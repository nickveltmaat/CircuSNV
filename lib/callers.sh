# shellcheck shell=bash
# Variant callers (VarDict, Mutect2, LoFreq, SiNVICT), VCF normalisation and the retry wrapper.
# Sourced by CircuSNV.sh; uses its global settings.
#
# Each caller takes <input.bam> <output_dir> <regions.bed> and writes <sample>_<Tool>_RAW.vcf
# (strand-bias filtered) and <sample>_<Tool>.vcf.gz (+ .csi, all filters, normalised, restricted
# to the panel). When the sample builds its own MNV input (KEEP_MNV_INPUT=true, set per sample
# by run_tumor_sample), it also copies its unfiltered intermediate VCF into
# <output_dir>/mnvcalling. <regions.bed> is where the caller looks; with MNV flanking it is wider
# than the panel.
#
# A caller stops at the first step that fails (set -e, pipefail) and returns its status. A tool
# that is killed halfway leaves a VCF that looks complete, so no step may fail unnoticed: write
# the steps as separate commands ('a && b' hides a failing a from set -e) and start a caller
# only through run_caller_with_retries.

# Copy unfiltered caller output into <output_dir>/mnvcalling, only when the sample builds its own
# MNV input: not for a follow-up sample (it reuses its baseline's MNVs), not with -H false and
# not for the normals of the panel of normals (KEEP_MNV_INPUT unset).
# Usage: copy_mnv_input <output_dir> <file>...
copy_mnv_input() {
  local out=$1
  shift
  [[ "${KEEP_MNV_INPUT:-false}" == "true" ]] || return 0
  cp "$@" "$out/mnvcalling"
}

# Normalize, atomize, restrict to the panel, compress and index a filtered VCF. Writes
# <output_vcf>.gz (+ .csi). Normalisation can move a record to the edge of a region, so the
# panel restriction comes after it.
# Usage: process_vcf <input.vcf[.gz]> <output.vcf> <label for the log>
process_vcf() {
  local input_vcf=$1
  local output_vcf=$2
  local label=$3

  bcftools norm -O v -m -any -f "$Reference" -a --atom-overlaps . -c w "$input_vcf" | bcftools norm -d all -O z -o "${output_vcf}.unrestricted.gz"
  restrict_to_regions "${output_vcf}.unrestricted.gz" "${output_vcf}.gz" "$REGIONS_PANEL" "$label"
  rm -f "${output_vcf}.unrestricted.gz"
  bcftools index -f "${output_vcf}.gz"
}

Vardict() { #1: Input .bam file   #2 Output folder   #3 Regions BED
  local bam=$1
  local out=${2%/}
  local regions=$3
  local base_name
  base_name=$(basename "$bam" .bam)
  echo "Analyzing ${base_name} with VarDict..."
  (
    load_module "$MODULE_R"
    load_modules

    vardict-java -th "$THREADS" -r 1 -G "$Reference" -f 0.00000000001 -N "$base_name" -I 20 -L 20 -Y 20 --nosv --deldupvar -q "$Qual" -Q "$Qual" -b "$bam" -c 1 -S 2 -E 3 -g 4 "$regions" | \
    teststrandbias.R | var2vcf_valid.pl -S -N "$base_name" -E -f 0.00000000001 > "$out/${base_name}_VarDict_RAW_inter.vcf"

    bcftools filter -O v -i "(FORMAT/ALD[0:0]/FORMAT/ALD[0:1]) >= ${SB} & (FORMAT/ALD[0:0]/FORMAT/ALD[0:1]) <= ${SBU} & (INFO/ODDRATIO[0]) > 0 & INFO/PMEAN < 67" \
    "$out/${base_name}_VarDict_RAW_inter.vcf" 2>/dev/null > "$out/${base_name}_VarDict_RAW.vcf"

    bgzip -c "$out/${base_name}_VarDict_RAW.vcf" > "$out/${base_name}_VarDict_inter.vcf.gz"
    bcftools index -f "$out/${base_name}_VarDict_inter.vcf.gz"
    copy_mnv_input "$out" "$out/${base_name}_VarDict_inter.vc"*
    bcftools filter -O z -i "FORMAT/DP > ${RDP} & FORMAT/AF > ${VAF} & FORMAT/VD > ${MRD}" "$out/${base_name}_VarDict_inter.vcf.gz" > "$out/${base_name}_VarDict_inter2.vcf.gz"
    process_vcf "$out/${base_name}_VarDict_inter2.vcf.gz" "$out/${base_name}_VarDict.vcf" "$base_name VarDict"
    # Only VarDict's own intermediates: the callers run in parallel in the same directory
    rm -rf "$out/${base_name}_VarDict"*inter*.*
    echo -e "VarDict DONE for $base_name\n"
  )
}

Mutect2() { #1: Input .bam file    #2: Output folder    #3 Regions BED
  local bam=$1
  local out=${2%/}
  local regions=$3
  local base_name
  base_name=$(basename "$bam" .bam)
  echo "Analyzing ${base_name} with Mutect2..."
  (
    load_module "$MODULE_GATK"
    load_modules

    gatk --java-options "-Xmx$MUTECT2_JAVA_MEM" Mutect2 --QUIET --verbosity ERROR --create-output-variant-index false --native-pair-hmm-threads "$THREADS" --min-base-quality-score "$Qual" --callable-depth 10 --minimum-allele-fraction 0.00000000001 -R "$Reference" -I "$bam" -O "$out/${base_name}_Mutect2_RAW.vcf" -L "$regions"
    gatk FilterMutectCalls --QUIET --verbosity ERROR --create-output-variant-index false --min-allele-fraction 0.00000000001 -R "$Reference" -V "$out/${base_name}_Mutect2_RAW.vcf" -O "$out/${base_name}_M2_Fstats1.vcf"
    bcftools filter -O v -i "(FORMAT/SB[0:2]/FORMAT/SB[0:3]) >= ${SB} & (FORMAT/SB[0:2]/FORMAT/SB[0:3]) <= ${SBU}" "$out/${base_name}_M2_Fstats1.vcf" > "$out/${base_name}_M2_Fstats.vcf"

    grep -v '^##contig=<ID=chrUn\|^##contig=<ID=HLA' "$out/${base_name}_M2_Fstats.vcf" | grep -v '_alt' | grep -v '_random' > "$out/${base_name}_M2_F2stats.vcf"
    copy_mnv_input "$out" "$out/${base_name}_M2_F2stats.vc"*
    bcftools filter -O z -i "FORMAT/DP > ${RDP} & FORMAT/AF > ${VAF} & FORMAT/AD[0:1] > ${MRD}" "$out/${base_name}_M2_F2stats.vcf" > "$out/${base_name}M2_F3stats.vcf.gz"
    process_vcf "$out/${base_name}M2_F3stats.vcf.gz" "$out/${base_name}_Mutect2.vcf" "$base_name Mutect2"

    rm -rf "$out/${base_name}"*tats.*
    echo -e "Mutect2 DONE for $base_name\n"
  )
}

Lofreq() { #1: Input .bam file    #2: Output folder    #3 Regions BED
  local bam=$1
  local out=${2%/}
  local regions=$3
  local base_name
  base_name=$(basename "$bam" .bam)
  echo "Analyzing ${base_name} with LoFreq..."
  (
    load_modules
    load_module "$MODULE_SAMTOOLS"

    # Temporary BAM with only the reads that touch the target regions. LoFreq then calls on
    # the whole of these reads, so it also reports positions up to a read length outside the
    # regions; process_vcf and the MNV input remove those afterwards.
    local tmpbam
    tmpbam=$(mktemp --suffix=.bam "$out/${base_name}_regions_XXXX")
    # Remove the temporary BAM also when a step below fails
    trap 'rm -f "$tmpbam" "$tmpbam.bai"' EXIT
    samtools view -b -M -L "$regions" "$bam" -o "$tmpbam"
    samtools index "$tmpbam"

    # 1) one multi-threaded LoFreq run on the subset BAM. LoFreq refuses to overwrite its
    # output, so remove what an earlier attempt left.
    rm -f "$out/${base_name}_LoFreq_inter.vcf"
    lofreq call-parallel \
      --pp-threads "$THREADS" \
      --no-default-filter \
      --call-indels \
      -C 10 \
      -f "$Reference" \
      -q "$Qual" -Q "$Qual" \
      -o "$out/${base_name}_LoFreq_inter.vcf" \
      "$tmpbam"

    # 2) dedupe
    awk '!seen[$0]++' "$out/${base_name}_LoFreq_inter.vcf" \
      > "$out/${base_name}_LoFreq_inter_RAW.vcf"

    # 3) DP4 strand-bias filter
    bcftools filter -O v \
      -i "(INFO/DP4[2]/INFO/DP4[3]) >= ${SB} & (INFO/DP4[2]/INFO/DP4[3]) <= ${SBU}" \
      "$out/${base_name}_LoFreq_inter_RAW.vcf" \
      > "$out/${base_name}_LoFreq_RAW.vcf"

    # 4) compress & index
    bgzip -c "$out/${base_name}_LoFreq_RAW.vcf" \
      > "$out/${base_name}_LoFreq_inter.vcf.gz"
    bcftools index -f "$out/${base_name}_LoFreq_inter.vcf.gz"
    copy_mnv_input "$out" "$out/${base_name}_LoFreq_inter.vcf."*

    # 5) final DP+AF+MRD filter
    bcftools filter -O z \
      -i "INFO/DP > ${RDP} & INFO/AF > ${VAF} & INFO/DP4[2]+INFO/DP4[3] > ${MRD}" \
      "$out/${base_name}_LoFreq_inter.vcf.gz" \
      > "$out/${base_name}_LoFreq_inter2.vcf.gz"
    process_vcf "$out/${base_name}_LoFreq_inter2.vcf.gz" \
                "$out/${base_name}_LoFreq.vcf" "$base_name LoFreq"

    rm -f "$tmpbam" "$tmpbam.bai"
    rm -rf "$out/${base_name}_LoFreq_inter"*.*
    echo -e "LoFreq DONE for $base_name\n"
  )
}

# Run bam-readcount for one BED chunk (used by Sinvict). Its messages (many, about single reads)
# are only shown when it fails. They are kept next to the chunk, not in the readcount directory:
# SiNVICT reads every file in there.
run_bam_readcount() {
  local bam=$1
  local chunk_file=$2
  local output_file=$3
  load_modules
  local messages="${chunk_file%.bed}.err" status=0
  bam-readcount -l "$chunk_file" -w 1 -b "$Qual" -f "$Reference" "$bam" 2> "$messages" > "$output_file" || status=$?
  if (( status != 0 )); then
    echo "ERROR: bam-readcount failed (exit $status) for $(basename "$chunk_file")" >&2
    tail -n 3 "$messages" >&2
  fi
  return "$status"
}

Sinvict() { #1: Input .bam file    #2: Output folder    #3 Regions BED
  local bam=$1
  local out=${2%/}
  local regions=$3
  local base_name chunk_file header_lines
  base_name=$(basename "$bam" .bam)
  echo "Analyzing ${base_name} with bam-readcount && SiNVICT..."

  local readcount_dir="$out/${base_name}_SiNVICT_inter_bamreadcount"
  mkdir -p "$readcount_dir/"

  # Number of chunks for parallel processing
  local N=$THREADS

  # Split the BED file into N chunks (excluding the header lines) and add the header lines back to each chunk
  # (grep exits 1 when the BED has no header lines; that is not an error)
  header_lines=$( { grep -P "^browser|^track" "$regions" || true; } | wc -l)
  tail -n +$((header_lines + 1)) "$regions" | split -l $((($(wc -l < "$regions") - header_lines) / N + 1)) -d -a 2 --additional-suffix=.bed - "$out/bed_chunk_"

  for chunk_file in "$out/bed_chunk_"*.bed; do
    { grep -P "^browser|^track" "$regions" || true; cat "$chunk_file"; } > "${chunk_file}.tmp"
    mv "${chunk_file}.tmp" "$chunk_file"
  done

  # Run bam-readcount in parallel using background jobs; a chunk that fails would leave its part
  # of the panel without calls
  (
    local pids=() pid
    for chunk_file in "$out/bed_chunk_"*.bed; do
      run_bam_readcount "$bam" "$chunk_file" "$readcount_dir/output_$(basename "$chunk_file" .bed).bamreadcount" & pids+=($!)
    done
    for pid in "${pids[@]}"; do
      wait "$pid"
    done
    echo 'bamreadcount finished'
  )

  # Merge bam-readcount output files
  cat "$readcount_dir/output_"*.bamreadcount > "$readcount_dir/output.bamreadcount"

  # Run SiNVICT on the bam-readcount directory. The trailing slashes on -t and -o are kept
  # exactly as before, because SiNVICT builds its file paths from these strings.
  (
    load_module "$MODULE_HTSLIB"
    sinvict -m 10 -t "$readcount_dir/" -o "$out/"
  )

  (
    load_module "$MODULE_SAMTOOLS"
    pythonscript "$CIRCUSNV_HOME/scripts/sinvict_to_vcf2.py" "$out/calls_level1.sinvict" "$out/${base_name}_SiNVICT_inter.vcf" "$Reference"
  )

  (
    load_modules

    bcftools sort -o "$out/${base_name}_SiNVICT_inter_RAW1.vcf" -O v "$out/${base_name}_SiNVICT_inter.vcf"
    bcftools filter -O v -i "(FORMAT/MSB[0:0]/FORMAT/MSB[0:1]) >= ${SB} & (FORMAT/MSB[0:0]/FORMAT/MSB[0:1]) <= ${SBU}" "$out/${base_name}_SiNVICT_inter_RAW1.vcf" > "$out/${base_name}_SiNVICT_RAW.vcf"
    bgzip -c "$out/${base_name}_SiNVICT_RAW.vcf" > "$out/${base_name}_SiNVICT_inter_RAW.vcf.gz"

    bcftools index -f "$out/${base_name}_SiNVICT_inter_RAW.vcf.gz"
    copy_mnv_input "$out" "$out/${base_name}_SiNVICT_inter_RAW.vc"*

    bcftools filter -O z -i "FORMAT/DP > ${RDP} & FORMAT/VAF > ${VAF} & FORMAT/MDP > ${MRD}" "$out/${base_name}_SiNVICT_inter_RAW.vcf.gz" > "$out/${base_name}_SiNVICT_inter3.vcf.gz"
    process_vcf "$out/${base_name}_SiNVICT_inter3.vcf.gz" "$out/${base_name}_SiNVICT.vcf" "$base_name SiNVICT"

    rm -rf "$out/"*SiNVICT_inter* "$out/"*alls_level* "$out/"*bed_chunk_*
    echo -e "SiNVICT DONE for $base_name\n"
  )
}

# Retry wrapper: an attempt counts only when the caller returned 0 and its files exist.
# Usage: run_caller_with_retries <caller function> <bam> <outdir> <regions.bed> [max_attempts] [sleep_seconds]
run_caller_with_retries() {
  local caller="$1"; shift
  local bam="$1"; shift
  local outdir="${1%/}"; shift
  local regions="$1"; shift
  local max_attempts="${1:-3}"; shift || true
  local sleep_seconds="${1:-10}"; shift || true

  local base
  base=$(basename "$bam" .bam)

  # Expected outputs for each caller
  local expected=()
  case "$caller" in
    Vardict)
      expected+=("$outdir/${base}_VarDict_RAW.vcf" "$outdir/${base}_VarDict.vcf.gz.csi")
      ;;
    Mutect2)
      expected+=("$outdir/${base}_Mutect2_RAW.vcf" "$outdir/${base}_Mutect2.vcf.gz.csi")
      ;;
    Lofreq)
      expected+=("$outdir/${base}_LoFreq_RAW.vcf" "$outdir/${base}_LoFreq.vcf.gz.csi")
      ;;
    Sinvict|SiNVICT|SiNVict)
      expected+=("$outdir/${base}_SiNVICT_RAW.vcf" "$outdir/${base}_SiNVICT.vcf.gz.csi")
      ;;
    *)
      echo "run_caller_with_retries: unknown caller '$caller'" >&2
      return 2
      ;;
  esac

  local attempt=1
  local missing f status
  while (( attempt <= max_attempts )); do
    echo "[${caller}] attempt ${attempt}/${max_attempts} for sample ${base} (outdir=${outdir})"

    # The caller runs as a background job that is waited for: tested directly with if or ||, it
    # would run with set -e switched off, and a step that fails halfway would go unnoticed.
    status=0
    ( "$caller" "$bam" "$outdir" "$regions" ) &
    wait "$!" || status=$?

    # Verify expected files exist and are non-empty
    missing=()
    for f in "${expected[@]}"; do
      if [[ ! -s "$f" ]]; then
        missing+=("$f")
      fi
    done

    if (( status == 0 && ${#missing[@]} == 0 )); then
      echo "[${caller}] success for ${base}"
      return 0
    fi

    echo "[${caller}] attempt $attempt failed: exit status $status, missing or empty: ${missing[*]:-none}" >&2
    if (( attempt < max_attempts )); then
      echo "[${caller}] retrying in ${sleep_seconds}s..."
      sleep "$sleep_seconds"
    fi
    attempt=$((attempt + 1))
  done

  echo "[${caller}] failed after ${max_attempts} attempts for ${base}" >&2
  return 1
}
