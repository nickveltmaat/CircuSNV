# shellcheck shell=bash
# OpenCRAVAT annotation and matched-control read metrics.
# Sourced by CircuSNV.sh; uses its global settings.

# Annotate with OpenCRAVAT.
# Usage: annotate <input.txt (tab-delimited variants)> <run name> <output format>...
annotate() {
  local input=$1
  local name=$2
  shift 2
  echo -e "annotating $input with OpenCravat..."
  activate_env
  oc run "$input" \
    -l hg38 \
    -n "$name" --silent --mp "$THREADS" \
    -a cgc cadd_exome clinpred cosmic mutation_assessor thousandgenomes gnomad3 repeat \
    -t "$@"
  deactivate_env
}

# Function to add reads info from matched control to each mutation found in tumor sample 
add_matched_control_metrics() {
  local mutations="$1"
  local samplename="$2"
  local matched_control ctrl

  echo "[MATCHED CTRL] Adding matched control metrics for each mutation..."

  # find matched control (strip CR if present)
  matched_control=$(
    awk -F $'\t' -v s="$samplename" '$1==s{gsub(/\r/,"",$4); print $4; exit}' "$CrosslinkTable"
  )
  [[ -z "$matched_control" ]] && { echo "ERROR: no matched_control for $samplename" >&2; return 1; }

  # control BAM: found by name among the BAMs selected with -I
  ctrl=$(bam_for_sample "$matched_control")
  [[ -n "$ctrl" && -f "$ctrl" ]] || { echo "ERROR: matched control $matched_control is not among the BAMs selected with -I" >&2; return 1; }

  ensure_bam_index "$ctrl" "$MODULE_SAMTOOLS"

  local out="${mutations%.txt}.control_reads.txt"
  local merged="${mutations%.txt}.with_control.txt"

  # make temporary files
  local bedfile
  local pileupfile
  bedfile=$(mktemp "${TMPDIR:-/tmp}/ctrl_pos.XXXXXX.bed")
  pileupfile=$(mktemp "${TMPDIR:-/tmp}/ctrl_pileup.XXXXXX.txt")

  # cleanup on exit
  trap 'rm -f "$bedfile" "$pileupfile"' RETURN INT TERM

  # create BED with 0-based start, 1-based end for each mutation position
  # (also remove potential CRs)
  awk -F $'\t' 'BEGIN{OFS="\t"} {gsub(/\r/,"",$0); if(NF>=2 && $1!="" && $2!="") print $1, $2-1, $2}' "$mutations" > "$bedfile"

  # run mpileup once for all positions (-l accepts a BED), write stdout to pileupfile
  # use -A -B to include anomalous reads & disable BAQ, and the same base quality as the callers
  echo "[MATCHED CTRL] Running samtools mpileup for all positions..."
  samtools mpileup -f "$Reference" -l "$bedfile" -d 10000000 -A -B -Q "$Qual" "$ctrl" > "$pileupfile"

  # Parse the pileup and the mutation file in one awk run: first load the pileup lines into an
  # array keyed by chr:pos, then count the reference and alternative reads for each mutation.
  awk -v OFS="\t" -v CONTROL="$matched_control" -v OUT="$out" -v MERGED="$merged" '
    # Count the reads that support REF and ALT in a mpileup read-bases string. A match is "." or
    # ","; a mismatch is the base; an indel after a base is +<n><bases> or -<n><bases>. Upper
    # case is the forward strand, lower case the reverse strand: compare in upper case.
    #   SNV:   ALT is the ALT base only (another mismatch is neither REF nor ALT)
    #   indel: ALT is exactly this insertion or deletion, REF a base without an indel after it
    function count_ref_alt(s, REF, ALT,   i, L, c, sign, num, seq, wanted, snv) {
      N_REF = 0; N_ALT = 0
      REF = toupper(REF); ALT = toupper(ALT)
      snv = (length(REF) == 1 && length(ALT) == 1)
      if (length(ALT) > length(REF)) wanted = "+" substr(ALT, length(REF) + 1)
      else if (length(REF) > length(ALT)) wanted = "-" substr(REF, length(ALT) + 1)

      # remove start-of-read markers (^ and a mapping quality character) and end-of-read markers
      gsub(/\^./, "", s)
      gsub(/\$/, "", s)

      L = length(s); i = 1
      while (i <= L) {
        c = toupper(substr(s, i, 1)); i++
        sign = substr(s, i, 1); seq = ""
        if (sign == "+" || sign == "-") {
          i++; num = ""
          while (i <= L && substr(s, i, 1) ~ /[0-9]/) { num = num substr(s, i, 1); i++ }
          seq = sign toupper(substr(s, i, num + 0))
          i += num
        }
        if (c == "*" || c == "#") continue   # the base is deleted in this read
        if (snv) {
          if (c == "." || c == ",") N_REF++
          else if (c == ALT) N_ALT++
        } else {
          if (seq == "") N_REF++
          else if (seq == wanted) N_ALT++
        }
      }
    }

    # --- load pileup into array keyed by chr:pos ---
    # (by file name, not FNR==NR: the pileup is empty when the control has no reads here)
    FILENAME == ARGV[1] {
      # pileup format: chr pos ref depth read_bases qual...
      pile_rb[$1 ":" $2] = $5
      pile_dp[$1 ":" $2] = $4 + 0
      next
    }

    # --- process mutations file lines ---
    {
      # preserve original fields reliably even if info contains tabs (we assume tabs separate the standard 6 columns)
      chrom = $1; pos = $2; ref = $3; alt = $4; sample = $5
      # info might be empty or could contain tabs; reconstruct it starting at $6 if present
      info = ""
      if (NF >= 6) {
        info = $6
        for (i = 7; i <= NF; i++) info = info OFS $i
      }

      key = chrom ":" pos
      N_REF = 0; N_ALT = 0; dp = 0
      if (key in pile_rb) {
        count_ref_alt(pile_rb[key], ref, alt)
        dp = pile_dp[key]
      }

      # write control reads output (control name only)
      print chrom, pos, ref, alt, sample, CONTROL, N_REF, N_ALT, dp > OUT

      # build merged info: append CONTROL and counts to original info
      # write merged line: keep six-columns-like shape: chrom pos ref alt sample new_info
      print chrom, pos, ref, alt, sample, info "_CONTROL:" CONTROL "_CREF:" N_REF "_CALT:" N_ALT "_CDP:" dp > MERGED
    }
  ' "$pileupfile" "$mutations"

  echo "[MATCHED CTRL] Wrote control reads to: $out"
  echo "[MATCHED CTRL] Wrote merged input+control to: $merged"

  # cleanup (trap will remove tmp files)
  return 0
}
