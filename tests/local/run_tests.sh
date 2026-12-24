#!/usr/bin/env bash
# Local tests of the pipeline functions with stand-in tools (tests/local/stubs.sh) and made-up
# records. They check the glue between the tools: exit statuses, file handling, counting and
# option checks. They do not test the tools themselves, and do not replace a cluster test.
#
# Usage: bash tests/local/run_tests.sh [repository directory [case name pattern]]
#        for example: bash tests/local/run_tests.sh . 'control_*'
# Exit status: 0 = all tests passed, 1 = a test failed.
set -euo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
self="$here/$(basename "${BASH_SOURCE[0]}")"

# --- One case: runs in its own process with the settings of CircuSNV.sh (set -euo pipefail) ---

setup_case() {
  # shellcheck source=tests/local/stubs.sh
  source "$here/stubs.sh"
  local m
  for m in config args common inputs checks regions callers filters annotate mnv pon samples; do
    # shellcheck source=/dev/null
    source "$CIRCUSNV_HOME/lib/$m.sh"
  done
  apply_default_config
  set_default_options
  THREADS=3 SB=0.1 SBU=10
  ENV_DIR="$PWD/env"
  mkdir -p env/bin out
  echo 'deactivate() { :; }' > env/bin/activate
  Reference="$PWD/ref.fa"
  touch ref.fa S1.bam S1.bam.bai
  printf 'chr1\t50\t150\tA\nchr1\t250\t350\tB\nchr1\t450\t550\tC\nchr1\t650\t750\tD\nchr1\t850\t950\tE\n' > panel.bed
  REGIONS_PANEL="$PWD/panel.bed"
}

# Run a caller through the retry wrapper the way run_tumor_sample does; print its exit status
# and the number of records in the final per-caller VCF.
call() {
  local status=0 vcf="out/S1_$2.vcf.gz" n=0
  run_caller_with_retries "$1" "$PWD/S1.bam" "$PWD/out/" "$PWD/panel.bed" "${ATTEMPTS:-1}" 0 >&2 &
  wait "$!" || status=$?
  [[ -f "$vcf" ]] && n=$(grep -vc '^#' "$vcf" || true)
  if (( status == 0 )); then echo "ok $n"; else echo "failed"; fi
}

control_counts() { # prints CREF CALT per variant
  printf 'samplename\ttimepoint\tcorresponding_baseline\tmatched_control\nS1\tbaseline\t\tC1\n' > table.tsv
  CrosslinkTable=table.tsv
  touch C1.bam C1.bam.bai
  INPUT_ARGS=(S1.bam C1.bam)
  resolve_inputs
  STUB_PILEUP="$PWD/pileup.txt"; export STUB_PILEUP
  ( add_matched_control_metrics variants.txt S1 ) >&2
  sed 's/.*_CREF:\([0-9]*\)_CALT:\([0-9]*\)_.*/\1 \2/' variants.with_control.txt | paste -sd' ' -
}

validate() { # validate_args exits on errors: print the first error, or 'valid'
  touch L.bed
  set_default_options
  parse_args -I S1.bam -R ref.fa -L L.bed "$@"
  ( validate_args ) > v.txt 2>&1 && echo valid || head -n 1 v.txt
}

run_case() {
  case "$1" in
    vardict_ok)            call Vardict VarDict;;
    vardict_killed)        STUB_VARDICT_DIES=1; export STUB_VARDICT_DIES; call Vardict VarDict;;
    mutect2_ok)            call Mutect2 Mutect2;;
    mutect2_filter_dies)   STUB_GATK_DIES=FilterMutectCalls; export STUB_GATK_DIES; call Mutect2 Mutect2;;
    sinvict_ok)            call Sinvict SiNVICT;;
    sinvict_chunk_fails)   STUB_READCOUNT_FAILS=bed_chunk_01; export STUB_READCOUNT_FAILS; call Sinvict SiNVICT;;
    lofreq_ok)             call Lofreq LoFreq;;
    lofreq_retry)          ATTEMPTS=2 STUB_FAIL=filter STUB_FAIL_ONCE="$PWD/once"; export STUB_FAIL STUB_FAIL_ONCE; call Lofreq LoFreq;;
    norm_fails)            STUB_FAIL=norm; export STUB_FAIL; call Vardict VarDict;;
    index_stale)
      echo old > S1.bam.bai; touch -d '2 hours ago' S1.bam.bai; echo new > S1.bam
      ensure_bam_index "$PWD/S1.bam" x >&2; cat S1.bam.bai;;
    index_current)
      echo bam > S1.bam; touch -d '2 hours ago' S1.bam; echo kept > S1.bam.bai
      ensure_bam_index "$PWD/S1.bam" x >&2; cat S1.bam.bai;;
    control_snv)
      printf 'chr1\t100\tC\tT\tS1\tx\n' > variants.txt
      printf 'chr1\t100\tC\t15\t....,,,,TTtAaG.+1G\tI\n' > pileup.txt; control_counts;;
    control_indels)
      printf 'chr1\t200\tA\tAG\tS1\tx\nchr1\t300\tAG\tA\tS1\tx\n' > variants.txt
      printf 'chr1\t200\tA\t9\t.+1G.+1G,+1g,+1g,+1g.,.,\tI\nchr1\t300\tA\t4\t.-1G,-1g.,\tI\n' > pileup.txt; control_counts;;
    control_no_reads)
      printf 'chr1\t100\tC\tT\tS1\tx\n' > variants.txt; : > pileup.txt; control_counts;;
    control_mpileup_fails) # stops after the first of two positions
      printf 'chr1\t100\tC\tT\tS1\tx\nchr1\t200\tC\tT\tS1\tx\n' > variants.txt
      printf 'chr1\t100\tC\t2\t.T\tI\nchr1\t200\tC\t2\t.T\tI\n' > pileup.txt
      STUB_MPILEUP_FAILS=1; export STUB_MPILEUP_FAILS; control_counts;;
    unmet_bin_edge)
      printf 'chr1\t0\t10\t0.95\nchr1\t10\t20\t0.10\n' > unmet.bed
      printf 'chr1\t9\tA\tG\ta\nchr1\t10\tA\tG\tb\nchr1\t11\tA\tG\tc\n' > m.txt
      unmet_filter S1 m.txt unmet.bed 0.90 test >&2; cut -f2 m.txt | paste -sd' ' -;;
    unmet_download_dies)
      printf 'chr1\t9\tA\tG\ta\n' > m.txt; STUB_IGVTOOLS_DIES=1; export STUB_IGVTOOLS_DIES
      ( unmet_filter S1 m.txt unmet.bed 0.90 test ) >&2 & wait "$!" || true
      [[ -e unmet.bed ]] && echo "half file left" || echo "nothing left";;
    pon_indel_position)
      printf '##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tAG\tA\t.\tPASS\t.\nchr1\t200\t.\tC\tT\t.\tPASS\t.\n' > pon.vcf
      printf 'chr1\t100\tA\tAG\ti1\nchr1\t100\tA\tT\ti2\nchr1\t200\tC\tCA\ti3\nchr2\t100\tA\tAG\ti4\n' > m.txt
      pon_indel_position_filter S1 m.txt pon.vcf >&2; cut -f5 m.txt | paste -sd' ' -;;
    mnv_copy)
      printf 'samplename\ttimepoint\tcorresponding_baseline\nB1\tbaseline\t\nF1\tfollow-up\tB1\n' > table.tsv
      CrosslinkTable=table.tsv; MNV=true; echo "$(needs_mnv_input B1) $(needs_mnv_input F1)";;
    strand_symmetric) # 9/10 and 10/9 supporting reads must be treated alike
      u=$(strand_bias_upper 0.9); awk -v u="$u" 'BEGIN { print (9/10 >= 0.9), (10/9 <= u), (10/8 <= u) }';;
    strand_exact)  u=$(strand_bias_upper 0.025); awk -v u="$u" 'BEGIN { print (40/1 <= u), (41/1 <= u) }';;
    strand_above_1)        validate -S 1.5;;
    strand_valid)          validate -S 0.025;;
    slurm_without_cpus)    THREADS=""; SLURM_JOB_ID=1; unset SLURM_CPUS_PER_TASK; validate;;
    slurm_with_threads)    SLURM_JOB_ID=1; unset SLURM_CPUS_PER_TASK; validate --threads 4;;
    pon_dir_without_bams)  mkdir -p normals; validate -P normals;;
    input_same_name)       mkdir -p a b; touch a/X.bam b/X.bam; INPUT_ARGS=('[ab]'); resolve_inputs; echo "${INPUT_PROBLEMS[0]}";;
    input_glob)            mkdir -p a b; touch a/X.bam a/X.bam.bai b/Y.bam; INPUT_ARGS=('[ab]/*'); resolve_inputs; echo "${INPUT_BAMS[*]}";;
    table_windows)         printf 'samplename\ttimepoint\r\nS1\tbaseline\r\n' > table.tsv; CrosslinkTable=table.tsv; crosslink_sample_order;;
    table_typo)            printf 'samplename\ttimepoint\nS1\tbaseline\nS2\tfollowup\n' > table.tsv; CrosslinkTable=table.tsv; crosslink_warnings;;
    table_no_header)       printf 'S1\tbaseline\nS2\tbaseline\n' > table.tsv; CrosslinkTable=table.tsv; INPUT_ARGS=(S1.bam); resolve_inputs; crosslink_problems | head -n 1;;
    table_no_baseline)
      printf 'samplename\ttimepoint\tcorresponding_baseline\nS1\tfollow-up\tB9\n' > table.tsv
      CrosslinkTable=table.tsv; MNV=true; INPUT_ARGS=(S1.bam); resolve_inputs; crosslink_problems;;
    sinvict_vaf)
      printf 'chr1\t100\tg\tA\t10000\tG\t14\t0.14\t+:7\t-:7\t0.5\tSomatic\n' > calls.txt
      python3 "$CIRCUSNV_HOME/scripts/sinvict_to_vcf2.py" calls.txt o.vcf ref.fa; grep -v '^#' o.vcf | cut -f10 | cut -d: -f2;;
    contig_other)
      printf 'chrM\t5\tA\tG\t1001\nchr2\t5\tA\tG\t1001\nchrX\t5\tA\tG\t1001\n' > sites.txt
      python3 "$CIRCUSNV_HOME/scripts/isec_to_vcf.py" sites.txt o.vcf FALSE; grep -o 'ID=[^>]*' o.vcf | paste -sd' ' -;;
    finish_pon)       pon_case 'chr1\t30\tA\tT\t11\n';;
    finish_pon_empty) pon_case '';;
    finish_pon_none)  : > none; for f in BLACKLIST_combined PoN_Sinvict PoN_Mutect2 PoN_Lofreq PoN_Vardict; do cp none $f.txt; done
      python3 "$CIRCUSNV_HOME/scripts/finish_pon.py" 20 . && echo "$(wc -c < BLACKLIST_combined_complete.txt) bytes";;
    merge_pon)      merge_case 'chr1\t100\tA\tG\t10\n';;
    merge_nothing_left) merge_case '';;
    compare_url_row)
      python3 - <<'PY'
import openpyxl, os
for d, vaf in (('A', 0.1), ('B', 0.2)):
    os.makedirs(d + '/S')
    w = openpyxl.Workbook(); w.active.title = 'Variant'
    w.active.append(['chr1', 100, 'https://example.org/rs1', vaf]); w.save(d + '/S/f.xlsx')
PY
      python3 "$CIRCUSNV_HOME/tests/nibbler/compare_outputs.py" A B | tail -n 1;;
    compare_empty)
      mkdir -p A B; python3 "$CIRCUSNV_HOME/tests/nibbler/compare_outputs.py" A B | tail -n 1;;
    *) echo "unknown case $1"; return 1;;
  esac
}

# finish_pon.py with two normals; $1 = the variants of LoFreq in the normals
pon_case() {
  printf 'chrX\t10\tA\tG\t0101\nchr2\t20\tA\tAG\t0101\n' > BLACKLIST_combined.txt
  printf 'chr10\t5\tC\tT\t10\n' > PoN_Sinvict.txt
  printf 'chr2\t20\tA\tAG\t11\n' > PoN_Mutect2.txt
  printf 'chr2\t20\tA\tAG\t11\nchrX\t10\tA\tG\t11\n' > PoN_Vardict.txt
  printf "$1" > PoN_Lofreq.txt
  python3 "$CIRCUSNV_HOME/scripts/finish_pon.py" 20 .
  tr '\t' ':' < BLACKLIST_combined_complete.txt | paste -sd' ' -
}

# merge_variants.py in 'pon' mode: one variant called by all tools; $1 = what the PoN left over
merge_case() {
  mkdir -p o/S1/isec/PoN-filtered
  local h='##x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'
  printf 'chr1\t100\tA\tG\t1111\n' > o/S1/isec/sites.txt
  printf "$1" > o/S1/isec/PoN-filtered/sites.txt
  printf "$h\tFORMAT\tcalls_level1.sinvict\nchr1\t100\t.\tA\tG\t.\tPASS\t.\tDP:VAF:MDP:MSB\t100:0.1:10:5,5\n" | gzip > o/S1/isec/0000.vcf.gz
  printf "$h\tFORMAT\tS1\nchr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:AD:AF:DP\t0/1:90,10:0.1:100\n" | gzip > o/S1/isec/0001.vcf.gz
  printf "$h\nchr1\t100\t.\tA\tG\t.\tPASS\tDP=100;AF=0.1;SB=0;DP4=45,45,5,5\n" | gzip > o/S1/isec/0002.vcf.gz
  printf "$h\tFORMAT\tS1\nchr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP:VD:AD:AF\t0/1:100:10:90,10:0.1\n" | gzip > o/S1/isec/0003.vcf.gz
  python3 "$CIRCUSNV_HOME/scripts/merge_variants.py" S1 pon o
  if [[ -s o/S1/merged_vcfs.txt ]]; then cat o/S1/merged_vcfs.txt; else echo "empty list"; fi
}

if [[ "${1:-}" == "--case" ]]; then
  setup_case
  run_case "$2"
  exit
fi

# --- The test run --------------------------------------------------------------------------

repo=$(cd "${1:-$here/../..}" && pwd)
pattern=${2:-*}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir "$work/bin"
# On Windows 'python3' can be a shortcut to the app store that does not run anything
if ! python3 -c '' >/dev/null 2>&1; then
  printf '#!/bin/bash\nexec python "$@"\n' > "$work/bin/python3"
  chmod +x "$work/bin/python3"
fi

# The cases do not depend on each other: they run side by side, each in its own directory, and
# are reported in the order below.
max_jobs=$(nproc 2>/dev/null || echo 4)
(( max_jobs <= 16 )) || max_jobs=16
running=0
names=() wanted=() labels=()

# Usage: expect <case> <expected last line of the output (a pattern)> <what is tested>
expect() {
  # shellcheck disable=SC2053  # a pattern
  [[ "$1" == $pattern ]] || return 0
  names+=("$1") wanted+=("$2") labels+=("$3")
  mkdir "$work/$1"
  if (( running >= max_jobs )); then wait -n || true; running=$((running - 1)); fi
  ( cd "$work/$1" && PATH="$work/bin:$PATH" CIRCUSNV_HOME="$repo" bash "$self" --case "$1" > stdout.txt 2> stderr.txt ) &
  running=$((running + 1))
}

expect vardict_ok           "ok 10"  "VarDict: complete output is accepted"
expect vardict_killed       "failed" "VarDict killed halfway: not accepted as a result"
expect mutect2_ok           "ok 10"  "Mutect2: complete output is accepted"
expect mutect2_filter_dies  "failed" "FilterMutectCalls stops halfway: not accepted"
expect sinvict_ok           "ok 5"   "SiNVICT: complete output is accepted"
expect sinvict_chunk_fails  "failed" "bam-readcount fails for one part of the panel: not accepted"
expect lofreq_ok            "ok 1"   "LoFreq: complete output is accepted"
expect lofreq_retry         "ok 1"   "LoFreq: a second attempt works after a failed first one"
expect norm_fails           "failed" "bcftools norm stops halfway: not accepted"
expect index_stale          "index of new" "BAM index older than its BAM is rebuilt"
expect index_current        "kept"   "a current BAM index is kept"
expect control_snv          "9 3"    "matched control, SNV: only the ALT base counts as ALT"
expect control_indels       "4 5 2 2" "matched control, indels: both strands are counted"
expect control_no_reads     "0 0"    "matched control without reads at the variants: 0 counts"
expect control_mpileup_fails "(stopped*" "matched control: a failing mpileup is not reported as 0 reads"
expect unmet_bin_edge       "11"     "UNMET: a variant gets the score of its own position"
expect unmet_download_dies  "nothing left" "UNMET: a failed download leaves no half score file"
expect pon_indel_position   "i2 i3 i4" "PoN: indels at a PoN indel position are removed, SNVs kept"
expect mnv_copy             "true false" "MNV input: baselines yes, follow-ups no"
expect strand_symmetric     "1 1 0"  "strand bias: 9/10 and 10/9 are treated alike"
expect strand_exact         "1 0"    "strand bias: the limit itself (40/1 at 0.025) still passes"
expect strand_above_1       "ERROR: -S/--strand-bias*" "strand bias above 1 (nothing can pass) is refused"
expect strand_valid         "valid"  "strand bias 0.025 is accepted"
expect slurm_without_cpus   "ERROR: running under Slurm without --cpus-per-task*" "Slurm job without --cpus-per-task is refused"
expect slurm_with_threads   "valid"  "Slurm job without --cpus-per-task, but with --threads"
expect pon_dir_without_bams "ERROR: *no .bam files*" "-P directory without BAM files is refused"
expect input_same_name      "-I: two BAM files for sample 'X'*" "-I: two BAMs with the same sample name are refused"
expect input_glob           "a/X.bam b/Y.bam" "-I: a pattern over two directories, indexes skipped"
expect table_windows        "S1"     "crosslink table with Windows line endings and two columns"
expect table_typo           "*S2*followup*" "crosslink table: an unknown timepoint is reported"
expect table_no_header      "*header*" "crosslink table without a header line is reported"
expect table_no_baseline    "*S1*B9*" "crosslink table: a follow-up without its baseline is reported"
expect sinvict_vaf          "0.0014" "SiNVICT: the VAF is not rounded to 0.1%"
expect contig_other         "ID=chr2 ID=chrX ID=chrM" "VCF header: contigs other than chr1-22, X and Y"
expect finish_pon           "chr1:30:A:T:0010 chr2:20:A:AG:0101 chr10:5:C:T:1000 chrX:10:A:G:0101" "PoN: variants of a single tool are added"
expect finish_pon_empty     "chr2:20:A:AG:0101 chr10:5:C:T:1000 chrX:10:A:G:0101" "PoN: a tool without calls in the normals"
expect finish_pon_none      "0 bytes" "PoN: no variants at all"
expect merge_pon            "chr1	100	A	G	SV-M2-LF-VD:1111_AF:0.1_DP:100_MRD:10" "merging the metrics of the callers"
expect merge_nothing_left   "empty list" "merging: no variant left after the PoN"
expect compare_url_row      "Result: DIFFERENT" "compare_outputs: a variant row with a URL is compared"
expect compare_empty        "Result: ERROR (no files*" "compare_outputs: two empty directories are not IDENTICAL"

wait || true
passed=0
failed=0
for i in "${!names[@]}"; do
  dir="$work/${names[$i]}"
  got=$(tail -n 1 "$dir/stdout.txt" | tr -d '\r')
  [[ -n "$got" ]] || got="(stopped: $(tail -n 1 "$dir/stderr.txt" | tr -d '\r'))"
  # shellcheck disable=SC2053  # the expected value is a pattern
  if [[ "$got" == ${wanted[$i]} ]]; then
    passed=$((passed + 1)); echo "PASS  ${labels[$i]}"
  else
    failed=$((failed + 1)); echo "FAIL  ${labels[$i]}"
    echo "        expected: ${wanted[$i]}"; echo "        got:      $got"
  fi
done

echo
echo "$passed passed, $failed failed"
(( failed == 0 ))
