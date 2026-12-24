# shellcheck shell=bash
# Stand-ins for the external tools, as functions (fast, and nothing to install). They pass
# made-up records through and can be told to fail; they do none of the real work. Files that
# the pipeline names .gz are plain text here. Sourced by run_tests.sh.

module() { :; }

# Print the header and the records of a VCF ($1, or stdin); $2 = 1: records only; $3 = 1: only
# the first half of the records. Without a header: status 1, as bcftools does.
vcf_records() {
  local line n=0 i records=() header=0
  while IFS= read -r line; do
    if [[ "$line" == \#* ]]; then header=1; [[ "$2" == 1 ]] || printf '%s\n' "$line"; else records+=("$line"); fi
  done < "${1:-/dev/stdin}"
  (( header )) || return 1
  n=${#records[@]}
  if [[ "$3" == 1 ]]; then n=$((n / 2)); fi
  for ((i = 0; i < n; i++)); do printf '%s\n' "${records[$i]}"; done
}

# STUB_FAIL=<subcommand>: that subcommand writes half of its records and fails; with
# STUB_FAIL_ONCE=<file> only the first time (until <file> exists).
bcftools() (
  sub=$1; shift
  out="" body=0 file="" fail=0
  while [[ $# -gt 0 ]]; do
    case "$1" in
      -o) out=$2; shift 2;;
      -H) body=1; shift;;
      -f) if [[ "$sub" == index ]]; then shift; else shift 2; fi;;
      -O|-T|--targets-overlap|-m|-c|-d|-i|-p|-n|--atom-overlaps) shift 2;;
      -*) shift;;
      *) file=$1; shift;;
    esac
  done
  if [[ "${STUB_FAIL:-}" == "$sub" ]]; then
    fail=1
    if [[ -n "${STUB_FAIL_ONCE:-}" ]]; then
      if [[ -e "$STUB_FAIL_ONCE" ]]; then fail=0; else : > "$STUB_FAIL_ONCE"; fi
    fi
  fi
  if [[ "$sub" == index ]]; then
    (( fail == 0 )) || exit 1
    echo index > "$file.csi"
    exit 0
  fi
  vcf_records "$file" "$body" "$fail" > "${out:-/dev/stdout}" || exit 1
  exit "$fail"
)

bgzip() { [[ "$1" == "-c" ]] && shift; printf '%s\n' "$(< "$1")"; }

vcf_header() { printf '##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'; }

# Ten calls; STUB_VARDICT_DIES=1: killed after four of them (as by the out-of-memory killer)
vardict-java() (
  for i in 1 2 3 4 5 6 7 8 9 10; do
    if [[ "${STUB_VARDICT_DIES:-}" == 1 && $i == 5 ]]; then exit 137; fi
    printf 'chr1\t%s\t.\tA\tG\t.\tPASS\t.\n' "$((i * 100))"
  done
)
teststrandbias.R() { local line; while IFS= read -r line; do printf '%s\n' "$line"; done; }
var2vcf_valid.pl() { vcf_header; teststrandbias.R; }

# Mutect2 and FilterMutectCalls; STUB_GATK_DIES=<tool>: that tool stops halfway its output
gatk() (
  while [[ $# -gt 0 ]]; do
    case "$1" in Mutect2|FilterMutectCalls) tool=$1; shift;; -O) o=$2; shift 2;; *) shift;; esac
  done
  vcf_header > "$o"
  for i in 1 2 3 4 5 6 7 8 9 10; do
    if [[ "${STUB_GATK_DIES:-}" == "$tool" && $i == 5 ]]; then exit 1; fi
    printf 'chr1\t%s\t.\tA\tG\t.\tPASS\t.\n' "$((i * 100))" >> "$o"
  done
)

# Like the real one, call-parallel refuses to overwrite its output file
lofreq() (
  while [[ $# -gt 0 ]]; do case "$1" in -o) o=$2; shift 2;; *) shift;; esac; done
  if [[ -e "$o" ]]; then echo "Cowardly refusing to overwrite already existing VCF output file $o" >&2; exit 1; fi
  { vcf_header; printf 'chr1\t100\t.\tA\tG\t.\tPASS\tDP=100;AF=0.1;SB=0;DP4=45,45,5,5\n'; } > "$o"
)

# One line per region of the -l file; STUB_READCOUNT_FAILS=<chunk name>: status 1 for that chunk
bam-readcount() (
  while [[ $# -gt 0 ]]; do case "$1" in -l) l=$2; shift 2;; -w|-b|-f) shift 2;; *) shift;; esac; done
  if [[ -n "${STUB_READCOUNT_FAILS:-}" && "$l" == *"$STUB_READCOUNT_FAILS"* ]]; then
    echo "BAM indexing file is not available." >&2; exit 1
  fi
  while IFS=$'\t' read -r chrom start _; do printf '%s\t%s\n' "$chrom" "$start"; done < "$l"
)
sinvict() (
  while [[ $# -gt 0 ]]; do case "$1" in -t) t=$2;; -o) o=$2;; esac; shift 2; done
  while IFS=$'\t' read -r chrom pos; do
    printf '%s\t%s\tgene\tA\t1000\tG\t50\t5.0\t+:25\t-:25\t0.5\tSomatic\n' "$chrom" "$pos"
  done < "${t}output.bamreadcount" > "${o}calls_level1.sinvict"
)

# index: writes 'index of <BAM content>'; mpileup: prints STUB_PILEUP, and with
# STUB_MPILEUP_FAILS=1 only its first line before it fails
samtools() (
  sub=$1; shift
  case "$sub" in
    view) while [[ $# -gt 0 ]]; do case "$1" in -o) o=$2; shift 2;; -L) shift 2;; *) shift;; esac; done; echo bam > "$o";;
    index) echo "index of $(< "$1")" > "${2:-$1.bai}";;
    mpileup)
      n=0
      while IFS= read -r line; do
        printf '%s\n' "$line"; n=$((n + 1))
        if [[ "${STUB_MPILEUP_FAILS:-}" == 1 ]]; then echo "failed to read the BAM" >&2; exit 1; fi
      done < "$STUB_PILEUP";;
  esac
)

# 'bedtools intersect -a A -b B -loj' with BED semantics: 0-based, end not included
bedtools() (
  while [[ $# -gt 0 ]]; do case "$1" in -a) a=$2; shift 2;; -b) b=$2; shift 2;; *) shift;; esac; done
  mapfile -t regions < "$b"
  while IFS= read -r line; do
    IFS=$'\t' read -r chrom start end _ <<< "$line"
    hit=0
    for region in "${regions[@]}"; do
      IFS=$'\t' read -r rc rs re _ <<< "$region"
      if [[ "$rc" == "$chrom" ]] && (( rs < end && start < re )); then printf '%s\t%s\n' "$line" "$region"; hit=1; fi
    done
    (( hit )) || printf '%s\t.\t-1\t-1\t.\n' "$line"
  done < "$a"
)

wget() { while [[ $# -gt 0 ]]; do case "$1" in -O) echo tdf > "$2"; shift 2;; *) shift;; esac; done; }
# tdftobedgraph <in> <out>; STUB_IGVTOOLS_DIES=1: stops after the first line
igvtools() (
  printf 'chr1\t0\t10\t0.1\n' > "$3"
  [[ "${STUB_IGVTOOLS_DIES:-}" != 1 ]] || exit 1
  printf 'chr1\t10\t20\t0.95\n' >> "$3"
)
