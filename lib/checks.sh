# shellcheck shell=bash
# Pre-run checks: find missing inputs, resources, modules and tools before hours of compute
# are spent. Skipped with --skip-checks.
# Sourced by CircuSNV.sh; uses its global settings.

# Print one line per problem with modules and commands. Every group of modules is loaded in
# its own subshell, so modules from different toolchains do not clash.
tool_problems() {
  # Runs in a subshell (process substitution): the module system is not written for set -u
  set +u
  if ! type module >/dev/null 2>&1; then
    echo "the 'module' command is not available"
    return 0
  fi
  (
    local m t
    for m in "$MODULE_ZLIB" "$MODULE_HTSLIB" "$MODULE_BCFTOOLS" "$MODULE_SAMTOOLS" "$MODULE_R" "$MODULE_GATK"; do
      module load "$m" >/dev/null 2>&1 || echo "cannot load module $m"
    done
    for t in bcftools bgzip samtools gatk vardict-java teststrandbias.R var2vcf_valid.pl \
             lofreq bam-readcount sinvict Rscript perl awk; do
      command -v "$t" >/dev/null 2>&1 || echo "command not found: $t"
    done
  )
  if [[ -n "$PoN" && -d "$PoN" ]]; then
    ( module load "$MODULE_SAMTOOLS_PON" >/dev/null 2>&1 || echo "cannot load module $MODULE_SAMTOOLS_PON" )
  fi
  if [[ "$UNMET" == "true" ]] || mnv_flank_active; then
    (
      module load "$MODULE_BEDTOOLS" >/dev/null 2>&1 || echo "cannot load module $MODULE_BEDTOOLS"
      command -v bedtools >/dev/null 2>&1 || echo "command not found: bedtools"
    )
  fi
  if [[ "$UNMET" == "true" ]]; then
    if [[ ! -f "$UNMET_BED" ]]; then
      (
        command -v wget >/dev/null 2>&1 || echo "command not found: wget (needed to download the UNMET scores)"
        module load "$MODULE_IGV" >/dev/null 2>&1 || echo "cannot load module $MODULE_IGV"
        command -v igvtools >/dev/null 2>&1 || echo "command not found: igvtools (needed to convert the UNMET scores)"
      )
    fi
  fi
  if [[ "$MNV" == "true" ]]; then
    ( module load "$MODULE_GCC_MNVISTA" >/dev/null 2>&1 || echo "cannot load module $MODULE_GCC_MNVISTA" )
  fi
}

# Print one line per problem with the Python environment.
env_problems() {
  # Runs in a subshell (process substitution): the venv activate script is not written for set -u
  set +u
  if [[ ! -f "$ENV_DIR/bin/activate" ]]; then
    echo "Python env not found: $ENV_DIR (set ENV_DIR in a --config file)"
    return 0
  fi
  (
    source "$ENV_DIR/bin/activate"
    command -v python3 >/dev/null 2>&1 || echo "python3 not found in $ENV_DIR"
    command -v oc >/dev/null 2>&1 || echo "OpenCRAVAT ('oc') not found in $ENV_DIR"
    python3 -c 'import pandas, numpy, openpyxl' >/dev/null 2>&1 || echo "Python packages pandas, numpy and openpyxl are not all installed in $ENV_DIR"
  )
}

# Print one line per problem with the crosslink table: no header line (the first sample would be
# skipped), no samples, a baseline or follow-up whose BAM was not selected with -I, and with -H
# true a follow-up whose baseline is not in the table and has no MNV results in the output
# directory (that sample would fail after hours of variant calling).
crosslink_problems() {
  [[ -n "$CrosslinkTable" ]] || return 0
  local s baseline
  if awk -F $'\t' '{ sub(/\r$/, "") } NR==1 { exit !($2=="baseline" || $2=="follow-up") }' "$CrosslinkTable"; then
    echo "the crosslink table has no header line; the first line would be skipped: $CrosslinkTable"
  fi
  if [[ -z "$(crosslink_sample_order)" ]]; then
    echo "the crosslink table lists no sample with timepoint 'baseline' or 'follow-up': $CrosslinkTable"
  fi
  if [[ "$MNV" == "true" ]]; then
    while IFS=$'\t' read -r s baseline; do
      if [[ ! -s "$OutputDir/$baseline/mnvcalling/results/results.vcf" ]]; then
        echo "follow-up '$s' needs a baseline from the crosslink table for MNV calling (corresponding_baseline: '$baseline')"
      fi
    done < <(awk -F $'\t' '
      { sub(/\r$/, "") }
      FNR==1 { next }
      NR==FNR { if ($2=="baseline") known[$1] = 1; next }
      $2=="follow-up" && !($3 in known) && !seen[$1]++ { print $1 "\t" $3 }' "$CrosslinkTable" "$CrosslinkTable")
  fi
  while IFS= read -r s; do
    if [[ -z "$(bam_for_sample "$s")" ]]; then
      echo "sample '$s' from the crosslink table is not among the BAMs selected with -I"
    fi
  done < <(crosslink_sample_order)
}

# Print one line per matched control (-T true) whose BAM was not selected with -I. Controls are
# found by name among the selected BAMs; they are not processed as samples themselves.
matched_control_problems() {
  [[ "${Matched,,}" == "true" ]] || return 0
  local s
  while IFS= read -r s; do
    if [[ -z "$(bam_for_sample "$s")" ]]; then
      echo "matched control '$s' is not among the BAMs selected with -I"
    fi
  done < <(awk -F $'\t' 'NR>1 {gsub(/\r/,"",$4); if ($4 != "" && !seen[$4]++) print $4}' "$CrosslinkTable")
}

# Print one line per sample of the crosslink table that is not processed because of its
# timepoint, such as a typing error ('followup', 'Baseline'). Rows for controls are expected.
crosslink_warnings() {
  [[ -n "$CrosslinkTable" ]] || return 0
  awk -F $'\t' '
    { sub(/\r$/, "") }
    NR>1 && $1 != "" && $2 != "baseline" && $2 != "follow-up" && tolower($2) !~ /^controls?$/ {
      print "sample \047" $1 "\047 in the crosslink table is not processed: its timepoint is \047" $2 "\047, not \047baseline\047 or \047follow-up\047"
    }' "$CrosslinkTable"
}

# Print one line per warning (problems the pipeline may survive).
check_warnings() {
  [[ -f "$Reference.fai" ]] || echo "reference index not found: $Reference.fai"
  [[ -f "${Reference%.*}.dict" ]] || echo "sequence dictionary for GATK not found: ${Reference%.*}.dict"
  if [[ "$UNMET" == "true" && ! -f "$UNMET_BED" ]]; then
    echo "UNMET scores not found: $UNMET_BED; they will be downloaded and converted"
  fi
  crosslink_warnings
  return 0
}

run_checks() {
  local problems=() warnings=() line out_parent

  if [[ "$MNV" == "true" && ! -x "$MNVISTA" ]]; then
    problems+=("MNVista not found or not executable: $MNVISTA (set MNVISTA in a --config file)")
  fi
  if [[ -e "$OutputDir" ]]; then
    [[ -w "$OutputDir" ]] || problems+=("output directory is not writable: $OutputDir")
  else
    out_parent=$(dirname "$OutputDir")
    [[ -w "$out_parent" ]] || problems+=("cannot create the output directory in: $out_parent")
  fi
  if [[ -n "$PoN" ]]; then
    if [[ -e "$PON_DIR" ]]; then
      [[ -w "$PON_DIR" ]] || problems+=("PoN work directory is not writable: $PON_DIR")
    else
      [[ -w "$(dirname "$PON_DIR")" ]] || problems+=("cannot create the PoN work directory: $PON_DIR")
    fi
  fi

  while IFS= read -r line; do [[ -n "$line" ]] && problems+=("$line"); done < <(env_problems)
  while IFS= read -r line; do [[ -n "$line" ]] && problems+=("$line"); done < <(tool_problems)
  while IFS= read -r line; do [[ -n "$line" ]] && problems+=("$line"); done < <(crosslink_problems)
  while IFS= read -r line; do [[ -n "$line" ]] && problems+=("$line"); done < <(matched_control_problems)
  while IFS= read -r line; do [[ -n "$line" ]] && warnings+=("$line"); done < <(check_warnings)

  if (( ${#warnings[@]} )); then
    printf 'WARNING: %s\n' "${warnings[@]}" >&2
  fi
  if (( ${#problems[@]} )); then
    printf 'ERROR: %s\n' "${problems[@]}" >&2
    echo "Pre-run checks failed. Fix the problems above, or run with --skip-checks if a check is wrong." >&2
    exit 1
  fi
  echo "Pre-run checks passed."
}
