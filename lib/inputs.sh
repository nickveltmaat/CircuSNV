# shellcheck shell=bash
# Input selection: expand the -I values into the sample BAMs, and find a BAM by sample name.
# Sourced by CircuSNV.sh; uses its global settings.
#
# -I takes a BAM file, a directory (all its *.bam files) or a glob pattern, and may be given
# more than once. A pattern the shell already expanded (-I dir/*/*.bam without quotes) arrives
# as several paths after one -I; a quoted pattern ('dir/*/*.bam') is expanded here. Directories
# matched by a pattern give their *.bam files; other files matched by a pattern, such as BAM
# indexes, are skipped. resolve_inputs sets, once per run:
#   INPUT_BAMS      the selected BAM files, in the order of -I, each file once
#   BAM_OF          sample name (file name without .bam) -> BAM file
#   INPUT_PROBLEMS  one line per problem with the selection

# Add the BAM files of one -I value to the selection.
# Usage: add_input <value>
add_input() {
  local arg=$1
  local path bam name key
  local matches=() found=()

  [[ "$arg" != "/" ]] && arg=${arg%/}
  if [[ -e "$arg" ]]; then
    matches=("$arg")
  else
    while IFS= read -r path; do matches+=("$path"); done < <(compgen -G "$arg" || true)
    if (( ${#matches[@]} == 0 )); then
      INPUT_PROBLEMS+=("-I: no file or directory matches '$arg'")
      return 0
    fi
  fi

  for path in "${matches[@]}"; do
    if [[ -d "$path" ]]; then
      while IFS= read -r bam; do found+=("$bam"); done < <(compgen -G "$path/*.bam" || true)
    elif [[ -f "$path" && "$path" == *.bam ]]; then
      found+=("$path")
    elif [[ "$path" == "$arg" ]]; then
      INPUT_PROBLEMS+=("-I: not a .bam file or a directory: $arg")
      return 0
    fi
  done
  if (( ${#found[@]} == 0 )); then
    INPUT_PROBLEMS+=("-I: no .bam files in '$arg'")
    return 0
  fi

  for bam in "${found[@]}"; do
    # The same file through two -I values is selected once
    key=$(readlink -f "$bam")
    [[ -z "${INPUT_SEEN[$key]:-}" ]] || continue
    INPUT_SEEN[$key]=1
    # Output directories and the crosslink table work by sample name, so names must be unique
    name=$(basename "$bam" .bam)
    if [[ -n "${BAM_OF[$name]:-}" ]]; then
      INPUT_PROBLEMS+=("-I: two BAM files for sample '$name': ${BAM_OF[$name]} and $bam")
      continue
    fi
    BAM_OF[$name]=$bam
    INPUT_BAMS+=("$bam")
  done
}

# Expand all -I values (INPUT_ARGS) into INPUT_BAMS and BAM_OF; problems go to INPUT_PROBLEMS.
resolve_inputs() {
  local arg
  INPUT_BAMS=()
  INPUT_PROBLEMS=()
  declare -gA BAM_OF=()
  declare -gA INPUT_SEEN=()
  for arg in ${INPUT_ARGS[@]+"${INPUT_ARGS[@]}"}; do
    add_input "$arg"
  done
}

# Print the selected BAM file of a sample, or nothing when it was not selected.
bam_for_sample() {
  echo "${BAM_OF[$1]:-}"
}

# Print the sample names of the crosslink table in processing order: the baselines first, then
# the follow-ups (each once, first occurrence kept; controls are not processed). A table saved on
# Windows has a CR at the end of every line, which would hide a timepoint in the last column.
crosslink_sample_order() {
  local timepoint
  for timepoint in baseline follow-up; do
    awk -F $'\t' -v t="$timepoint" '{ sub(/\r$/, "") } NR>1 && $2==t && !seen[$1]++{print $1}' "$CrosslinkTable"
  done
}

# Print the BAM files to process, one per line, in processing order. Without a crosslink table:
# every selected BAM. With one: the baselines and then the follow-ups of the table that were
# selected (the pre-run checks report table samples that were not selected).
list_sample_bams() {
  local s bam
  if [[ -n "${CrosslinkTable:-}" && -f "$CrosslinkTable" ]]; then
    while IFS= read -r s; do
      bam=$(bam_for_sample "$s")
      if [[ -n "$bam" ]]; then
        echo "$bam"
      fi
    done < <(crosslink_sample_order)
  else
    for bam in ${INPUT_BAMS[@]+"${INPUT_BAMS[@]}"}; do
      echo "$bam"
    done
  fi
}

# With a crosslink table: print the names of selected BAMs that the table does not list as a
# baseline or follow-up (they are not processed; matched controls are among them).
selected_not_in_table() {
  [[ -n "${CrosslinkTable:-}" && -f "$CrosslinkTable" ]] || return 0
  local bam name
  local -A listed=()
  while IFS= read -r name; do listed[$name]=1; done < <(crosslink_sample_order)
  for bam in ${INPUT_BAMS[@]+"${INPUT_BAMS[@]}"}; do
    name=$(basename "$bam" .bam)
    if [[ -z "${listed[$name]:-}" ]]; then
      echo "$name"
    fi
  done
}
