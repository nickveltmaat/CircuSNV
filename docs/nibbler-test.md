# Testing a CircuSNV branch on Nibbler

You need: one small, anonymised input that you ran before with the old pipeline, that run's
output directory (the reference) and its options (see the settings block in its Slurm `.out`
file). Replace `<...>` with your own paths; `<work>` is a directory under your group's
`/groups/<group>/tmp*/` area, `<install>` is your current CircuSNV installation.

`CircuSNV.sh` sets no Slurm resources: every `sbatch CircuSNV.sh` below needs
`--job-name=<name> --cpus-per-task=16 --mem=16G --time=<time>` (or your own values) before
`CircuSNV.sh`. The Slurm output then goes to `<name>.out` and `<name>.err`. The old version
(`e88243c`) still has its own `#SBATCH` header and writes `CircuSNV.out` and `CircuSNV.err`.

## Quick test

1. `module load git`
2. `cd <work>`
3. First time: `git clone https://github.com/nickveltmaat/CircuSNV.git circusnv-v2`
4. `cd circusnv-v2`
5. `git fetch origin` and `git switch <branch to test>` (later updates: `git pull`)
6. Link the files that are not in git: `ln -s <install>/env env`, and when used also
   `ln -s <install>/MNVista MNVista`, `ln -s <install>/hg38_genome.UNMET_bin10bp.bed .`.
   The production pipeline always uses the MNV panel of normals when `-P` and `-H true` are
   given; to compare like with like, add `--mnv-pon <install>/MNV_PoN_No_overlap_new.txt` to
   the new run. With `-P`, the new version also removes indels at PoN indel positions (D16);
   add `--pon-indel-match allele` to compare like with like, or leave it out and expect fewer
   indels in `merged_vcfs.txt` and later files.
7. Check without running: `bash CircuSNV.sh --dry-run <options of the reference run> -O <work>/new_output`
8. Run: `sbatch --job-name=test_new <resources> CircuSNV.sh <options of the reference run> -O <work>/new_output`
9. Follow it with `squeue -u $USER`; when it is gone, read `tail -n 30 test_new.out test_new.err`
10. Compare: `env/bin/python3 tests/nibbler/compare_outputs.py <reference_output> <work>/new_output`
11. Report back: the `Result:` line and the table of the comparison, the exit status, and the
    last lines of the `.err` file. Never paste sample names, patient numbers, VCF or Excel
    content, or the output of `--no-mask`/`--show-records`.

`Result: IDENTICAL` means the new version reproduces the reference. If `python3` is not found
in step 10, load the Python module that the env was built with first.

## UNMET scores

The UNMET lookup assumes that the score file follows the BED convention: 0-based, end not
included. In such a file a bin starts at the end of the previous bin; with 1-based, closed bins
it would start one later. This prints the two counts; the first should be large and the second 0:

    head -n 50000 <install>/hg38_genome.UNMET_bin10bp.bed | awk '{ if ($2 == e) a++; else if ($2 == e + 1) b++; e = $3 } END { print a + 0, b + 0 }'

Checked on 2026-12-24: 95% of the bins start at the end of the previous one, none one later, and
the usual width (end minus start) is 10.

## Calls outside the panel

Since the panel restriction (D15 in `docs/known-issues.md`), a run with `-H true` should have no
MNV input outside the BED. Count per tool combination and per distance to the nearest region
(counts only, safe to share):

    bash tests/nibbler/off_target_check.sh <output>/<sample>/mnvcalling/sites.txt <regions.bed>

A reference run of the production pipeline shows the records that are now removed; the new run
should report 0 (exit status 0). With `--mnv-flank-regions`, check the MNV input against
`<output>/.circusnv/regions/mnv.bed` instead: records in the flanks are then expected outside
the panel BED. The run log lists per sample and tool how many calls were removed
(`grep 'record(s) removed' <job-name>.out`). Compared with a reference run, `compare_outputs.py`
then shows fewer records in the per-tool VCFs, `isec/`, `mnvcalling/` and possibly the final
list: those are the calls outside the panel.

## Only if there are differences

Differences can come from the new code, or from things that changed since the reference run
(annotation databases, tool versions). To tell them apart, run the old version now on the same
input and compare the two fresh runs:

1. `cd <work>/circusnv-v2` and `git worktree add --detach ../circusnv-old e88243c8361e53b107400ce2e662e6e767189b1e`
2. In `../circusnv-old`, link `env`, `MNVista` and the other files as in step 6. That commit
   has an older `isec_to_vcf.py` than the cluster installation (different MNV results), so
   also copy it: `cp <install>/isec_to_vcf.py ../circusnv-old/`
3. The old script changes to a fixed directory; make it use the directory it is submitted
   from instead (local change, never committed):
   `sed -i 's|^cd /groups/.*$|cd "$SLURM_SUBMIT_DIR"|' ../circusnv-old/CircuSNV.sh`
   and check that `git -C ../circusnv-old diff --stat` shows 1 line changed.
4. Submit it from its own directory, with absolute paths for all inputs: `cd ../circusnv-old`
   and `sbatch CircuSNV.sh <options> -O <work>/old_output`
5. Compare: `../circusnv-v2/env/bin/python3 ../circusnv-v2/tests/nibbler/compare_outputs.py <work>/old_output <work>/new_output`
6. Clean up afterwards: `git -C <work>/circusnv-v2 worktree remove --force ../circusnv-old`

Report the same lines as above, for both comparisons.
