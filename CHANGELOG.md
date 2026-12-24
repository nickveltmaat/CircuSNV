# Changelog

## 2.0.0-dev (unreleased)

A restructured version with the same scientific behaviour: the callers, filters, thresholds
and output files are unchanged unless listed under "Behaviour changes" or "Fixes".

### Behaviour changes
- The MNV panel of normals is off by default and is used only with `--mnv-pon FILE`. Before,
  MNVista always got `MNV_PoN_No_overlap_new.txt` from the installation directory whenever
  `-P` was given; now `-P` is only the PoN for the SNV calls. To get the old MNV results with
  `-P`, add `--mnv-pon <install>/MNV_PoN_No_overlap_new.txt`.
- The per-tool calls (main path and MNV input) are restricted to the regions of `-L`, after
  normalisation: a call is kept when its REF span overlaps a region. LoFreq called on whole
  reads that touch a region, so it reported positions up to a read length outside the panel,
  and VarDict reported some calls within a few bases of a region. These calls are gone from
  the per-tool VCFs, the merged lists, the MNV input and the final list. The run log shows
  per sample and tool how many calls were removed. The normals of the panel of normals are
  restricted the same way.
- With a panel of normals, an indel is also removed when the PoN has an indel with other
  alleles at the same position (`--pon-indel-match position`, the default). The PoN filter
  compared exact alleles only, so a 1-bp insertion in a short G/C stretch passed when the
  normals showed the opposite 1-bp deletion at the same anchor base (polymerase slippage).
  SNVs and the MNV input are not affected. The removed indels are listed per sample in
  `intermediate-files/merged_vcfs_PoN_indel_position_removed.txt`;
  `--pon-indel-match allele` gives the old behaviour.

- The UNMET score is looked up at the position of the variant. Before, it was the score of the
  next base: with scores per 10 bp, one in ten variants got the score of the neighbouring bin.
- The matched-control read counts (`CREF`, `CALT`, `CDP`) count indels on both strands (before,
  reverse-strand reads were missed), count only the variant's own allele for an SNV (before,
  every other base), and use the base quality limit of `-Q`. A failing `samtools mpileup` stops
  the sample instead of giving counts of 0.
- The VAF of SiNVICT is no longer rounded to 0.1%, so the mean VAF can differ in its last digits.
- The strand-bias window is symmetric. The upper bound was cut off after two decimals, so with
  the default `-S 0.9` a variant with 10 forward and 9 reverse reads was removed while 9 and 10
  passed. Values such as 0.1 and 0.025 give the same results as before. `-S` above 1 is refused.

### Structure
- `CircuSNV.sh` is a short entry point; the code lives in `lib/` (one module per stage) and
  the Python helpers in `scripts/`.
- No hard-coded `cd`: the installation directory is found automatically (also under
  `sbatch`). Relative paths, including the default `./output`, are taken from the directory
  the pipeline is started from.
- Module versions, resource paths and fixed values are settings with the old values as
  defaults, overridable with `--config` (see `config/circusnv.example.conf`).
- Variables are quoted throughout; MNVista is called without `eval`.

### Usability
- Long options next to every short option, `--help` with the real defaults, `--version`.
- All options are validated before starting, and every problem is reported at once.
- Pre-run checks for inputs, the Python environment, MNVista, modules and commands
  (`--skip-checks` to turn them off).
- `--dry-run` shows the settings, samples and steps without running anything.
- Timestamped output and a log file per run in `<output>/.circusnv/`.
- `--resume` skips samples that finished in an earlier run; `--cleanup` removes
  intermediate files after each sample; `--threads` sets the thread count.
- `--mnv-pon` sets the MNV panel of normals (see "Behaviour changes").
- `--pon-indel-match position|allele` chooses how the PoN filter matches indels (see
  "Behaviour changes"); the settings block shows the value.
- `-I` accepts BAM files, directories and glob patterns (quoted, or expanded by the shell),
  and can be given more than once, so samples can be selected across directories. Sample
  names must be unique. Without `-X` every selected BAM is a tumor sample; with `-X` every
  baseline and follow-up of the table must be selected, and other selected BAMs are skipped.
  Matched controls are found by name among the selected BAMs, so `-T true` no longer needs a
  directory as `-I`.
- `CircuSNV.sh` no longer sets Slurm resources (job name, CPUs, memory, time): give them to
  `sbatch`. The Slurm output goes to `<job-name>.out` and `<job-name>.err` instead of
  `CircuSNV.out` and `CircuSNV.err`. A Slurm job without `--cpus-per-task` (and without
  `--threads`) stops at the start instead of running 12 threads per tool on one CPU.
- The README was rewritten, with the workflow as a diagram; the old flow chart image is gone.
- `--mnv-flank-regions PATTERN` and `--mnv-flank-bp INT` (default 200): with `-H true`, the
  regions whose last BED column matches the pattern are extended for calling and the MNV
  input, so MNVista also sees variants in their flanks; the main results stay inside the
  panel. `--dry-run` and the run log show how many regions match.

### Robustness
- The pipeline runs with `set -euo pipefail`. The exit status of every caller is checked, for
  tumor samples and for the normals of the panel of normals (which now also get retries).
- A failing sample no longer stops the other samples; the run ends with a list of failed
  samples and a non-zero exit status.
- A caller attempt counts only when all of its steps succeeded. Before, a VarDict or
  FilterMutectCalls killed halfway, or a bam-readcount that failed for part of the panel, left a
  partial result that was used without an error.
- The pre-run checks report a crosslink table without a header line or without samples, unknown
  timepoints, and follow-ups without a baseline; a `-P` directory without BAM files is refused.
- The Python helpers exit with status 1 on wrong arguments.

### Fixes
- The per-tool PoN lists could be read before they were written (race condition).
- VarDict's cleanup could delete intermediate files of LoFreq and SiNVICT while they ran.
- A BAM index could be taken for present when another sample's name started the same way.
- Retries of a caller failed on files left by the previous attempt.
- LoFreq's temporary BAM stayed behind when LoFreq failed.
- A BAM index older than its BAM was marked as current with `touch`; it is now rebuilt.
- A half-converted UNMET score file was used by the next run.
- Building the panel of normals loaded only the BCFtools module in one step; with some other
  modules loaded (such as git) bcftools then missed the libcrypto library and stopped.
- Building the panel of normals stopped when one caller had no variants in any normal, and
  always with a recent version of pandas.
- A sample without variants after the PoN filter stopped with an error; it now ends with
  `NO_MUTS.txt`. Variants on contigs other than chr1-22, X and Y no longer stop a sample (D14).
- A missing MNV panel of normals (a `--mnv-pon` file that does not exist, with `-H true`)
  stops the run before it starts; before, MNVista got the missing file without a warning.
- `isec_to_vcf.py` is now the version that runs on the cluster. The version in git was older:
  it wrote the MNV input without AF, DP and MRD as INFO fields, which gave different MNV
  results. The contigs in its VCF headers are now sorted.

### Efficiency
- Normalised caller VCFs are written compressed directly.
- The four MNV inputs are normalised in parallel.
- The unfiltered caller VCFs are copied into `mnvcalling/` only for samples that build their
  own MNV input. Follow-up samples (which reuse their baseline's MNVs), runs with `-H false`
  and the normals of the panel of normals no longer get these copies, which can be large.

### Documentation and testing
- README rewritten; `requirements.txt`; `docs/known-issues.md` lists open decisions.
- `tests/nibbler/compare_outputs.py` compares the output of two runs record by record;
  `docs/nibbler-test.md` describes the test on the cluster. Rows with variants in Excel files
  are always compared (before, a row with a URL was skipped).
- `tests/local/run_tests.sh` tests the pipeline functions without a cluster.
