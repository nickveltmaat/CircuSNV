# Known issues and open decisions

Each item needs a decision about the intended behaviour. Until it is decided, the pipeline
keeps the behaviour of the original code (the baseline), and the documentation describes that
behaviour. Items marked "decided" are done.

## Differences between the original README and the code

### K1. Default strand-bias threshold (`-S`)
- Code: 0.9 (the forward/reverse ratio must lie between 0.9 and 1.11).
- Original usage text and README: 0.1 (between 0.1 and 10).
- Now: the help text and README show the code default, 0.9.
- Hint: the `Strand Bias:` line in the settings block of old Slurm `.out` files shows which
  value validated runs used.
- Status: to be decided by Nick.

### K2. UNMET threshold
- Code: variants with an UNMET score of 0.90 or higher are removed.
- Original README: scores above 0.93 are removed.
- Now: README shows 0.90; the value is the setting `UNMET_THRESHOLD`.
- Status: to be decided by Nick.

### K3. Output directory (`-O`) and relative paths
- Decided: `-O` stays optional (default `./output`); relative paths resolve against the
  directory the pipeline is started from, now that the hard-coded `cd` is gone.

### K4. Python dependencies
- `requirements.txt` lists pandas, numpy, openpyxl, open-cravat (and scipy for
  `matched_filtering.py`), without versions.
- Open: pin the versions from `pip freeze` of the environment that produced the reference
  results.
- Status: waiting for that output.

### K5. Matched control (`-T`)
- Code: adds the reference/alternative read counts of the matched control to each variant;
  it does not filter. `scripts/matched_filtering.py` (Fisher test, VAF difference and ratio)
  is not called.
- Original README: described filtering with `matched_filtering.py`.
- Options: keep metrics only (README now says so); call `matched_filtering.py` again
  (behaviour change); or remove the script.
- Status: to be decided by Nick.

### K6. Percentage for single-tool PoN variants
- Code: 20% of the normals (setting `PON_MIN_NORMALS_PCT`). An old comment said 50%; the
  comment is gone.
- Status: to be decided by Nick (20 is used).

### K7. Directory paths with or without a trailing slash
- Decided and done: trailing slashes are removed once from `-I`, `-O` and `-P`, and paths are
  built as `dir/file` everywhere. SiNVICT still gets its directory arguments with a trailing
  slash, as before.

## Decisions found during the restructuring

### D8. Mutect2 FILTER column is ignored
- `FilterMutectCalls` runs, but the later `bcftools filter` steps do not look at the FILTER
  column, so variants that Mutect2 flags (for example as `weak_evidence`) are kept.
- Options: keep as is; or keep only `PASS` variants (behaviour change).
- Status: to be decided by Nick.

### D9. Panel-of-normals work directory is shared between runs
- The PoN is built in `PoN/` in the installation directory. The step that merges the normals
  lists every `PoN/*/` directory, so normals from an earlier run with other normals are
  included.
- Options: clear `PoN/` at the start of a PoN run, or build the PoN under the output directory
  (behaviour change when stale normals exist).
- Status: to be decided by Nick. Until then: remove `PoN/` before a run with a different set
  of normals.

### D10. Contig order in VCFs written by `isec_to_vcf.py`
- The `##contig` header lines come from a Python `set`, so their order can differ between runs.
  The records are not affected.
- Option: sort the contigs (changes only the header order).
- Status: resolved. The cluster version of `isec_to_vcf.py`, now in git, sorts the contigs
  (see D14).

### D11. Two annotation steps
- The first OpenCRAVAT run annotates with all annotators, although post-filtering only needs
  Sequence Ontology, 1000 Genomes/gnomAD frequencies and the repeat class.
- Option: annotate the first time with `thousandgenomes gnomad3 repeat` only. The final list
  stays the same, but `merged_vcfs_annotated.xlsx` and `removed_variants.xlsx` lose the
  columns of the other annotators.
- Status: to be decided by Nick (the two steps stay; see CLAUDE.md).

### D12. Matched control with a single BAM (`-T true -I file.bam`)
- Control BAMs were looked up in the input directory, so with a single BAM they were never
  found.
- Decided and done: `-I` selects BAM files, directories and glob patterns, and matched
  controls are found by name among the selected BAMs. Select the controls along with the
  samples (for example `-I plasma/ -I controls/`); the pre-run checks report a control that was
  not selected.

### D13. Threads
- Each of the four callers gets the full thread count (`--cpus-per-task` of the job, or
  `--threads`), and SiNVICT
  starts as many bam-readcount processes, so a sample uses about four times the requested
  CPUs.
- Option: divide the threads over the callers. This may change the speed, and for some tools
  the order of records; it needs a test.
- Status: to be decided by Nick.

### D14. `isec_to_vcf.py` fails on contigs other than chr1-22, X and Y
- The contig sort key returns a number for `chr1`-`chr22`, `chrX` and `chrY` and the name for
  any other contig (such as `chrM` or `chrUn_...`). Python 3 cannot compare the two, so the
  script stops with a TypeError when a variant lies on such a contig. The old pipeline did not
  check the exit status and went on with an incomplete VCF; now the sample fails.
- Option: sort other contigs after `chrY`, by name.
- Status: to be decided by Nick.

### D15. Per-tool calls outside the panel
- LoFreq ran on a BAM of the reads that touch the panel (`samtools view -L`) without a region
  restriction, so it called positions up to a read length (about 150 bp) outside the panel.
  VarDict reported some calls within 5 bp of a region edge (after normalisation). In one
  test sample the MNV input (`mnvcalling/sites.txt`) held 866 such records: 603 LoFreq only,
  260 VarDict only, 2 LoFreq+VarDict and 1 SiNVICT+VarDict; Mutect2 (`-L`) had none. The
  original pipeline (`e88243c`) did the same.
- Decided and done: after normalisation, every per-tool VCF of the main path and the MNV input
  is restricted to the panel (`bcftools view -T <bed> --targets-overlap 1`: the REF span must
  overlap a region). Optional flanking for MNV calling: `--mnv-flank-regions`.
- Not changed: LoFreq itself still calls on the whole reads. Restricting LoFreq to the regions
  (`lofreq call-parallel -l`) would be faster, but it also lowers the number of tests in
  LoFreq's Bonferroni correction and so changes which calls inside the panel pass; that is a
  separate decision.
- Check a run with `tests/nibbler/off_target_check.sh` (see `docs/nibbler-test.md`).

### D16. PoN filter for indels in short repeats
- The PoN filter (`bcftools isec`, default `-c none`) removes exact allele matches only.
  In short G/C stretches, polymerase slippage shows up in the normals mostly as a 1-bp
  deletion and in some tumor samples as a 1-bp insertion, both left-aligned to the same anchor
  base. The insertion was then kept: in a cohort run of November 2026, such insertions
  (called by SiNVICT and VarDict) reached the final list in several samples, in BRAF, NUP214,
  SMARCA4, SPEN, STAT5A, ARID1A and STAT6. The original pipeline did the same.
- Decided and done: with a PoN, an indel is also removed when the blacklist has an indel with
  other alleles at the same position (`--pon-indel-match position`, default; `allele` keeps
  the old behaviour). Implemented as a filter on `merged_vcfs.txt` after the PoN step, not as
  `bcftools isec -c indels`: with that option bcftools considers only the first indel per
  position in each file, so a second indel at the same position could be lost without a PoN
  hit. A dry run on that run's output removed only indels (94 sites, 326 sample-site pairs;
  70 of the sites were 1-bp insertions, 57 occurred in two or more samples).
- Risk: a real indel at a position where the normals show an artefact indel is removed too.
  The removed indels are listed in `merged_vcfs_PoN_indel_position_removed.txt` for review.
- Not changed: `bcftools norm -d all` in the per-tool normalisation keeps one record per
  position, and VarDict (`var2vcf_valid.pl` without `-A`) reports only the strongest allele
  per position. In a test sample this dropped about 3% of the Mutect2 and SiNVICT records.
  Keeping all alleles (`-d exact`, VarDict `-A`) is a separate decision; the Mutect2 depth
  filter (`FORMAT/AD[0:1]`) would then have to be applied after splitting multi-allelic
  records.
- No homopolymer filter yet: OpenCRAVAT's repeat annotator (RepeatMasker) does not cover
  short stretches. A reference-based filter for 1-bp indels in homopolymers is an option if
  artefacts without a PoN hit remain.

## To watch in the first test runs

- **Exit codes that were never checked.** With strict error handling, a non-zero exit of
  OpenCRAVAT (`oc run`), MNVista or a Python helper now stops the sample. If one of them
  returns non-zero although it worked, that call needs an exception.
- **Slurm resources.** `CircuSNV.sh` no longer sets the job name, CPUs, memory or time; a job
  without `--cpus-per-task` stops at the start. Check that `--mem` and `--time` are large
  enough for a full run.
- **SiNVICT input directory.** SiNVICT reads the bam-readcount directory, which holds both the
  per-chunk files and the merged file. Whether SiNVICT reads every file in it (and so sees
  each position twice) cannot be told from the code. The old and new version behave the same
  here. If it does, `<sample>_SiNVICT_RAW.vcf` would list calls twice; the normalised
  `<sample>_SiNVICT.vcf.gz` is deduplicated (`bcftools norm -d all`).
- **`raw-data/`.** Each sample gets an empty `raw-data/` directory, as before; the per-tool
  VCFs stay in the sample directory.
