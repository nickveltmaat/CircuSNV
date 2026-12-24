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
- Consequence: of the variants without any strand bias, 0.9 keeps 38% with 4 supporting reads,
  none with 5, 25% with 10 and 33% with 50 (binomial distribution). With 0.1 this is 88%, 94%,
  100% and 100%.
- Status: to be decided by Nick. Advice: 0.1, as in the original README.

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
  included. Two runs with `-P` at the same time write into the same directory and mix.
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
- Status: to be decided by Nick (the two steps stay for now: post-filtering
  loses the layout of the first annotation).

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
- Decided and done: other contigs are sorted after `chrY`, by name (also in
  `merge_variants.py`).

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

## Points about the method

Found in a review of the whole pipeline. They follow from tool defaults or from the original
design; changing them changes the results.

### D17. Detection limit of SiNVICT
- SiNVICT tests every position against a fixed error rate of 1% (`-e`, not set by the pipeline)
  and needs a score above 95. It therefore needs at least 24 supporting reads at a depth of 440
  (VAF 5.5%), 33 at 850 (3.9%), 54 at 2000 (2.7%) and 101 at 5000 (2.0%). Below that only three
  callers can report a variant, and `-C 2` means two out of three. In a test with simulated reads
  (depth about 1400) it found 21 of 21 variants at a VAF of 5% or more and 6 of 7 at 4%, but none
  of the 28 at 2% or less. `-m 10` has no effect: it
  works on a later filter level than the file that is read.
- Options: keep; or set a lower error rate that fits the data (more calls, also of artefacts).

### D18. LoFreq calls no indels without indel qualities
- `--call-indels` needs indel qualities (BI/BD tags) in the BAM. Without them LoFreq uses quality
  0 for every indel and gives no error. For indels then only VarDict, Mutect2 and SiNVICT count.
- Checked: LoFreq called no indels at all in an earlier run.
- Consequence with `-C 2`: below the limit of SiNVICT (D17) an indel must be found by both VarDict
  and Mutect2. In a test with simulated reads, 12 of 12 indels with a VAF of 4% or more passed
  `-C 2`, but only 1 of 12 at 2% or less. For SNVs this was 16 of 16 and 13 of 16.
- Options: keep; or add the qualities to the temporary BAM with `lofreq indelqual --dindel`.
  Advice: test the latter, because low-VAF indels are now almost all lost.

### D19. Overlapping mates are counted twice
- cfDNA fragments are about 167 bp, so with 2x150 bp reads both mates cover most of the fragment.
  VarDict (without `-u`), LoFreq and bam-readcount count both. One molecule is then two
  supporting reads, one per strand: `-M 3` is passed by two molecules, and a strand ratio close to
  1 says little. The matched-control counts (samtools mpileup) count a pair once.
- Check whether the pre-processing already clips overlapping mates or makes consensus reads.
- Options: keep; or VarDict `-UN` and clipping before calling.

### D20. Mutect2 keeps at most 50 reads per start position
- `--max-reads-per-alignment-start` is 50 by default. With 150 bp reads that caps the depth at
  about 7500. It plays no role at depths up to a few thousand; above that, set it to 0.

### D21. Neighbouring SNVs are annotated one by one
- Atomising is needed to compare the callers, but two changes in one codon are then annotated
  as two amino-acid changes (BRAF V600K, GTG>AAG, as V600M and V600E). MNVista reports them
  together, the final SNV list does not.

### D22. Population frequency limit of 0.01%
- Some known hotspot mutations are in gnomAD above this limit, because of clonal haematopoiesis
  in the donors, and are removed. They are listed in `removed_variants.xlsx`.
- Without a matched control, variants from clonal haematopoiesis cannot be told apart from
  tumour variants.

### D23. MNVista settings differ between sample and matched control
- The sample is run with `-T 15 -R 150`, its matched control with `-T 12 -R 100`, as in the
  original pipeline. The results are then not directly comparable. The reason is not recorded.

### D24. `-V`, `-D` and `-M` are limits that a call must exceed
- The filters use "greater than", so `--min-alt-reads 3` needs 4 reads. The README describes it;
  the option names say "min".

## To watch in the first test runs

- **Exit codes that were never checked.** With strict error handling, a non-zero exit of any step
  of a caller (VarDict, GATK, LoFreq, bam-readcount, SiNVICT, bcftools) fails the attempt, and one of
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
