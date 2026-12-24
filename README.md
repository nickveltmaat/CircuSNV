# *Circu*SNV
#### A scalable, high-sensitivity variant calling pipeline for cfDNA

CircuSNV detects somatic single-nucleotide variants (SNVs), small insertions and deletions
(indels) and multi-nucleotide variants (MNVs) in targeted sequencing data of *circu*lating
tumour DNA (ctDNA). It works without matched normal samples and is built for very low variant
allele frequencies (VAF), such as minimal residual disease (MRD) monitoring with liquid
biopsies.

At very low VAF, real variants are hard to tell apart from sequencing and PCR errors. CircuSNV
handles this in layers:
- four variant callers with different statistical models, and only variants that several of
  them report;
- a panel of normals (PoN) that removes artefacts that recur in healthy samples;
- the UNMET score, which removes variants in sequence contexts that are known to be error-prone;
- annotation and post-filtering on functional effect and population frequency;
- optionally, MNV calling with [MNVista](https://github.com/lymphomaresearchgroningen/MNVista),
  which uses the fact that two variants seen together on the same reads are much less likely
  to be errors.

## Contents

- [Workflow](#workflow)
- [Requirements](#requirements)
- [Installation](#installation)
- [Running CircuSNV](#running-circusnv)
- [Options](#options)
- [Input files](#input-files)
- [Output](#output)
- [Development and testing](#development-and-testing)
- [References](#references)

## Workflow

```mermaid
flowchart TD
    subgraph inputs ["Inputs"]
        BAMS["Tumor BAMs<br/>-I: files, directories or glob patterns"]
        BED["Target regions<br/>-L: BED file"]
        XT["Crosslink table<br/>-X: baselines, follow-ups, controls"]
        NORM["Normal BAMs or a blacklist<br/>-P"]
    end

    NORM --> PON["Panel of normals<br/>four callers per normal → blacklist"]
    BAMS --> ORDER["Sample selection and order<br/>baselines first, then follow-ups"]
    XT --> ORDER

    subgraph persample ["For every sample"]
        CALL["Variant calling in parallel<br/>VarDict · Mutect2 · LoFreq · SiNVICT"]
        FILT["Per caller: strand bias, depth, VAF, supporting reads<br/>normalise · keep calls inside the panel"]
        MERGE["Merge<br/>called by at least -C callers"]
        PONF["PoN filter<br/>blacklisted alleles, and indels at blacklisted indel positions"]
        UNMET["UNMET filter (-U)<br/>error-prone sequence context"]
        ANN1["Annotation with OpenCRAVAT"]
        POST["Post-filtering<br/>functional effect · population frequency · repeats"]
        CTRL["Matched-control read counts (-T)"]
        ANN2["Final annotation<br/>Excel and VCF"]
        CALL --> FILT --> MERGE --> PONF --> UNMET --> ANN1 --> POST --> CTRL --> ANN2
    end

    subgraph mnv ["MNV calling (-H true)"]
        MIN["MNV input<br/>unfiltered calls of all callers"]
        MNVB["MNVista on the sample"]
        MNVF["MNVista on each follow-up<br/>at the MNVs of its baseline"]
        MNVC["MNVista on the matched control (-T)"]
        MIN --> MNVB
        MNVB -.-> MNVF
        MNVB -.-> MNVC
    end

    ORDER --> CALL
    BED --> CALL
    PON --> PONF
    CALL -. "baselines and runs without -X" .-> MIN
    ANN2 --> FINAL[("final-list/")]
    MNVB --> RES[("mnvcalling/results/")]
```

The steps in more detail:

1. **Checks.** All options are validated, and unless `--skip-checks` is given, the inputs, the
   Python environment, MNVista, the environment modules and every required command are
   checked before any work starts. A missing BAM index is created.
2. **Sample selection.** `-I` selects the BAM files (see [Input files](#input-files)). Without
   a crosslink table every selected BAM is analysed as a tumor sample. With a crosslink table
   (`-X`) the table decides which samples are analysed and in which order: all baselines
   first, then all follow-ups, because a follow-up reuses the MNVs found in its baseline.
3. **Panel of normals (optional, `-P`).** Given a directory of normal BAMs, the four callers
   run on every normal. Per caller, the calls of all normals are combined. A variant called
   by at least two callers goes on the blacklist, and so does a variant called by one caller
   in at least 20% of the normals. Instead of normal BAMs, `-P` can also take a ready-made
   blacklist.
4. **Variant calling.** [VarDict](https://pubmed.ncbi.nlm.nih.gov/27060149/),
   [Mutect2](https://www.biorxiv.org/content/10.1101/861054v1),
   [LoFreq](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3526318/) and
   [SiNVICT](https://pubmed.ncbi.nlm.nih.gov/27531099/) run in parallel on the target
   regions, each with up to three attempts. An attempt counts only when every step of it
   succeeded, so a tool that is killed halfway does not leave a sample with part of its
   variants. The callers differ in how they model errors, so
   their false positives differ too, while real variants tend to be found by several of them.
5. **Filtering per caller.** Each caller's calls are filtered on strand bias (the
   forward/reverse ratio of the supporting reads must lie between `-S` and 1/`-S`), read depth
   (above `-D`), VAF (above `-V`) and supporting reads (more than `-M`); `-Q` sets the minimum
   base quality for all callers. The calls are then normalised (split, left-aligned and
   atomised with bcftools) and restricted to the regions of `-L`: LoFreq and VarDict also
   report positions just outside the panel, which are removed here.
6. **Merging.** Variants reported by at least `-C` callers are kept. For each variant the
   depth, VAF and number of supporting reads of every caller are averaged, and the callers
   that found it are recorded as a tag (`SV-M2-LF-VD:0101` means Mutect2 and VarDict).
7. **PoN filter.** Variants on the blacklist are removed. In addition, an indel is removed
   when the blacklist has an indel with other alleles at the same position: polymerase
   slippage in a short repeat often shows up as a deletion in the normals and as an insertion
   in a tumor sample, at the same anchor base (`--pon-indel-match`, see
   [docs/known-issues.md](docs/known-issues.md) D16). Those removed indels are kept in a
   separate file for review.
8. **UNMET filter (optional, `-U true`).** Variants with an
   [UNMET](https://doi.org/10.1093/nar/gkad1140) score of 0.90 or higher lie in sequence
   contexts that are hard to sequence correctly, and are removed. The 10-bp binned UNMET scores
   are downloaded and converted on first use.
9. **MNV calling (optional, `-H true`).** See [MNV calling](#mnv-calling).
10. **Annotation.** OpenCRAVAT annotates the variants with functional effect, population
    frequencies (1000 Genomes, gnomAD), cancer databases (COSMIC, Cancer Gene Census),
    pathogenicity scores and repeat regions.
11. **Post-filtering.** Synonymous, 5' and 3' UTR, intronic and 2 kb up- or downstream
    variants are removed, as are variants with a population frequency above 0.01% in 1000
    Genomes or gnomAD (likely germline polymorphisms). With `-U true`, variants in repeat
    regions are removed too. Every removed variant is listed with its reason.
12. **Matched-control read counts (optional, `-T true`).** For each remaining variant, the
    reference and alternative read counts in the sample's matched control (from the crosslink
    table) are added, with the same base quality limit as the callers. This is information for
    interpretation; nothing is filtered on it.
13. **Final annotation.** The remaining variants are annotated again, to an Excel file and a
    VCF. The second annotation is deliberate: post-filtering loses the layout of the first.

### MNV calling

An MNV here is a set of nearby variants that occur together on the same reads (in phase).
Sequencing errors rarely hit two positions of the same read in the same way, so phased
variants can be called reliably at VAFs where single SNVs cannot.
[MNVista](https://github.com/lymphomaresearchgroningen/MNVista) ([Silljé et al., BMC
Bioinformatics 2026](https://link.springer.com/article/10.1186/s12859-026-06702-x)) finds them.

- **Input.** The unfiltered calls of all four callers (called by at least one caller,
  normalised, restricted to the panel and its flanks, and filtered on UNMET with `-U true`)
  form the candidate list. MNVista then looks for reads that carry several candidates together.
- **Baselines and samples without `-X`** build their own candidate list. **Follow-up
  samples** are only checked at the MNVs found in their baseline, which keeps the analysis
  focused and fast. With `-T true`, MNVista also runs on the matched control of each
  baseline, at the baseline's MNVs.
- **Flanks.** Hypermutated regions often carry MNVs whose partner lies just outside a target
  region. With `--mnv-flank-regions PATTERN`, the regions whose name (last BED column) matches
  the pattern are extended by `--mnv-flank-bp` bases on each side for calling and the MNV
  input. For example, `--mnv-flank-regions '_(SE|ASHM)$'` extends regions named `*_SE` or
  `*_ASHM`. The SNV results still stay inside the panel, and the panel of normals always uses
  the panel without flanks.
- **MNV panel of normals.** `--mnv-pon FILE` gives MNVista a list of MNVs seen in normals
  (its `-C` option). It is independent of `-P` and off by default.

## Requirements

- A Linux cluster with Slurm and environment modules (Lmod/EasyBuild), and bash 4.2 or newer.
  The modules the pipeline loads are listed, with their default names, in
  [config/circusnv.example.conf](config/circusnv.example.conf).
- Process-ready BAM files, for example pre-processed following the
  [GATK best practices](https://gatk.broadinstitute.org/hc/en-us/articles/360035535912-Data-pre-processing-for-variant-discovery).
- A reference FASTA (hg38; the annotation and UNMET steps assume hg38) with its `.fai` index
  and GATK `.dict`.
- Tools: GATK 4.3, VarDict Java (`vardict-java`, `teststrandbias.R` and `var2vcf_valid.pl` on
  `PATH`), SAMtools, BCFtools, HTSlib, LoFreq, bam-readcount, SiNVICT, R and Perl; for
  `-U true` also BEDTools, `wget` and IGV (`igvtools`); for `-H true` MNVista, and BEDTools
  when `--mnv-flank-regions` is used.
- A Python 3 virtual environment `env/` in the installation directory with the packages from
  [requirements.txt](requirements.txt) and the OpenCRAVAT annotators `cgc cadd_exome clinpred
  cosmic mutation_assessor thousandgenomes gnomad3 repeat`.

## Installation

```
git clone https://github.com/nickveltmaat/CircuSNV
cd CircuSNV
python3 -m venv ./env
source ./env/bin/activate
pip install -r requirements.txt
oc module install-base
oc module install cgc cadd_exome clinpred cosmic mutation_assessor thousandgenomes gnomad3 repeat
deactivate
```

See the [OpenCRAVAT installation instructions](https://open-cravat.readthedocs.io/en/latest/1.-Installation-Instructions.html)
for details.

Pre-built LoFreq and SiNVICT (with bam-readcount) can be
[downloaded](https://drive.google.com/drive/folders/1QBt0NdPqjQU_y-A7omxoyiPfl1DL65Xn?usp=sharing)
as `tools.zip`. Unzip it in the installation directory and add the tools to your `PATH`, for
example in `~/.bashrc`, which Slurm jobs read through `--get-user-env`:

```
export PATH=$PATH:/path/to/CircuSNV/tools/lofreq/src/lofreq/
export PATH=$PATH:/path/to/CircuSNV/tools/lofreq/src/scripts/
export PATH=$PATH:/path/to/CircuSNV/tools/sinvict/bam-readcount/build/bin/
export PATH=$PATH:/path/to/CircuSNV/tools/sinvict/
```

For MNV calling, get [MNVista](https://github.com/lymphomaresearchgroningen/MNVista) and place
the executable in the installation directory, or point to it with `MNVISTA` in a config file.

## Running CircuSNV

CircuSNV runs as a Slurm job. `CircuSNV.sh` sets no resources itself, so give the job name,
CPUs, memory and time to `sbatch`:

```
sbatch --job-name=my_run --cpus-per-task=16 --mem=16G --time=7-00:00:00 \
  /path/to/CircuSNV/CircuSNV.sh \
  -I 'bams/batch*/*.bam' -R hg38.fasta -L panel.bed -O results/ \
  -V 0.001 -D 100 -C 2 -P normals/ -U true
```

- The Slurm output and error go to `<job-name>.out` and `<job-name>.err` in the directory the
  job is submitted from (without `--job-name`: `CircuSNV.sh.out` and `CircuSNV.sh.err`). A
  new job with the same name overwrites them; the log of every run is also kept in
  `<output>/.circusnv/`.
- Each of the four callers uses `--cpus-per-task` threads (or `--threads`). A job without
  `--cpus-per-task` stops at the start, because it would get only one CPU.
- The script itself keeps `--nodes=1`, `--get-user-env` and `--export=NONE`, so the job uses
  your login environment (modules, `PATH`) and nothing else from the submitting shell.
- Submit from the directory where relative paths should be resolved: `-I`, `-O` and the other
  paths are taken from there.

Start with `--dry-run` (directly with `bash`, no `sbatch` needed): it checks everything and
shows the settings, the selected samples in processing order and the steps, without running
anything.

```
bash /path/to/CircuSNV/CircuSNV.sh -I 'bams/batch*/*.bam' -R hg38.fasta -L panel.bed \
  -O results/ --dry-run
```

Without `--resume`, a run stops before it starts when the output directory already holds
results for one of its samples. If a sample fails, the other samples still run; the run then
ends with a non-zero exit status and lists the failed samples, which `--resume` redoes.

### Examples

Tumor-only samples from several sequencing runs, with a panel of normals:

```
sbatch --job-name=tumor_only --cpus-per-task=16 --mem=16G --time=7-00:00:00 \
  CircuSNV.sh -I 'runs/*/tumor_*.bam' -R hg38.fasta -L panel.bed \
  -P normals/ -C 2 -U true -O tumor_only/
```

Baselines and follow-ups with MNV calling, matched controls and flanked regions for MNVs:

```
sbatch --job-name=followup --cpus-per-task=16 --mem=16G --time=7-00:00:00 \
  CircuSNV.sh -I plasma/ -I controls/ -R hg38.fasta -L panel.bed \
  -X crosslink_table.tsv -T true -H true -U true -P normals/ \
  --mnv-flank-regions '_(SE|ASHM)$' -O followup/
```

## Options

| Option | Value | Description | Default |
| --- | --- | --- | --- |
| `-I`, `--input` | paths | BAM files, directories or glob patterns; see [Input files](#input-files) | required |
| `-R`, `--reference` | file | reference FASTA | required |
| `-L`, `--regions` | file | BED file with target regions | required |
| `-V`, `--min-vaf` | number | VAF threshold: a call needs a higher VAF | `0.001` |
| `-D`, `--min-depth` | integer | depth threshold: a call needs a higher read depth | `100` |
| `-C`, `--min-callers` | 1-4 | minimum number of callers that report a variant | `1` |
| `-Q`, `--min-base-quality` | integer | minimum base quality | `25` |
| `-M`, `--min-alt-reads` | integer | supporting-reads threshold: a call needs more supporting reads | `3` |
| `-S`, `--strand-bias` | number | the forward/reverse ratio of the supporting reads must lie between this value and its inverse | `0.9` |
| `-P`, `--pon` | path | directory with normal BAMs, or a ready-made blacklist file | off |
| `--pon-indel-match` | `position`/`allele` | `position`: an indel is also removed when the PoN has another indel at the same position; `allele`: exact alleles only, as in the original pipeline | `position` |
| `-U`, `--unmet` | `true`/`false` | UNMET score and repeat-region filtering | `false` |
| `-H`, `--mnv` | `true`/`false` | MNV calling with MNVista | `false` |
| `-B`, `--mnv-prior` | number | Bayesian prior for MNVista | `0.5` |
| `--mnv-pon` | file | MNV panel of normals for MNVista (its `-C` option), independent of `-P` | off |
| `--mnv-flank-regions` | pattern | with `-H true`: extend the regions whose last BED column matches this extended regular expression (needs a BED with at least 4 columns and `<reference>.fai`) | off |
| `--mnv-flank-bp` | integer | bases added on each side of those regions | `200` |
| `-X`, `--crosslink-table` | file | crosslink table, see [Input files](#input-files) | off |
| `-T`, `--matched-control` | `true`/`false` | add matched-control read counts (needs `-X`) | `false` |
| `-O`, `--output` | directory | main output directory | `./output` |
| `--threads` | integer | threads per caller | `--cpus-per-task` of the job, else `12` |
| `--config` | file | settings file, see [config/circusnv.example.conf](config/circusnv.example.conf) | none |
| `--dry-run` | | check everything and show what would run, then stop | |
| `--resume` | | skip samples that finished in an earlier run into the same output directory | |
| `--cleanup` | | remove `isec/` and the MNV intermediates after each finished sample | |
| `--skip-checks` | | do not run the pre-run checks | |
| `-h`, `--help` / `--version` | | show help / version | |

Settings that are not options (module names, resource paths, the UNMET threshold, the PoN
percentage) can be changed in a config file; see
[config/circusnv.example.conf](config/circusnv.example.conf). The order of precedence is:
built-in defaults, then the config file, then the command line.

## Input files

### BAM files (`-I`)

`-I` accepts BAM files, directories (all `*.bam` files in them) and glob patterns, and can be
given more than once:

```
-I sample1.bam
-I bams/
-I 'runs/*/*.bam'                 # quoted: CircuSNV expands the pattern
-I runs/*/*.bam                   # unquoted: the shell expands it, which works too
-I plasma/ -I 'controls/*.bam'    # several selections together
```

A pattern that matches directories takes the BAM files in them; other files it matches, such
as `.bai` indexes, are skipped. A file selected twice is analysed once. The sample name is the
file name without `.bam`, and it has to be unique: two BAM files with the same name in
different directories are an error, because the output directories and the crosslink table
work by sample name.

### Crosslink table (`-X`)

A tab-separated file with a header line, and sample names without the `.bam` extension. The
`matched_control` column is only needed with `-T true`.

| samplename | timepoint | corresponding_baseline | matched_control |
| --- | --- | --- | --- |
| SAMPLE_A | baseline | | CONTROL_X |
| SAMPLE_B | follow-up | SAMPLE_A | CONTROL_X |
| SAMPLE_C | baseline | | CONTROL_Y |
| SAMPLE_D | follow-up | SAMPLE_C | CONTROL_Y |

With a crosslink table, only the samples marked `baseline` or `follow-up` are analysed: first
all baselines, then all follow-ups. Every one of them has to be among the BAMs selected with
`-I`, and with `-T true` so do the matched controls (they are looked up by name, not
analysed). Selected BAMs that are not a baseline or follow-up in the table are skipped and
listed in the log. The pre-run checks also report a missing header line, an unknown timepoint
and, with `-H true`, a follow-up without its baseline.

### Panel of normals (`-P`)

Either a directory with normal BAMs, from which the blacklist is built as described in the
[workflow](#workflow), or a ready-made blacklist: a tab-separated file without header.

| | | | |
| --- | --- | --- | --- |
| chr1 | 2556714 | A | G |
| chr1 | 9710458 | G | GC |

The panel of normals is built in `PoN/` in the installation directory. That directory is
shared between runs: remove it before a run with a different set of normals, and do not run two
jobs with `-P` from the same installation at the same time (see
[docs/known-issues.md](docs/known-issues.md) D9).

## Output

```
<output>/
├── <sample>/
│   ├── <sample>_<Tool>_RAW.vcf         # per caller, after the strand-bias filter (Mutect2: before)
│   ├── <sample>_<Tool>.vcf.gz(.csi)    # per caller, all filters, normalised, inside the panel
│   ├── isec/                           # merged calls (bcftools isec) and PoN-filtered calls
│   ├── mnvcalling/                     # MNV input and MNVista results (with -H true)
│   │   └── results/                    # MNVista output; matched_control/ with -T true
│   ├── intermediate-files/             # merged variant lists and the first annotation
│   ├── filtering-info/                 # variants left after each filter, removed variants
│   ├── final-list/                     # annotated final variants (Excel and VCF)
│   └── raw-data/                       # (empty, kept for compatibility)
└── .circusnv/                          # run logs, resume markers, regions/ (BEDs of the run)
```

- **`final-list/`** holds the result: `Final_list_<sample>.xlsx` and a VCF. The `Tags` column
  carries the callers that found the variant (`SV-M2-LF-VD`), the mean VAF, depth and
  supporting reads (`AF`, `DP`, `MRD`), the UNMET score with `-U true`, and with `-T true`
  the matched-control read counts (`CREF`, `CALT`, `CDP`).
- **`filtering-info/`** shows how many variants were left after each post-filter
  (`filtering_info.txt`) and lists every removed variant with the reason
  (`removed_variants.xlsx`).
- **`intermediate-files/`** holds the merged variant lists before annotation;
  `merged_vcfs_PoN_indel_position_removed.txt` lists the indels removed because the PoN has an
  indel at the same position.
- **`mnvcalling/`** holds the MNV input (`sites.vcf`) and MNVista's results. For baselines and
  samples without `-X` it also holds copies of the unfiltered caller VCFs the input was built
  from; follow-ups only get the MNVs of their baseline.
- A sample without variants after post-filtering gets `NO_MUTS.txt` and an empty
  `final-list/`.
- `--cleanup` removes `isec/` and everything in `mnvcalling/` except `results/` after each
  finished sample.

## Development and testing

The pipeline code lives in `CircuSNV.sh` (entry point) and `lib/` (bash modules, one per
stage); the Python helpers are in `scripts/`. `bash tests/local/run_tests.sh` tests the pipeline
functions with stand-in tools and made-up records in about a minute, without a cluster (it needs
Python with pandas and openpyxl). Changes are then tested on the cluster by comparing the output
with a reference run: see [docs/nibbler-test.md](docs/nibbler-test.md) and
[tests/nibbler/compare_outputs.py](tests/nibbler/compare_outputs.py). Open questions about
intended behaviour are listed in [docs/known-issues.md](docs/known-issues.md), planned work in
[docs/roadmap.md](docs/roadmap.md), and changes per version in [CHANGELOG.md](CHANGELOG.md).

## References

- MNVista: Silljé L, Lunter G, Nijland M, et al. MNVista: accurate identification of
  multi-nucleotide variants from next generation sequencing data. *BMC Bioinformatics*
  (2026). [doi:10.1186/s12859-026-06702-x](https://link.springer.com/article/10.1186/s12859-026-06702-x).
  Code: [lymphomaresearchgroningen/MNVista](https://github.com/lymphomaresearchgroningen/MNVista).
- VarDict: Lai Z, et al. *Nucleic Acids Research* (2016).
  [PubMed 27060149](https://pubmed.ncbi.nlm.nih.gov/27060149/).
- Mutect2: Benjamin D, et al. *bioRxiv* (2019).
  [doi:10.1101/861054](https://www.biorxiv.org/content/10.1101/861054v1).
- LoFreq: Wilm A, et al. *Nucleic Acids Research* (2012).
  [PMC3526318](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3526318/).
- SiNVICT: Kockan C, et al. *Bioinformatics* (2017).
  [PubMed 27531099](https://pubmed.ncbi.nlm.nih.gov/27531099/).
- UNMET: [doi:10.1093/nar/gkad1140](https://doi.org/10.1093/nar/gkad1140).
- OpenCRAVAT: [open-cravat.readthedocs.io](https://open-cravat.readthedocs.io/).

## License

[Apache License 2.0](LICENSE)
