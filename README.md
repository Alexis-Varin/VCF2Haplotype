# VCF2Haplotype

Utilities to derive a haplotype panel from a phased reference VCF and score samples in a query VCF against that panel. `vcf2variants.py` builds the panel; `vcf2haplotype.py` performs per-sample diplotype matching; `haplotype2csv.py` optionally converts compatible text reports to a sample-by-variant CSV.

## Workflow

```text
vcf2variants.py with phased reference VCF ────────────┐
                                                      ├─> vcf2haplotype.py ─> haplotype2csv.py (optional)
or manual creation of variants CSV + haplotypes CSV ──┘
```

## Installation

```bash
conda env create -f environment.yml
conda activate vcf2haplotype
```

The environment file uses `nodefaults`, conda-forge, and bioconda; keep `channel_priority: strict` when configuring conda (for example, `conda config --set channel_priority strict`). It pins GSL to conda-forge `2.7` to provide `libgsl.so.25`. If a runtime reports that `libgsl.so.25` is missing, verify strict channel priority and that this environment was created from the provided YAML rather than mixing packages from `defaults`.

Dependencies in `environment.yml`: Python 3.10, pysam 0.24.0, bcftools 1.21, htslib 1.21, and conda-forge gsl 2.7.

## 1. Build a panel with `vcf2variants.py`

This script reads phased genotypes in selected regions of a reference VCF. It writes the panel's variant CSV and haplotype-list CSV, plus an optional summary TSV. Coordinates in `--region` and CSV `pos` are **1-based and inclusive**, consistent with VCF POS.

### Parameters

| Flag | Required / default | Description |
|---|---|---|
| `-h`, `--help` | Off | Show argparse help and exit. |
| `--vcf VCF` | Required | Phased, bgzipped and indexed VCF/BCF. |
| `--chr CHROM` | Required | One chromosome, e.g. `20` or `chr20`. |
| `--region START-END` | At least one `--region` or `--regions-file` required; repeatable | 1-based inclusive interval; may be used together with `--regions-file`. |
| `--regions-file FILE` | Optional | File with one `START-END` interval per line; blank lines and `#` comments ignored. Optional `chrN:` prefix must agree with `--chr`. |
| `--annotate DBSNP_VCF` | Optional | Indexed, bgzipped/tabix dbSNP VCF to fill `id` with rsIDs. |
| `--build {GRCh38,GRCh37}` | `GRCh38` | Assembly used to map chromosome names to dbSNP RefSeq accession names. |
| `--prefix PREFIX` | `v` | Prefix for generated haplotype labels; must be nonempty and not end in a digit. |
| `--variants CSV_NAME` | Required | Name of output variant panel CSV. |
| `--haplotypes CSV_NAME` | Required | Name of output CSV containing one `haplotype` column. |
| `--summary SUMMARY_NAME` | Optional; summary goes to stderr when omitted | Write a TSV of haplotype counts, frequencies, number of ALT alleles, and allele sequence at each CSV variant. |
| `--pass-only` | Off | Keep records with `FILTER=PASS` or no FILTER value (`.`). |

Using a reference VCF from a large population study is strongly recommended. For example the latest Phase 3 data can be accessed at: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/

Automatic annotation of variants against a reference such as the NCBI dbSNP is also available. For example the latest dbSNP 157 can be accessed at: https://ftp.ncbi.nih.gov/snp/archive/b157/VCF/

The dbSNP's INDELs are right-aligned, while most other resources and generated VCFs (for example from the 1000 Genomes Project or GATK `HaplotypeCaller`) are left-aligned; it is important to normalize both reference and query VCFs with:

```bash
bcftools norm -f GCF_000001405.40_GRCh38.p14_genomic.fna -m -any -d exact GCF_000001405.40.gz -Oz -o GCF_000001405.40.norm.gz
tabix GCF_000001405.40.norm.gz
```

The NCBI genomic fasta can be accessed at: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/

### Examples

Minimal run with defaults (replace the example file and coordinates with your data):

```bash
python vcf2variants.py \
  --vcf reference.chr20.vcf.gz --chr 20 --region 10296899-10297077 \
  --variants variants.csv --haplotypes haplotypes.csv
```

Multiple regions, custom labels, annotation and a saved summary:

```bash
python vcf2variants.py \
  --vcf reference.chr20.vcf.gz --chr 20 \
  --region 10296899-10297077 --region 10297174-10297246 \
  --annotate GCF_000001405.40.norm.gz \
  --prefix Var --variants variants.csv --haplotypes haplotypes.csv \
  --summary summary.tsv --pass-only
```

The following outputs were captured from an actual run on a small, synthetic, indexed phased VCF using `--chr 20 --region 100-106 --region 110-110 --prefix Demo` (the toy coordinates and file paths differ from the illustrative command above).

`variants.csv`:
```csv
SNP,id,pos,bases,haplotypes
SNP1,rs001,101-101,A>G,Demo4
SNP2,rs002,105-105,C>T,Demo2
SNP3,rs003,110-110,G>A,Demo3/Demo4
```
`pos` is `start-end` (1-based inclusive; use the same convention as VCF POS). `bases` describes REF>ALT; supported examples include SNV `A>G`, deletion `CCT>C`, insertion `A>AGT`, and legacy `delCGA`. `haplotypes` lists the haplotypes carrying the ALT allele separated by `/`; every haplotype omitted from that field is treated as REF at that row. `id` can be a variant identifier or `.`.

`haplotypes.csv`:
```csv
haplotype
Demo1
Demo2
Demo3
Demo4
```
`haplotype` has one unique label per row, including the all-REF haplotype. Optionally, a second column `family` can be manually added, if multiple haplotypes fall into the same category:
```csv
haplotype,family
Demo1,FamA
Demo2,FamA
Demo3,FamA
Demo4,FamB
```

`summary.tsv`:
```text
haplotype   count   frequency   n_alt_alleles   SNP1   SNP2   SNP3
Demo1       1       0.250000    0               A      C      G
Demo2       1       0.250000    1               A      T      G
Demo3       1       0.250000    1               A      C      A
Demo4       1       0.250000    2               G      C      A
```

By default, `<prefix>1` is the all-REF haplotype; ALT haplotypes are numbered by descending frequency (ties broken by allele vector). In the captured run above, `--prefix Demo` substitutes `Demo1`, `Demo2`, and so on. The variants file contains only ALT alleles observed on usable haplotypes. A short run summary is written to stderr; the optional summary TSV is written there too unless `--summary` is provided.

As an alternative, the `variants.csv` and `haplotypes.csv` can also be manually created, but need to strictly follow the structure described above. When creating such a panel, ensure its haplotype list is complete and labels match the values in `variants.csv`. These CSVs must describe the same locus and genome assembly as the query VCF. Use consistent chromosome names (for example `20` versus `chr20`); this script accepts `1`/`chr1` style equivalents, but the scorer's chromosome resolution is limited to the input contig and its `chr`-prefixed/unprefixed counterpart.

## 2. Score query samples with `vcf2haplotype.py`

This script matches panel variants against the query VCF/BCF and ranks candidate diplotypes for each selected sample by chromosome-level allele disagreements. It uses bcftools and pysam and requires an indexed VCF/BCF.

### Parameters

| Flag | Required / default | Description |
|---|---|---|
| `-h`, `--help` | Off | Show argparse help and exit. |
| `--vcf VCF` | Required | Indexed (`.tbi`/`.csi`) query VCF/BCF. |
| `--variants VARIANTS` | Required | Panel CSV; requires `pos`, `bases`, and `haplotypes`. `SNP` or `id` provides the row label; `chrom` or `CHROM` can override the default chromosome per row. |
| `--haplotypes HAPLOTYPES` | Required | CSV with required `haplotype` and optional `family` columns. |
| `--out OUT` | Required | Output report filename; use a `.txt` suffix. |
| `--chrom CHROM` | Required | Default chromosome for rows without a chromosome column, e.g. `20` or `chr20`. |
| `--samples SAMPLES` | All query samples | Optional comma-separated subset of sample names. |
| `--absent {missing,homref}` | `missing` | Treat panel sites absent from the query file as unknown/not scored (`missing`, default), or assume HOM_REF (`homref`). |
| `--min-dp MIN_DP` | `0` (off) | Do not score calls with FORMAT/DP below this integer threshold. |
| `--show-haplotype-support` | Off | Include per-haplotype support tables in each sample report. |
| `--min-gq MIN_GQ` | `20` | Minimum PL/AD confidence margin for genotype arbitration. |
| `--het-frac HET_FRAC` | `0.45` | Expected ALT fraction used for heterozygous AD arbitration. |

Panel CSV rows encode the ALT haplotypes in the slash-delimited `haplotypes` column; all haplotypes in `--haplotypes` not listed there are interpreted as REF. Haplotypes must be unique and must not contain `/`.

### Examples

All samples with the default absent-site and depth settings:

```bash
python vcf2haplotype.py \
  --vcf query.chr20.vcf.gz --variants variants.csv \
  --haplotypes haplotypes.csv --out calls.txt --chrom 20
```

A subset of samples, the haplotype support table and requiring at least 10 reads at each scored call:

```bash
python vcf2haplotype.py \
  --vcf query.chr20.vcf.gz --variants variants.csv \
  --haplotypes haplotypes.csv --out selected_calls.txt --chrom chr20 \
  --samples SAMPLE_A,SAMPLE_B --min-dp 10 \
  --show-haplotype-support
```

Each sample section has a fixed-width variant table (`SNP_ID POS_RANGE CHROM POS REF ALT QUAL GT CLASS DP AD VAF`), ranked diplotype candidates, a best-call section, and report-level `SUMMARY` table. `--show-haplotype-support` adds per-haplotype diagnostics. If the haplotype CSV has multiple family values, sample sections include `Best family:`; with no family column, family output is omitted. A family column with one unique value also disables family output. The script prints `Done. N sample(s) -> FILE` to stdout.

The following excerpt is from a family-enabled run on the tiny synthetic phased/indexed VCF used for the examples above:

```text
SAMPLE: REF
SNP_ID     POS_RANGE      CHROM    POS      REF      ALT      QUAL     GT     CLASS      DP     AD       VAF
SNP1       101-101        20       101      A        G        .        0|0    HOM_REF    28     28,0     0.00
SNP2       105-105        20       105      C        T        .        0|0    HOM_REF    26     26,0     0.00
SNP3       110-110        20       110      G        A        .        0|0    HOM_REF    25     25,0     0.00

Best diplotype:        Demo1 / Demo1  (mismatches=0)  [scored 3/3 sites; 0 absent]
Best family:           FamA / FamA
Call status:           MATCH

SAMPLE_STATS: n_unknown_allele = 0   flags = -

SAMPLE: QUERY
SNP_ID     POS_RANGE      CHROM    POS      REF      ALT      QUAL     GT     CLASS      DP     AD       VAF
SNP1       101-101        20       101      A        G        .        0|1    HET        32     18,14    0.44
SNP2       105-105        20       105      C        T        .        1|0    HET        31     18,13    0.42
SNP3       110-110        20       110      G        A        .        0|1    HET        33     19,14    0.42

Best diplotype:        Demo2 / Demo4  (mismatches=0)  [scored 3/3 sites; 0 absent]
Best family:           FamA / FamB
Call status:           MATCH

SAMPLE_STATS: n_unknown_allele = 0   flags = GT_PL_MISMATCH

SAMPLE: NOCALL
SNP_ID     POS_RANGE      CHROM    POS      REF      ALT      QUAL     GT     CLASS      DP     AD       VAF
SNP1       101-101        20       101      A        G        .        .      MISSING    0      .        .
SNP2       105-105        20       105      C        T        .        .      MISSING    0      .        .
SNP3       110-110        20       110      G        A        .        .      MISSING    0      .        .

Best diplotype:        NA (not inferable)  [scored 0/3 sites; 0 absent]
Best family:           NA
Call status:           NA

SAMPLE_STATS: n_unknown_allele = 3   flags = NOVEL_OR_STAR_ALLELE
```

Query genotypes are resolved using GT and, when relevant, PGT/PL/AD arbitration; diagnostics can be reported in `SAMPLE_STATS`. Unphased heterozygous calls do not establish phase orientation, but their dosage can still contribute to diplotype matching. Tied best diplotypes are marked `TIES`; the first ranked diplotype is displayed.

## 3. Optional conversion with `haplotype2csv.py`

This script converts a compatible per-sample text report to a CSV with one sample per row and variant GTs as columns. The parser requires each sample section to include a SNP table, best diplotype with mismatch/scoring details, call status, and `SAMPLE_STATS` flags. `Best family:` is optional: family values are included in the CSV only when the report has family metadata.

### Parameters

| Flag | Required / default | Description |
|---|---|---|
| `-h`, `--help` | Off | Show argparse help and exit. |
| `--input INPUT` | Required | Text report to parse. |
| `--output OUTPUT` | Required | Output CSV; must not resolve to the same path as `--input`. |
| `--missing-gt MISSING_GT` | `NA` | Replacement for `N/A`, `.`, `./.`, `.｜.`, or missing table entries. |

Output columns are `sample,diplotype,[family,]mismatches,call,flags` followed by each encountered `SNP_ID` in its first-seen order. The `family` column is present only when at least one report sample has a `Best family:` line; if it is present, samples without a family value have a blank cell. It removes whitespace around `/` in diplotypes/families. The examples below were produced by converting the synthetic reports above :

### Examples

```bash
python haplotype2csv.py --input calls.txt --output calls.csv
```

Example output from the family-enabled run:

```csv
sample,diplotype,family,mismatches,call,flags,SNP1,SNP2,SNP3
REF,Demo1/Demo1,FamA/FamA,0,MATCH,-,0|0,0|0,0|0
QUERY,Demo2/Demo4,FamA/FamB,0,MATCH,GT_PL_MISMATCH,0|1,1|0,0|1
NOCALL,NA,NA,,NOT_INFERABLE,NOVEL_OR_STAR_ALLELE,NA,NA,NA
```

With a report generated from a haplotype CSV without a `family` column, family output is omitted:

```csv
sample,diplotype,mismatches,call,flags,SNP1,SNP2,SNP3
REF,Demo1/Demo1,0,MATCH,-,0|0,0|0,0|0
QUERY,Demo2/Demo4,0,MATCH,GT_PL_MISMATCH,0|1,1|0,0|1
NOCALL,NA,,NOT_INFERABLE,NOVEL_OR_STAR_ALLELE,NA,NA,NA
```

Choose a custom missing-GT value:

```bash
python haplotype2csv.py --input calls.txt --output calls.csv --missing-gt .
```

## Phasing, coordinates, and data consistency

- `vcf2variants.py` requires a phased reference VCF for meaningful haplotype construction. It uses the GT field's phased status (`|`); it does **not** use PGT. An unphased heterozygous GT marks both haplotypes for that sample unusable across the panel; those haplotypes are omitted from frequency counts. In this source, no per-SNP warning is issued for these reference calls; the stderr run summary reports the number dropped. Missing alleles also make haplotypes unusable; haploid absent chromosomes are counted separately.
- `vcf2haplotype.py` uses its `resolve_genotype(...)` helper for GT/PGT and optional PL/AD arbitration. Unphased heterozygous calls can contribute dosage but do not define phased orientation.
- Keep reference-panel and query VCF on the **same assembly** (for example, GRCh37 versus GRCh38), with matching coordinates and allele representations. `vcf2variants.py --build` only affects dbSNP annotation contig mapping; it does not convert coordinates or VCF assemblies.
- VCF/BCF inputs must be indexed. VCFs should be bgzip-compressed and have a `.tbi` or `.csi` index; for example, use `bgzip` and `tabix`. `vcf2variants.py` requires the reference input to be indexed. If `--annotate` is used, the dbSNP VCF must also be bgzipped and indexed.
- For INDELs, equivalent variants may have different representations. Use consistently normalized/left-aligned records against the same reference sequence; the scripts may warn when the panel representation is not found exactly.
- Keep chromosome naming consistent (`20` versus `chr20`). `vcf2variants.py` accepts common prefixed/unprefixed forms; in query scoring, use names present in the VCF or the corresponding `chr`/non-`chr` counterpart.

## Research-use notice

For research use only. This software does not establish clinical validity or diagnostic performance. Validate the panel, reference build, sample quality, phasing, and results in the intended application before use; do not use outputs as the sole basis for clinical decisions.

## Citation

A manuscript describing this pipeline has been submitted and is currently under review. Once the publication is accepted, this section will be updated with the full reference so that the pipeline can be cited. Until then, please cite the GitHub repository.
