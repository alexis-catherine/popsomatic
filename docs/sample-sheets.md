# Sample and unit sheets

## Sample sheet (`config/samples.tsv`)

One row per library. Tab-separated; lines starting with `#` are ignored.

| column | required | meaning |
|---|---|---|
| `sample` | yes | Unique library ID (e.g. GSM accession). Letters, digits, `_.-` |
| `animal` | yes | ID shared by every tissue of the same mouse. The cross-tissue filter and the panel of normals count **animals**, not samples, so this must be right |
| `line` | yes | Strain or line: `B6`, `NZO`, `CAST`, `BXD32`, `CC001`, `DO` |
| `mode` | yes | `inbred`, `bxd`, `cc` or `do` (next section) |
| `tissue` | yes | e.g. `liver` |
| `sex`, `diet` | no | Carried into the burden table for modelling |
| `population` | no | Cohort label for `bxd`/`cc`/`do` (defaults to the mode). Use it to keep separate studies apart |
| `age` | no | Age at sacrifice, one unit for the whole sheet (weeks or months). Used as a covariate in qtl2 scans when a cohort has several ages |
| `generation` | no | DO outbreeding generation for GBRS (default `genotypes.gbrs.do_generation`) |
| `germline_vcf` | no | Germline SNVs for this animal or line on the common reference. Used for STAR WASP filtering (heterozygous sites) |

## Unit sheet (`config/units.tsv`)

`config/units.tsv` has one row per sequencing run: `sample`, `unit`, `layout` (`PE`/`SE`), and either `srr` (downloaded with `prefetch` + `fasterq-dump`, validated with `vdb-validate`) or local `fq1`/`fq2`. Lanes of the same library are merged before duplicate marking.


| column | required | meaning |
|---|---|---|
| `sample` | yes | Must match a `sample` in the sample sheet |
| `unit` | yes | Run or lane ID, unique within the sample (an SRR accession is a good choice) |
| `layout` | yes | `PE` or `SE` |
| `srr` | one of | SRA run accession; the FASTQs are downloaded and `fq1`/`fq2` are ignored |
| `fq1`, `fq2` | one of | Local FASTQ paths (gzipped is fine); `fq2` only for `PE`. Relative paths are relative to the project folder |

Both sheets are checked against JSON schemas in `config/schemas/` when the workflow starts, so a typo in a column name or a mode stops the run before any job is submitted.

## Example

The toy dataset in `.test/config/` has all four modes in one sheet:

```tsv
sample      animal  line   mode    tissue  sex  diet     population
B6_1        B6m1    B6     inbred  liver   M    control
CAST_1      CASTm1  CAST   inbred  liver   M    control
DO1_liver   DO1     DO     do      liver   F    chow     DO_test
DO1_kidney  DO1     DO     do      kidney  F    chow     DO_test
BXD1_liver  BXD1m1  BXD1   bxd     liver   F    chow     BXD_test
```

```tsv
sample      unit  layout  srr  fq1                          fq2
B6_1        L1    PE           data/B6_1_R1.fastq.gz        data/B6_1_R2.fastq.gz
```

and a public-data sheet with SRA accessions (`config/units_bxd.tsv`):

```tsv
sample      unit         layout  srr
GSM...      SRR...       PE      SRR...
```

## Cohorts

Each sample's **cohort** is the set of samples it is compared against for the panel of normals and the beta-binomial background. It is derived from the sheet: in `inbred` mode, every animal of the same `line` (`inbred-B6`); in `bxd`, `cc` and `do`, every animal with the same `population` (`bxd-BXD_heart`). Use `population` to keep separate studies apart, or to pool them on purpose. `results/samples.resolved.tsv` shows the cohort and reference picked for every sample.
