# Configuration reference

All settings live in `config/config.yaml` in the project folder. The file is heavily commented; the full default file is reproduced at the bottom of this page. The [Methods](methods.md) page explains what each setting does to the results.

## How configuration is combined

Snakemake reads `config/config.yaml` from the folder it runs in. You can layer more files on top:

```bash
snakemake ... --configfile config/config.yaml config/my_overlay.yaml
```

Later files override earlier ones key by key, so an overlay only needs the keys it changes. Overlays keep a study's changes short and visible. The repository has examples: `config/chpc_smoke.yaml` (one chromosome, small cohort), `config/bxd_all.yaml` (a BXD study) and `.test/config/*.yaml`. A single value can also be set on the command line with `--config key=value`, which is handy for one-off tests but leaves no record, so prefer files.

The configuration is checked against `config/schemas/config.schema.yaml` when the workflow starts.

## The sections

| section | what it controls | change it when |
|---|---|---|
| `samples`, `units` | paths to the sheets | you keep several sheets in one folder |
| `exclude_samples` | libraries left out of signatures, dN/dS, mosaics and qtl2 but kept in calling and the panels of normals | QC finds contaminated or damaged libraries after calling |
| `references` | FASTA + annotation per genome (URL or local path), annotation method (`ensembl`, `liftoff`, `none`) | you use other strains, another Ensembl release, or local copies |
| `line_reference` | which reference each inbred `line` is aligned to | always, for inbred mode |
| `common_reference` | the shared reference (GRCm39) used by bxd/cc/do, and the optional second alignment of inbred samples | you want the cross-reference concordance check |
| `ibd_b6` | regions identical by descent with B6, a sensitivity set | rarely |
| `contigs_regex`, `scatter_count` | contigs that are called on; how many chunks calling is split into | smoke tests (`'^19$'`), very large cohorts |
| `modes` | per-mode reference, genotype source, cohort, PoN rule, matched normals, VAF cap | you want a different design rule for a population |
| `genotypes` | founder VCFs, BXD `.geno`, GBRS bundle and settings, pseudo-reference options | always, for bxd/cc/do |
| `fetch` | keep or delete FASTQs after alignment | disk is tight |
| `star`, `library`, `reads` | STAR options, read length, strandedness, read-end mask, MAPQ/base quality | read length differs from 100 bp (`star.sjdb_overhang`) |
| `callable`, `candidates`, `pon`, `cross_tissue` | depth threshold, candidate screen, panel-of-normals rules, coverage requirement in other animals | small cohorts (`pon.min_covered_animals`) |
| `mosaic` | early embryonic mosaic classification across tissues | |
| `spikein` | number of planted SNVs and their VAFs | |
| `mutect2`, `shearwater` | caller options | |
| `filters` | alt-read and strand thresholds, VAF cap or germline-het test | you want the beta-binomial germline test |
| `primary_set` | which caller and which flagged classes make the headline call set | sensitivity analyses |
| `editing` | A-to-I and C-to-U (APOBEC1) site lists and policies | other tissues or species |
| `foreign_alleles` | drop calls whose alt is germline in another strain: `catalogue` (founder SNPs, all modes) and `other_strains` (the other inbred lines of the run) | several strains were prepared together |
| `library_checks` | score every inbred library for RNA of another strain, RNA damage and a wrong sex; a report, nothing is dropped; needs a local MGP VCF; off by default | always worth running before calling: `snakemake library_checks` |
| `exclude_ig_loci` | leave the whole antibody loci (Igh, Igk, Igl) out of calls and callable bases; on by default | you study B cells |
| `exclude_bed`, `liftover` | extra regions to drop; lifting site lists between assemblies | |
| `signatures` | SBS96/SigProfiler settings, COSMIC build, RNA-SBS nuisance signatures | you have the COSMIC RNA-SBS file |
| `annotation` | SnpEff and dN/dS | |
| `qtl2` | QTL scans for bxd/cc/do | mapping studies |

## Files you must supply yourself

Some inputs cannot be downloaded automatically:

| key | file | where to get it |
|---|---|---|
| `genotypes.bxd.geno` | BXD genotypes (`BXD.geno`) | [GeneNetwork](https://genenetwork.org) |
| `genotypes.gbrs.data_dir` | GBRS reference bundle (GRCm39, Ensembl 105) | Zenodo record 8186981 |
| `signatures.rna_sbs` | COSMIC RNA-SBS signatures (192 channels) | [COSMIC](https://cancer.sanger.ac.uk/signatures/rna-sbs/) (free registration) |
| `editing.source` | REDIportal mouse editing sites (optional) | [REDIportal](http://srv00.recas.ba.infn.it/atlas/) |

Large public files that *can* be downloaded (Ensembl FASTA/GTF, MGP VCFs) are better downloaded once to local disk and given as paths, especially on a cluster: many parallel region requests over HTTPS can fail partway.

## Default configuration

```yaml
--8<-- "config/config.yaml"
```
