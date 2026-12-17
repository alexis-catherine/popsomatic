# Your own data

A new study takes five steps. Each is covered in more detail in the vignettes and the user guide.

## 1. Make a project folder

```bash
bash ~/software/popsomatic/scripts/init_project.sh ~/projects/my_study
cd ~/projects/my_study
```

## 2. Fill the sample and unit sheets

`config/samples.tsv` has one row per **library**. The columns that matter most:

- `animal`: the same ID for every tissue of one mouse. The panel of normals and the cross-tissue filter count animals, not libraries, so this must be right.
- `line`: the strain or line (`B6`, `CAST`, `BXD32`, `CC001`, `DO`).
- `mode`: `inbred`, `bxd`, `cc` or `do` (see [Population modes](modes.md)).
- `tissue`, and optionally `sex`, `diet`, `age`, `population`.

`config/units.tsv` has one row per **sequencing run** of a library: an SRA run accession (`srr`) or local FASTQ paths (`fq1`, `fq2`), and `PE`/`SE`. Lanes of one library are merged before duplicate marking.

Full column lists: [Sample and unit sheets](sample-sheets.md). For public data, build the sheets with a script from the GEO/SRA run table rather than by hand; `scripts/bxd_sheets.py` and `scripts/gxdiet_sheet.py` are worked examples.

!!! warning "Animal IDs in public data"
    GEO records often do not say which libraries come from the same mouse.
    If two tissues of one animal are given different animal IDs, a shared
    early mosaic variant looks recurrent and is removed, and the cross-tissue
    filter cannot work. Check this before the first run.

## 3. Edit the configuration

Open `config/config.yaml`. For most studies you only touch:

- `references:` the genomes and annotations (Ensembl URLs or local files) and `line_reference:` which strain uses which assembly (inbred mode).
- `star.sjdb_overhang`: read length minus 1.
- `genotypes:` for BXD/CC/DO: the founder VCF and either the BXD `.geno` file or the GBRS reference bundle. Download big files to local disk first and give the local path.
- `pon.min_covered_animals`: how many *other* animals of a cohort must cover a base before it counts as callable (default 5). Lower it for small cohorts; the workflow warns when a cohort is too small.
- `signatures.rna_sbs`: path to the COSMIC RNA-SBS file, if you have it (it cannot be downloaded automatically).

Everything else has defaults chosen for mouse bulk RNA-seq; the [configuration reference](configuration.md) explains each key. Rather than editing the main file for each experiment, you can put changes in a small overlay file and pass both: `--configfile config/config.yaml config/my_overlay.yaml` (later files win).

## 4. Dry run, then a small test

```bash
./run.sh -n --quiet rules
```

Before the full run, run one chromosome on a few samples. An overlay like this (see `config/chpc_smoke.yaml` for a complete one) restricts calling to chr19:

```yaml
contigs_regex: '^19$'
scatter_count: 2
```

Check the logs, the callable bases per sample, and that the planted spike-ins are recovered (`results/spikein/`).

## 5. The full run

```bash
./run.sh --profile profiles/local --cores 16       # one big machine
./run.sh --profile profiles/slurm                  # a SLURM cluster
```

See [Running on a laptop, server or cluster](running.md) for profiles, resources, disk, and keeping a long run alive.
