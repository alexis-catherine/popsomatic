# Vignette 2: inbred strains on their own assemblies

**Design:** three inbred strains (C57BL/6J, CAST/EiJ, NZO/HlLtJ), three female livers each, public data from GEO [GSE235054](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235054). Calling is restricted to chromosome 19 to keep the run small; alignment is genome-wide so reads still map where they belong.

**You need:** a SLURM cluster or a server with ≥ 64 GB of memory, ~250 GB of disk, and about a day (mostly downloads, three STAR indexes and nine alignments).

**Files:** [samples.tsv](inbred-liver/samples.tsv), [units.tsv](inbred-liver/units.tsv), [overlay.yaml](inbred-liver/overlay.yaml).

## Why own assemblies

A wild-derived strain such as CAST differs from the B6 reference at about one base in 150. Aligned to GRCm39, each of those differences is a mismatch: reads from divergent regions map worse, germline variants swamp the candidates, and the callable territory shrinks in exactly the strains you want to compare. In `inbred` mode each strain is aligned to its own assembly instead, so a CAST read sees CAST bases. Ensembl ships gene annotation for the CAST and NZO assemblies of Ferraj et al. (2023), projected from GRCm39, so every strain gets real gene models.

Three consequences to keep in mind:

- Calls are reported in each assembly's own coordinates. Genes are matched across strains through the GRCm39 parent IDs in the annotated table.
- Territory differs a little between strains (annotation and assembly differ). Burden is always calls per **callable base of that sample**, which absorbs this, and the IBD-with-B6 sensitivity set (`n_both_ibd`, `rate_both_ibd`) restricts the comparison to regions where the strains are identical by descent with B6.
- The panel of normals is the other animals of the same strain. Three animals is the minimum: each callable base needs the other two covered (`pon.min_covered_animals: 2` in the overlay). Real studies should have more.

## Set up

```bash
bash ~/software/popsomatic/scripts/init_project.sh ~/projects/inbred_liver
cd ~/projects/inbred_liver
V=https://alexis-catherine.github.io/popsomatic/vignettes/inbred-liver
for f in samples.tsv units.tsv overlay.yaml; do curl -fsSL -o config/$f $V/$f; done
```

The sample sheet (animal = library, since each mouse gave one liver here):

```tsv
--8<-- "docs/vignettes/inbred-liver/samples.tsv"
```

The unit sheet gives SRA accessions, so the workflow downloads the reads itself:

```tsv
--8<-- "docs/vignettes/inbred-liver/units.tsv"
```

and the overlay:

```yaml
--8<-- "docs/vignettes/inbred-liver/overlay.yaml"
```

The default `config/config.yaml` already maps `B6` → GRCm39, `CAST` → CAST_EiJ_v3 and `NZO` → NZO_HlLtJ_v3 (`line_reference:`) and downloads them from Ensembl release 116. For another strain, add its assembly under `references:` and a `line_reference:` entry.

## Run

```bash
./run.sh --configfile config/config.yaml config/overlay.yaml -n --quiet rules    # plan
./run.sh --configfile config/config.yaml config/overlay.yaml --profile profiles/slurm
```

What happens, in order (rule names in brackets, so you can follow `logs/`):

1. Download the three assemblies and annotations (`get_fasta`, `annotation`) and build STAR indexes (`star_index`, ~45 GB memory each).
2. Download each run from SRA (`fetch_sra`) and align with STAR two-pass (`star_align`), merge lanes and mark duplicates (`merge_markdup`), split spliced reads (`split_n_cigar`) and mask bases near read ends and junctions (`mask_block_ends`).
3. Callable bases per sample (`callable_raw`), then only where the other animals of the strain are also covered (`cohort_coverage`, `callable_final`).
4. Candidates and joint read counts across the strain (`sample_candidates`, `cohort_counts`), the recurrence panel of normals (`recurrence_pon`), Mutect2 (`mutect2_chunk`, `mutect2_filter`) and the beta-binomial caller (`shearwater`).
5. Filters, burden and spectra (`filter_calls`), annotation (`annotate_calls`), spike-in recall (`spikein_*`), editing indexes (`editing_index`, `apobec1_index`) and the IBD-with-B6 windows (`ibd_b6_windows`).

## Look at the results

```bash
column -t results/calls/CAST_EiJ_v3/inbred-CAST.burden.tsv | cut -c1-150
```

One row per library: callable bases, `n_primary` and `rate_primary` (the headline), and robustness columns. Compare strains with:

- `rate_primary` and the recall-corrected `rate_primary_corrected` in `results/spikein/{ref}/{cohort}.burden_corrected.tsv`. If spike-in recall differs between strains, compare the corrected rates.
- `rate_both_ibd` for the IBD-with-B6 regions.
- `results/editing/{ref}/{cohort}.apobec1.tsv` (APOBEC1 activity per library). In liver, C-to-U editing differs between strains and sexes, which is why the C-to-U class is left out of the primary set by default.

[Vignette 5](results-in-r.md) shows how to combine the three strains' tables and model burden in R.

## Scaling up

For a full study, drop `contigs_regex` and `scatter_count` from the overlay (the defaults call all autosomes and X with 24 chunks), and remove the `pon` override so that the default k = 5 applies. With ten or more animals per strain, also turn `signatures.enabled` back on.
