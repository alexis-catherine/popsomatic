# popsomatic

**Somatic SNVs from bulk RNA-seq in genetically diverse mice.**

popsomatic is a [Snakemake](https://snakemake.readthedocs.io) workflow. You give it FASTQs (or SRA run accessions) and a sample sheet that says which animal, strain or line, and population each library comes from. It aligns every library to the right genome for that animal, builds a population-aware panel of normals, calls with two callers, removes RNA-specific artifacts (editing, strand and read-end errors), and returns per-sample calls, a burden on that sample's own callable bases, spectra, and optional signatures and QTL scans.

It is built for public RNA-seq of mouse populations that have no matched normal DNA:

| population | mode | aligned to | panel of normals |
|---|---|---|---|
| classical and wild-derived inbred strains (B6, NZO, CAST, ...) | `inbred` | the strain's own assembly | other animals of the strain |
| BXD recombinant inbred lines | `bxd` | a per-line pseudo-reference | animals of all lines in the study |
| Collaborative Cross | `cc` | a per-line pseudo-reference (GBRS) | animals of all lines in the study |
| Diversity Outbred | `do` | a per-animal pseudo-reference (GBRS) | other tissues of the same animal, plus the population |

!!! note "Why the population design matters"
    Tumour studies remove germline variants with a matched normal. Here the
    population does that job. Animals of an inbred line are genetically
    identical, so a true somatic variant should appear in one animal, while a
    germline variant or a recurrent artifact appears in many. In BXD and CC,
    lines that inherited the same founder haplotype share its germline
    variants, so counting animals across the whole population removes them.
    See [Population modes](modes.md).

## Where to start

- **New here?** [Install](install.md) it, then run the [quick start](quickstart.md) on the bundled toy data. It takes 15-60 minutes on a laptop, most of it building the software environments once.
- **Have data?** Read [Your own data](own-data.md), then the vignette closest to your design: [inbred strains](vignettes/inbred-strains.md), [BXD](vignettes/bxd.md) or [CC/DO](vignettes/cc-do.md).
- **Have results?** [Outputs](outputs.md) describes every table, and [Analysing the results in R](vignettes/results-in-r.md) shows how to model burden and plot spectra.

## What it reports

- Per-sample somatic SNV calls with every filter as its own column, so you can see why a site was dropped.
- Burden as calls per callable base, where the callable bases are computed on the same reads, with the same thresholds, as the calls. Headline and robustness versions (with and without RNA-editing classes, both callers, ≥ 4 alt fragments, IBD-with-B6 regions).
- Recall from spike-ins planted into each sample's own BAM, and a recall-corrected burden, so samples with different depth or genome can be compared.
- Spectra on the transcribed strand, SBS96 catalogs with trinucleotide opportunity, and signature fits with RNA nuisance signatures.
- Early embryonic mosaic variants when an animal has several tissues.
- RNA editing estimates (A-to-I and APOBEC1 C-to-U) per library, for use as covariates.
- r/qtl2 scans of burden and spectra for BXD, CC and DO.

## Status

Version 0.2 (December 2026). The `inbred` mode has run at scale (hundreds of libraries, ten tissues). `bxd` has run on subsets of public BXD heart data. `cc` and `do` (through GBRS) have run on small public test sets only. Interfaces and defaults may still change before 1.0; the [changelog](changelog.md) lists every change that alters results.
