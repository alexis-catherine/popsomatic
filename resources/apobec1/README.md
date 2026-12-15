# Known mouse APOBEC1 C-to-U editing sites (GRCm39)

`apobec1_c2u_sites.GRCm39.bed` (BED6, 0-based) lists 68 APOBEC1-dependent
C-to-U editing sites in wild-type mouse small intestine and liver from
Blanc et al. 2014, *Genome Biology* 15:R79 (doi:10.1186/gb-2014-15-6-r79),
Additional file 1. The strand column is the strand of the edited
transcript: on `+` the site is a genomic C read as T; on `-` it is a genomic
G read as A. `name` is the current Ensembl 116 gene name; the canonical
*Apob* site is `Apob_C6666`. `apobec1_c2u_sites.GRCm39.tsv` has the same sites
with the gene name used in the paper, tissue, evidence and source tables.

## What was included

| Paper table | Sites | Kept as |
|---|---|---|
| 1A, 1E (wild-type exonic targets, intestine / liver) | 13 | `sanger` if Sanger-confirmed, else `rnaseq` |
| 1C, 1D (cohort targets confirmed by Sanger in mucosa or enterocytes) | 6 | `sanger` (*Casp6*, *Atf2*, *Ptpn3*, *Rb1*, *Abcb7*, BC003331/*Odr4*) |
| 2, 4 (mooring-motif alignments of wild-type intestine / liver targets) | 46 more | `rnaseq` unless also in a Sanger table |
| 3B (liver targets also edited after Apobec1 rescue) | 3 more | `sanger` |

Left out: table 1B and the unconfirmed rows of 1D (the authors call them
mapping artefacts or Sanger-negative), table 3C (hyper-editing seen only after
adenoviral Apobec1 overexpression), and table 4 rows below threshold in
wild-type liver.

## How the coordinates were placed

The paper gives mm9 positions (checked: the mm9 base, not the mm10 one, is
the expected C or G at every site). Each site was lifted mm9 -> GRCm39 with
the UCSC `mm9ToMm39` chain, and for the 52 sites with a printed 65-nt flank
the flank was also matched to the GRCm39 sequence (exact match for 45; 1 to 8
mismatches for the rest). Every lifted site is the expected base (C on `+`,
G on `-`) and lies in an Ensembl 116 protein-coding gene on the same strand.

## Limits

These are intestine and liver sites, chosen in those tissues. In tissues where
the host genes are not expressed the site-based index has no coverage; the
3' UTR C-to-U index (rule `apobec1_index`) does not depend on this list.
More sites exist (e.g. Soleymanjahi et al. 2021 *RNA* 27:876, 177 sites;
Rayon-Estrada et al. 2017 *PNAS*, macrophages), but their coordinates were
not available in machine-readable form. Add rows to the BED (GRCm39, BED6
with transcript strand) or point `editing.c2u_sites` at your own file.
