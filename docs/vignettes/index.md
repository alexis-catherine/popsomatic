# Vignettes

Each vignette is a complete, runnable example on public data, with the sheets and overlay you need, what the workflow does at each step, and what to look at in the results. They build on each other, but each can be read alone.

| vignette | design | runs on | time |
|---|---|---|---|
| [1. A tour of the toy run](toy-tour.md) | synthetic: inbred, BXD and DO in one run | a laptop | 15-60 min |
| [2. Inbred strains](inbred-strains.md) | B6, CAST, NZO livers on their own assemblies | a server or cluster | ~1 day |
| [3. BXD](bxd.md) | six BXD lines + parents, heart | a server or cluster | ~1 day |
| [4. CC and DO](cc-do.md) | one CC line, one DO mouse with two tissues; GBRS | a cluster with Apptainer | hours |
| [5. Analysing the results in R](results-in-r.md) | burden models and spectra from the output tables | a laptop | minutes |

The toy run of vignette 1 also runs in CI on every change (with GATK replaced by a stub), and CI checks that the planted SNVs come back. Vignettes 2-4 restrict calling to chromosome 19 (and, for BXD, subsample reads) so that they finish in a day; their setup follows runs made while the workflow was developed, but the trimmed versions here are not run automatically, so please report anything that does not work as written.

The sheets and overlays are in the repository under `docs/vignettes/` and can be downloaded from these pages.
