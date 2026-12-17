# Population modes

Each mode sets the reference a sample is aligned to, which samples form its **cohort** (the panel of normals and the beta-binomial background), and the germline expectation. Defaults live in `config/config.yaml` under `modes:` and can be changed there.

| | `inbred` | `bxd` | `cc` | `do` |
|---|---|---|---|---|
| Genome expectation | Homozygous everywhere | B6 / DBA/2J mosaic, mostly fixed, residual segregating regions | 8-founder mosaic, mostly fixed, residual heterozygosity | Heterozygous almost everywhere |
| Reference | The strain's own assembly (`line_reference`) | Per-line SNV pseudo-reference from the BXD genotypes | Per-line pseudo-reference from GBRS | Per-animal pseudo-reference from GBRS |
| Founder haplotypes (`genotypes`) | none | `bxd_geno`: GeneNetwork BXD genotypes (B/D) | `gbrs`: GBRS on the line's own RNA-seq (all animals and tissues averaged) | `gbrs`: GBRS on the animal's own RNA-seq (all tissues averaged) |
| Cohort | Animals of the same strain | All BXD animals in the population | All CC animals in the population | All DO animals in the population |
| Panel of normals | Site-allele with alt reads in ≥ 2 animals of the strain | Same rule across lines: DBA/2J alleles recur in every line carrying the D haplotype | Same, across lines sharing a founder haplotype | Same, removes common germline alleles and recurrent artifacts |
| Matched normal | None (cross-tissue filter if several tissues) | None (cross-tissue filter) | None (cross-tissue filter) | **Other tissues of the same animal**, passed to Mutect2 as normals; ≥ 2 tissues per animal required |
| Germline guard | Recurrence | Recurrence + VAF ≤ 0.35; calls in single-animal lines tagged `line_singleton` | Same as BXD | Matched normals + cross-tissue read evidence + VAF ≤ 0.35 |

## Pseudo-references and germline (bxd, cc, do)

 Each genome (BXD or CC line, DO animal) gets founder haplotype blocks, either from GBRS (founders A-H on the GRCm39 grid, GBRS reference bundle for Ensembl 105) or from the BXD genotypes. Crossing those blocks with MGP REL-2112 founder SNPs gives the genome's germline SNVs (`results/genotypes/{cohort}/germline.vcf.gz`, one column per genome). Homozygous-alt SNVs are written into GRCm39 to make an SNV-only pseudo-reference, so coordinates, annotation, territory and callable bases stay those of GRCm39 and everything after alignment is reported there. Reads are also piled up and called against that pseudo-reference (SplitNCigarReads, Mutect2, the cohort pileup, read support, editing index and trinucleotide opportunity), so a genome's own homozygous SNVs are reference bases and every call's REF is the genome's own base. Otherwise those SNVs become Mutect2 candidates at VAF 1 and set off its clustered-event and haplotype filters in proportion to each line's non-B6 share. The cohort pileup is run once per genome, and samples get zero-count rows for alleles seen in other samples with the same REF base. Expect one pseudo-reference FASTA per genome on disk (about 2.7 GB each for GRCm39) until that genome's last calling job finishes. Only the founder strains of the genotype sources in use are read from the founder VCF (BXD: DBA_2J only). Download that VCF, or a per-chromosome subset, to local disk first: many region requests over HTTPS can fail partway through. Heterozygous SNVs drive STAR WASP filtering. WASP is skipped for a genome with none, such as a fully inbred line. All of these germline SNVs flag calls as `known_germline`. Set `reference: common` to align to plain GRCm39 instead. The GBRS export and grid parsers detect columns heuristically, so check `results/genotypes/{cohort}/haplotypes.tsv` on the first real run. GBRS ships DO transition matrices only. CC uses `genotypes.gbrs.cc_transition`, an early-generation DO matrix.

## Why cohorts are population-wide for BXD and CC

 those designs have one or two animals per line, so a within-line normal has almost no power. A germline variant, however, is shared by every line that inherited that founder haplotype, so counting animals across the whole population removes it, while a somatic variant stays private to one animal.

