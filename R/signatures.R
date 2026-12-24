# SBS96 catalogs, trinucleotide-opportunity rescaling, pooled catalogs for
# de novo extraction, artifact QC of extracted signatures, and exposures as
# mapping phenotypes. Depends on R/popsomatic.R (sourced first).

SBS96 <- local({
  b <- c("A", "C", "G", "T")
  subs <- list(C = c("A", "G", "T"), T = c("A", "C", "G"))
  out <- character()
  for (r in c("C", "T")) for (a in subs[[r]]) for (x in b) for (y in b)
    out <- c(out, sprintf("%s[%s>%s]%s", x, r, a, y))
  out
})
sbs96_context <- function(ch) paste0(substr(ch, 1, 1), substr(ch, 3, 3), substr(ch, 7, 7))
sbs96_sub <- function(ch) substr(ch, 3, 5)

#' Per-sample SBS96 counts with their trinucleotide opportunity.
#' calls: PASS calls (editing class removed); trinuc: sample, context, callable.
#'
#' With strand_trinuc (sample, sense-strand context, callable) and classes
#' (strand_classes() of the call set), channels of a substitution counted on
#' one transcript strand only also get the opportunity of that strand
#' (opportunity_counted: callable bases whose sense trinucleotide is the
#' kept orientation's) and n_strand_corrected = n * opportunity /
#' opportunity_counted, the count expected had both orientations been
#' countable (about 2 n). Two-strand channels keep n. rate_strand_corrected
#' is n over the opportunity that was actually open. n stays the raw count.
sbs96_table <- function(calls, trinuc, strand_trinuc = NULL, classes = NULL) {
  grid <- CJ(sample = unique(trinuc$sample), channel = SBS96)
  cnt <- if (nrow(calls)) calls[!is.na(sbs96), .(n = .N), by = .(sample, channel = sbs96)] else
    data.table(sample = character(), channel = character(), n = integer())
  out <- merge(grid, cnt, by = c("sample", "channel"), all.x = TRUE)
  out[is.na(n), n := 0L]
  out[, context := sbs96_context(channel)]
  out <- merge(out, trinuc[, .(sample, context, opportunity = callable)], by = c("sample", "context"),
               all.x = TRUE)
  out[, rate := fifelse(opportunity > 0, n / opportunity, NA_real_)]
  out[, `:=`(strands_counted = 2L, opportunity_counted = as.numeric(opportunity))]
  if (!is.null(strand_trinuc) && !is.null(classes)) {
    k <- classes[, .(strands = strands[1], kept_tx = if (strands[1] == 1L) tx[kept][1] else NA_character_),
                 by = class6]
    out[, sub := sbs96_sub(channel)]
    out[k, on = c(sub = "class6"), `:=`(strands_counted = i.strands, kept_tx = i.kept_tx)]
    # the kept orientation's trinucleotide as the transcript reads it: the
    # channel's own context when the pyrimidine orientation is kept (sense
    # T>C), its reverse complement when the purine one is (sense G>A)
    out[, sense_context := fifelse(is.na(kept_tx), NA_character_,
                                   fifelse(substr(kept_tx, 1, 1) == substr(sub, 1, 1), context, revcomp(context)))]
    out[strand_trinuc, on = c("sample", sense_context = "context"), opp1 := as.numeric(i.callable)]
    out[strands_counted == 1L, opportunity_counted := fifelse(is.na(opp1), 0, opp1)]
    out[strands_counted == 0L, opportunity_counted := 0]
  }
  out[, rate_strand_corrected := fifelse(opportunity_counted > 0, n / opportunity_counted, NA_real_)]
  out[, n_strand_corrected := fifelse(strands_counted == 2L, as.numeric(n), rate_strand_corrected * opportunity)]
  setorder(out, sample, channel)
  out[, .(sample, channel, n, opportunity, rate, strands_counted, opportunity_counted,
          rate_strand_corrected, n_strand_corrected)]
}

#' Rescale counts from callable-territory context to genome context:
#' n_g[c] = n[c] * (G[c]/sum G) / (O[c]/sum O), then rescaled to keep each
#' catalog's total. SigProfiler and COSMIC signatures assume genome context.
rescale_to_genome <- function(tab, genome_freq) {
  g <- genome_freq[, .(context, gfrac = count / sum(count))]
  x <- merge(tab, g, by.x = "context", by.y = "context", all.x = TRUE)
  x[is.na(gfrac), gfrac := 0]   # context absent from the sampled genome
  x[, ofrac := opportunity / sum(opportunity), by = group]
  x[, w := fifelse(ofrac > 0, gfrac / ofrac, 0)]
  x[, n_adj := n * w]
  # one test per group, so if/else (fifelse needs a test as long as the group)
  x[, n_adj := if (sum(n_adj) > 0) n_adj * sum(n) / sum(n_adj) else n_adj * 0, by = group]
  x
}

#' Pool per-sample tables into groups (e.g. line x tissue) and write a
#' SigProfiler matrix (MutationType + one column per group), genome-rescaled
#' and rounded.
pooled_matrix <- function(sbs, samples, by, genome_freq) {
  x <- merge(sbs, samples[, c("sample", by), with = FALSE], by = "sample")
  x[, group := do.call(paste, c(.SD, sep = "_")), .SDcols = by]
  p <- x[, .(n = sum(n), opportunity = sum(opportunity)), by = .(group, channel)]
  p[, context := sbs96_context(channel)]
  p <- rescale_to_genome(p, genome_freq)
  m <- dcast(p, channel ~ group, value.var = "n_adj", fill = 0)
  for (j in names(m)[-1]) set(m, j = j, value = round(m[[j]]))
  setnames(m, "channel", "MutationType")
  m[match(SBS96, MutationType)]
}

#' Flag extracted signatures that look like RNA or library artifacts.
#' sigs: MutationType + one column per signature (probabilities).
signature_qc <- function(sigs) {
  sub <- sbs96_sub(sigs$MutationType)
  ctx <- sbs96_context(sigs$MutationType)
  rbindlist(lapply(names(sigs)[-1], function(s) {
    p <- sigs[[s]] / sum(sigs[[s]])
    share <- tapply(p, sub, sum)
    wcw <- sum(p[sub == "C>T" & substr(ctx, 1, 1) %in% c("A", "T") & substr(ctx, 3, 3) %in% c("A", "T")])
    flags <- c(
      if (share[["T>C"]] > 0.5) "editing_like(T>C>50%; A>G on the other strand)",
      if (share[["C>T"]] > 0.6 && wcw > 0.5 * share[["C>T"]]) "APOBEC1_like(C>T in WCW)",
      if (share[["C>T"]] > 0.6) "C>T_dominant(RT/deamination damage or APOBEC)",
      if (share[["C>A"]] > 0.6) "C>A_dominant(8-oxoG library damage; compare SBS18/SBS45)"
    )
    data.table(signature = s,
               C_A = share[["C>A"]], C_G = share[["C>G"]], C_T = share[["C>T"]],
               T_A = share[["T>A"]], T_C = share[["T>C"]], T_G = share[["T>G"]],
               qc_flags = if (length(flags)) paste(flags, collapse = "; ") else "")
  }))
}

#' Centred log-ratio of exposures (rows = samples), with a pseudocount.
clr <- function(m, pseudo = 0.5) {
  l <- log(m + pseudo)
  l - rowMeans(l)
}

# ---------------------------------------------------------------------------
# COSMIC RNA-SBS (Martinez-Ruiz et al. 2023): 192 channels on the RNA (sense)
# strand, e.g. "A[A>G]A" = A>G on the transcript with A on both sides.
# ---------------------------------------------------------------------------
RNA192 <- local({
  b <- c("A", "C", "G", "T")
  out <- character()
  for (r in b) for (a in setdiff(b, r)) for (x in b) for (y in b)
    out <- c(out, sprintf("%s[%s>%s]%s", x, r, a, y))
  sort(out)
})

#' Sense-strand RNA channel of calls with a known transcript strand
#' (NA when the strand is unknown or the context is missing).
rna192_class <- function(context, ref, alt, strand) {
  ok <- strand %chin% c("+", "-") & !is.na(context) & nchar(context) == 3 & !grepl("N", context)
  minus <- strand == "-"
  ctx <- ifelse(minus, revcomp(ifelse(ok, context, "NNN")), context)
  r <- ifelse(minus, COMP[ref], ref); a <- ifelse(minus, COMP[alt], alt)
  ifelse(ok, paste0(substr(ctx, 1, 1), "[", r, ">", a, "]", substr(ctx, 3, 3)), NA_character_)
}

#' Collapse a 192-channel RNA signature table (MutationType + signatures)
#' to SBS96 by folding purine-reference channels onto their pyrimidine
#' complement. Each column is renormalised to sum to 1.
rna_to_sbs96 <- function(rna) {
  ch <- rna[[1]]
  r <- substr(ch, 3, 3)
  flip <- r %chin% c("A", "G")
  x <- substr(ch, 1, 1); y <- substr(ch, 7, 7); a <- substr(ch, 5, 5)
  ch96 <- ifelse(flip, paste0(COMP[y], "[", COMP[r], ">", COMP[a], "]", COMP[x]), ch)
  d <- as.data.table(rna)[, -1, with = FALSE][, MutationType := ch96]
  d <- d[, lapply(.SD, sum), by = MutationType]
  for (j in names(d)[-1]) set(d, j = j, value = d[[j]] / sum(d[[j]]))
  d[match(SBS96, MutationType)]
}

#' Expand an SBS96 signature to 192 RNA channels, half to each orientation
#' (a DNA process has no preference for the transcribed strand).
sbs96_to_rna192 <- function(p96, channels96 = SBS96) {
  x <- substr(channels96, 1, 1); y <- substr(channels96, 7, 7)
  r <- substr(channels96, 3, 3); a <- substr(channels96, 5, 5)
  other <- paste0(COMP[y], "[", COMP[r], ">", COMP[a], "]", COMP[x])
  v <- setNames(numeric(length(RNA192)), RNA192)
  v[channels96] <- v[channels96] + p96 / 2
  v[other] <- v[other] + p96 / 2
  v
}

#' Non-negative exposures by multiplicative (EM / KL-NMF) updates.
#' x: counts over channels; S: channels x signatures (columns sum to 1).
fit_exposures <- function(x, S, iter = 2000, tol = 1e-8) {
  e <- rep(sum(x) / ncol(S), ncol(S))
  if (sum(x) == 0) return(setNames(rep(0, ncol(S)), colnames(S)))
  for (k in seq_len(iter)) {
    fit <- as.vector(S %*% e)
    ratio <- ifelse(fit > 0, x / fit, 0)
    e_new <- e * as.vector(crossprod(S, ratio))
    if (max(abs(e_new - e)) < tol * sum(x)) { e <- e_new; break }
    e <- e_new
  }
  setNames(e, colnames(S))
}

#' Per-sample RNA-SBS fit on strand-resolved calls: RNA-SBS signatures plus
#' strand-symmetric DNA background signatures (e.g. SBS1, SBS5). Returns
#' long exposures and the RNA-SBS1 (ADAR) fraction per sample.
rna_sbs_fit <- function(calls, rna_sigs, dna_sigs, background = c("SBS1", "SBS5")) {
  rn <- names(rna_sigs)[-1]
  S_rna <- as.matrix(as.data.table(rna_sigs)[match(RNA192, rna_sigs[[1]]), ..rn])
  S_rna[is.na(S_rna)] <- 0
  S_rna <- sweep(S_rna, 2, colSums(S_rna), "/")
  bg <- intersect(background, names(dna_sigs))
  S_bg <- if (length(bg)) sapply(bg, function(s) sbs96_to_rna192(dna_sigs[[s]][match(SBS96, dna_sigs[[1]])])) else NULL
  S <- cbind(S_rna, S_bg)
  rownames(S) <- RNA192
  cnt <- calls[!is.na(rna192), .(n = .N), by = .(sample, rna192)]
  rbindlist(lapply(unique(calls$sample), function(s) {
    x <- setNames(numeric(length(RNA192)), RNA192)
    z <- cnt[sample == s]
    x[z$rna192] <- z$n
    e <- fit_exposures(x, S)
    data.table(sample = s, signature = names(e), exposure = e,
               frac = if (sum(e) > 0) e / sum(e) else NA_real_, n_strand_resolved = sum(x))
  }))
}
