#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L || (length(args) == 3L && args[3L] != "leading-edge-universe")) {
  stop("Usage: Rscript cbc_full_reanalysis.R <project root> <results directory> [leading-edge-universe]")
}
universe_only <- length(args) == 3L
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
project <- normalizePath(args[1], mustWork = TRUE)
arch <- file.path(project, "vegf_pathway_resistance_architecture")
phase <- file.path(arch, "phase0_5_resistance_architecture")
official <- file.path(arch, "manuscript", "phase10C.1_methods_provenance_consistency", "phase10C.1_full_review",
                      "supplementary", "FINAL_SUPPLEMENTARY_TABLES")
.libPaths(c(file.path(phase, "software", "R_library"), .libPaths()))
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(fgsea)
  library(msigdbr)
  library(babelgene)
})
source(file.path(dirname(script), "cbc_experimental_inputs.R"))

read_tsv <- function(...) read.delim(file.path(...), check.names = FALSE)
read_expression_tsv <- function(path) {
  tab <- read_tsv(path)
  expr <- as.matrix(tab[-1L])
  rownames(expr) <- tab[[1L]]
  stopifnot(is.numeric(expr), !anyDuplicated(rownames(expr)), all(is.finite(expr)))
  expr
}

out_exp <- file.path(args[2], "正式实验情境")
out_rec <- file.path(args[2], "外部复现检验")
if (!universe_only) {
  dir.create(out_exp, recursive = TRUE, showWarnings = FALSE)
  dir.create(out_rec, recursive = TRUE, showWarnings = FALSE)
}
write_tsv <- function(x, folder, file) {
  write.table(x, file.path(folder, file), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

frozen <- c(MTORC1 = "HALLMARK_MTORC1_SIGNALING", UPR = "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
            IFNG = "HALLMARK_INTERFERON_GAMMA_RESPONSE", IFNA = "HALLMARK_INTERFERON_ALPHA_RESPONSE",
            EMT = "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
            INFLAMMATORY_RESPONSE = "HALLMARK_INFLAMMATORY_RESPONSE")
human <- msigdbr(db_species = "HS", species = "Homo sapiens", collection = "H")
mouse <- msigdbr(db_species = "HS", species = "Mus musculus", collection = "H")
stopifnot(identical(unique(human$db_version), "2026.1.Hs"), identical(unique(mouse$db_version), "2026.1.Hs"))
pathways <- split(human$gene_symbol, human$gs_name)
mouse_pathways <- split(toupper(mouse$gene_symbol), mouse$gs_name)
stopifnot(length(pathways) == 50L, length(mouse_pathways) == 50L)
inventory <- read_tsv(official, "TableS1_dataset_and_contrast_inventory.tsv")
inventory <- inventory[inventory$manuscript_role %in% c("discovery core", "final external validation"), ]
archived_external <- read_tsv(official, "TableS5_final_external_validation_statistics.tsv")
specs <- c(discovery_inputs(phase), external_inputs(arch, phase))
stopifnot(length(specs) == 20L, setequal(names(specs), inventory$contrast_ID), !anyDuplicated(names(specs)))
specs <- specs[inventory$contrast_ID]

# Archived external matrices store uppercase mouse symbols. Resolve their
# original case from the same babelgene reference used by orthologs().
reference <- getFromNamespace("orthologs_df", "babelgene")
canonical_mouse <- unique(reference$symbol[reference$taxon_id == 10090L & !is.na(reference$symbol)])
case_key <- toupper(canonical_mouse)
canonical_mouse <- canonical_mouse[!case_key %in% case_key[duplicated(case_key)]]

map_orthologs <- function(s) {
  mouse_genes <- s$symbols
  if (!is.null(s$ortholog_archive)) {
    m <- subset(read_tsv(s$ortholog_archive), one_to_one)
  } else {
    recognized <- canonical_mouse[match(toupper(mouse_genes), toupper(canonical_mouse))]
    m <- orthologs(unique(na.omit(recognized)), species = "mouse", human = FALSE, min_support = 3, top = FALSE)
    m <- m[!is.na(m$symbol) & !is.na(m$human_symbol) & nzchar(m$symbol) & nzchar(m$human_symbol), ]
    key <- toupper(m$symbol)
    m <- m[ave(m$human_symbol, key, FUN = length) == 1L & ave(key, m$human_symbol, FUN = length) == 1L, ]
  }
  stopifnot(!anyDuplicated(toupper(m$symbol)), !anyDuplicated(m$human_symbol))
  setNames(m$human_symbol, toupper(m$symbol))
}

make_ranks <- function(values, s, map, projected = FALSE) {
  values <- values[is.finite(values)]
  symbols <- toupper(names(values))
  names(values) <- if (s$mouse && !projected) unname(map[symbols]) else symbols
  values <- values[!is.na(names(values))]
  if (anyDuplicated(names(values))) {
    values <- values[order(abs(values), decreasing = TRUE)]
    values <- values[!duplicated(names(values))]
  }
  sort(values, decreasing = TRUE)
}

if (universe_only) {
  subset_paths <- pathways[unname(frozen[c("MTORC1", "UPR")])]
  rows <- lapply(names(specs), function(id) {
    context <- specs[[id]]
    model <- eBayes(context$fit, trend = !context$count, robust = TRUE)
    t <- setNames(model$t[, context$coef], rownames(model$t))[context$archived_rank_order]
    ranks <- make_ranks(t, context, if (context$mouse) map_orthologs(context) else NULL)
    measured <- lapply(subset_paths, intersect, names(ranks))
    data.frame(contrast = id, pathway = names(measured), n_ranked_genes = length(ranks),
      n_measured_pathway_genes = lengths(measured),
      measured_pathway_genes = vapply(measured, paste, collapse = ";", FUN.VALUE = character(1)), row.names = NULL)
  })
  dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
  write_tsv(do.call(rbind, rows), args[2], "可测通路基因.tsv")
  quit(save = "no", status = 0L)
}

compare_to_archived <- function(id, s, fit) {
  old <- if (s$old_trend) fit$trend_on else fit$trend_off
  actual <- setNames(old$t[, s$coef], rownames(old$t))
  expected <- setNames(s$old_t, s$old_symbol)
  stopifnot(setequal(names(actual), names(expected)))
  delta <- max(abs(actual[names(expected)] - expected))
  if (delta > 1e-8) stop(id, ": archived moderated t discrepancy of ", signif(delta, 5))
  delta
}

fit_comparison <- function(i) {
  id <- inventory$contrast_ID[i]
  s <- specs[[id]]
  stage <- if (inventory$manuscript_role[i] == "discovery core") "discovery" else "external"
  tier <- sub(".*(Tier [AB])", "\\1", inventory$evidence_tier[i])
  dataset <- inventory$dataset[i]
  fit <- list(trend_off = eBayes(s$fit, trend = FALSE, robust = TRUE))
  if (!s$count) fit$trend_on <- eBayes(s$fit, trend = TRUE, robust = TRUE)
  archived_t_diff <- compare_to_archived(id, s, fit)
  if (stage == "discovery") {
    archived <- read_tsv(phase, "results", "round2a", "gsea", paste0(id, "_hallmark_full.tsv"))
  } else {
    archived <- archived_external[archived_external$contrast == id, ]
  }
  stopifnot(all(frozen %in% archived$pathway))
  map <- if (s$mouse) map_orthologs(s) else NULL
  fit_modes <- c(harmonized = if (s$count) "trend_off" else "trend_on")
  if (!s$count) fit_modes <- c(fit_modes, microarray_trend_off = "trend_off")
  if (s$mouse && stage == "external") fit_modes <- c(fit_modes, mouse_Hallmark_projection = fit_modes[[1L]])
  all <- lapply(names(fit_modes), function(mode) {
    model <- fit[[fit_modes[[mode]]]]
    vals <- setNames(model$t[, s$coef], rownames(model$t))[s$archived_rank_order]
    projected <- mode == "mouse_Hallmark_projection"
    ranks <- make_ranks(vals, s, map, projected)
    set.seed(20260908)
    gsea <- as.data.frame(fgseaMultilevel(if (projected) mouse_pathways else pathways, ranks,
      minSize = 15, maxSize = 500, eps = 0, nPermSimple = 10000,
      BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)))
    if (!all(frozen %in% gsea$pathway) || !all(is.finite(gsea$NES)) || !all(is.finite(gsea$pval))) {
      stop(id, " (", mode, ") has an incomplete enrichment run. Missing frozen sets: ",
           paste(setdiff(frozen, gsea$pathway), collapse = ", "), "; rank size: ", length(ranks))
    }
    idx <- match(gsea$pathway, archived$pathway)
    data.frame(stage = stage, dataset = dataset, tier = tier, contrast = id, scenario = mode,
      assay = if (s$count) "TMM/voom RNA-seq" else "microarray", trend = fit_modes[[mode]] == "trend_on",
      n_target = unname(s$reported_group_n[1L]), n_reference = unname(s$reported_group_n[2L]),
      n_modeled = s$n_modeled, n_genes = length(ranks), pathway = gsea$pathway, set_genes = gsea$size,
      ES = gsea$ES, NES = gsea$NES, P = gsea$pval, FDR_Hallmark = gsea$padj,
      archived_NES = archived$NES[idx], archived_FDR_Hallmark = archived$padj[idx],
      leading_edge = vapply(gsea$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1)))
  })
  enriched <- do.call(rbind, all)
  audit <- data.frame(stage = stage, dataset = dataset, tier = tier, contrast = id,
    assay = enriched$assay[1], n_modeled = s$n_modeled, genes_in_original_fit = length(s$old_t),
    max_archived_moderated_t_delta = archived_t_diff,
    ortholog_policy = if (s$mouse) "one-to-one among eligible mouse-human mappings, >=3 sources" else "human symbols")
  message("Reanalyzed ", id)
  list(enrichment = enriched, audit = audit, mapping = map)
}

parallel_tasks <- function(items, run) {
  cores <- as.integer(Sys.getenv("CBC_WORKERS", "4"))
  stopifnot(!is.na(cores), cores >= 1L)
  result <- parallel::mclapply(items, run, mc.cores = cores, mc.preschedule = FALSE)
  failed <- which(vapply(result, inherits, logical(1), "try-error"))
  if (length(failed)) stop(paste(unlist(result[failed]), collapse = "\n"))
  result
}

fits <- parallel_tasks(seq_len(nrow(inventory)), fit_comparison)
enrichment <- do.call(rbind, lapply(fits, `[[`, "enrichment"))
audit <- do.call(rbind, lapply(fits, `[[`, "audit"))
candidate <- enrichment[enrichment$pathway %in% frozen, ]
candidate$program <- names(frozen)[match(candidate$pathway, frozen)]
candidate$delta_NES <- candidate$NES - candidate$archived_NES
candidate$direction_change <- sign(candidate$NES) != sign(candidate$archived_NES)
candidate$FDR_threshold_change <- (candidate$FDR_Hallmark < .05) != (candidate$archived_FDR_Hallmark < .05)
main <- candidate[candidate$scenario == "harmonized", ]
stopifnot(nrow(main) == 120L, sum(main$stage == "discovery") == 48L)
write_tsv(enrichment, out_exp, "Hallmark富集结果.tsv")
write_tsv(candidate, out_exp, "六条通路结果对照.tsv")
write_tsv(audit, out_exp, "原模型复现与数据核对.tsv")

dataset_scores <- function(rows) {
  groups <- split(rows, list(rows$dataset, rows$program), drop = TRUE)
  do.call(rbind, lapply(groups, function(z) {
    use_sign <- function(x) if (all(x > 0)) "positive" else if (all(x < 0)) "negative" else "mixed"
    data.frame(dataset = z$dataset[1], tier = z$tier[1], program = z$program[1], n_contexts = nrow(z),
      median_NES = median(z$NES), direction = use_sign(z$NES), archived_direction = use_sign(z$archived_NES))
  }))
}

external <- main[main$stage == "external", ]
by_dataset <- dataset_scores(external)
stopifnot(nrow(by_dataset) == 48L, length(unique(by_dataset$dataset)) == 8L)
write_tsv(by_dataset, out_rec, "外部数据集方向.tsv")

direction_summary <- do.call(rbind, lapply(c("all", "Tier A", "Tier B"), function(tier) {
  x <- if (tier == "all") by_dataset else by_dataset[by_dataset$tier == tier, ]
  do.call(rbind, lapply(names(frozen), function(program) {
    r <- x[x$program == program, ]
    data.frame(tier = tier, program = program, n_datasets = nrow(r), positive = sum(r$direction == "positive"),
      negative = sum(r$direction == "negative"), mixed = sum(r$direction == "mixed"),
      archived_positive = sum(r$archived_direction == "positive"), archived_negative = sum(r$archived_direction == "negative"),
      archived_mixed = sum(r$archived_direction == "mixed"))
  }))
}))
write_tsv(direction_summary, out_rec, "外部评估分层汇总.tsv")

# A separate sample-label statistic on the fixed, within-study scale. Welch t
# ranks and signed enrichment scores are recomputed for every allocation. Voom
# weights from the observed labels are not reused in the permutation null.
context_permutation <- function(i) {
  id <- inventory$contrast_ID[i]
  s <- specs[[id]]
  input <- s$label_null_expr
  map <- fits[[i]]$mapping
  if (s$mouse) {
    symbols <- unname(map[toupper(rownames(input))])
    keep <- !is.na(symbols)
    input <- input[keep, , drop = FALSE]
    rownames(input) <- symbols[keep]
  } else {
    rownames(input) <- toupper(rownames(input))
  }
  stopifnot(!anyDuplicated(rownames(input)))
  y <- s$observed
  n <- length(y)
  nt <- sum(y)
  nr <- n - nt
  positions <- combn(n, nt)
  group <- matrix(0, n, ncol(positions))
  group[cbind(c(positions), rep(seq_len(ncol(positions)), each = nt))] <- 1
  observed_col <- which(colSums(group != y) == 0L)
  stopifnot(length(observed_col) == 1L)
  prefilter_sets <- lapply(pathways[frozen], function(genes) which(rownames(input) %in% genes))
  stopifnot(all(lengths(prefilter_sets) >= 15L), all(lengths(prefilter_sets) <= 500L))
  total <- rowSums(input)
  square <- input^2
  total_sq <- rowSums(square)
  es <- matrix(NA_real_, ncol(group), length(frozen))
  for (j in seq_len(ncol(group))) {
    sums_target <- drop(input %*% group[, j])
    sq_target <- drop(square %*% group[, j])
    sums_reference <- total - sums_target
    sq_reference <- total_sq - sq_target
    var_target <- pmax(sq_target - sums_target^2 / nt, 0) / (nt - 1)
    var_reference <- pmax(sq_reference - sums_reference^2 / nr, 0) / (nr - 1)
    se <- sqrt(var_target / nt + var_reference / nr)
    effect <- sums_target / nt - sums_reference / nr
    t <- numeric(length(effect))
    positive_se <- se > 1e-12
    t[positive_se] <- effect[positive_se] / se[positive_se]
    separated <- !positive_se & abs(effect) > 1e-12
    if (any(separated)) t[separated] <- sign(effect[separated]) * (max(abs(t)) + 1)
    ord <- order(-t, rownames(input), method = "radix")
    rank_position <- order(ord)
    es[j, ] <- vapply(prefilter_sets, function(genes) calcGseaStat(t[ord], rank_position[genes], gseaParam = 1), numeric(1))
  }
  stopifnot(all(is.finite(es)))
  observed_es <- es[observed_col, ]
  compare <- sweep(es, 2L, observed_es, "-")
  result <- data.frame(dataset = inventory$dataset[i], tier = sub(".*(Tier [AB])", "\\1", inventory$evidence_tier[i]),
    contrast = id, program = names(frozen), n_target = nt, n_reference = nr, n_labelings = nrow(es),
    n_rank_genes = nrow(input), set_genes = lengths(prefilter_sets), observed_ES = observed_es,
    P_positive = colMeans(compare >= -1e-12), P_negative = colMeans(compare <= 1e-12))
  message("Enumerated ", nrow(es), " labelings for ", id)
  result
}

indices <- which(inventory$manuscript_role == "final external validation")
perm <- do.call(rbind, parallel_tasks(indices, context_permutation))
stopifnot(nrow(perm) == 72L, all(perm$P_positive > 0), all(perm$P_negative > 0))
write_tsv(perm, out_rec, "情境内精确标签置换.tsv")

# Conjunction within a dataset by the maximum directional marginal P value.
# This intersection-union rule permits shared biological units between contexts.
dataset_perm <- do.call(rbind, lapply(split(perm, list(perm$dataset, perm$program), drop = TRUE), function(g) {
  data.frame(dataset = g$dataset[1L], tier = g$tier[1L], program = g$program[1L], n_contexts = nrow(g),
    P_positive_all_contexts = max(g$P_positive), P_negative_all_contexts = max(g$P_negative),
    positive_resolution = max(1 / g$n_labelings), negative_resolution = max(1 / g$n_labelings))
}))
stopifnot(nrow(dataset_perm) == 48L)
write_tsv(dataset_perm, out_rec, "数据集级置换证据.tsv")

partial_conjunction <- function(p, r, method) {
  tail <- sort(p)[seq.int(r, length(p))]
  if (method == "Fisher") pchisq(-2 * sum(log(tail)), df = 2 * length(tail), lower.tail = FALSE)
  else min(1, length(tail) * tail[1L])
}

recurrence <- do.call(rbind, lapply(c("all", "Tier A"), function(group) {
  x <- if (group == "all") dataset_perm else dataset_perm[dataset_perm$tier == group, ]
  do.call(rbind, lapply(c("Fisher", "Bonferroni"), function(method) {
    tab <- do.call(rbind, lapply(names(frozen), function(program) {
      g <- x[x$program == program, ]
      pos <- g$P_positive_all_contexts
      neg <- g$P_negative_all_contexts
      tests <- c(P_positive_at_least_two = partial_conjunction(pos, 2L, method),
                 P_positive_at_least_one = partial_conjunction(pos, 1L, method),
                 P_negative_at_least_one = partial_conjunction(neg, 1L, method))
      primary <- program %in% c("MTORC1", "UPR")
      data.frame(dataset_group = group, program = program, n_datasets = nrow(g), method = method,
        hypothesis = if (primary) "positive in >=2 datasets" else "positive and negative across datasets",
        as.list(tests), P_directional_hypothesis = if (primary) tests[1L] else max(tests[2:3]), row.names = NULL)
    }))
    tab$P_Holm_six <- p.adjust(tab$P_directional_hypothesis, method = "holm")
    tab
  }))
}))
write_tsv(recurrence, out_rec, "六通路跨数据集推断.tsv")

sign_flip <- do.call(rbind, lapply(c("all", "Tier A"), function(tier) {
  data <- if (tier == "all") by_dataset else by_dataset[by_dataset$tier == tier, ]
  tab <- do.call(rbind, lapply(names(frozen), function(program) {
    z <- data[data$program == program, ]
    scores <- z$median_NES
    signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(scores))))
    permuted_means <- drop(signs %*% scores) / length(scores)
    observed <- mean(scores)
    leave_one <- (sum(scores) - scores) / (length(scores) - 1)
    data.frame(dataset_group = tier, program = program, n_datasets = length(scores),
      n_sign_patterns = nrow(signs), mean_dataset_median_NES = observed,
      leave_one_min_mean_NES = min(leave_one), leave_one_max_mean_NES = max(leave_one),
      P_two_sided_sign_flip = mean(abs(permuted_means) >= abs(observed) - 1e-12))
  }))
  tab$P_Holm_six <- p.adjust(tab$P_two_sided_sign_flip, method = "holm")
  tab
}))
write_tsv(sign_flip, out_rec, "数据集级NES符号翻转敏感性.tsv")
