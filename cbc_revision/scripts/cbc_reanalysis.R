#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || !args[1] %in% c("pilot", "gbm")) {
  stop("Usage: Rscript cbc_reanalysis.R <pilot|gbm> <project root> <results directory>")
}
project <- normalizePath(args[2], mustWork = TRUE)
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
arch <- file.path(project, "vegf_pathway_resistance_architecture")
phase <- file.path(arch, "phase0_5_resistance_architecture")
formal_tables <- file.path(arch, "manuscript", "phase10C.1_methods_provenance_consistency",
                           "phase10C.1_full_review", "supplementary", "FINAL_SUPPLEMENTARY_TABLES")
.libPaths(c(file.path(phase, "software", "R_library"), .libPaths()))
suppressPackageStartupMessages({
  library(limma)
  library(fgsea)
  library(msigdbr)
})

read_tsv <- function(...) read.delim(file.path(...), check.names = FALSE)
write_tsv <- function(x, file) {
  write.table(x, file.path(out, file), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
read_expr <- function(...) {
  tab <- read_tsv(...)
  expr <- as.matrix(tab[-1])
  rownames(expr) <- tab[[1]]
  stopifnot(is.numeric(expr), !anyDuplicated(rownames(expr)), all(is.finite(expr)))
  expr
}

frozen <- c(MTORC1 = "HALLMARK_MTORC1_SIGNALING",
            UPR = "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
            IFNG = "HALLMARK_INTERFERON_GAMMA_RESPONSE",
            IFNA = "HALLMARK_INTERFERON_ALPHA_RESPONSE",
            EMT = "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
            INFLAMMATORY_RESPONSE = "HALLMARK_INFLAMMATORY_RESPONSE")
human <- msigdbr(db_species = "HS", species = "Homo sapiens", collection = "H")
stopifnot(identical(unique(human$db_version), "2026.1.Hs"))
pathways <- split(human$gene_symbol, human$gs_name)
stopifnot(length(pathways) == 50L, all(frozen %in% names(pathways)))

pilot <- function() {
  mouse <- msigdbr(db_species = "HS", species = "Mus musculus", collection = "H")
  stopifnot(identical(unique(mouse$db_version), unique(human$db_version)))
  mouse_pathways <- split(mouse$gene_symbol, mouse$gs_name)
  d2 <- file.path(phase, "data", "processed_round2a")
  r3a <- file.path(phase, "round3a_validation")
  de2 <- file.path(phase, "results", "round2a", "differential")
  orthologs <- read_tsv(d2, "GSE76068_stroma_mouse_to_human_orthologs.tsv")
  orthologs <- subset(orthologs, one_to_one)
  stopifnot(!anyDuplicated(orthologs$symbol), !anyDuplicated(orthologs$human_symbol))
  validation <- read_tsv(r3a, "data", "metadata", "validation_sample_manifest.tsv")
  validation <- subset(validation, dataset == "GSE64052" & include_exclude == "include_primary")
  e64052 <- read_expr(r3a, "data", "processed", "GSE64052_gene_expression.tsv")
  stopifnot(nrow(validation) == 28L, setequal(colnames(e64052), validation$GSM))
  archived6 <- read_tsv(formal_tables, "TableS5_final_external_validation_statistics.tsv")
  sources <- list()
  for (compartment in c("tumor", "stroma")) {
    unit <- paste0("GSE76068_", compartment)
    id <- paste0(unit, "_Escape_vs_Response")
    expr <- read_expr(d2, paste0(unit, "_gene_level_expression.tsv"))
    m <- read_tsv(d2, paste0(unit, "_metadata.tsv"))
    stopifnot(identical(colnames(expr), m$analysis_sample_id), nrow(m) == 12L,
              all(table(m$biological_replicate, m$treatment_state) == 1L))
    state <- factor(m$treatment_state, levels = c("pretreatment", "response", "escape"))
    block <- factor(m$biological_replicate, levels = paste0("BR", 1:4))
    design <- model.matrix(~ 0 + state + block)
    contrasts <- makeContrasts(stateresponse - statepretreatment, stateescape - stateresponse,
                               stateescape - statepretreatment, levels = design)
    old <- read_tsv(de2, paste0(id, "_gene_stats.tsv"))
    sources[[id]] <- list(fit = contrasts.fit(lmFit(expr, design), contrasts), coef = 2L,
                          ordered_genes = old$gene_symbol, old_t = old$t, mouse = compartment == "stroma",
                          n_target = 4L, n_reference = 4L, n_modeled = nrow(design),
                          candidate_labelings = 2^nlevels(block), seed = 20260908,
                          archived = read_tsv(phase, "results", "round2a", "gsea", paste0(id, "_hallmark_full.tsv")))
  }
  for (id in unique(validation$proposed_contrast)) {
    m <- subset(validation, proposed_contrast == id)
    group <- factor(m$resistance_state, levels = c("untreated baseline", "resistant during continued therapy"))
    stopifnot(!anyNA(group), all(table(group) >= 4L))
    design <- model.matrix(~ group)
    old <- read_tsv(r3a, "results", "differential", paste0(id, "_gene_statistics.tsv"))
    archived <- read_tsv(r3a, "results", "gsea", paste0(id, "_hallmark_full.tsv"))
    formal <- subset(archived6, contrast == id)
    stopifnot(nrow(formal) == 6L, isTRUE(all.equal(formal$NES, archived$NES[match(formal$pathway, archived$pathway)])))
    sources[[id]] <- list(fit = lmFit(e64052[, m$GSM], design), coef = 2L,
                          ordered_genes = old$gene_symbol, old_t = old$t, mouse = FALSE,
                          n_target = sum(group == levels(group)[2]), n_reference = sum(group == levels(group)[1]),
                          n_modeled = nrow(design), candidate_labelings = choose(nrow(design), sum(group == levels(group)[2])),
                          seed = 20260909, archived = archived)
  }
  stopifnot(length(sources) == 5L)

  scenarios <- data.frame(
    scenario = c("archived_settings", "harmonized", "trend_off", "higher_nPermSimple", "mouse_projected"),
    trend = c(TRUE, TRUE, FALSE, TRUE, TRUE), simple = c(1000L, 1000L, 1000L, 10000L, 1000L),
    use_archived_seed = c(TRUE, FALSE, FALSE, FALSE, FALSE), projected = c(FALSE, FALSE, FALSE, FALSE, TRUE))
  full <- list()
  diagnostics <- list()
  for (id in names(sources)) {
    s <- sources[[id]]
    old_nes <- setNames(s$archived$NES, s$archived$pathway)
    old_fdr <- setNames(s$archived$padj, s$archived$pathway)
    fits <- list(enabled = eBayes(s$fit, trend = TRUE, robust = TRUE),
                 disabled = eBayes(s$fit, trend = FALSE, robust = TRUE))
    for (i in seq_len(nrow(scenarios))) {
      sc <- scenarios[i, ]
      if (sc$projected && !s$mouse) next
      fit <- fits[[if (sc$trend) "enabled" else "disabled"]]
      new_t <- setNames(fit$t[, s$coef], rownames(fit$t))[s$ordered_genes]
      stopifnot(all(is.finite(new_t)))
      old_delta <- max(abs(new_t - s$old_t))
      if (sc$trend && old_delta > 1e-8) stop("Archived moderated t mismatch in ", id, ": ", old_delta)
      ranks <- new_t
      sets <- pathways
      if (sc$projected) {
        sets <- mouse_pathways
      } else if (s$mouse) {
        ix <- match(names(ranks), orthologs$symbol)
        keep <- !is.na(ix)
        ranks <- setNames(ranks[keep], orthologs$human_symbol[ix[keep]])
      } else {
        names(ranks) <- toupper(names(ranks))
      }
      if (anyDuplicated(names(ranks))) {
        ranks <- ranks[order(abs(ranks), decreasing = TRUE)]
        ranks <- ranks[!duplicated(names(ranks))]
      }
      ranks <- sort(ranks, decreasing = TRUE)
      seed <- if (sc$use_archived_seed) s$seed else 20260908L
      set.seed(seed)
      fg <- as.data.frame(fgseaMultilevel(sets, ranks, minSize = 15, maxSize = 500, eps = 0,
                                         nPermSimple = sc$simple,
                                         BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)))
      stopifnot(nrow(fg) == 50L, all(is.finite(fg$NES)))
      fg$leadingEdge <- vapply(fg$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))
      fg$contrast <- id
      fg$scenario <- sc$scenario
      fg$trend <- sc$trend
      fg$nPermSimple <- sc$simple
      fg$seed <- seed
      fg$mapping <- if (sc$projected) "MSigDB human Hallmark projected to mouse" else if (s$mouse) "archived 1-to-1 mouse to human" else "human symbols"
      fg$n_ranked_genes <- length(ranks)
      fg$n_target <- s$n_target
      fg$n_reference <- s$n_reference
      fg$n_modeled <- s$n_modeled
      fg$archived_NES <- unname(old_nes[fg$pathway])
      fg$archived_Hallmark_FDR <- unname(old_fdr[fg$pathway])
      idx <- paste(id, sc$scenario)
      full[[idx]] <- fg[, c("contrast", "scenario", "mapping", "trend", "nPermSimple", "seed",
                            "n_target", "n_reference", "n_modeled", "n_ranked_genes", "pathway", "size", "ES",
                            "NES", "pval", "padj", "log2err", "archived_NES", "archived_Hallmark_FDR", "leadingEdge")]
      diagnostics[[idx]] <- data.frame(contrast = id, scenario = sc$scenario,
        genes_in_archived_fit = length(s$old_t), nonduplicated_rank_genes = length(ranks),
        moderated_t_spearman = cor(new_t, s$old_t, method = "spearman"), max_abs_archived_t_change = old_delta,
        n_Hallmark = nrow(fg), n_finite_Hallmark_p = sum(is.finite(fg$pval)),
        n_direction_changes = sum(sign(fg$NES) != sign(fg$archived_NES)),
        NES_spearman_vs_archived = cor(fg$NES, fg$archived_NES, method = "spearman"),
        max_abs_archived_NES_change = max(abs(fg$NES - fg$archived_NES)),
        within_contrast_candidate_labelings_if_exchangeable = s$candidate_labelings)
    }
  }
  full <- do.call(rbind, full)
  diagnostics <- do.call(rbind, diagnostics)
  small <- full[match(full$pathway, frozen, nomatch = 0L) > 0L, ]
  small <- small[order(small$contrast, match(small$scenario, scenarios$scenario), match(small$pathway, frozen)), ]
  small$program <- names(frozen)[match(small$pathway, frozen)]
  small$direction_changed <- sign(small$NES) != sign(small$archived_NES)
  small$FDR_below_0.05_changed <- (small$padj < .05) != (small$archived_Hallmark_FDR < .05)
  write_tsv(diagnostics, "统一前后诊断.tsv")
  write_tsv(small[, c("contrast", "program", "scenario", "n_ranked_genes", "size", "NES", "pval", "padj",
                      "archived_NES", "archived_Hallmark_FDR", "direction_changed", "FDR_below_0.05_changed")], "六通路对照.tsv")
  write_tsv(full, "Hallmark富集结果.tsv")
}

permutations <- function(n, n_target) {
  positions <- combn(n, n_target)
  assignment <- matrix(FALSE, n, ncol(positions))
  assignment[cbind(c(positions), rep(seq_len(ncol(positions)), each = n_target))] <- TRUE
  assignment
}

empirical_p <- function(null, observed) {
  stopifnot(all(is.finite(null)), is.finite(observed))
  mean(abs(null) >= abs(observed) - 1e-12)
}

gbm <- function() {
  root <- file.path(phase, "round3b_human_translation")
  scores <- read_tsv(root, "results", "patient_level", "GSE79671_patient_program_deltas.tsv")
  scores <- scores[scores$program %in% names(frozen), ]
  manifest <- read_tsv(root, "data", "metadata", "GSE79671_sample_manifest.tsv")
  pre <- subset(manifest, paired_status == "complete_pair" & before_after == "Pre")
  post <- subset(manifest, paired_status == "complete_pair" & before_after == "Post")
  post <- post[match(pre$subject_id, post$subject_id), ]
  stopifnot(nrow(pre) == 16L, !anyDuplicated(pre$subject_id), identical(pre$subject_id, post$subject_id),
            identical(pre$responder_status, post$responder_status), identical(pre$batch, post$batch), nrow(scores) == 96L)
  responder <- pre$responder_status == "Responder"
  stopifnot(sum(responder) == 6L)
  n <- length(responder)
  n_target <- sum(responder)
  n_reference <- n - n_target
  delta <- vapply(names(frozen), function(p) {
    row <- scores[scores$program == p, ]
    row <- row[match(pre$subject_id, row$subject_id), ]
    stopifnot(identical(row$responder_status, pre$responder_status), identical(row$batch, pre$batch),
              max(abs(row$delta - (row$post_score - row$pre_score))) < 1e-12)
    row$delta
  }, numeric(n))
  choices <- permutations(n, n_target)
  observed <- which(colSums(choices != responder) == 0L)
  stopifnot(ncol(choices) == 8008L, length(observed) == 1L)
  constrain <- function(strata) {
    block <- model.matrix(~ 0 + factor(strata))
    colSums(crossprod(block, choices) != as.numeric(crossprod(block, responder))) == 0L
  }
  batch <- constrain(pre$batch)
  origin <- constrain(pre$pretreatment_source_primary_flag)
  stopifnot(batch[observed], origin[observed])
  weights <- choices / n_target - (!choices) / n_reference
  mean_effects <- crossprod(weights, delta)
  rank_effects <- crossprod(weights, apply(delta, 2, rank))
  cases <- list(unrestricted = rep(TRUE, ncol(choices)), within_batch = batch,
                within_pretreatment_tissue_origin = origin)

  score_results <- lapply(names(cases), function(case) {
    keep <- cases[[case]]
    # Fixed stratum margins can shift the conditional null mean. For the
    # restricted tests, compare distances from that conditional center.
    center_mean <- if (case == "unrestricted") rep(0, length(frozen)) else colMeans(mean_effects[keep, , drop = FALSE])
    center_rank <- if (case == "unrestricted") rep(0, length(frozen)) else colMeans(rank_effects[keep, , drop = FALSE])
    mean_p <- vapply(seq_along(frozen), function(k) empirical_p(mean_effects[keep, k] - center_mean[k],
                                                               mean_effects[observed, k] - center_mean[k]), numeric(1))
    rank_p <- vapply(seq_along(frozen), function(k) empirical_p(rank_effects[keep, k] - center_rank[k],
                                                               rank_effects[observed, k] - center_rank[k]), numeric(1))
    data.frame(program = names(frozen), permutation = case, n_allocations = sum(keep),
      mean_delta_responder = colMeans(delta[responder, , drop = FALSE]),
      mean_delta_nonresponder = colMeans(delta[!responder, , drop = FALSE]),
      mean_delta_difference = mean_effects[observed, ], null_center_mean = center_mean,
      p_exact_mean = mean_p, p_Holm_mean = p.adjust(mean_p, "holm"),
      rank_mean_difference = rank_effects[observed, ], null_center_rank = center_rank,
      p_exact_rank = rank_p, p_Holm_rank = p.adjust(rank_p, "holm"),
      n_responder_up = colSums(delta[responder, , drop = FALSE] > 0),
      n_nonresponder_up = colSums(delta[!responder, , drop = FALSE] > 0))
  })

  within <- lapply(c(TRUE, FALSE), function(group) {
    d <- delta[responder == group, , drop = FALSE]
    signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), nrow(d))))
    randomized <- signs %*% d / nrow(d)
    observed_mean <- colMeans(d)
    p <- vapply(seq_along(frozen), function(k) empirical_p(randomized[, k], observed_mean[k]), numeric(1))
    data.frame(group = if (group) "Responder" else "NonResponder", program = names(frozen),
               n_patients = nrow(d), n_sign_patterns = nrow(signs), mean_delta = observed_mean, p_exact = p)
  })
  within <- do.call(rbind, within)
  within$p_Holm_12 <- p.adjust(within$p_exact, "holm")
  dropout <- do.call(rbind, lapply(seq_len(n), function(k) {
    keep <- seq_len(n) != k
    data.frame(omitted_patient = pre$subject_id[k], omitted_group = pre$responder_status[k],
               program = names(frozen), mean_delta_difference = colMeans(delta[keep & responder, , drop = FALSE]) -
                 colMeans(delta[keep & !responder, , drop = FALSE]))
  }))
  write_tsv(do.call(rbind, score_results), "患者级组间置换.tsv")
  write_tsv(within, "患者级组内符号置换.tsv")
  write_tsv(dropout, "逐患者剔除.tsv")

  # Separate whole-transcriptome sensitivity: use fixed TMM logCPM and paired
  # patient deltas. A Welch t ranking and signed enrichment score are recomputed
  # per allocation. This does not reproduce the archived voom model's statistic.
  expr <- read_expr(root, "data", "processed", "GSE79671_TMM_logCPM.tsv")
  d <- expr[, post$sample_title, drop = FALSE] - expr[, pre$sample_title, drop = FALSE]
  symbols <- rownames(d)
  s <- as.matrix(d)
  squared <- s^2
  total <- rowSums(s)
  total_squares <- rowSums(squared)
  idx <- lapply(pathways[frozen], function(x) which(symbols %in% x))
  stopifnot(all(lengths(idx) >= 15L), all(lengths(idx) <= 500L))
  expr_es <- matrix(NA_real_, ncol(choices), length(frozen))
  step <- 128L
  for (first in seq.int(1L, ncol(choices), by = step)) {
    cols <- first:min(first + step - 1L, ncol(choices))
    membership <- choices[, cols, drop = FALSE] * 1
    sum_r <- s %*% membership
    sum_n <- total - sum_r
    square_r <- squared %*% membership
    square_n <- total_squares - square_r
    within_r <- pmax(square_r - sum_r^2 / n_target, 0)
    within_n <- pmax(square_n - sum_n^2 / n_reference, 0)
    se <- sqrt(within_r / (n_target * (n_target - 1)) + within_n / (n_reference * (n_reference - 1)))
    tt <- (sum_r / n_target - sum_n / n_reference) / se
    stopifnot(!any(is.infinite(tt)))
    tt[is.na(tt)] <- 0
    for (j in seq_along(cols)) {
      ord <- order(-tt[, j], symbols, method = "radix")
      positions <- order(ord)
      ordered_t <- tt[ord, j]
      expr_es[cols[j], ] <- vapply(idx, function(genes) calcGseaStat(ordered_t, positions[genes], gseaParam = 1), numeric(1))
    }
  }
  archived <- read_tsv(root, "results", "gsea", "H3_Responder_change_vs_NonResponder_change_hallmark_full.tsv")
  archived <- archived[match(frozen, archived$pathway), ]
  stopifnot(!anyNA(archived$NES))
  es_results <- lapply(names(cases), function(case) {
    valid <- cases[[case]]
    center <- if (case == "unrestricted") rep(0, length(frozen)) else colMeans(expr_es[valid, , drop = FALSE])
    p <- vapply(seq_along(frozen), function(k) empirical_p(expr_es[valid, k] - center[k], expr_es[observed, k] - center[k]), numeric(1))
    data.frame(program = names(frozen), permutation = case, n_allocations = sum(valid),
               genes_in_set = lengths(idx), signed_ES = expr_es[observed, ], null_center_ES = center,
               p_exact = p, p_Holm = p.adjust(p, "holm"),
               archived_voom_NES = archived$NES, archived_preranked_p = archived$pval, archived_Hallmark_FDR = archived$padj)
  })
  write_tsv(do.call(rbind, es_results), "配对转录组富集置换.tsv")
}

if (args[1] == "pilot") pilot() else gbm()
