#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 4L) {
  stop("Usage: Rscript cbc_gbm_composition.R <project root> <marker TSV> <output directory> [harmonized enrichment TSV]")
}
phase <- file.path(normalizePath(args[1], mustWork = TRUE), "vegf_pathway_resistance_architecture", "phase0_5_resistance_architecture")
.libPaths(c(file.path(phase, "software", "R_library"), .libPaths()))
suppressPackageStartupMessages(library(msigdbr))
gbm <- file.path(phase, "round3b_human_translation")
output <- args[3]
dir.create(output, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(...) read.delim(file.path(...), check.names = FALSE, colClasses = NA)
write_tsv <- function(tab, name) {
  write.table(tab, file.path(output, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

programs <- c(MTORC1 = "HALLMARK_MTORC1_SIGNALING", UPR = "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
              IFNG = "HALLMARK_INTERFERON_GAMMA_RESPONSE", IFNA = "HALLMARK_INTERFERON_ALPHA_RESPONSE",
              EMT = "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
              INFLAMMATORY_RESPONSE = "HALLMARK_INFLAMMATORY_RESPONSE")
signals <- c("T_cell", "Myeloid", "Endothelial")
references <- c("MCPcounter", "GBM_scRNAseq")
markers <- read_tsv(args[2])
stopifnot(setequal(markers$reference, references), setequal(markers$cell_signal, signals),
          !anyDuplicated(markers[, c("reference", "cell_signal", "gene")]))
hall <- msigdbr(db_species = "HS", species = "Homo sapiens", collection = "H")
stopifnot(identical(unique(hall$db_version), "2026.1.Hs"), all(programs %in% hall$gs_name))
pathway_genes <- unique(hall$gene_symbol[hall$gs_name %in% programs])

manifest <- read_tsv(gbm, "data", "metadata", "GSE79671_sample_manifest.tsv")
pre <- subset(manifest, paired_status == "complete_pair" & before_after == "Pre")
post <- subset(manifest, paired_status == "complete_pair" & before_after == "Post")
post <- post[match(pre$subject_id, post$subject_id), ]
stopifnot(nrow(pre) == 16L, nrow(post) == 16L, !anyDuplicated(pre$subject_id),
          identical(pre$subject_id, post$subject_id), identical(pre$responder_status, post$responder_status),
          identical(pre$batch, post$batch), identical(pre$pretreatment_source_primary_flag, post$pretreatment_source_primary_flag))
y <- as.integer(pre$responder_status == "Responder")
stopifnot(sum(y) == 6L, sum(1L - y) == 10L)
n <- length(y)
sample_info <- rbind(pre, post)
stopifnot(!anyDuplicated(sample_info$sample_title))

table <- read_tsv(gbm, "data", "processed", "GSE79671_TMM_logCPM.tsv")
logcpm <- as.matrix(table[, sample_info$sample_title, drop = FALSE])
rownames(logcpm) <- table$gene_symbol
stopifnot(!anyDuplicated(rownames(logcpm)), is.numeric(logcpm), all(is.finite(logcpm)))

archived_delta <- read_tsv(gbm, "results", "patient_level", "GSE79671_patient_program_deltas.tsv")
archived_delta <- archived_delta[archived_delta$program %in% names(programs), ]
stopifnot(nrow(archived_delta) == n * length(programs), !anyDuplicated(archived_delta[, c("subject_id", "program")]))
delta_program <- vapply(names(programs), function(program) {
  z <- archived_delta[archived_delta$program == program, ]
  z <- z[match(pre$subject_id, z$subject_id), ]
  stopifnot(identical(z$subject_id, pre$subject_id), identical(z$responder_status, pre$responder_status),
            isTRUE(all.equal(z$post_score - z$pre_score, z$delta, tolerance = 1e-12)))
  z$delta
}, numeric(n))

markers$measured <- markers$gene %in% rownames(logcpm)
markers$overlap_frozen_Hallmark <- markers$gene %in% pathway_genes
markers$retained <- markers$measured & !markers$overlap_frozen_Hallmark
write_tsv(markers, "标记基因纳入记录.tsv")

sample_percentile <- apply(logcpm, 2L, function(v) (rank(v, ties.method = "average") - 0.5) / length(v) - 0.5)
sample_scores <- lapply(references, function(reference) {
  x <- markers[markers$reference == reference, ]
  selected <- lapply(signals, function(signal) x$gene[x$cell_signal == signal & x$retained])
  names(selected) <- signals
  minimum <- if (reference == "MCPcounter") 3L else 2L
  if (any(lengths(selected) < minimum)) stop("Insufficient non-overlapping markers in ", reference)
  score <- vapply(selected, function(g) colMeans(logcpm[g, , drop = FALSE]), numeric(nrow(sample_info)))
  rank_score <- vapply(selected, function(g) colMeans(sample_percentile[g, , drop = FALSE]), numeric(nrow(sample_info)))
  rownames(score) <- rownames(rank_score) <- sample_info$sample_title
  list(mean_logCPM = score, mean_rank = rank_score)
})
names(sample_scores) <- references

coverage <- do.call(rbind, lapply(split(markers, list(markers$reference, markers$cell_signal)), function(g) {
  data.frame(reference = g$reference[1L], cell_signal = g$cell_signal[1L], n_markers = nrow(g),
             n_measured = sum(g$measured), n_measured_overlapping_frozen_Hallmark = sum(g$measured & g$overlap_frozen_Hallmark),
             n_retained = sum(g$retained), retained_markers = paste(sort(g$gene[g$retained]), collapse = ";"))
}))
write_tsv(coverage, "细胞标记覆盖.tsv")

sample_rows <- list()
patient_rows <- list()
deltas <- list()
for (reference in references) {
  for (scoring in names(sample_scores[[reference]])) {
    values <- sample_scores[[reference]][[scoring]]
    key <- paste(reference, scoring, sep = "|")
    matched <- values[post$sample_title, , drop = FALSE] - values[pre$sample_title, , drop = FALSE]
    rownames(matched) <- pre$subject_id
    deltas[[key]] <- matched
    sample_rows[[key]] <- do.call(rbind, lapply(signals, function(cell) {
      data.frame(reference = reference, scoring = scoring, cell_signal = cell,
        subject_id = sample_info$subject_id, GSM = sample_info$GSM,
        response_history = sample_info$responder_status, timepoint = sample_info$before_after, score = values[, cell])
    }))
    patient_rows[[key]] <- do.call(rbind, lapply(signals, function(cell) {
      data.frame(reference = reference, scoring = scoring, cell_signal = cell, subject_id = pre$subject_id,
        response_history = pre$responder_status, batch = pre$batch, pretreatment_primary_tissue = pre$pretreatment_source_primary_flag,
        pre_score = values[pre$sample_title, cell], post_score = values[post$sample_title, cell], post_minus_pre = matched[, cell])
    }))
  }
}
write_tsv(do.call(rbind, sample_rows), "样本细胞信号分数.tsv")
write_tsv(do.call(rbind, patient_rows), "患者细胞信号配对变化.tsv")

allocations <- combn(n, sum(y))
labels <- matrix(0L, n, ncol(allocations))
labels[cbind(c(allocations), rep(seq_len(ncol(allocations)), each = sum(y)))] <- 1L
observed_assignment <- which(colSums(labels != y) == 0L)
stopifnot(ncol(labels) == 8008L, length(observed_assignment) == 1L)
assignment_weights <- labels / sum(y) - (1L - labels) / sum(1L - y)

cell_tests <- do.call(rbind, lapply(names(deltas), function(key) {
  pair <- strsplit(key, "|", fixed = TRUE)[[1L]]
  z <- deltas[[key]]
  null <- crossprod(assignment_weights, z)
  diff <- null[observed_assignment, ]
  p <- colMeans(sweep(abs(null), 2L, abs(diff), "-") >= -1e-12)
  data.frame(reference = pair[1L], scoring = pair[2L], cell_signal = signals, n_allocations = ncol(labels),
    average_change_responder = colMeans(z[y == 1L, , drop = FALSE]), average_change_nonresponder = colMeans(z[y == 0L, , drop = FALSE]),
    difference = diff, P_exact = p, P_Holm_three_cell_signals = p.adjust(p, method = "holm"))
}))
write_tsv(cell_tests, "细胞信号组间置换.tsv")

hc3 <- function(model, key = "response") {
  x <- model.matrix(model)
  if (qr(x)$rank != ncol(x)) stop("Composition model is rank deficient")
  bread <- solve(crossprod(x))
  residual_weight <- residuals(model) / (1 - hatvalues(model))
  cov <- bread %*% crossprod(x * residual_weight) %*% bread
  se <- sqrt(cov[key, key])
  b <- coef(model)[key]
  limit <- qt(.975, model$df.residual) * se
  c(beta = unname(b), se = se, lower = unname(b) - limit, upper = unname(b) + limit)
}

fits <- list()
for (key in names(deltas)) {
  pair <- strsplit(key, "|", fixed = TRUE)[[1L]]
  z <- deltas[[key]]
  for (program in names(programs)) {
    data <- data.frame(change = delta_program[, program], response = y, z)
    base <- lm(change ~ response, data)
    unadjusted <- hc3(base)
    for (terms in c(as.list(signals), list(signals))) {
      model <- lm(reformulate(c("response", terms), response = "change"), data)
      adjusted <- hc3(model)
      fold_beta <- vapply(seq_len(n), function(i) unname(coef(update(model, data = data[-i, ]))["response"]), numeric(1))
      estimates <- data.frame(reference = pair[1L], scoring = pair[2L], program = program,
        covariates = paste(terms, collapse = ";"), n_patients = n,
        unadjusted_difference = unadjusted["beta"], unadjusted_CI_low = unadjusted["lower"], unadjusted_CI_high = unadjusted["upper"],
        adjusted_difference = adjusted["beta"], adjusted_CI_low = adjusted["lower"], adjusted_CI_high = adjusted["upper"],
        absolute_effect_attenuation = 1 - abs(adjusted["beta"] / unadjusted["beta"]),
        partial_R2_cell_signals = 1 - deviance(model) / deviance(base),
        unadjusted_LOO_RMSE = sqrt(mean((residuals(base) / (1 - hatvalues(base)))^2)),
        adjusted_LOO_RMSE = sqrt(mean((residuals(model) / (1 - hatvalues(model)))^2)),
        LOO_adjusted_min = min(fold_beta), LOO_adjusted_max = max(fold_beta), row.names = NULL)
      fits[[length(fits) + 1L]] <- estimates
    }
  }
}
write_tsv(do.call(rbind, fits), "通路与细胞信号调整.tsv")

if (length(args) == 4L) {
  experimental <- read_tsv(args[4])
  sources <- list(
    GSE76068 = c("GSE76068_tumor_Escape_vs_Response", "GSE76068_stroma_Escape_vs_Response"),
    GSE26644 = c("GSE26644_tumor_Bevacizumab_resistant_vs_vehicle", "GSE26644_stroma_Bevacizumab_resistant_vs_vehicle"),
    GSE84048 = c("GSE84048_bulk_resistant_vs_sensitive", "GSE84048_endothelium_resistant_vs_sensitive"),
    GSE78698 = c("GSE78698_tumor_long_vs_short_nintedanib", "GSE78698_endothelium_long_vs_short_nintedanib"))
  keep <- c("MTORC1", "UPR", "EMT")
  context <- do.call(rbind, lapply(names(sources), function(id) {
    z <- experimental[experimental$scenario == "harmonized" & experimental$dataset == id & experimental$program %in% keep, ]
    pair <- sources[[id]]
    a <- z[z$contrast == pair[1L], ]; b <- z[z$contrast == pair[2L], ]
    a <- a[match(keep, a$program), ]; b <- b[match(keep, b$program), ]
    stopifnot(identical(a$program, keep), identical(b$program, keep))
    data.frame(dataset = id, program = keep, context_A = pair[1L], NES_A = a$NES, FDR_Hallmark_A = a$FDR_Hallmark,
      context_B = pair[2L], NES_B = b$NES, FDR_Hallmark_B = b$FDR_Hallmark, concordant_direction = sign(a$NES) == sign(b$NES))
  }))
  write_tsv(context, "实验数据分离区室通路对照.tsv")
}
