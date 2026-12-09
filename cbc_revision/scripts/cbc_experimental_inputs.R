# Prepare the 20 contrasts from the CBC sample and expression archives.

read_series_matrix <- function(path) {
  lines <- readLines(gzfile(path), warn = FALSE)
  first <- match("!series_matrix_table_begin", lines) + 1L
  last <- match("!series_matrix_table_end", lines) - 1L
  stopifnot(is.finite(first), is.finite(last), first <= last)
  read.delim(text = paste(lines[first:last], collapse = "\n"), check.names = FALSE, comment.char = "")
}

read_annotation <- function(path) {
  read.delim(gzfile(path), skip = 27, check.names = FALSE, quote = "", comment.char = "")
}

read_soft_platform <- function(path) {
  lines <- readLines(path, warn = FALSE)
  first <- match("!platform_table_begin", lines) + 1L
  last <- match("!platform_table_end", lines) - 1L
  stopifnot(is.finite(first), is.finite(last), first <= last)
  read.delim(text = paste(lines[first:last], collapse = "\n"), check.names = FALSE, quote = "", comment.char = "", fill = TRUE)
}

clean_symbol <- function(x) {
  x <- sub("[[:space:]]*///.*$", "", trimws(as.character(x)))
  x <- sub("[[:space:]]*//.*$", "", x)
  x <- toupper(trimws(sub("[;,|].*$", "", x)))
  x[x %in% c("", "---", "NA", "NULL")] <- NA_character_
  x
}

collapse_expression <- function(expr, symbols) {
  keep <- !is.na(symbols) & rowSums(!is.finite(expr)) == 0L
  expr <- expr[keep, , drop = FALSE]
  symbols <- symbols[keep]
  order_by_iqr <- order(symbols, -apply(expr, 1L, IQR))
  rows <- order_by_iqr[!duplicated(symbols[order_by_iqr])]
  out <- expr[rows, , drop = FALSE]
  rownames(out) <- symbols[rows]
  out
}

platform_expression <- function(path, annotation, symbol_col, log_transform) {
  tab <- read_series_matrix(path)
  expr <- as.matrix(tab[-1L])
  storage.mode(expr) <- "double"
  if (log_transform) expr <- log2(expr + 1)
  expr <- normalizeBetweenArrays(expr, method = "quantile")
  symbols <- clean_symbol(annotation[[symbol_col]][match(tab[[1L]], annotation$ID)])
  collapse_expression(expr, symbols)
}

collapse_counts <- function(expr, symbols) {
  symbols <- clean_symbol(symbols)
  keep <- !is.na(symbols) & rowSums(!is.finite(expr) | expr < 0) == 0L
  rowsum(expr[keep, , drop = FALSE], group = symbols[keep], reorder = FALSE)
}

read_legacy_counts <- function(path) {
  soffice <- Sys.which("soffice")
  if (!nzchar(soffice)) stop("LibreOffice is required to read the GSE328515 legacy XLS deposit.")
  work <- tempfile("gse328515-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE))
  xls <- file.path(work, "counts.xls")
  input <- gzfile(path, "rb")
  output <- file(xls, "wb")
  repeat {
    chunk <- readBin(input, what = "raw", n = 1048576L)
    if (!length(chunk)) break
    writeBin(chunk, output)
  }
  close(input)
  close(output)
  profile <- paste0("-env:UserInstallation=file://", work, "/profile")
  status <- system2(soffice, c(profile, "--headless", "--convert-to", "csv", "--outdir", shQuote(work), shQuote(xls)),
                    stdout = TRUE, stderr = TRUE)
  csv <- file.path(work, "counts.csv")
  if (!file.exists(csv)) stop(paste(status, collapse = "\n"))
  read.csv(csv, check.names = FALSE)
}

discovery_inputs <- function(phase) {
  input <- file.path(phase, "data", "processed_round2a")
  stats <- file.path(phase, "results", "round2a", "differential")
  paired_contrasts <- c("stateresponse-statepretreatment", "stateescape-stateresponse", "stateescape-statepretreatment")
  units <- list(
    GSE76068_tumor = c(Escape_vs_Response = "stateescape-stateresponse"),
    GSE76068_stroma = c(Escape_vs_Response = "stateescape-stateresponse"),
    GSE73571_tumor = c(Resistant_vs_Sensitive = "groupresistant-groupsensitive"),
    GSE180687_endothelial = c(Resistant_vs_Sensitive = "groupresistant-groupsensitive"),
    GSE64472_stroma = c(Cediranib_resistant_vs_sensitive = "groupcediranib_resistant-groupcediranib_sensitive",
                      Vandetanib_resistant_vs_sensitive = "groupvandetanib_resistant-groupvandetanib_sensitive"),
    GSE26644_tumor = c(Bevacizumab_resistant_vs_vehicle = "groupresistant-groupvehicle"),
    GSE26644_stroma = c(Bevacizumab_resistant_vs_vehicle = "groupresistant-groupvehicle"))
  specs <- list()
  for (unit in names(units)) {
    m <- read_tsv(input, paste0(unit, "_metadata.tsv"))
    expr <- read_expression_tsv(file.path(input, paste0(unit, "_gene_level_expression.tsv")))
    stopifnot(identical(colnames(expr), m$analysis_sample_id))
    if (startsWith(unit, "GSE76068")) {
      state <- factor(m$treatment_state, levels = c("pretreatment", "response", "escape"))
      block <- factor(m$biological_replicate, levels = paste0("BR", 1:4))
      stopifnot(all(table(state, block) == 1L))
      design <- model.matrix(~ 0 + state + block)
      contrasts <- makeContrasts(contrasts = paired_contrasts, levels = design)
    } else {
      group <- switch(sub("_.*", "", unit),
        GSE73571 = factor(ifelse(grepl("acquired resistant", m$treatment_state), "resistant", "sensitive"),
                          levels = c("sensitive", "resistant")),
        GSE180687 = factor(ifelse(grepl("control", m$biological_group), "control",
                            ifelse(grepl("sensitive", m$biological_group), "sensitive", "resistant")),
                           levels = c("control", "sensitive", "resistant")),
        GSE64472 = factor(ifelse(grepl("cediranib_sensitive", m$biological_group), "cediranib_sensitive",
                          ifelse(grepl("cediranib_acquired", m$biological_group), "cediranib_resistant",
                          ifelse(grepl("vandetanib_sensitive", m$biological_group), "vandetanib_sensitive", "vandetanib_resistant")))),
        GSE26644 = factor(ifelse(grepl("vehicle", m$biological_group), "vehicle", "resistant"),
                          levels = c("vehicle", "resistant")))
      design <- model.matrix(~ 0 + group)
      contrasts <- makeContrasts(contrasts = unname(units[[unit]]), levels = design)
    }
    fit <- contrasts.fit(lmFit(expr, design), contrasts)
    for (contrast in names(units[[unit]])) {
      id <- paste0(unit, "_", contrast)
      archive <- read_tsv(stats, paste0(id, "_gene_stats.tsv"))
      symbols <- rownames(expr)
      mouse <- unique(archive$species) == "Mus musculus"
      parts <- strsplit(unname(units[[unit]][contrast]), "-", fixed = TRUE)[[1]]
      specs[[id]] <- list(fit = fit, coef = match(unname(units[[unit]][contrast]), colnames(contrasts)),
        reported_group_n = colSums(design[, parts, drop = FALSE]), mouse = mouse, count = FALSE,
        old_trend = TRUE, old_symbol = archive$gene_symbol, old_t = archive$t, n_modeled = nrow(design),
        archived_rank_order = archive$gene_symbol, symbols = symbols,
        ortholog_archive = if (mouse) file.path(input, paste0(unit, "_mouse_to_human_orthologs.tsv")) else NULL)
    }
  }
  specs
}

external_inputs <- function(arch, phase) {
  specs <- list()
  r3a <- file.path(phase, "round3a_validation")
  ms <- file.path(arch, "manuscript")
  m8c1 <- file.path(ms, "phase8c1_dataset_cleanup", "metadata")
  m8c2 <- file.path(ms, "phase8c2_search_completeness", "metadata")

  add <- function(id, expr, numerator, denominator, mouse = FALSE, count = FALSE,
                  old_trend = FALSE, archive, archived_design = "contrast") {
    stopifnot(!anyDuplicated(c(denominator, numerator)), all(c(denominator, numerator) %in% colnames(expr)),
              length(numerator) >= 3L, length(denominator) >= 3L, !anyDuplicated(rownames(expr)))
    x <- expr[, c(denominator, numerator), drop = FALSE]
    y <- rep(c(FALSE, TRUE), c(length(denominator), length(numerator)))
    design <- if (archived_design == "coefficient") model.matrix(~ y) else model.matrix(~ 0 + factor(y))
    if (count) {
      dge <- DGEList(round(x))
      keep <- filterByExpr(dge, design)
      dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
      voom_data <- voom(dge, design, plot = FALSE)
      label_null_expr <- cpm(dge, log = TRUE, prior.count = 0.5)
      fit <- lmFit(voom_data, design)
    } else {
      label_null_expr <- x
      fit <- lmFit(x, design)
    }
    if (archived_design == "contrast") {
      cmat <- matrix(c(-1, 1), ncol = 1L, dimnames = list(colnames(design), "target_minus_reference"))
      fit <- contrasts.fit(fit, cmat)
    }
    old <- read_tsv(archive)
    specs[[id]] <<- list(fit = fit, coef = if (archived_design == "coefficient") 2L else 1L,
      reported_group_n = c(target = sum(y), reference = sum(!y)), mouse = mouse, count = count,
      old_trend = old_trend, old_symbol = old$gene_symbol, old_t = old$t,
      n_modeled = ncol(x), archived_rank_order = old$gene_symbol, symbols = rownames(fit$coefficients),
      label_null_expr = label_null_expr, observed = y)
  }

  m <- read_tsv(r3a, "data", "metadata", "validation_sample_manifest.tsv")
  for (dataset in c("GSE64052", "GSE86525")) {
    expr <- read_expression_tsv(file.path(r3a, "data", "processed", paste0(dataset, "_gene_expression.tsv")))
    dm <- m[m$dataset == dataset & m$include_exclude == "include_primary", ]
    for (id in unique(dm$proposed_contrast)) {
      cm <- dm[dm$proposed_contrast == id, ]
      num <- grepl("resistant", cm$resistance_state, fixed = TRUE)
      add(id, expr, cm$GSM[num], cm$GSM[!num], old_trend = TRUE, archived_design = "coefficient",
          archive = file.path(r3a, "results", "differential", paste0(id, "_gene_statistics.tsv")))
    }
  }

  raw249 <- read.delim(gzfile(file.path(arch, "data", "raw", "GSE249415", "GSE249415_raw_HS.txt.gz")),
                       check.names = FALSE, quote = "", comment.char = "")
  reference <- paste0("control.", 1:3)
  target <- paste0("B20.", 1:3)
  expr249 <- normalizeBetweenArrays(log2(as.matrix(raw249[, c(reference, target)]) + 1), method = "quantile")
  symbols <- toupper(trimws(raw249$SYMBOL))
  symbols[symbols %in% c("", "---", "NA", "NULL") | grepl("///|//|;|,", symbols)] <- NA_character_
  add("GSE249415_B20_vs_IgG", collapse_expression(expr249, symbols), target, reference,
      archive = file.path(ms, "phase8c_integrity", "GSE249415", "GSE249415_B20_vs_IgG_gene_statistics.tsv"))

  c1_archive <- function(id) file.path(ms, "phase8c1_dataset_cleanup", "analysis", sub("_.*", "", id), paste0(id, "_gene_statistics.tsv"))
  c2_archive <- function(id) file.path(ms, "phase8c2_search_completeness", "analysis", sub("_.*", "", id), paste0(id, "_gene_statistics.tsv"))
  expr <- platform_expression(file.path(m8c1, "GSE121153_series_matrix.txt.gz"),
    read_annotation(file.path(r3a, "data", "raw", "GPL570.annot.gz")), "Gene symbol", TRUE)
  id <- "GSE121153_xenograft_resistant_vs_parental"
  add(id, expr, paste0("GSM34270", 17:21), paste0("GSM34270", 12:14), archive = c1_archive(id))

  expr <- platform_expression(file.path(m8c1, "GSE84048_series_matrix.txt.gz"),
    read_soft_platform(file.path(m8c1, "GPL10787_full.soft")), "GENE_SYMBOL", TRUE)
  id <- "GSE84048_bulk_resistant_vs_sensitive"
  add(id, expr, paste0("GSM222649", 6:9), paste0("GSM222649", 2:5), mouse = TRUE, archive = c1_archive(id))
  id <- "GSE84048_endothelium_resistant_vs_sensitive"
  add(id, expr, paste0("GSM222648", 4:7), paste0("GSM222648", 0:3), mouse = TRUE, archive = c1_archive(id))

  raw <- read.delim(gzfile(file.path(m8c2, "GSE207976_LSEC-RE_vs_LSEC-CTL_Allgene_info.txt.gz")), check.names = FALSE)
  expr <- as.matrix(raw[, grep("^Count_", names(raw), value = TRUE)])
  storage.mode(expr) <- "double"
  colnames(expr) <- sub("^Count_[[:space:]]*", "", colnames(expr))
  id <- "GSE207976_LSEC_resistant_vs_sensitive"
  add(id, collapse_counts(expr, raw$symbol), paste0("LSEC-RE", 1:3), paste0("LSEC-C", 1:3),
      mouse = TRUE, count = TRUE, archive = c2_archive(id))

  raw <- read_legacy_counts(file.path(m8c2, "GSE328515_Processed-data_counts.xls.gz"))
  expr <- as.matrix(raw[, grep("_count$", names(raw), value = TRUE)])
  storage.mode(expr) <- "double"
  id <- "GSE328515_H22_LR_vs_NR"
  add(id, collapse_counts(expr, raw$gene_name), paste0("LR", 1:3, "_count"), paste0("NR", 1:3, "_count"),
      mouse = TRUE, count = TRUE, archive = c2_archive(id))

  expr <- platform_expression(file.path(m8c2, "GSE78698_series_matrix.txt.gz"),
    read_annotation(file.path(m8c2, "GPL6246.annot.gz")), "Gene symbol", FALSE)
  id <- "GSE78698_tumor_long_vs_short_nintedanib"
  add(id, expr, paste0("GSM207279", 2:6), c(paste0("GSM207278", 8:9), paste0("GSM207279", 0:1)),
      mouse = TRUE, archive = c2_archive(id))
  id <- "GSE78698_endothelium_long_vs_short_nintedanib"
  add(id, expr, paste0("GSM207280", 3:7), paste0("GSM207280", 0:2), mouse = TRUE, archive = c2_archive(id))
  specs
}
