# Gene-selection ablation on the gastruloids (SI of the article, section
# "Gene selection"). Four designs, on the same bulk samples and cells:
#   own    the selection published with the method, on every gene shared by
#          the reference and the bulk; methods without one are left out
#   welch  the omnibus panel of the article (stored fits)
#   hvg    as many genes as the omnibus panel, the most variable ones
#          (sctransform) among the genes that pass the same gate
#   r2_05, r2_01  nested parts of the omnibus panel, genes with a deviance
#          share of at least 0.05 or 0.01 (stored fits)
# The variable genes are the "Welch" panel of a reference of their own,
# `suppinger_hvg`, so the scripts of the main analysis fit them unchanged.
#
# From the repository root, in this order (fit = scripts/04_01_stats_deconvolution.R
# reference=suppinger_hvg gene_sets=welch families=shrinkage):
#   Rscript scripts/04_09_stats_gene_selection.R stages=panels
#   Rscript scripts/03_05_stats_plugin_covariance.R reference=suppinger_hvg
#   Rscript $fit stages=sweep times=48h,72h
#   Rscript $fit stages=sweep times=96h lambda_levels=0.375,0.5,0.625
#   Rscript $fit stages=tables
#   Rscript $fit stages=comparators,tables \
#     comparators=<all but mead, demixsc_aligned and gls>
#   Rscript $fit stages=restarts,tables \
#     extra_starts=equal,wls,rnasieve,demixsc_wnnls
#   Rscript $fit stages=comparators,tables comparators=gls
#   Rscript scripts/04_09_stats_gene_selection.R stages=own,tables
# GLS comes last because it reads the shrinkage intensity selected in the
# tables. At 96 h one intensity takes half an hour to an hour, so the grid
# starts at 0.5 and stops once the maximum of the bulk likelihood is bracketed.
#
# Outputs, output/deconvolution/gene_selection/:
#   own_<method>_<time>.rds     one stored fit (estimates, genes, status)
#   gene_selection_errors.csv   RMSE per method, design and time: mean of the
#                               RMSE of the three control samples (as in the
#                               article), and "all", its mean over the times

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
for (f in c(
  "02_00_utils.R",
  "02_01_stats_quality_control.R",
  "03_01_stats_covariance_estimation.R",
  "04_01_stats_deconvolution.R"
)) {
  source(file.path(root, "R", f))
}
cli_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), commandArgs(TRUE), value = TRUE)
  if (length(hit) == 0L) {
    return(default)
  }
  strsplit(sub("^[^=]*=", "", hit[[1L]]), ",", fixed = TRUE)[[1L]]
}
stages <- cli_value("stages", c("panels", "own", "tables"))
time_levels <- cli_value("times", c("48h", "72h", "96h"))
cores <- as.integer(cli_value("cores", 6L))
seed <- 20261224L
main <- reference_dirs("suppinger", root)
hvg <- reference_dirs("suppinger_hvg", root)
out_dir <- file.path(main$deconvolution, "gene_selection")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
read_table <- function(...) {
  utils::read.csv(file.path(...), fileEncoding = "UTF-8")
}
write_table <- function(x, ...) {
  utils::write.csv(x, file.path(...), row.names = FALSE, fileEncoding = "UTF-8")
}

# ==========================================================================
# Panels of highly variable genes ----
# ==========================================================================

if ("panels" %in% stages) {
  slots <- readRDS(file.path(main$tier_01, "scored_slots.rds"))
  ranked <- readRDS(file.path(main$tier_02, "cross_cell.rds"))$tests
  for (dir in hvg[c("tier_01", "tier_02")]) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  }
  # Same cells and labels as the main reference: a link to the counts (large,
  # not in Git), a copy of the table.
  to <- file.path(hvg$tier_01, "scored_slots.rds")
  if (!file.exists(to)) {
    stopifnot(file.symlink(
      normalizePath(file.path(main$tier_01, "scored_slots.rds")),
      to
    ))
  }
  file.copy(
    file.path(main$tier_01, "cell_counts.csv"),
    hvg$tier_01,
    overwrite = TRUE
  )
  for (tm in c("48h", "72h", "96h")) {
    tested <- ranked[[tm]][!is.na(ranked[[tm]]$welch_perm_pval), ]
    size <- nrow(read_table(main$tier_02, paste0("selected_", tm, ".csv")))
    counts <- slots$slots[[tm]]$counts[tested$gene, ]
    attributes_of <- withr::with_seed(
      seed,
      sctransform::vst(counts, verbosity = 0)$gene_attr
    )
    tested$residual_variance <- attributes_of$residual_variance[
      match(tested$gene, rownames(attributes_of))
    ]
    top <- order(-tested$residual_variance, tested$gene)[seq_len(size)]
    panel <- tested[top, c("gene", "deviance_r2", "residual_variance")]
    panel$rank <- seq_len(size)
    write_table(panel, hvg$tier_02, paste0("selected_", tm, ".csv"))
    message(
      tm,
      ": ",
      size,
      " variable genes of ",
      nrow(tested),
      ", ",
      sum(panel$gene %in% tested$gene[tested$welch_perm_pass]),
      " of them in the omnibus panel"
    )
  }
}

# ==========================================================================
# Selection published with each method ----
# ==========================================================================

# Mean and variance of every gene in every type (genes x types), cells per
# type.
type_moments <- function(counts, type) {
  types <- sort(unique(type))
  n <- as.numeric(table(type)[types])
  each <- function(fun) {
    out <- vapply(
      types,
      function(j) {
        fun(counts[, type == j, drop = FALSE])
      },
      numeric(nrow(counts))
    )
    dimnames(out) <- list(rownames(counts), types)
    out
  }
  mean <- each(Matrix::rowMeans)
  square <- each(function(x) Matrix::rowMeans(x^2))
  list(
    mean = mean,
    var = sweep(square - mean^2, 2L, n / (n - 1), "*"),
    n = stats::setNames(n, types)
  )
}

# Two-sided t-test with unequal variances, from the moments of two groups.
welch_p <- function(m1, v1, n1, m2, v2, n2) {
  se2 <- v1 / n1 + v2 / n2
  df <- se2^2 / ((v1 / n1)^2 / (n1 - 1) + (v2 / n2)^2 / (n2 - 1))
  2 * stats::pt(-abs(m1 - m2) / sqrt(se2), df)
}

# CIBERSORT (Newman et al. 2015, "LM22 signature matrix"): t-test of one type
# against all the other cells, FDR < 0.3, genes ranked by fold change; the
# number of genes per type, 50 to 200, that gives the signature of smallest
# condition number.
select_cibersort <- function(counts, type) {
  mu <- type_moments(counts, type)$mean
  lists <- lapply(colnames(mu), function(j) {
    m <- type_moments(counts, ifelse(type == j, "a", "b"))
    p <- welch_p(
      m$mean[, "a"],
      m$var[, "a"],
      m$n[["a"]],
      m$mean[, "b"],
      m$var[, "b"],
      m$n[["b"]]
    )
    ratio <- m$mean[, "a"] / m$mean[, "b"]
    keep <- which(stats::p.adjust(p, "BH") < 0.3 & ratio > 1)
    rownames(counts)[keep[order(-ratio[keep])]]
  })
  best <- function(size) unique(unlist(lapply(lists, utils::head, size)))
  sizes <- 50:200
  best(sizes[[which.min(vapply(
    sizes,
    function(size) {
      kappa(mu[best(size), ])
    },
    numeric(1)
  ))]])
}

# ReDeconv (Lu et al. 2025, p. 14): t-test p <= 0.05 and fold change >= 2
# against every other type, then the 100 genes per type of smallest SD / mean.
select_redeconv <- function(counts, type, size = 100L) {
  m <- type_moments(counts, type)
  types <- colnames(m$mean)
  unique(unlist(lapply(types, function(j) {
    ok <- vapply(
      setdiff(types, j),
      function(k) {
        p <- welch_p(
          m$mean[, j],
          m$var[, j],
          m$n[[j]],
          m$mean[, k],
          m$var[, k],
          m$n[[k]]
        )
        p <= 0.05 & m$mean[, j] >= 2 * m$mean[, k]
      },
      logical(nrow(m$mean))
    )
    keep <- which(rowSums(ok) == ncol(ok))
    cv <- sqrt(m$var[keep, j]) / m$mean[keep, j]
    rownames(m$mean)[keep[order(cv)]][seq_len(min(size, length(keep)))]
  })))
}

# DWLS (Tsoucas et al. 2019, p. 7): its own signature step (MAST, FDR < 0.01,
# log2 fold change > 0.5, smallest condition number).
select_dwls <- function(counts, type) {
  dir <- withr::local_tempdir()
  withr::local_options(mc.cores = cores)
  codes <- paste0("type", match(type, sort(unique(type))))
  utils::capture.output(
    signature <- suppressMessages(
      DWLS::buildSignatureMatrixMAST(as.matrix(counts), codes, dir)
    )
  )
  rownames(signature)
}

# BayesPrism (Chu et al. 2022, supplement pp. 14 and 19): no ribosomal,
# mitochondrial, X or Y gene, at least 5 cells; then its default outlier rule,
# genes above 1% of the counts in more than 10% of the bulk samples.
select_bayesprism <- function(counts, bulk) {
  utils::capture.output(
    kept <- colnames(BayesPrism::cleanup.genes(
      input = t(as.matrix(counts)),
      input.type = "count.matrix",
      species = "mm",
      # Its mouse gene list has no MALAT1 group.
      gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "chrX", "chrY"),
      exp.cells = 5
    ))
  )
  share <- sweep(bulk[kept, ], 2L, colSums(bulk[kept, ]), "/")
  kept[rowMeans(share > 0.01) <= 0.1]
}

# Each entry returns the genes and the estimates (long table).
own <- list(
  DWLS = function(d) {
    genes <- select_dwls(d$counts, d$type)
    list(genes, deconvolute_dwls(d$bulk[genes, ], d$mu[genes, ]))
  },
  CIBERSORT = function(d) {
    genes <- select_cibersort(d$counts, d$type)
    list(genes, deconvolute_cibersort(d$bulk[genes, ], d$mu[genes, ]))
  },
  ReDeconv = function(d) {
    genes <- select_redeconv(d$counts, d$type)
    list(
      genes,
      deconvolute_redeconv(
        d$bulk[genes, ],
        d$mu[genes, ],
        sqrt(d$var[genes, ])
      )
    )
  },
  # `rnasieve` trims 2% of the cells, then drops the genes that no type
  # expresses in 20% of its cells. The genes below 10% are dropped here
  # first: they cannot pass, and the input files stay small.
  `RNA-Sieve` = function(d) {
    detected <- vapply(
      unique(d$type),
      function(j) {
        Matrix::rowMeans(d$counts[, d$type == j] > 0)
      },
      numeric(nrow(d$counts))
    )
    genes <- rownames(d$counts)[apply(detected, 1L, max) >= 0.1]
    passing <- sum(apply(detected, 1L, max) >= 0.2)
    list(
      seq_len(passing),
      package_result_long(DeCovarT::deconvolute_rnasieve(
        d$bulk[genes, ],
        t(as.matrix(d$counts[genes, ])),
        d$type,
        trim_percent = 0.02,
        gene_thresh = 0.2
      ))
    )
  },
  # No selection: every gene, weighted.
  SCDC = function(d) {
    list(
      rownames(d$counts),
      deconvolute_scdc(
        d$bulk,
        t(as.matrix(d$counts)),
        d$type
      )
    )
  },
  BayesPrism = function(d) {
    genes <- select_bayesprism(d$counts, d$bulk)
    list(
      genes,
      deconvolute_bayesprism(
        d$bulk[genes, ],
        t(as.matrix(d$counts[genes, ])),
        d$type,
        d$mu[genes, ],
        n_cores = cores,
        seed = seed
      )
    )
  }
)

if ("own" %in% stages) {
  slots <- readRDS(file.path(main$tier_01, "scored_slots.rds"))
  htseq <- read_bulk_htseq(
    file.path(
      root,
      "data",
      "raw",
      "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"
    )
  )
  design <- bulk_sample_design(colnames(htseq$counts))
  for (tm in time_levels) {
    slot <- slots$slots[[tm]]
    all_bulk <- bulk_symbol_counts(htseq, slots$shared)
    all_bulk <- all_bulk[, design$sample_id[design$time == tm]]
    genes <- intersect(rownames(slot$counts), rownames(all_bulk))
    # A gene without a count in one of the two datasets carries nothing.
    genes <- genes[
      Matrix::rowSums(slot$counts[genes, ]) > 0 & rowSums(all_bulk[genes, ]) > 0
    ]
    m <- type_moments(slot$counts[genes, ], slot$cell_type)
    d <- list(
      counts = slot$counts[genes, ],
      type = as.character(slot$cell_type),
      bulk = all_bulk[genes, ],
      mu = m$mean,
      var = m$var
    )
    for (method in intersect(names(own), cli_value("methods", names(own)))) {
      path <- file.path(
        out_dir,
        sprintf("own_%s_%s.rds", gsub("[^A-Za-z]", "", method), tm)
      )
      if (file.exists(path)) {
        next
      }
      started <- proc.time()[["elapsed"]]
      got <- withr::with_seed(
        seed,
        run_with_conditions(function() {
          own[[method]](d)
        })
      )
      elapsed <- proc.time()[["elapsed"]] - started
      if (inherits(got$value, "error")) {
        message(method, " ", tm, ": error, ", conditionMessage(got$value))
        next
      }
      saveRDS(
        list(
          method = method,
          time = tm,
          genes = length(got$value[[1L]]),
          estimates = got$value[[2L]],
          warnings = got$warnings,
          elapsed = elapsed
        ),
        path
      )
      message(
        method,
        " ",
        tm,
        ": ok, ",
        length(got$value[[1L]]),
        " genes, ",
        round(elapsed),
        " s"
      )
    }
  }
}

# ==========================================================================
# Errors of the designs ----
# ==========================================================================

if ("tables" %in% stages) {
  observed <- read_table(main$deconvolution, "observed_proportions.csv")
  # Stored fits: the comparators, and DeCovarT at the intensity selected by the
  # bulk likelihood of each arm.
  stored <- function(dir, design_of) {
    x <- read_table(dir, "proportions_long.csv")
    x <- x[
      x$family == "comparator" |
        (x$algorithm == "DeCovarT shrinkage" &
          grepl(", bulk likelihood ", x$method, fixed = TRUE)),
    ]
    data.frame(
      method = x$algorithm,
      design = design_of(x$gene_set),
      x[c("time", "sample_id", "cell_type", "proportion", "genes")]
    )
  }
  selected <- lapply(
    Sys.glob(file.path(out_dir, "own_*.rds")),
    function(path) {
      x <- readRDS(path)
      data.frame(
        method = x$method,
        design = "own",
        time = x$time,
        x$estimates[c("sample_id", "cell_type", "proportion")],
        genes = x$genes
      )
    }
  )
  est <- rbind(
    stored(main$deconvolution, identity),
    stored(hvg$deconvolution, function(gene_set) "hvg"),
    do.call(rbind, selected)
  )
  # The reference follows the control protocol (Chir pulse at 48 h).
  est <- est[grepl("_CTL_", est$sample_id), ]
  est$observed <- observed$observed[match(
    paste(est$time, est$cell_type),
    paste(observed$time, observed$cell_type)
  )]
  stopifnot(!anyNA(est$observed))
  # Not run in the article: MEAD needs several donors, and the aligned DeMixSC
  # uses bulk samples of other times.
  est <- est[!grepl("^MEAD|aligned", est$method), ]
  keys <- c("method", "design", "time")
  per_sample <- stats::aggregate(
    cbind(rmse = (proportion - observed)^2, genes = genes) ~
      sample_id + time + design + method,
    est,
    mean,
    na.action = stats::na.pass
  )
  per_sample$rmse <- sqrt(per_sample$rmse)
  errors <- stats::aggregate(
    cbind(rmse, genes) ~ time + design + method,
    per_sample,
    mean,
    na.action = stats::na.pass
  )
  all_times <- stats::aggregate(rmse ~ design + method, errors, mean)
  complete <- table(errors$method, errors$design) == length(time_levels)
  all_times <- all_times[
    complete[cbind(all_times$method, all_times$design)],
  ]
  errors <- rbind(
    errors,
    data.frame(time = "all", all_times, genes = NA)[names(errors)]
  )
  errors <- errors[do.call(order, errors[c("time", "design", "rmse")]), ]
  write_table(
    errors[c(keys, "genes", "rmse")],
    out_dir,
    "gene_selection_errors.csv"
  )
  wide <- stats::reshape(
    errors[errors$time == "all", c("method", "design", "rmse")],
    idvar = "method",
    timevar = "design",
    direction = "wide"
  )
  print(wide, digits = 2, row.names = FALSE)
}
