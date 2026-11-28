# mkdir -p logs
# nohup Rscript --no-save --no-restore \
#   scripts/02_07_stats_pijuan_reference.R \
#   > "logs/02_07_stats_pijuan_reference_$(date +%F).log" 2>&1 &
#
# Tier (i) of the Pijuan-Sala atlases used as the single-cell reference of
# the Suppinger bulks (proof of concept). Four references:
#   ps2019_knowledge, ps2019_spillover  2019 atlas (data/raw/pijuan_sala_2019_atlas)
#   ps2024_knowledge, ps2024_spillover  extended atlas (data/raw/pijuan_sala_extended_atlas)
# Atlas labels are aggregated at the level of the Suppinger annotation
# (data/dictionaries/pijuan_sala_celltype_map.csv):
#   knowledge  only labels with a Suppinger counterpart
#   spillover  every label, the unmatched ones merged into coarse classes
# Stage windows: 48 h E6.5-E6.75, 72 h E7.0-E7.5, 96 h E8.0-E8.5; mixed
# gastrulation cells are excluded. Each slot is a simple random draw of as
# many cells as the scored Suppinger cells of that time; the gates are the
# Suppinger ones (prepare_scored_counts(), presence_gate(): 20 cells per
# type, 20 detected cells, 2 per type, positive variance).
#
# Outputs:
#   output/references/<reference>/feature_selection/tier_01/
#     scored_slots.rds         slots in the Suppinger structure (not in Git)
#     cell_counts.csv          cells per time x class, scored or rare
#     gene_filter_summary.csv  genes at each gate, per time
#   output/references/pijuan_sala/
#     count_scale_checks.csv   scale of the deposited values, per atlas
#     original_cells_check.csv ps2024 vs ps2019 library sizes of shared cells
#     atlas_compositions.csv   cells per atlas x time x label (full windows)
#     ontology_check.csv       ontology relation of each aggregated label
#     reference_summary.csv    cells, classes and genes per reference x time
#     pseudobulk_<atlas>.rds   summed counts per label x time (kinship tree)
#   output/references/_cache/  streaming passes (not in Git)

# ==========================================================================
# SECTION 0 · Dependencies, settings, paths ----
# ==========================================================================

root <- here::here()
suppressPackageStartupMessages(library(Matrix))
source(file.path(root, "R", "02_00_utils.R"))
source(file.path(root, "R", "02_01_stats_quality_control.R"))
source(file.path(root, "R", "02_07_stats_pijuan_reference.R"))

min_cells <- 20L
min_cells_type <- 2L
max_fractional_share <- 1
time_levels <- c("48h", "72h", "96h")
atlases <- c(
  ps2019 = "pijuan_sala_2019_atlas",
  ps2024 = "pijuan_sala_extended_atlas"
)
strategies <- c("knowledge", "spillover")
seed <- 20261127L
n_original_check <- 1000L

bulk_path <- file.path(
  root,
  "data",
  "raw",
  "GSE229386_AllHTSeqCountsWithGeneNames.txt.gz"
)
dict_dir <- file.path(root, "data", "dictionaries")
cache_root <- file.path(root, "output", "references", "_cache")
shared_dir <- file.path(root, "output", "references", "pijuan_sala")
dir.create(shared_dir, recursive = TRUE, showWarnings = FALSE)

write_out <- function(x, path) {
  utils::write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8")
}

map <- utils::read.csv(
  file.path(dict_dir, "pijuan_sala_celltype_map.csv"),
  stringsAsFactors = FALSE,
  na.strings = "",
  fileEncoding = "UTF-8"
)
suppinger_ontology <- utils::read.csv(
  file.path(dict_dir, "suppinger_celltype_ontology.csv"),
  stringsAsFactors = FALSE,
  na.strings = "",
  fileEncoding = "UTF-8"
)
suppinger_counts <- utils::read.csv(
  file.path(reference_dirs("suppinger", root)$tier_01, "cell_counts.csv"),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8"
)
n_target <- tapply(
  suppinger_counts$cells[suppinger_counts$scored],
  suppinger_counts$time_point[suppinger_counts$scored],
  sum
)[time_levels]
message(
  "Cells per slot (Suppinger scored cells): ",
  paste(names(n_target), n_target, collapse = ", ")
)
htseq <- read_bulk_htseq(bulk_path)

# ==========================================================================
# SECTION 1 · One streaming pass per atlas: counts, scale, pseudo-bulks ----
# ==========================================================================

atlas_data <- list()
scale_rows <- list()
for (atlas in names(atlases)) {
  raw_dir <- file.path(root, "data", "raw", atlases[[atlas]])
  if (!dir.exists(raw_dir)) {
    stop(
      "Missing ",
      raw_dir,
      ". From the repository root run: dvc pull ",
      "data/raw/",
      atlases[[atlas]],
      ".dvc"
    )
  }
  cache <- file.path(cache_root, atlas)
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  cells <- atlas_cell_table(atlas, raw_dir, cache)
  genes <- atlas_gene_table(atlas, raw_dir, cache)
  window <- !is.na(cells$time) & !is.na(cells$label)
  group_key <- paste(cells$label, cells$time, sep = "\r")
  group_levels <- unique(group_key[window])
  groups <- ifelse(window, match(group_key, group_levels), NA_integer_)
  source_cmd <- if (atlas == "ps2019") {
    paste("cat", shQuote(file.path(raw_dir, "raw_counts.mtx")))
  } else {
    paste(
      "tar -xzOf",
      shQuote(file.path(raw_dir, "embryo_counts.tar.gz")),
      "embryo_counts/counts.mtx"
    )
  }
  pass_dir <- file.path(cache, "pass")
  message("Streaming pass, ", atlas)
  stream_mtx_pass(source_cmd, nrow(cells), which(window), groups, pass_dir)
  kept <- utils::read.delim(
    file.path(pass_dir, "keep_columns.tsv"),
    header = FALSE
  )$V1
  stopifnot(identical(as.integer(kept), which(window)))

  size_factors <- if (atlas == "ps2019") {
    scan(file.path(raw_dir, "sizefactors.tab"), quiet = TRUE)
  }
  checks <- count_scale_checks(pass_dir, size_factors)
  checks <- data.frame(atlas = atlas, checks)
  scale_rows[[atlas]] <- checks
  if (!checks$untransformed) {
    stop("The deposited values of ", atlas, " do not look like raw counts.")
  }
  library_size <- utils::read.delim(
    file.path(pass_dir, "colsums.tsv"),
    header = FALSE
  )$V2
  stopifnot(length(library_size) == nrow(cells))
  cells$library_size <- library_size

  # Pseudo-bulk sums per label x time over the full windows.
  gs <- data.table::fread(
    file.path(pass_dir, "group_sums.tsv"),
    header = FALSE,
    col.names = c("gene", "group", "x")
  )
  pseudo <- Matrix::sparseMatrix(
    i = gs$gene,
    j = gs$group,
    x = gs$x,
    dims = c(nrow(genes), length(group_levels)),
    dimnames = list(genes$ensembl_id, group_levels)
  )
  parts <- do.call(rbind, strsplit(group_levels, "\r", fixed = TRUE))
  saveRDS(
    list(
      counts = pseudo,
      genes = genes,
      label = parts[, 1L],
      time = parts[, 2L],
      cells = as.integer(table(factor(groups, seq_along(group_levels))))
    ),
    file.path(shared_dir, paste0("pseudobulk_", atlas, ".rds"))
  )

  # Window cells, genes renamed to the bulk symbols one-to-one.
  bulk_genes <- atlas_bulk_genes(genes, htseq)
  message("Reading the window cells of ", atlas)
  counts <- read_pass_matrix(pass_dir, genes$ensembl_id, cells$cell[window])
  counts <- counts[bulk_genes$row, , drop = FALSE]
  rownames(counts) <- bulk_genes$gene
  atlas_data[[atlas]] <- list(
    cells = cells[window, , drop = FALSE],
    counts = counts,
    genes = genes,
    bulk_genes = bulk_genes
  )
  rm(counts, pseudo, gs)
  gc()
}
write_out(
  do.call(rbind, scale_rows),
  file.path(shared_dir, "count_scale_checks.csv")
)

# The extended atlas re-releases the 2019 cells ("Original"). If neither
# matrix was transformed, their counts on the genes of both atlases are
# identical (library sizes differ: the two gene lists differ).
c19 <- atlas_data$ps2019$counts
c24 <- atlas_data$ps2024$counts
shared_cells <- intersect(
  atlas_data$ps2024$cells$cell[atlas_data$ps2024$cells$original],
  colnames(c19)
)
pick <- withr::with_seed(
  seed,
  sample(shared_cells, min(n_original_check, length(shared_cells)))
)
common <- intersect(rownames(c19), rownames(c24))
diff <- abs(c19[common, pick, drop = FALSE] - c24[common, pick, drop = FALSE])
original_check <- data.frame(
  cell = pick,
  genes_compared = length(common),
  sum_ps2019 = Matrix::colSums(c19[common, pick, drop = FALSE]),
  sum_ps2024 = Matrix::colSums(c24[common, pick, drop = FALSE]),
  entries_differing = Matrix::colSums(diff > 0),
  max_abs_difference = apply(diff, 2L, max)
)
write_out(original_check, file.path(shared_dir, "original_cells_check.csv"))
message(
  "Original cells identical on ",
  length(common),
  " shared genes: ",
  sum(original_check$entries_differing == 0),
  " of ",
  nrow(original_check)
)
rm(c19, c24, diff)

# ==========================================================================
# SECTION 2 · Descriptive tables: compositions, ontology ----
# ==========================================================================

compositions <- do.call(
  rbind,
  lapply(names(atlas_data), function(atlas) {
    ce <- atlas_data[[atlas]]$cells
    tab <- as.data.frame(
      table(time = ce$time, label = ce$label),
      stringsAsFactors = FALSE
    )
    tab <- tab[tab$Freq > 0L, , drop = FALSE]
    m <- map[map$atlas == atlas, , drop = FALSE]
    row <- match(tab$label, m$celltype_atlas)
    data.frame(
      atlas = atlas,
      time = tab$time,
      celltype_atlas = tab$label,
      cells = tab$Freq,
      suppinger_type = m$suppinger_type[row],
      spillover_class = m$spillover_class[row],
      lineage = m$lineage[row],
      stringsAsFactors = FALSE
    )
  })
)
write_out(compositions, file.path(shared_dir, "atlas_compositions.csv"))

onto <- ontoProc::getOnto("cellOnto")
relation <- ontology_relation(
  map$ontology_id,
  suppinger_ontology$ontology_id[match(
    map$suppinger_type,
    suppinger_ontology$celltypeannotation
  )],
  onto
)
ontology_check <- data.frame(
  map[, c(
    "atlas",
    "celltype_atlas",
    "ontology_id",
    "ontology_name",
    "suppinger_type"
  )],
  suppinger_ontology_id = suppinger_ontology$ontology_id[
    match(map$suppinger_type, suppinger_ontology$celltypeannotation)
  ],
  relation,
  stringsAsFactors = FALSE
)
ontology_check$relation[is.na(
  map$suppinger_type
)] <- "not aggregated (spill-over class)"
write_out(ontology_check, file.path(shared_dir, "ontology_check.csv"))

# ==========================================================================
# SECTION 3 · Four references: draw, gate, slots ----
# ==========================================================================

summary_rows <- list()
k <- 0L
for (atlas in names(atlas_data)) {
  ad <- atlas_data[[atlas]]
  m <- map[map$atlas == atlas, , drop = FALSE]
  for (strategy in strategies) {
    k <- k + 1L
    reference <- paste(atlas, strategy, sep = "_")
    out_dir <- reference_dirs(reference, root)$tier_01
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    class <- aggregate_atlas_labels(ad$cells$label, m, strategy)
    eligible_time <- ifelse(is.na(class), NA_character_, ad$cells$time)
    drawn <- draw_cells(eligible_time, n_target, seed + k)
    message(reference, ": ", length(drawn), " cells drawn")
    prepared <- prepare_scored_counts(
      counts = ad$counts[, drawn, drop = FALSE],
      time_point = ad$cells$time[drawn],
      cell_type = class[drawn],
      library_size = ad$cells$library_size[drawn],
      allowed_types = unique(stats::na.omit(class)),
      bulk_genes = htseq$genes$gene_name,
      bulk_ensembl = htseq$genes$ensembl_id,
      bulk_row_id = htseq$genes$row_id,
      batch = ad$cells$sample[drawn],
      time_levels = time_levels,
      min_cells = min_cells,
      max_fractional_share = max_fractional_share
    )

    cell_counts <- do.call(
      rbind,
      lapply(time_levels, function(tm) {
        in_time <- ad$cells$time[drawn] == tm
        tab <- table(class[drawn][in_time])
        data.frame(
          time_point = tm,
          cell_type = names(tab),
          cells = as.integer(tab),
          scored = names(tab) %in% prepared$slots[[tm]]$scored_types,
          stringsAsFactors = FALSE
        )
      })
    )
    write_out(cell_counts, file.path(out_dir, "cell_counts.csv"))

    gene_rules <- do.call(
      rbind,
      lapply(time_levels, function(tm) {
        slot <- prepared$slots[[tm]]
        rules <- gene_filter_rules(
          slot$counts,
          slot$cell_type,
          min_cells_total = min_cells,
          min_cells_type = min_cells_type
        )
        rules$time_point <- tm
        rules
      })
    )
    presence <- lapply(time_levels, function(tm) {
      slot <- prepared$slots[[tm]]
      gate <- presence_gate(
        slot$counts,
        slot$cell_type,
        min_cells_total = min_cells,
        min_cells_type = min_cells_type
      )
      gate$time_point <- tm
      gate
    })
    names(presence) <- time_levels

    gene_rule_summary <- do.call(
      rbind,
      lapply(time_levels, function(tm) {
        r <- gene_rules[gene_rules$time_point == tm, , drop = FALSE]
        data.frame(
          time_point = tm,
          rule = c(
            "atlas genes",
            "atlas genes one-to-one with a bulk symbol",
            "zero in every cell of the slot",
            "fails the presence gate (>= 20 cells, >= 2 in every type, variance > 0)",
            "enters tier (ii)"
          ),
          genes = c(
            nrow(ad$genes),
            nrow(prepared$slots[[tm]]$counts),
            sum(r$all_zero),
            sum(!r$pass_presence),
            sum(r$pass_presence)
          ),
          stringsAsFactors = FALSE
        )
      })
    )
    write_out(gene_rule_summary, file.path(out_dir, "gene_filter_summary.csv"))

    summary_rows[[reference]] <- do.call(
      rbind,
      lapply(time_levels, function(tm) {
        cc <- cell_counts[cell_counts$time_point == tm, , drop = FALSE]
        data.frame(
          reference = reference,
          atlas = atlas,
          strategy = strategy,
          time_point = tm,
          stages = paste(pijuan_stage_windows()[[tm]], collapse = ", "),
          eligible_cells = sum(eligible_time %in% tm),
          drawn_cells = sum(cc$cells),
          scored_cells = sum(cc$cells[cc$scored]),
          classes_drawn = nrow(cc),
          classes_scored = sum(cc$scored),
          rare_classes = paste(cc$cell_type[!cc$scored], collapse = "; "),
          genes_gate = sum(presence[[tm]]$pass),
          stringsAsFactors = FALSE
        )
      })
    )

    saveRDS(
      list(
        slots = prepared$slots,
        shared = prepared$shared,
        presence = presence,
        gene_rules = gene_rules,
        fractional = prepared$fractional,
        reference = reference,
        atlas = atlas,
        strategy = strategy,
        stage_windows = pijuan_stage_windows(),
        drawn_cells = ad$cells$cell[drawn],
        seed = seed + k,
        min_cells = min_cells,
        min_cells_type = min_cells_type,
        max_fractional_share = max_fractional_share,
        time_levels = time_levels
      ),
      file.path(out_dir, "scored_slots.rds")
    )
    rm(prepared)
    gc()
  }
}
reference_summary <- do.call(rbind, summary_rows)
write_out(reference_summary, file.path(shared_dir, "reference_summary.csv"))
print(reference_summary[, c(
  "reference",
  "time_point",
  "scored_cells",
  "classes_scored",
  "rare_classes",
  "genes_gate"
)])
message("Wrote ", shared_dir)
