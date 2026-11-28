# Pijuan-Sala atlases as an alternative single-cell reference.
#
# Helpers of scripts/02_07_stats_pijuan_reference.R: read the deposited
# counts of the 2019 atlas (Pijuan-Sala et al.) and of the extended atlas
# (Imaz-Rosshandler et al.), check that they are untransformed counts,
# aggregate the atlas labels at the level of the Suppinger annotation and
# draw the cells of each reference slot. The slots are then built by
# prepare_scored_counts() (R/02_01_stats_quality_control.R), as for
# Suppinger.

#' Stage windows of the atlases matched to the Suppinger bulk times.
#'
#' @return Named list, one character vector of stages per bulk time.
pijuan_stage_windows <- function() {
  list(
    "48h" = c("E6.5", "E6.75"),
    "72h" = c("E7.0", "E7.25", "E7.5"),
    "96h" = c("E8.0", "E8.25", "E8.5")
  )
}

#' Bulk time of each atlas cell, from its stage.
#'
#' @param stage Stage label per cell (`"E7.25"`, `"mixed_gastrulation"`).
#' @param windows Output of [pijuan_stage_windows()].
#' @return Character vector, `NA` outside every window.
stage_to_time <- function(stage, windows = pijuan_stage_windows()) {
  lookup <- stats::setNames(
    rep(names(windows), lengths(windows)),
    unlist(windows, use.names = FALSE)
  )
  unname(lookup[as.character(stage)])
}

#' Cell table of one atlas, in the column order of its count matrix.
#'
#' ps2019: `meta.tab` (one row per column of `raw_counts.mtx`); the label
#' is `celltype`, `NA` for doublets and stripped nuclei. ps2024:
#' `cell_metadata.csv` of `embryo_counts.tar.gz` (the column order of
#' `counts.mtx`); the label is `celltype_extended_atlas`.
#'
#' @param atlas `"ps2019"` or `"ps2024"`.
#' @param raw_dir Folder of the atlas under `data/raw/`.
#' @param cache_dir Folder for the tables extracted from the archive.
#' @return A data frame with `cell`, `column` (1-based index in the
#'   matrix), `stage`, `sample`, `label`, `time`.
atlas_cell_table <- function(atlas, raw_dir, cache_dir) {
  atlas <- match.arg(atlas, c("ps2019", "ps2024"))
  if (atlas == "ps2019") {
    meta <- utils::read.delim(
      file.path(raw_dir, "meta.tab"),
      stringsAsFactors = FALSE
    )
    excluded <- meta$doublet %in% TRUE | meta$stripped %in% TRUE
    if (any(!is.na(meta$celltype[excluded]))) {
      stop("A doublet or stripped cell carries a cell-type label.")
    }
    out <- data.frame(
      cell = meta$cell,
      stage = meta$stage,
      sample = as.character(meta$sample),
      label = meta$celltype,
      stringsAsFactors = FALSE
    )
  } else {
    path <- extract_atlas_member(
      file.path(raw_dir, "embryo_counts.tar.gz"),
      "embryo_counts/cell_metadata.csv",
      cache_dir
    )
    meta <- utils::read.csv(path, stringsAsFactors = FALSE)
    released <- utils::read.csv(
      file.path(raw_dir, "metadata_cells.csv"),
      stringsAsFactors = FALSE
    )
    if (!identical(meta$cell, released$cell)) {
      stop("cell_metadata.csv and metadata_cells.csv list different cells.")
    }
    out <- data.frame(
      cell = released$cell,
      stage = released$stage,
      sample = as.character(released$sample),
      label = released$celltype_extended_atlas,
      original = released$embryo_version == "Original",
      stringsAsFactors = FALSE
    )
  }
  out$column <- seq_len(nrow(out))
  out$time <- stage_to_time(out$stage)
  out
}

#' Gene table of one atlas, in the row order of its count matrix.
#'
#' @inheritParams atlas_cell_table
#' @return A data frame with `ensembl_id` and `symbol`.
atlas_gene_table <- function(atlas, raw_dir, cache_dir) {
  atlas <- match.arg(atlas, c("ps2019", "ps2024"))
  if (atlas == "ps2019") {
    g <- utils::read.delim(
      file.path(raw_dir, "genes.tsv"),
      header = FALSE,
      stringsAsFactors = FALSE
    )
    out <- data.frame(ensembl_id = g$V1, symbol = g$V2)
  } else {
    path <- extract_atlas_member(
      file.path(raw_dir, "embryo_counts.tar.gz"),
      "embryo_counts/gene_metadata.csv",
      cache_dir
    )
    g <- utils::read.csv(path, stringsAsFactors = FALSE)
    released <- utils::read.csv(
      file.path(raw_dir, "metadata_genes.csv"),
      stringsAsFactors = FALSE
    )
    id_col <- intersect(c("id", "ensembl_id", "gene_id", "X"), names(g))[[1L]]
    if (!identical(g[[id_col]], released$id)) {
      stop("gene_metadata.csv and metadata_genes.csv list different genes.")
    }
    out <- data.frame(ensembl_id = released$id, symbol = released$mgi_symbol)
  }
  if (
    anyDuplicated(out$ensembl_id) ||
      !all(grepl("^ENSMUSG\\d+$", out$ensembl_id))
  ) {
    stop("Atlas gene ids are not unique unversioned ENSMUSG ids.")
  }
  out
}

#' Extract one small member of a tar archive into a cache folder.
#'
#' @param archive Path of the `.tar.gz`.
#' @param member Path of the member inside the archive.
#' @param cache_dir Destination folder.
#' @return Path of the extracted file.
extract_atlas_member <- function(archive, member, cache_dir) {
  dest <- file.path(cache_dir, basename(member))
  if (!file.exists(dest)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    status <- system2(
      "tar",
      c("-xzOf", shQuote(archive), shQuote(member)),
      stdout = dest
    )
    if (!identical(status, 0L) || file.size(dest) == 0) {
      unlink(dest)
      stop("Could not extract ", member, " from ", archive)
    }
  }
  dest
}

#' One streaming pass over a MatrixMarket count file.
#'
#' `mawk` reads the coordinate entries (genes in rows, cells in columns)
#' once and writes four files to `out_dir`:
#' - `triplets.tsv`: gene, new column index, value, for the cells listed
#'   in `keep_columns` (renumbered in that order);
#' - `colsums.tsv`: column sum of every cell (the full library size);
#' - `group_sums.tsv`: gene, group, summed value, for the cells with a
#'   group (pseudo-bulk sums of the kinship tree);
#' - `scale.tsv`: number of entries, negative entries, non-integer
#'   entries, smallest non-zero value, largest value, and the number of
#'   entries above 10 and above 100.
#'
#' @param source_cmd Shell command that prints the `.mtx` text.
#' @param n_cols Number of columns of the matrix.
#' @param keep_columns Columns whose entries are kept.
#' @param groups Integer group per column, `NA` for none.
#' @param out_dir Output folder; an existing complete pass is reused.
#' @return The path `out_dir`, invisibly.
stream_mtx_pass <- function(source_cmd, n_cols, keep_columns, groups, out_dir) {
  done <- file.path(out_dir, "DONE")
  if (file.exists(done)) {
    return(invisible(out_dir))
  }
  if (length(groups) != n_cols) {
    stop("`groups` must have one value per column.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  keep_file <- file.path(out_dir, "keep_columns.tsv")
  utils::write.table(
    data.frame(old = keep_columns, new = seq_along(keep_columns)),
    keep_file,
    sep = "\t",
    row.names = FALSE,
    col.names = FALSE
  )
  group_file <- file.path(out_dir, "groups.tsv")
  has_group <- which(!is.na(groups))
  utils::write.table(
    data.frame(col = has_group, group = groups[has_group]),
    group_file,
    sep = "\t",
    row.names = FALSE,
    col.names = FALSE
  )
  prog <- paste(
    'FILENAME == ARGV[1] { keep[$1] = $2; next }',
    'FILENAME == ARGV[2] { grp[$1] = $2; next }',
    '/^%/ { next }',
    '!dims { dims = 1; next }',
    '{',
    '  v = $3 + 0; n++; cs[$2] += v;',
    '  if (v < 0) neg++;',
    '  if (v != int(v)) nonint++;',
    '  if (v != 0 && (minnz == "" || v < minnz)) minnz = v;',
    '  if (maxv == "" || v > maxv) maxv = v;',
    '  if (v > 10) gt10++;',
    '  if (v > 100) gt100++;',
    '  if ($2 in keep) print $1 "\\t" keep[$2] "\\t" $3 > TRIP;',
    '  if ($2 in grp) gs[$1 SUBSEP grp[$2]] += v;',
    '}',
    'END {',
    '  for (j = 1; j <= NCOLS; j++) print j "\\t" (cs[j] + 0) > CS;',
    '  for (k in gs) { split(k, a, SUBSEP); print a[1] "\\t" a[2] "\\t" gs[k] > GS }',
    '  print n "\\t" (neg + 0) "\\t" (nonint + 0) "\\t" minnz "\\t" maxv "\\t" (gt10 + 0) "\\t" (gt100 + 0) > SC',
    '}',
    sep = "\n"
  )
  prog_file <- file.path(out_dir, "pass.awk")
  writeLines(prog, prog_file)
  cmd <- sprintf(
    "%s | mawk -v NCOLS=%d -v TRIP=%s -v CS=%s -v GS=%s -v SC=%s -f %s %s %s -",
    source_cmd,
    as.integer(n_cols),
    shQuote(file.path(out_dir, "triplets.tsv")),
    shQuote(file.path(out_dir, "colsums.tsv")),
    shQuote(file.path(out_dir, "group_sums.tsv")),
    shQuote(file.path(out_dir, "scale.tsv")),
    shQuote(prog_file),
    shQuote(keep_file),
    shQuote(group_file)
  )
  status <- system2("bash", c("-c", shQuote(paste("set -o pipefail;", cmd))))
  if (!identical(status, 0L)) {
    stop("The streaming pass failed: ", cmd)
  }
  writeLines(format(Sys.time()), done)
  invisible(out_dir)
}

#' Sparse matrix of the kept cells from a streaming pass.
#'
#' @param pass_dir Output folder of [stream_mtx_pass()].
#' @param genes Gene names, in matrix row order.
#' @param cells Cell names of the kept columns, in the order of
#'   `keep_columns`.
#' @return A dgCMatrix, genes by cells.
read_pass_matrix <- function(pass_dir, genes, cells) {
  trip <- data.table::fread(
    file.path(pass_dir, "triplets.tsv"),
    header = FALSE,
    col.names = c("i", "j", "x")
  )
  Matrix::sparseMatrix(
    i = trip$i,
    j = trip$j,
    x = trip$x,
    dims = c(length(genes), length(cells)),
    dimnames = list(genes, cells)
  )
}

#' Scale of the deposited values: are they untransformed counts?
#'
#' Integrality is reported, not required: Alevin counts are fractional
#' (Suppinger tier (i)). Untransformed counts have no negative value, a
#' smallest non-zero value near 1 (not the small values of CPM or of a
#' log), large values in the tail, and column sums that vary across
#' cells (CPM or size-factor normalisation makes them constant).
#'
#' @param pass_dir Output folder of [stream_mtx_pass()].
#' @param size_factors Optional deposited size factors, one per column.
#' @return A one-row data frame of the statistics and `untransformed`.
count_scale_checks <- function(pass_dir, size_factors = NULL) {
  sc <- utils::read.delim(
    file.path(pass_dir, "scale.tsv"),
    header = FALSE,
    col.names = c(
      "entries",
      "negative",
      "non_integer",
      "min_nonzero",
      "max",
      "above_10",
      "above_100"
    )
  )
  cs <- utils::read.delim(
    file.path(pass_dir, "colsums.tsv"),
    header = FALSE,
    col.names = c("column", "library_size")
  )$library_size
  q <- stats::quantile(cs, c(0.05, 0.5, 0.95))
  out <- data.frame(
    sc,
    library_q05 = q[[1L]],
    library_median = q[[2L]],
    library_q95 = q[[3L]],
    library_cv = stats::sd(cs) / mean(cs),
    stringsAsFactors = FALSE
  )
  out$sizefactor_cor <- if (is.null(size_factors)) {
    NA_real_
  } else {
    stats::cor(cs / stats::median(cs), size_factors)
  }
  out$untransformed <- out$negative == 0 &
    out$min_nonzero >= 0.5 &
    out$max >= 100 &
    out$library_cv > 0.2
  out
}

#' Atlas genes renamed to the bulk symbols, one-to-one on Ensembl ids.
#'
#' The atlas has 37 duplicated symbols, so the join is on the
#' unversioned Ensembl id. An atlas gene is kept when its id is carried
#' by bulk rows of exactly one symbol, and that symbol by no other atlas
#' gene. Rows are then named by the bulk `gene_name`, so that
#' [prepare_scored_counts()] and [bulk_symbol_counts()] match them on
#' symbols as for Suppinger.
#'
#' @param atlas_genes Output of [atlas_gene_table()].
#' @param htseq Output of [read_bulk_htseq()].
#' @return The rows of `atlas_genes` that are kept, with `row` (index in
#'   the atlas matrix) and `gene` (bulk symbol).
atlas_bulk_genes <- function(atlas_genes, htseq) {
  bulk <- htseq$genes
  sym_per_id <- tapply(bulk$gene_name, bulk$ensembl_id, function(s) {
    s <- unique(s)
    if (length(s) == 1L) s else NA_character_
  })
  out <- atlas_genes
  out$row <- seq_len(nrow(out))
  out$gene <- unname(sym_per_id[out$ensembl_id])
  out <- out[!is.na(out$gene), , drop = FALSE]
  dup <- out$gene[duplicated(out$gene)]
  out[!out$gene %in% dup, , drop = FALSE]
}

#' Aggregate atlas labels at the level of the Suppinger annotation.
#'
#' @param label Atlas label per cell.
#' @param map Rows of `pijuan_sala_celltype_map.csv` for this atlas.
#' @param strategy `"knowledge"`: keep the labels with a Suppinger
#'   counterpart (`include_knowledge`), named by it; `"spillover"`: keep
#'   every label, the unmatched ones named by their `spillover_class`.
#' @return Character vector of classes, `NA` for dropped cells.
aggregate_atlas_labels <- function(label, map, strategy) {
  strategy <- match.arg(strategy, c("knowledge", "spillover"))
  present <- unique(stats::na.omit(label))
  unmapped <- setdiff(present, map$celltype_atlas)
  if (length(unmapped) > 0L) {
    stop(
      "Atlas labels without a row in the map: ",
      paste(unmapped, collapse = ", ")
    )
  }
  row <- match(label, map$celltype_atlas)
  if (strategy == "knowledge") {
    ifelse(map$include_knowledge[row] %in% TRUE, map$suppinger_type[row], NA)
  } else {
    ifelse(
      !is.na(map$suppinger_type[row]) & nzchar(map$suppinger_type[row]),
      map$suppinger_type[row],
      map$spillover_class[row]
    )
  }
}

#' Simple random draw of a fixed number of cells per bulk time.
#'
#' Only the absolute number of cells matches the target; the draw is not
#' stratified, so its composition follows the atlas window. A window with
#' fewer eligible cells than the target gives all of them (E6.5-E6.75
#' holds fewer cells than the 10,891 scored Suppinger cells at 48 h).
#'
#' @param time Bulk time per cell, `NA` for ineligible cells.
#' @param n_target Named integer vector, cells per time.
#' @param seed RNG seed.
#' @return Integer indices of the drawn cells, sorted.
draw_cells <- function(time, n_target, seed) {
  idx <- withr::with_seed(
    seed,
    lapply(names(n_target), function(tm) {
      pool <- which(time %in% tm)
      if (length(pool) <= n_target[[tm]]) {
        message(
          "Only ",
          length(pool),
          " eligible cells at ",
          tm,
          " for ",
          n_target[[tm]],
          " requested: all are kept."
        )
        return(pool)
      }
      pool[sample.int(length(pool), n_target[[tm]])]
    })
  )
  sort(unlist(idx))
}

#' Ancestors of an ontology term over `is_a`, `part_of` and
#' `develops_from`.
#'
#' `ontologyIndex::get_ancestors()` follows `is_a` only, so a somite
#' compartment never reaches "somite". Kinship between embryonic states is
#' mostly carried by `part_of` (anatomy) and `develops_from` (lineage).
#'
#' @param onto An `ontology_index` with those fields.
#' @param id One term id.
#' @return Character vector of ancestor ids, `id` included.
kin_ancestors <- function(onto, id) {
  fields <- intersect(c("parents", "part_of", "develops_from"), names(onto))
  seen <- character()
  todo <- id
  while (length(todo) > 0L) {
    seen <- c(seen, todo)
    nxt <- unlist(
      lapply(fields, function(f) onto[[f]][todo]),
      use.names = FALSE
    )
    todo <- setdiff(unique(nxt[!is.na(nxt)]), seen)
  }
  seen
}

#' Relation between the ontology terms of an atlas label and of its
#' Suppinger type.
#'
#' Terms come from the Cell Ontology, or from UBERON when CL has no term
#' (both are in `ontoProc::getOnto("cellOnto")`). The relation is read on
#' [kin_ancestors()] (`is_a`, `part_of`, `develops_from`).
#'
#' @param atlas_id,suppinger_id Term ids (empty string when none).
#' @param onto An `ontology_index`.
#' @return A data frame with `relation` (`"same term"`,
#'   `"atlas term below"`, `"atlas term above"`, `"common parent"`,
#'   `"common ancestor"`, `"no shared ancestor"`, `"no term"`) and
#'   `closest_common` (name of the shared ancestor with the most
#'   ancestors of its own).
ontology_relation <- function(atlas_id, suppinger_id, onto) {
  one <- function(a, s) {
    if (is.na(a) || is.na(s) || !nzchar(a) || !nzchar(s)) {
      return(c("no term", NA_character_))
    }
    if (a == s) {
      return(c("same term", onto$name[[a]]))
    }
    anc_a <- kin_ancestors(onto, a)
    anc_s <- kin_ancestors(onto, s)
    if (s %in% anc_a) {
      return(c("atlas term below", onto$name[[s]]))
    }
    if (a %in% anc_s) {
      return(c("atlas term above", onto$name[[a]]))
    }
    common <- intersect(anc_a, anc_s)
    if (length(common) == 0L) {
      return(c("no shared ancestor", NA_character_))
    }
    depth <- vapply(
      common,
      function(x) length(kin_ancestors(onto, x)),
      integer(1)
    )
    direct <- function(x) {
      unlist(lapply(c("parents", "part_of", "develops_from"), function(f) {
        onto[[f]][[x]]
      }))
    }
    c(
      if (length(intersect(direct(a), direct(s))) > 0L) {
        "common parent"
      } else {
        "common ancestor"
      },
      onto$name[[common[which.max(depth)]]]
    )
  }
  res <- mapply(one, atlas_id, suppinger_id, USE.NAMES = FALSE)
  data.frame(
    relation = res[1L, ],
    closest_common = res[2L, ],
    stringsAsFactors = FALSE
  )
}
