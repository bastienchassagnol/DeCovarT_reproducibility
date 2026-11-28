# Rscript --no-save --no-restore scripts/02_07_stats_ontology_check.R
#
# Second opinion on the ontology terms of the cell-type map: the curated
# terms of data/dictionaries/pijuan_sala_celltype_map.csv (picked by hand on
# ontoProc::getOnto("cellOnto")) against bionty (public CL and UBERON
# releases, no LaminDB instance), run by scripts/python/run_bionty_ontology.py
# through `uv run --script` (CSV in, CSV out; no reticulate).
#
# Outputs, output/references/pijuan_sala/:
#   ontology_bionty_raw.csv     bionty resolution of every label
#   ontology_comparison.csv     one row per label: curated vs bionty term,
#                               relation of the two on the ontoProc graph
#   ontology_coverage.csv       per source: labels, curated terms, bionty
#                               automatic terms by match type, agreement

root <- here::here()
source(file.path(root, "R", "02_07_stats_pijuan_reference.R"))
dict_dir <- file.path(root, "data", "dictionaries")
out_dir <- file.path(root, "output", "references", "pijuan_sala")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

map <- utils::read.csv(
  file.path(dict_dir, "pijuan_sala_celltype_map.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
sup <- utils::read.csv(
  file.path(dict_dir, "suppinger_celltype_ontology.csv"),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8",
  na.strings = c("", "NA")
)
labels <- rbind(
  data.frame(
    source = map$atlas,
    label = map$celltype_atlas,
    curated_id = map$ontology_id
  ),
  data.frame(
    source = "suppinger",
    label = sup$celltypeannotation,
    curated_id = sup$ontology_id
  )
)
labels$curated_id[is.na(labels$curated_id)] <- ""
in_csv <- file.path(tempdir(), "ontology_labels.csv")
raw_csv <- file.path(out_dir, "ontology_bionty_raw.csv")
utils::write.csv(labels, in_csv, row.names = FALSE, fileEncoding = "UTF-8")
status <- system2(
  "uv",
  c(
    "run",
    "--script",
    file.path(root, "scripts", "python", "run_bionty_ontology.py"),
    in_csv,
    raw_csv
  )
)
if (!identical(status, 0L)) {
  stop("run_bionty_ontology.py failed with status ", status, ".")
}
b <- utils::read.csv(
  raw_csv,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8",
  na.strings = c("", "NA")
)
stopifnot(nrow(b) == nrow(labels), identical(b$label, labels$label))
b$curated_in_bionty <- b$curated_in_bionty %in% c("True", "TRUE") # pandas writes True

# Relation of the automatic bionty term to the curated term on the ontoProc
# graph (is_a, part_of, develops_from), as for the atlas-Suppinger check.
onto <- ontoProc::getOnto("cellOnto")
known <- function(x) !is.na(x) & x %in% onto$id
rel <- ontology_relation(
  ifelse(known(b$bionty_id), b$bionty_id, ""),
  ifelse(known(b$curated_id), b$curated_id, ""),
  onto
)
b$relation_to_curated <- ifelse(
  is.na(b$bionty_id),
  "bionty: none",
  ifelse(
    is.na(b$curated_id),
    "curated: none",
    ifelse(
      b$bionty_id == b$curated_id,
      "same term",
      ifelse(
        !known(b$bionty_id) | !known(b$curated_id),
        "term absent from ontoProc",
        sub("atlas term", "bionty term", rel$relation)
      )
    )
  )
)
b$curated_in_ontoproc <- known(b$curated_id)
utils::write.csv(
  b,
  file.path(out_dir, "ontology_comparison.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cov <- do.call(
  rbind,
  lapply(split(b, b$source), function(d) {
    data.frame(
      source = d$source[1L],
      labels = nrow(d),
      curated_term = sum(!is.na(d$curated_id)),
      curated_in_bionty_release = sum(d$curated_in_bionty %in% TRUE),
      bionty_exact = sum(grepl("^exact", d$match_type)),
      bionty_search = sum(grepl("^search", d$match_type)),
      bionty_none = sum(d$match_type == "none"),
      bionty_same_as_curated = sum(d$relation_to_curated == "same term"),
      bionty_below_curated = sum(d$relation_to_curated == "bionty term below"),
      bionty_above_curated = sum(d$relation_to_curated == "bionty term above"),
      cl_version_bionty = d$cl_version[1L],
      uberon_version_bionty = d$uberon_version[1L],
      ontoproc_cl_terms = sum(grepl("^CL:", onto$id))
    )
  })
)
utils::write.csv(
  cov,
  file.path(out_dir, "ontology_coverage.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
print(cov)
# Labels the curated map leaves without a term: does bionty find one?
print(b[is.na(b$curated_id), c("source", "label", "bionty_id", "bionty_name", "match_type")])

# ==========================================================================
# Enrich the map (deterministic columns, rewritten on every run) ----
# ==========================================================================
# ontology_relation (vocabulary of GastroDeconv2FateMap 01_02):
#   unresolved           no curated term
#   exact                the curated term names the label's own concept
#                        (bionty exact match on it, or the label is the term
#                        name without "cell")
#   composite_to_parent  the same curated term serves several labels of the
#                        atlas (gut sub-regions, somite compartments, ...)
#   state_to_parent      a transitional or regional state mapped to a broader
#                        term (Caudal epiblast -> epiblast cell, ...)
# bionty_exact_id / _name: bionty exact name-or-synonym hit (CL 2025-12-17,
# UBERON 2025-12-04), obsolete terms dropped; empty when bionty has none.
ord <- match(paste(map$atlas, map$celltype_atlas), paste(b$source, b$label))
stopifnot(!anyNA(ord))
bm <- b[ord, ]
exact_hit <- grepl("^exact", bm$match_type) & !grepl("^obsolete", bm$bionty_name)
name_of <- function(id) {
  ifelse(id %in% onto$id, unname(onto$name[id]), NA_character_)
}
label_is_term <- tolower(sub("s$", "", map$celltype_atlas)) ==
  sub(" cell$", "", tolower(name_of(map$ontology_id)))
shared <- stats::ave(
  seq_len(nrow(map)),
  map$atlas,
  map$ontology_id,
  FUN = length
) >
  1L
map$ontology_relation <- ifelse(
  is.na(map$ontology_id),
  "unresolved",
  ifelse(
    (exact_hit & bm$bionty_id == map$ontology_id) | label_is_term %in% TRUE,
    "exact",
    ifelse(shared, "composite_to_parent", "state_to_parent")
  )
)
map$ontology_source <- paste0(
  "ontoProc ",
  as.character(utils::packageVersion("ontoProc")),
  " cellOnto (curated by hand)"
)
map$bionty_exact_id <- ifelse(exact_hit, bm$bionty_id, NA_character_)
map$bionty_exact_name <- ifelse(exact_hit, bm$bionty_name, NA_character_)
utils::write.csv(
  map,
  file.path(dict_dir, "pijuan_sala_celltype_map.csv"),
  row.names = FALSE,
  na = "",
  fileEncoding = "UTF-8"
)
print(table(map$atlas, map$ontology_relation))
