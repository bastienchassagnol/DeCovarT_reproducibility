# Raw data (immutable)

Do not edit files in this folder. Record the download command that
created each object. Large RDS files are gitignored; track them with DVC
when they exceed GitHub limits.

## Suppinger gastruloids (GEO)

Paper: Suppinger et al., Cell Stem Cell 2023.
DOI: <https://doi.org/10.1016/j.stem.2023.04.018>
GEO series: GSE229513 (single-cell), GSE229386 (bulk).

Both files are tracked with DVC in this repository. The pointers come
from the sibling repository `GastroDeconv2FateMap` and share its remote
(`mmg_cluster`). From **this** repository root:

```bash
dvc pull data/raw/GSE229513_gastruloidsobject.rds.dvc
dvc pull data/raw/GSE229386_AllHTSeqCountsWithGeneNames.txt.gz.dvc
```

| File | Content | Size |
|---|---|---:|
| `GSE229513_gastruloidsobject.rds` | Authors' Seurat 4.1.0 object: RNA counts (27,027 genes × 71,005 cells, Salmon/Alevin), SCT and integrated assays (2,944 integration genes) | about 14.6 GB |
| `GSE229386_AllHTSeqCountsWithGeneNames.txt.gz` | Bulk RNA-seq counts, one row per Ensembl id, column `gene_name`, early-Wnt (`_Early_`) and standard-Wnt (`_CTL_`) arms at 48, 72 and 96 h | about 1.1 MB |

Pull the RDS on a machine whose `data/raw` is not cloud-synced. The
HTSeq table is the bulk count matrix, not the single-cell counts.

## Pijuan-Sala mouse gastrulation atlases

Two versions of the same embryo atlas serve as alternative single-cell
references for the Suppinger bulks (`scripts/02_07_stats_pijuan_reference.R`).
Both folders are tracked with DVC on the same remote (`mmg_cluster`). The
copies were taken on 27 November 2026 from
`/mnt/DATA_11TB/projects/dtoo_project/gastruloids/00_original_data/reference/atlases/`
(`pijuan_sala_atlas/atlas/` and
`pijuan_sala_extended_atlas/ExtendedMouseAtlas/`). From **this**
repository root:

```bash
dvc pull data/raw/pijuan_sala_2019_atlas.dvc
dvc pull data/raw/pijuan_sala_extended_atlas.dvc
```

### 2019 atlas (`pijuan_sala_2019_atlas/`)

Paper: Pijuan-Sala et al., Nature 2019.
DOI: <https://doi.org/10.1038/s41586-019-0933-9>
ArrayExpress: E-MTAB-6967. Portal:
<https://marionilab.cruk.cam.ac.uk/MouseGastrulation2018/>; code:
<https://github.com/MarioniLab/EmbryoTimecourse2018>.

| File | Content | Size |
|---|---|---:|
| `raw_counts.mtx` | UMI counts (CellRanger 2.1.1, 10x v1), genes × cells, MatrixMarket `integer`: 29,452 × 139,331, 483,512,215 non-zero entries | about 6.7 GB |
| `genes.tsv` | unversioned Ensembl id and MGI symbol, one row per matrix row (37 symbols are duplicated) | 0.8 MB |
| `barcodes.tsv` | cell names `cell_1`, …, one per column | 1.6 MB |
| `meta.tab` | one row per column: `stage`, `sample`, `celltype` (`NA` for the 13,556 doublets and 9,466 stripped nuclei), `colour`, UMAP, … | 23 MB |
| `sizefactors.tab` | scran size factors, one per column | 2.4 MB |
| `README.txt` | the authors' description of the files | 2 kB |

### Extended atlas (`pijuan_sala_extended_atlas/`)

Paper: Imaz-Rosshandler et al., Development 2024, 151, dev201867, and its
2026 correction (Figs S7, S11 and Tables S3–S5 only).
DOI: <https://doi.org/10.1242/dev.201867>
Data page: <https://marionilab.github.io/ExtendedMouseAtlas/>; files:
<https://bioinformatics.stemcells.cam.ac.uk/rlh60/Supplemental/ExtendedMouseAtlas/>.
ArrayExpress: E-MTAB-11763 (10x) and E-MTAB-13645 (Smart-seq2), as listed
on the data page.

| File | Content | Size |
|---|---|---:|
| `embryo_counts.tar.gz` | `embryo_counts/counts.mtx` (UMI counts, genes × cells, MatrixMarket `integer`: 27,669 × 430,339, 1,544,753,956 non-zero entries, 22 GB uncompressed), `cell_metadata.csv`, `gene_metadata.csv` | about 4.5 GB |
| `metadata_cells.csv` | one row per cell: `stage` (E6.5–E9.5, `Mixed gastrulation`), `sample`, `embryo_version` (`Original` for the 116,312 cells of 2019, `Extension`), `celltype_extended_atlas` (88 labels), `celltype_PijuanSala2019`, … | 43 MB |
| `metadata_genes.csv` | `id` (unversioned Ensembl), `mgi_symbol`, highly variable gene statistics | 2 MB |
| `umap_layout.csv`, `pca_batch_corrected.csv` | the authors' layouts (not used) | 0.6 GB |

The matrix is read from the archive without unpacking it. Checks run by
`scripts/02_07_stats_pijuan_reference.R` (`count_scale_checks()`): no
negative value, smallest non-zero value 1, column sums that vary from cell
to cell (raw library sizes), and, for the 2019 atlas, library sizes
correlated with the deposited size factors. The results are in
`output/references/pijuan_sala/count_scale_checks.csv`.
