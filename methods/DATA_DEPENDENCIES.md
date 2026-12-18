# Data dependencies

What each script in `methods/` reads and writes, and where its input files live. The
large analysis inputs are kept in a local data workspace (referred to in the scripts as
`DATA_ROOT`, not in git because of their size); the smaller inputs are versioned here in
[`../data/`](../data).

## What to keep

- **Source inputs** (listed below) are kept in the data workspace; the small ones are
  versioned here in [`../data/`](../data).
- **Pipeline intermediates** (eggNOG split chunks, per-split `.orthologs`/`.seed_orthologs`,
  amino-acid dumps, coverage files, CD-HIT intermediates) are regenerable from the source
  inputs.

## Inputs versioned in this repo (`data/`)

| File | Size | Used by | Notes |
|------|------|---------|-------|
| `data/Metadata.xlsx` | 17 KB | several | Study sample metadata (sample, mouse ID, group, diet, week). |
| `data/sample.tsv` | <1 KB | — (reference) | Per-sample gene counts before (`D1`, detected ≥1 read) and after (`D2`, kept ≥2 reads) the catalog read filter, M01–M30. `D1 − D2` = gene-observations zeroed by the filter. Supporting data for the ≥2 threshold. |
| `data/normalized_counts_adjusted.csv` | 2 KB | `02.../01_allgenes_normalization.Rmd`, `02.../03_kegg_pathway_relative_abundance.Rmd`, `03.../02_kegg_module_pathway.Rmd` | Normalized relative abundance. An example subset is versioned here (header CSV `gene_id, M01…M30`); the full matrix is regenerated from `02_Counts`. |
| `data/merged_abundance_table.tsv` | 421 KB | `03.../01_metaphlan/02_metaphlan_abundance_converter.Rmd` | MetaPhlAn merged table. |
| `data/eggnog_ec_abundance.txt` | 1.2 MB | `02.../04_eggnog_ec_ko_summary.Rmd` | Per-sample relative abundance of eggNOG EC numbers (2,529 EC × M01–M30). |
| `data/eggnog_ko_abundance.txt` | 3.5 MB | `02.../04_eggnog_ec_ko_summary.Rmd` | Per-sample relative abundance of KEGG KO terms (8,634 KO × M01–M30). |

## Large inputs (not in git)

These exceed GitHub's file-size limits and live in your local data workspace. To re-run
the scripts, set each script's `DATA_ROOT` to that workspace and place the files in the
sub-folders below.

| File | Size | Location (under `DATA_ROOT`) | Used by |
|------|------|------------------------------|---------|
| `00_Functions_KEGG_AllGenes.tsv` | 243 MB | `functional_catalog/` | eggNOG/KEGG annotation table (source for `01_`) |
| `01_Functions_AllGenes.tsv` | 146 MB | `functional_catalog/` | `02_kegg_module_pathway.Rmd`, `03_kegg_pathway_relative_abundance.Rmd`, `01_allgenes_normalization.Rmd` |
| `02_Counts_AllGenes_PerSample.tsv` | 232 MB | `functional_catalog/` | `01_allgenes_normalization.Rmd` |
| `04_TPM_AllGenes_PerSample.tsv` | 693 MB | `functional_catalog/` | TPM-normalized per-sample abundance |
| `File_D.tsv` | 101 MB | `functional_catalog/` | `03_kegg_abundance.Rmd` |
| `01_KEGG_Modules` | 15 MB | `functional_catalog/` | `03_kegg_abundance.Rmd` |
| `Relative_Abundance.tsv` | 653 MB | script output | produced + reused by `02.../*.Rmd` |
| `TPM.tsv` | 693 MB | script output | produced by `01_allgenes_normalization.Rmd` |
| `clustered2_mice_gut_catalog.fa` | ~1 GB | `catalog_fasta/` | catalog QC scripts (fasta input) |
| `Stats_Functional_*.tsv` (per sample) | — | `merged_catalog_normalized/` | `02_catalog_read_filter.Rmd` |

## Per-script input → output

| Script | Reads | Writes |
|--------|-------|--------|
| `01_taxonomic-profile/00_nf-core/main.nf` | raw paired reads (now in ENA) | `*.contigs.fa`, `*.gff` gene calls |
| `01_taxonomic-profile/adding_sample_names.sh` | `*.fna` gene calls (prefixes sample name) | edits in place |
| `02.../01_catalog/02_calcN50.pl` | catalog `.fasta` (`-i`) | N50 stats |
| `02.../01_catalog/03_count_start_stop.pl` | catalog `.fa` (arg) | `*_stats.tsv`, `*_INTERNAL_STOPS.fa` |
| `02.../01_catalog/04_summarise_stats.py` | `clustered2_mice_gut_catalog_stats.tsv` | summary stats |
| `02.../02_catalog_qc/01_allgenes_normalization.Rmd` | `filtered_coverage_*_columns.txt`, `01_Functions_AllGenes.tsv`, `normalized_counts_adjusted.csv` | `Merged_AllGenes_Reads2.tsv`, `Relative_Abundance.tsv`, `TPM.tsv` |
| `02.../02_catalog_qc/03_kegg_pathway_relative_abundance.Rmd` | `01_Functions_AllGenes.tsv`, `normalized_counts_adjusted.csv` | KEGG module/pathway relative-abundance tables |
| `02.../02_catalog_qc/02_catalog_read_filter.Rmd` | `merged_catalog_normalized/Stats_Functional_*.tsv` | `filtered_catalog_2reads/Stats_Functional_Filtered_*.tsv` + read-count distribution plot |
| `02.../02_catalog_qc/05_catalog_filter_characterization.Rmd` | `allgenes_coverage/filtered_coverage_M*_columns.txt` (**unfiltered**) | `results/report/00_Catalog-QC/catalog_filter_panels.png` — supplementary figure characterising the >=2-read threshold |
| `02.../02_catalog_qc/04_eggnog_ec_ko_summary.Rmd` | `Metadata.xlsx`, `eggnog_ec_abundance.txt`, `eggnog_ko_abundance.txt` | EC/KO summaries |
| `03.../01_metaphlan/01_merge_metaphlan_tables.py` | `*metaphlan_profile.txt` (args) | `merged_abundance_table.tsv` |
| `03.../01_metaphlan/02_metaphlan_abundance_converter.Rmd` | `merged_abundance_table.tsv` | `*.rds` abundance/annotations |
| `03.../02_kegg_module_pathway.Rmd` | `01_Functions_AllGenes.tsv`, `normalized_counts_adjusted.csv` | KEGG module relative-abundance output |
| `03.../03_kegg_abundance.Rmd` | `01_KEGG_Modules`, `File_D.tsv` | `KEGG_Counts_Output.txt` |

## Downstream analysis (results/01–06)

- **`methods/04_global-compositional-analysis/`** holds the four R notebooks
  (alpha/beta diversity, abundance overview, group comparison) that produce
  `results/01`–`05`. The input paths point to `data/` (`MetaphlanAbundance_upSpecies.rds`,
  `MetaphlanAnnotations_upSpecies.rds`, `metadata.tsv`).
- **`methods/05_multi-omics-integration/`** covers the correlation + network analysis
  (`results/06`), built with Kendall correlations (FDR < 0.05 & |r| ≥ 0.5) and
  Cytoscape/DyNet; see its README. The edge tables
  (`CHOW_12w`/`CDAHFD_12w_filtered_correlations.tsv`) are included.

## Path conventions

A file versioned in git is read from its `data/` path. A large input is read through the
`DATA_ROOT` variable each script sets near the top — point it at your local data
workspace. Relative paths assume each notebook is knit from its own folder.
