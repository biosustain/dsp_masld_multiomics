# Data dependencies

What each script in `methods/` reads and writes, and where its input files live. The
large analysis inputs are kept in the backed-up `all_together/` workspace (outside git,
because of their size); the smaller inputs are versioned here in [`../data/`](../data).

## What to keep

- **Source inputs** (listed below) are kept in the backup; the small ones are versioned
  here in [`../data/`](../data).
- **Pipeline intermediates** in `all_together/` (eggNOG split chunks, per-split
  `.orthologs`/`.seed_orthologs`, amino-acid dumps, coverage files, CD-HIT intermediates)
  are regenerable from the source inputs.

## Inputs versioned in this repo (`data/`)

| File | Size | Used by | Notes |
|------|------|---------|-------|
| `data/Metadata.xlsx` | 17 KB | several | Study sample metadata (sample, mouse ID, group, diet, week). |
| `data/sample.tsv` | <1 KB | `02.../02_catalog_qc_plots.Rmd` | Sample list. |
| `data/normalized_counts_adjusted.csv` | 2 KB | `02.../01_allgenes_normalization.Rmd`, `02.../03_kegg_pathway_relative_abundance.Rmd`, `03.../02_kegg_module_pathway.Rmd` | Normalized relative abundance. An example subset is versioned here (header CSV `gene_id, M01…M30`); the full matrix is regenerated from `02_Counts`. |
| `data/merged_abundance_table.tsv` | 421 KB | `03.../01_metaphlan/02_metaphlan_abundance_converter.Rmd` | MetaPhlAn merged table. |
| `data/New_EGGNog_ECNumber_AB.txt` | 1.2 MB | `02.../99_scratch_eggnog_ec_ko.Rmd` | Per-sample relative abundance of eggNOG EC numbers (2,529 EC × M01–M30). |
| `data/New_EGGNog_KEGG_KO_AB.txt` | 3.5 MB | `02.../99_scratch_eggnog_ec_ko.Rmd` | Per-sample relative abundance of KEGG KO terms (8,634 KO × M01–M30). |

## Large inputs (kept in backup, outside git)

These exceed GitHub's file-size limits and are kept in the backed-up `all_together/`
workspace. To re-run the scripts, point each script's `base_dir` at the folder that
holds them.

| File | Size | Location in `all_together/` | Used by |
|------|------|--------------------------------------|---------|
| `00_Functions_KEGG_AllGenes.tsv` | 243 MB | `R_analysis/Share_Results_AllGenes/` | eggNOG/KEGG annotation table (source for `01_`) |
| `01_Functions_AllGenes.tsv` | 146 MB | `R_analysis/Share_Results_AllGenes/` (and `New/TESTE2/`) | `02_kegg_module_pathway.Rmd`, `03_kegg_pathway_relative_abundance.Rmd`, `01_allgenes_normalization.Rmd` |
| `02_Counts_AllGenes_PerSample.tsv` | 232 MB | `R_analysis/Share_Results_AllGenes/` | `02_kegg_module_pathway.Rmd` |
| `04_TPM_AllGenes_PerSample.tsv` | 693 MB | `R_analysis/Share_Results_AllGenes/` | TPM-normalized per-sample abundance |
| `File_D.tsv` | 101 MB | `R_analysis/Share_Results_AllGenes/New/` | `03_kegg_abundance.Rmd` |
| `01_KEGG_Modules` | 15 MB | `R_analysis/Share_Results_AllGenes/New/` | `03_kegg_abundance.Rmd` |
| `Relative_Abundance.tsv` | 653 MB | `R_analysis/Filtered_FunctionalCatalog2/` | produced + reused by `02.../*.Rmd` |
| `TPM.tsv` | 693 MB | `R_analysis/.../Filtered_2reads/Merged/` | produced by `01_allgenes_normalization.Rmd` |
| `clustered2_mice_gut_catalog.fa` | ~1 GB | `Organize_All_Files/`, `00_Albert_Results/Results/CDHIT/` | catalog QC scripts (fasta input) |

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
| `02.../02_catalog_qc/02_catalog_qc_plots.Rmd` | `zero_count_summary.txt`, `sample.tsv`, `Stats_Functional_*.tsv` | QC plots, merged tables |
| `02.../02_catalog_qc/99_scratch_eggnog_ec_ko.Rmd` | `Metadata.xlsx`, `New_EGGNog_ECNumber_AB.txt`, `New_EGGNog_KEGG_KO_AB.txt` | EC/KO summaries |
| `03.../01_metaphlan/01_merge_metaphlan_tables.py` | `*metaphlan_profile.txt` (args) | `merged_abundance_table.tsv` |
| `03.../01_metaphlan/02_metaphlan_abundance_converter.Rmd` | `merged_abundance_table.tsv` | `*.rds` abundance/annotations |
| `03.../02_kegg_module_pathway.Rmd` | `01_Functions_AllGenes.tsv`, `02_Counts_AllGenes_PerSample.tsv`, `normalized_counts_adjusted.csv` | KEGG counts/relative-abundance output |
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

Each input path points at where the file lives: a file versioned in git uses its
`data/` path; a large input uses a relative path into the backed-up `all_together/`
workspace. Relative paths assume each notebook is knit from its own folder.
