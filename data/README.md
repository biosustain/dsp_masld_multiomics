# data/

Small input files needed by the `methods/` scripts, versioned here so they are not
lost. Large inputs stay in the backup — see [`../methods/DATA_DEPENDENCIES.md`](../methods/DATA_DEPENDENCIES.md).

## Provenance

| File | Source (in local `all_together/` workspace) | What it is |
|------|---------------------------------------------|------------|
| `Metadata.xlsx` | `R_analysis/Metadata.xlsx` | Study sample metadata: sample name, mouse ID, group, diet, week, tissue. The authoritative metadata (the similarly named file under `Organize_All_Files/` is an unrelated scratch workbook). |
| `sample.tsv` | `R_analysis/sample.tsv` | Sample list used by `02_catalog_qc_plots.Rmd`. |
| `normalized_counts_adjusted.csv` | `R_analysis/Share_Results_AllGenes/New/TESTE2/` | ⚠️ **6-gene example only** (not the full matrix). Kept to document the format: a header CSV `gene_id, M01…M30` of normalized relative abundance. The full version is regenerated from `02_Counts_AllGenes_PerSample.tsv` by `01_allgenes_normalization.Rmd`. |
| `merged_abundance_table.tsv` | `MaY_TaxProfiler/new/merged_abundance_table.tsv` | MetaPhlAn merged abundance table. |
| `MetaphlanAbundance_upSpecies.rds` | `MaY_TaxProfiler/new/` | Species abundance matrix (30 shotgun samples × 452 taxa) — input to `methods/04`. |
| `MetaphlanAnnotations_upSpecies.rds` | `MaY_TaxProfiler/new/` | Species taxonomy annotation — input to `methods/04`. |
| `metadata.tsv` | derived from `Metadata.xlsx` | Tidy metadata for `methods/04`: `Sample`, `Group` (Chow/CDAHFD/CDAHFD_Abx), `Week`, etc. **Auto-generated — verify groupings.** |

> Note: some sample/column names in the analysis tables were curated manually by the
> author, so file formats are not always uniform across copies.
