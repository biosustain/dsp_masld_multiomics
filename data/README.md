# data/

Small input files used by the `methods/` scripts, versioned here. Large inputs stay in
the backup — see [`../methods/DATA_DEPENDENCIES.md`](../methods/DATA_DEPENDENCIES.md).

## Provenance

| File | Source | What it is |
|------|--------|------------|
| `Metadata.xlsx` | `R_analysis/Metadata.xlsx` | Study sample metadata: sample name, mouse ID, group, diet, week, tissue. |
| `sample.tsv` | `R_analysis/sample.tsv` | Sample list used by `02_catalog_qc_plots.Rmd`. |
| `normalized_counts_adjusted.csv` | `R_analysis/Share_Results_AllGenes/New/` | Example subset (header CSV `gene_id, M01…M30`) of normalized relative abundance; the full matrix is regenerated from `02_Counts_AllGenes_PerSample.tsv` by `01_allgenes_normalization.Rmd`. |
| `merged_abundance_table.tsv` | `MaY_TaxProfiler/new/merged_abundance_table.tsv` | MetaPhlAn merged abundance table. |
| `MetaphlanAbundance_upSpecies.rds` | `MaY_TaxProfiler/new/` | Species abundance matrix (30 shotgun samples × 452 taxa) — input to `methods/04`. |
| `MetaphlanAnnotations_upSpecies.rds` | `MaY_TaxProfiler/new/` | Species taxonomy annotation — input to `methods/04`. |
| `metadata.tsv` | derived from `Metadata.xlsx` | Tidy metadata for `methods/04`: `Sample`, `Group` (Chow/CDAHFD/CDAHFD_Abx), `Week`, etc. |
| `New_EGGNog_ECNumber_AB.txt` | gene-catalog functional annotation | Per-sample relative abundance of eggNOG EC numbers (2,529 EC × M01–M30) — input to `99_scratch_eggnog_ec_ko.Rmd`. |
| `New_EGGNog_KEGG_KO_AB.txt` | gene-catalog functional annotation | Per-sample relative abundance of KEGG KO terms (8,634 KO × M01–M30) — input to `99_scratch_eggnog_ec_ko.Rmd`. |
