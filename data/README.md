# data/

Small input files used by the `methods/` scripts, versioned here. Large inputs stay in
the local data workspace — see [`../methods/DATA_DEPENDENCIES.md`](../methods/DATA_DEPENDENCIES.md).

## Provenance

| File | Source | What it is |
|------|--------|------------|
| `Metadata.xlsx` | study metadata | Study sample metadata: sample name, mouse ID, group, diet, week, tissue. |
| `sample.tsv` | derived from catalog coverage | Per-sample gene counts before (`D1`, detected ≥1 read) and after (`D2`, kept ≥2 reads) the catalog read filter, M01–M30 — supporting data for the ≥2-read threshold. |
| `normalized_counts_adjusted.csv` | functional catalog | Example subset (header CSV `gene_id, M01…M30`) of normalized relative abundance; the full matrix is regenerated from `02_Counts_AllGenes_PerSample.tsv` by `01_allgenes_normalization.Rmd`. |
| `merged_abundance_table.tsv` | taxprofiler output | MetaPhlAn merged abundance table. |
| `MetaphlanAbundance_upSpecies.rds` | taxprofiler output | Species abundance matrix (30 shotgun samples × 452 taxa) — input to `methods/04`. |
| `MetaphlanAnnotations_upSpecies.rds` | taxprofiler output | Species taxonomy annotation — input to `methods/04`. |
| `metadata.tsv` | derived from `Metadata.xlsx` | Tidy metadata for `methods/04`: `Sample`, `Group` (Chow/CDAHFD/CDAHFD_Abx), `Week`, etc. |
| `eggnog_ec_abundance.txt` | gene-catalog functional annotation | Per-sample relative abundance of eggNOG EC numbers (2,529 EC × M01–M30) — input to `04_eggnog_ec_ko_summary.Rmd`. |
| `eggnog_ko_abundance.txt` | gene-catalog functional annotation | Per-sample relative abundance of KEGG KO terms (8,634 KO × M01–M30) — input to `04_eggnog_ec_ko_summary.Rmd`. |
