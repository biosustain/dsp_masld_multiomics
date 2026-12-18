# Global compositional analysis

Whole-community analysis of the MetaPhlAn species profiles: alpha diversity, beta
diversity, abundance overview, and group comparison. These R notebooks are the
pipeline behind `results/01`–`results/05`.

## Scripts

| Script | Produces (in `results/`) |
|--------|--------------------------|
| `01_alpha_diversity.Rmd` | `02_Alpha_Diversity/` (richness, Shannon) |
| `02_beta_diversity.Rmd` | `03_Beta_Diversity/` (PCoA) |
| `03_abundance_overview.Rmd` | `01_Abundance_overview/` (top taxa, barplots) |
| `04_group_comparison.Rmd` | `04_Group_Comparison_Taxonomical/` (and, for KEGG, `05_*`) |

## Inputs (wired to this repo)

All three are read from `data/` (paths already set in the scripts):

- `../../data/MetaphlanAbundance_upSpecies.rds` — species abundance (30 shotgun samples × 452 taxa)
- `../../data/MetaphlanAnnotations_upSpecies.rds` — taxonomy annotation
- `../../data/metadata.tsv` — sample metadata (generated from `data/Metadata.xlsx`)

Sample names in the `.rds` carry a `_SRR_db1.metaphlan` suffix; the scripts strip it
to `M01…M30`, which match the `Sample` column of `metadata.tsv`.

## What the scripts do

These notebooks run the compositional analysis:

- **Grouping** is by diet (`Group`: Chow vs CDAHFD) with `Week` (`6` / `12`) as the
  time factor. A small settings block at the top of the data-loading chunk sets the
  comparison:

  ```r
  groups <- c("Chow", "CDAHFD")   # CDAHFD_Abx excluded by default
  weeks  <- sort(unique(metadata$Week))   # 01–03: both weeks; 04 defaults to 12
  ```

  Edit `groups` / `weeks` to change the comparison (e.g. add `"CDAHFD_Abx"`, or set
  `weeks <- 12`).
- **Group comparison (`04`)**: per-taxon **two-sided Wilcoxon** after a **50% prevalence
  filter**, with **Benjamini-Hochberg FDR**, comparing Chow vs CDAHFD at the **12-week
  endpoint** (n = 6 each). Alpha-diversity metrics (`01`) are compared the same way.
- **Beta diversity (`02`)**: Bray-Curtis dissimilarity, PCoA, and PERMANOVA (with a
  dispersion test first).
- Samples are intersected between the abundance matrix and metadata (the metadata holds
  all 60 study samples; only the 30 shotgun samples are used).

Outputs are written to a local `results/report/` folder (git-ignored scratch).
