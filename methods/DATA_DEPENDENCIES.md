# Data dependencies

What each script in `methods/` reads and writes, where those input files live, and
which referenced inputs are currently **missing**. This exists so the large analysis
inputs (scattered across the local `all_together/` workspace + backup, not in git) are
not lost, and so the methodology can be reproduced.

## Rule of thumb for what to keep

- **Source inputs** (listed below) → keep in the backup. The small ones are versioned
  here in [`../data/`](../data).
- **Pipeline intermediates** in `all_together/` (eggNOG split chunks, per-split
  `.orthologs`/`.seed_orthologs`, amino-acid dumps, coverage files, CD-HIT scratch) →
  regenerable; safe to treat as disposable once the derived tables below exist.

## Inputs versioned in this repo (`data/`, small)

| File | Size | Used by | Notes |
|------|------|---------|-------|
| `data/Metadata.xlsx` | 17 KB | several | **Study sample metadata** (sample, mouse ID, group, diet, week). Canonical copy = `all_together/R_analysis/Metadata.xlsx`. |
| `data/sample.tsv` | <1 KB | `02.../02_catalog_qc_plots.Rmd` | Sample list. |
| `data/normalized_counts_adjusted.csv` | 2 KB | `02.../01_allgenes_normalization.Rmd`, `02.../03_kegg_pathway_relative_abundance.Rmd`, `03.../02_kegg_module_pathway.Rmd` | Normalized relative abundance. ⚠️ Only a **6-gene example** is kept (format: header CSV `gene_id, M01…M30`); full matrix regenerated from `02_Counts`. |
| `data/merged_abundance_table.tsv` | 421 KB | `03.../01_metaphlan/02_metaphlan_abundance_converter.Rmd` | MetaPhlAn merged table. |

## Large inputs — NOT in git (keep in backup)

These exceed GitHub's limits. To re-run the scripts, place them in the folder each
script's `base_dir` points to (set `base_dir` to that folder).

| File | Size | Current location in `all_together/` | Used by |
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
| `02.../02_catalog_qc/99_scratch_eggnog_ec_ko.Rmd` | `Metadata.xlsx`, `New_EGGNog_ECNumber_AB.txt`, `New_EGGNog_KEGG_KO_AB.txt` | EC/KO summaries (scratch) |
| `03.../01_metaphlan/01_merge_metaphlan_tables.py` | `*metaphlan_profile.txt` (args) | `merged_abundance_table.tsv` |
| `03.../01_metaphlan/02_metaphlan_abundance_converter.Rmd` | `merged_abundance_table.tsv` | `*.rds` abundance/annotations |
| `03.../02_kegg_module_pathway.Rmd` | `01_Functions_AllGenes.tsv`, `02_Counts_AllGenes_PerSample.tsv`, `03_RelativeAbundance_AllGenes_PerSample.tsv` ⚠️ | KEGG counts/relative-abundance output |
| `03.../03_kegg_abundance.Rmd` | `01_KEGG_Modules`, `File_D.tsv` | `KEGG_Counts_Output.txt` |

## Gaps — referenced by code but not found in the workspace

| Missing file | Referenced by | Assessment |
|--------------|---------------|------------|
| `03_RelativeAbundance_AllGenes_PerSample.tsv` | `03.../02_kegg_module_pathway.Rmd` | ✅ **Reconciled (provenance).** No such file was ever saved — the `Share_Results_AllGenes/` numbering skips it (`00, 01, 02, 04`). The relative abundance actually used is the normalized table from `01_allgenes_normalization.Rmd` (same input the sibling `03_kegg_pathway_relative_abundance.Rmd` uses). The script now points at `normalized_counts_adjusted.csv`; its reader is left untouched (see the in-script note) since column names were hand-curated. |
| `New_EGGNog_ECNumber_AB.txt`, `New_EGGNog_KEGG_KO_AB.txt` | `02.../99_scratch_eggnog_ec_ko.Rmd` | Not found. `99_scratch_eggnog_ec_ko.Rmd` is a scratch notebook (also contains a hardcoded `~/Documents/GitHub/mg_catalog_functions/...` path). Low priority — recover only if this notebook is still in use. |

> **Provenance caveat:** some sample/column names in the analysis tables were curated
> manually, so formats are not uniform across copies and the scripts are a record of
> what was run rather than a turnkey pipeline.

## Downstream analysis (results/01–06)

- **`methods/04_global-compositional-analysis/`** — now holds the four R notebooks
  (alpha/beta diversity, abundance overview, group comparison) that produce
  `results/01`–`05`. The input paths point to `data/` (`MetaphlanAbundance_upSpecies.rds`,
  `MetaphlanAnnotations_upSpecies.rds`, `metadata.tsv`).
- **`methods/05_multi-omics-integration/`** — the correlation + network code
  (`results/06`) is **not in the repo**: it was produced by a collaborator (Alberto)
  with Kendall correlations (FDR < 0.05 & |r| ≥ 0.5) and Cytoscape/DyNet. The README
  lists what to add, including `CHOW_12w`/`CDAHFD_12w_filtered_correlations.tsv`.

## Script input paths (fixed)

Every input path now points at where the file actually is: a file in git uses its
`data/` path; a file not in git uses a relative path into the local `all_together/`
workspace (gitignored, backed up). Output/intermediate paths that used to write to
the filesystem **root** (`/...`) were de-rooted to relative paths. The parsing/column
logic was left untouched, since sample names were hand-curated.

| Script | Input now points at |
|--------|---------------------|
| `03.../01_metaphlan/02_metaphlan_abundance_converter.Rmd` | `../../../data/merged_abundance_table.tsv` (git); outputs de-rooted |
| `03.../02_kegg_module_pathway.Rmd` | `01_Functions`/`02_Counts` → `../../all_together/...` (backup); `../../data/normalized_counts_adjusted.csv` (git) |
| `03.../03_kegg_abundance.Rmd` | `01_KEGG_Modules`, `File_D.tsv` → `../../all_together/...` (backup) |
| `02.../03_kegg_pathway_relative_abundance.Rmd` | `01_Functions` → `../../../all_together/...` (backup); `normalized_counts_adjusted.csv` → `../../../data/` (git) |
| `02.../01_allgenes_normalization.Rmd` | input dir → `../../../all_together/...` (backup); root `/...` outputs de-rooted |
| `02.../02_catalog_qc_plots.Rmd` | `sample.tsv` → `../../../data/` (git); `zero_count_summary.txt` + merged-catalog dir → `../../../all_together/...` (backup); root `/...` de-rooted |
| `02.../99_scratch_eggnog_ec_ko.Rmd` | `Metadata.xlsx` → `../../../data/` (git); absolute path removed (its `New_EGGNog_*_AB.txt` inputs remain **missing**) |

> Paths into `all_together/` work on the author's machine (it is gitignored but
> present + backed up). Anyone else must place the large inputs there, or adjust the
> path. Relative paths assume each notebook is knit from its own folder.
