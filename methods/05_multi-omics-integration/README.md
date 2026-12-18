# Multi-omics integration

Integration of gut-microbiota (taxa, KEGG features) with metabolite data via
correlation networks. This is the pipeline behind `results/06_Multiomics_analysis/`.

## Method (as used in the paper)

1. **Correlation** — Kendall rank correlation between metabolites and KEGG
   modules/pathways/taxa. Computed only where ≥ 3 measures and variance > 0;
   non-prokaryotic KEGG features removed by manual inspection. All correlations
   FDR-adjusted (Benjamini-Hochberg). Edges kept required **both** FDR < 0.05 **and**
   |r| ≥ 0.5 (positive correlations shown in the networks):

   ```python
   filtered_correlation = correlation_table[
       (correlation_table['FDR_P_taxa_comp'] <= 0.05) &
       (np.abs(correlation_table['Correlation']) > 0.5)
   ]
   ```

2. **Networks** — built and clustered in **Cytoscape**: `AutoAnnotate` (Markov Cluster
   Algorithm) for functional modules, `WordCloud` for metabolite-group frequency, and
   **DyNet** for node rewiring across conditions (CDAHFD 12w vs Chow 12w, Dn-score).

## Correlation tables (included)

The filtered metabolite–taxa correlation edge lists produced by the correlation step
(Kendall, FDR < 0.05 & |r| ≥ 0.5) are in this folder — these are the edges behind the
Chow and CDAHFD networks in `results/06`:

| File | Edges |
|------|-------|
| `CHOW_12w_filtered_correlations.tsv` | 291 |
| `CDAHFD_12w_filtered_correlations.tsv` | 381 |

Columns: `metabolite_id`, `Taxa`, `Correlation`, `AbsCorrelation`, `Corr_P_value`,
`FDR_P_taxa_comp` (BH-adjusted — directly relevant to reviewer comment 1),
`source_type`, `target_type`.

## Still to add (from Alberto)

- The Python correlation script (the snippet above is the core filter).
- The Cytoscape session (`.cys`) and/or DyNet export, if available.
