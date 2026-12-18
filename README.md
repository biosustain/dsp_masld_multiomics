# Multi-omics analysis of MASLD in a non-obese murine model

This repository contains the methodology and the results associated with the paper:

> **"Multi-omics analysis reveals microbiome-metabolite crosstalk in MASLD
> pathogenesis in a non-obese murine model"**

## Background

- Metabolic dysfunction-associated steatotic liver disease (MASLD) in mice is a condition resembling human non-alcoholic fatty liver disease (NAFLD).
- It is characterized by excessive fat accumulation in the liver due to metabolic dysfunction.
- Studying MASLD in mice is crucial because their metabolic and genetic similarities to humans allow researchers to investigate disease mechanisms and potential treatments.
- High-fat diet-induced mouse models are particularly valuable as they mimic the dietary and metabolic factors driving NAFLD in humans.
- They provide a controlled system to explore therapeutic strategies for this increasingly prevalent liver disease.
- In this paper, we characterized a new HF diet-induced MASLD mice model (CDAHFD — n = 6) and compared it to a Chow diet (n = 6) after 12 weeks of diet treatment.

## Methods

Analysis code for each step is in [`methods/`](methods):

1. [Taxonomic profiling](methods/01_taxonomic-profile)
2. [Gene catalog construction](methods/02_mice-gut-gene-catalog-construction)
3. [Functional profiling](methods/03_functional-profile)
4. [Global compositional analysis](methods/04_global-compositional-analysis)
5. [Multi-omics integration](methods/05_multi-omics-integration)

See [`methods/DATA_DEPENDENCIES.md`](methods/DATA_DEPENDENCIES.md) for the map of
which input file each script needs, where it lives, and which are missing.

## Results

All figures and tables from the paper are in [`results/`](results) — see its
[README](results/README.md) for the index:

- Abundance overviews
- Alpha diversity
- Beta diversity
- Two-group comparison (taxonomic and functional)
- Multi-omics integration

## Repository layout

| Path | Contents |
|------|----------|
| [`methods/`](methods) | Analysis code for each step + `DATA_DEPENDENCIES.md` |
| [`results/`](results) | All figures and tables from the paper |
| [`data/`](data) | Small input files the scripts need (metadata, normalized counts, MetaPhlAn table) |
| [`data_submission/`](data_submission) | ENA raw-read deposit records (accessions, sample metadata, checklists) |
| [`revision/`](revision) | Working area for the reviewer-revision round |

The raw reads and large pipeline intermediates (the local `all_together/`
workspace) are kept in backup and are **not** part of this repository.
