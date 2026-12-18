# MetaPhlAn abundance processing

Two steps to turn per-sample MetaPhlAn profiles into an annotated abundance table.

1. Merge the per-sample profiles into one table:

```bash
python 01_merge_metaphlan_tables.py db1/*metaphlan_profile.txt > merged_abundance_table.tsv
```

2. Convert/annotate the merged table with `02_metaphlan_abundance_converter.Rmd`
   (reads `merged_abundance_table.tsv`, writes the abundance/annotation `.rds` files).
