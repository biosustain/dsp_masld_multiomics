# Step of [nf-core/taxprofiler](https://nf-co.re/taxprofiler)
1. Read QC (FastQC)\n
2. Performs optional read pre-processing\n
    - Adapter clipping and merging (short-read: fastp, AdapterRemoval2)\n
    - Low complexity and quality filtering (short-read: bbduk, PRINSEQ++)\n
    - Host-read removal (short-read: BowTie2)\n
    - Run merging\n
3. Supports statistics for host-read removal (Samtools)\n
4. Performs taxonomic classification and/or profiling using MetaPhlAn\n
5. Present QC for raw reads (MultiQC)

# Command line to execute [nf-core/taxprofiler](https://nf-co.re/taxprofiler):
`nextflow run nf-core/taxprofiler -profile az,docker --input samplesheet.csv --databases databases.csv --outdir results_100bp --perform_shortread_qc --shortread_qc_tool adapterremoval --save_analysis_ready_fastqs --shortread_qc_minlength 100 --perform_shortread_complexityfilter --perform_shortread_hostremoval --hostremoval_reference 'az://masldmice/host_genome/GCF_000001635.27_GRCm39_genomic.fna' --perform_runmerging --save_runmerged_reads --run_metaphlan --run_profile_standardisation -w 'az://masldmice/work' -with-tower`

# Methods section in the paper

Genomic DNA was extracted from colonic content using the DNeasy PowerSoil Pro Kit (Qiagen, Hilden, Germany) according to the manufacturer’s protocol. and Shotgun metagenomic sequencing was carried out by Novogene Co., Ltd. (UK). Taxonomic profiling of the metagenomic samples was performed using the nf-core/taxprofiler v 1.1.7, a standardized  Nextflow-based workflow for taxonomic classification of metagenomic data from the nf-core collection. The pipeline was executed with Nextflow v24.04.2.

The pipeline was executed in Azure using the default settings unless otherwise stated. All tools were run within containerized environments via Docker to ensure reproducibility. Raw paired-end shotgun metagenomic reads (150 bp length) were provided as input. Quality control was handled with Adapter removal v 2.3.2 for adapter trimming and BBmap v39.1 to filter out low quality and complexity reads. After the quality control we filtered out the reads that were less than 100 bp. Then bowtie2 v 2.4.4  was used to filter out the host reads using the mice genome assembly GRCm39 as a reference (file: GCF_000001635.27_GRCm39_genomic.fna ). Only high-quality host-removed reads were retained for taxonomical profiling. MetaPhlAn (version 4.0.6), a marker gene-based classifier, was used for taxonomic classification. The corresponding MetaPhlAn database (version 4.0.6 - mpa_vJun23_CHOCOPhlAnSGB_202307) was used for identifying features across all taxonomic ranks. Relative abundance profiles were summarized at each taxonomical rank by custom R scripts. 