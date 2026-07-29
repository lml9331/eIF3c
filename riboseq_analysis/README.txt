Ribo-seq analysis: Effect of eIF3c perturbation on start codon selection


This analysis takes in Ribo-seq and RNA seq data, processes the raw reads and gets the normalized read counts at each start codon P-site.
Then it produces the data used in linear regression modelling in Weka, and produces the final plots.


ribo-seq_vogel-lab/
├── processing_raw_data/         	Raw read processing (bash / command line)
│   ├── KD/          				scripts for knockdown dataset
│   └── MT/							scripts for mutant dataset
└── analysing_read_counts/          Analysis of read counts in R
    ├── KD/
    └── MT/
    
    
    
Pipeline/ order of scripts

command line, processing raw data:
1. run_fastqc.sh
2. run_cutadapt.sh
3. run_star_align.sh
4. run_fastqc_aligned.sh
5. run_samtools.sh

command line, analyzing read counts
6. run_get_rpf_starts.txt (uses HPC_get_rpf_starts_exon_loop_28_32_3ntwindowEdits_reverseStrandEdits3_downstream_nts_rangeJoin)
7. HPC_aggregate_analyze_p_site_reads.r
8. HPC_downstream_analysis.r

in R, analyzing read counts
9. visualize_psite_dwnsm_aggregated.r
10. visualize_rna_corrected.r
11. visualize_psite_dwnsm_RESULT2.r
12. visualize_rna_corrected_RESULT2.r
13. trends_models_MT_KD_RESULT2.r


Note:
- result2 refers to those start codons filtered for high confidence initiation
- result1 refers to those start codons filtered for high confidence initiation and downstream occupancy (for correlating initiation vs downstream occupancy) to confirm true initiation
- apart from HPC_get_rpf_starts_exon_loop_28_32_3ntwindowEdits_reverseStrandEdits3_downstream_nts_rangeJoin and trends_models_MT_KD_RESULT2.r, each has their respective version of the script in KD and MT folders
