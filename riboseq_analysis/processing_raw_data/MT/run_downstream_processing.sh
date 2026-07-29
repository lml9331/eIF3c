#!/bin/bash
#
#SBATCH --job-name=dwnsm_processing
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64GB
#SBATCH --time=72:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=lml9331@nyu.edu
#SBATCH --account=torch_pr_142_general

#helper files in directory:
# downstream counts in downstream_counts
# sample_agg_for_analysis_seq_mutant.csv
# StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt
# utr5_start_positions.csv
# remove previous output tables if needed

module purge
module load r/4.5.1

Rscript HPC_downstream_analysis_mut.r

