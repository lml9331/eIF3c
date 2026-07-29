#!/bin/bash
#
#SBATCH --job-name=agg_psite_mut
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=128GB
#SBATCH --time=96:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=lml9331@nyu.edu
#SBATCH --account=torch_pr_142_general


#helper files in directory:
# StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt
# join corrected reads in a folder, so rscript can reference it
# utr5_start_positions.csv
# HPC_aggregate_analyze_p_site_reads_KD.R

module purge
module load r/4.5.1

Rscript HPC_aggregate_analyze_p_site_reads_mutant.r