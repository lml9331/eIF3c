#!/bin/bash
#
#SBATCH --job-name=bam_to_sam
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=128GB
#SBATCH --time=96:00:00
#SBATCH --array=1-10
#SBATCH --mail-type=END
#SBATCH --mail-user=lml9331@nyu.edu
#SBATCH --account=torch_pr_142_general


module purge


wc -l unique_all_lengths_* > total_unique_reads.txt
