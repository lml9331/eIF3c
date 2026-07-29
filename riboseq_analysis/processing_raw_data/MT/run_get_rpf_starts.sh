#!/bin/bash
#
#SBATCH --job-name=class
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=200GB
#SBATCH --time=96:00:00
#SBATCH --array=1-6
#SBATCH --mail-type=END
#SBATCH --mail-user=lml9331@nyu.edu
#SBATCH --account=torch_pr_142_general


#helper files in directory:
# HPC_get_rpf_starts_exon_loop_28_32_3ntwindowEdits_reverseStrandEdits3_downstream_nts_rangeJoin
# StSt_and_U9_and_Control_info_with_different_levels_of_cleanness.txt
# all sam files, cleaned OR all rpf distributions
# unique_sam_files.txt
# utr5_start_positions.csv
# rna_gene_names.csv (dont need this anymore)
# remove previous RPF reads distribution outputs if applicable, remove all join corrected reads if applicable

module purge
module load r/4.5.1

#runs from rpf distributions
sam_file=`head -n ${SLURM_ARRAY_TASK_ID} unique_filtered.txt | tail -n 1| awk '{print $1}'`

file_ID_long="${sam_file:47}"
echo "file ID long is $file_ID_long"

file_ID=`basename $file_ID_long _L006_R1_001_Aligned.sortedByCoord.out.sam.txt`
echo "file_ID is $file_ID"

#file_ID_long="${reads_file:42}"
#echo "file ID long is $file_ID_long"

#file_ID=`basename $file_ID_long .txt`
#echo "file_ID is $file_ID"

Rscript HPC_get_rpf_starts_exon_loop_28_32_3ntwindowEdits_reverseStrandEdits3_downstream_nts_rangeJoin.R ${sam_file} ${file_ID}

