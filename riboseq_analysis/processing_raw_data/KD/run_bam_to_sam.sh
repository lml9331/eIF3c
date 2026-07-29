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
module load r/4.5.1
#module load bioinformatics/20251223
#run-bioinformatics which samtools

bam_file=`head -n ${SLURM_ARRAY_TASK_ID} bam_files.txt | tail -n 1| awk '{print $1}'`

bam_ID_long="${bam_file:76}"
echo "bam_ID_long is $bam_ID_long"

bam_ID=`basename "$bam_ID_long" _Aligned.sortedByCoord.out.bam`
echo "bam_ID is $bam_ID"

#sam_file="trimmed_unfiltered_${bam_ID}.sam"

#run-bioinformatics samtools view -h -o $sam_file $bam_file

#awk 'BEGIN{OFS="\t"} !/^@/ && $5 == 255 { print $1, $2, $3, $4, $5, $6, $10 }' ${sam_file} > "unique_all_lengths_${bam_ID}.txt"


Rscript HPC_plot_length_distribution.R "unique_all_lengths_${bam_ID}.txt" $bam_ID


