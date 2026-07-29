#!/bin/bash
#
#SBATCH --job-name=class
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64GB
#SBATCH --time=96:00:00
#SBATCH --array=1-6
#SBATCH --mail-type=END
#SBATCH --mail-user=lml9331@nyu.edu
#SBATCH --account=torch_pr_142_general


module purge

#put back the array line in the parameters above
sam_file=`head -n ${SLURM_ARRAY_TASK_ID} trimmed_unfiltered.txt | tail -n 1| awk '{print $1}'`

sam_ID_long="${sam_file:73}"
echo "sam_ID_long is $sam_ID_long"

sam_ID=`basename "$sam_ID_long" .txt`
echo "sam_ID is $sam_ID"

#print the lines that don't start with a header @
#print only the lines that are uniquely mapped
#print columns of interest (include CIGAR string)
#output printed lines into filtered sam file

awk 'BEGIN{OFS="\t"} !/^@/ && $5 == 255 && length($10) >= 15 && length($10) <= 55 { print $1, $2, $3, $4, $5, $6, $10 }' "${sam_file}" > "unique_filtered_${sam_ID}.txt"