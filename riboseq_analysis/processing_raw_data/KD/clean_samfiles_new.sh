#!/bin/bash
#
#SBATCH --job-name=clean_samfiles
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=60GB
#SBATCH --array=1-10
#SBATCH --time=72:00:00
#SBATCH --mail-type=END

#SBATCH --mail-user=lml9331@nyu.edu


module purge

#put back the array line in the parameters above
sam_file=`head -n ${SLURM_ARRAY_TASK_ID} picard_samfiles.txt | tail -n 1| awk '{print $1}'`

sam_ID=`basename "$sam_file" .sam`
echo "sam_ID is $sam_ID"

#print the lines that don't start with a header @
#print only the lines that are uniquely mapped
#print columns of interest (include CIGAR string)
#output printed lines into filtered sam file

awk 'BEGIN{OFS="\t"} !/^@/ && $5 == 255 && length($10) >= 28 && length($10) <= 32 { print $1, $2, $3, $4, $5, $6, $10 }' ${sam_file} > "unique_filtered_${sam_ID}.txt"

#awk '!/^#/' "${sam_file}" | \
#awk '$5 == 255' | \
#awk '{print $1, $2, $3, $4, $5, $6, $10}' > "${sam_ID}_unique.sam"



