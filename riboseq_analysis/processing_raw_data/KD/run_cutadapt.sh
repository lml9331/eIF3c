#!/bin/bash
#
#SBATCH --job-name=cutadapt
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10GB
#SBATCH --time=72:00:00
#SBATCH --mail-type=END
#SBATCH --array=1-10
#SBATCH --mail-user=lml9331@nyu.edu


module purge
module load cutadapt/4.9


FP_file=`head -n ${SLURM_ARRAY_TASK_ID} FP_filenames.txt | tail -n 1| awk '{print $1}'`
FP_ID=`basename "$FP_file" .fq.gz`
echo "FP_ID is $FP_ID"

cutadapt -m 15 -u 3 -a AAAAAAAAAA $FP_file > "trimmed_${FP_ID}.fastq"