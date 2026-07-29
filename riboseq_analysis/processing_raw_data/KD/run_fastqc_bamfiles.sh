#!/bin/bash
#
#SBATCH --job-name=fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10GB
#SBATCH --time=72:00:00
#SBATCH --mail-type=END
#SBATCH --array=1-10
#SBATCH --mail-user=lml9331@nyu.edu


module purge
module load fastqc/0.11.9

#to make picard_bam_files.txt: ls picard*.bam > picard_bam_files.txt

bam_file=`head -n ${SLURM_ARRAY_TASK_ID} picard_bam_files.txt | tail -n 1| awk '{print $1}'`

fastqc ${bam_file}