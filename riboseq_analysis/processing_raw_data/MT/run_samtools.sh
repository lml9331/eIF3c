#!/bin/bash
#
#SBATCH --job-name=samtools
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=60GB
#SBATCH --time=72:00:00
#SBATCH --mail-type=END
#SBATCH --array=1-6
#SBATCH --mail-user=lml9331@nyu.edu


module purge
module load samtools/intel/1.20

bam_file=`head -n ${SLURM_ARRAY_TASK_ID} bam_files.txt | tail -n 1| awk '{print $1}'`

bam_ID=`basename "$bam_file" .bam`
echo "bam_ID is $bam_ID"

sam_file="${bam_ID}.sam"

samtools view -h -o $sam_file $bam_file
