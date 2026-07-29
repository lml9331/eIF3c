#!/bin/bash
#
#SBATCH --job-name=star_align
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100GB
#SBATCH --time=72:00:00
#SBATCH --mail-type=END
#SBATCH --array=1-6
#SBATCH --mail-user=lml9331@nyu.edu


module purge
module load star/intel/2.7.11a

FP_file=`head -n ${SLURM_ARRAY_TASK_ID} trimmed_filenames.txt | tail -n 1| awk '{print $1}'`

FP_ID=`basename "$FP_file" .fastq.gz.fastq`
echo "FP_ID is $FP_ID"


STAR \
  --runThreadN 8 \
  --genomeDir /scratch/work/cgsb/genomes/Public/Vertebrate_mammalian/Homo_sapiens/Ensembl/GRCh38.p10/Homo_sapiens.GRCh38.dna.toplevel_star_2.7.6a_index/ \
  --alignEndsType EndToEnd \
  --readFilesIn $FP_file \
  --outFileNamePrefix "star_output_${FP_ID}_" \
  --outSAMtype BAM SortedByCoordinate
  
#convert bam to sam
#module load samtools/intel/1.20

#$bam_file = "star_output_${FP_ID}_Aligned.sortedByCoord.out.bam"
#$sam_file = "${FP_ID}.sam"

#samtools view -h -o $sam_file $bam_file