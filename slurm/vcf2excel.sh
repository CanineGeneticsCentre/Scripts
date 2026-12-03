#!/bin/bash

#SBATCH -A MELLERSH-SL3-CPU
##SBATCH -A KCGC-SL2-CPU
#SBATCH -J vcf2excel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time 02:00:00
#SBATCH --mail-type=ALL
#SBATCH -p icelake

#SBATCH -o logs/job-%A_%a.out

. /etc/profile.d/modules.sh                # Leave this line (enables the module command)
module purge                               # Removes all modules still loaded
module load rhel8/default-ccl              # REQUIRED - loads the basic environment

# Exported variables...
# DISEASE_STATUS, VCF_DIR, SCRIPTS, CONFIG, SEG_SCORE, EFFECT_SCORE

source ${CONFIG}
# gives FASTA/REF/GDB_DATASET variables

INTERVALS=`find ${FASTA}/ -name '*genomicsDB.intervals'`

#CHR=`cut -f 1 -d':' ${FASTA}/${REF}-genomicsDB.intervals | cut -f 1 -d' ' | cut -d'_' -f 1 | uniq | head -${SLURM_ARRAY_TASK_ID} | tail -1`
CHR=`cut -f 1 -d':' ${INTERVALS} | cut -f 1 -d' ' | cut -d'_' -f 1 | uniq | head -${SLURM_ARRAY_TASK_ID} | tail -1`

if [[ ${#CHR} -lt 4 ]] ; then
  CHR="chr"${CHR}
fi

if [[ -s ${VCF_DIR}/${GDB_DATASET}-${CHR}.ann.vcf.gz ]]; then
	#echo "perl ${SCRIPTS}/../perl/vcf2excel.pl --default --vcf ${VCF_DIR}/${GDB_DATASET}-${CHR}.ann.vcf.gz --status_file ${DISEASE_STATUS}"
	perl ${SCRIPTS}/../perl/vcf2excel.pl --default --vcf ${VCF_DIR}/${GDB_DATASET}-${CHR}.ann.vcf.gz --status_file ${DISEASE_STATUS} --seg_score ${SEG_SCORE} --effect_score ${EFFECT_SCORE}
else 
	#echo "perl ${SCRIPTS}/../perl/vcf2excel.pl --default --vcf ${VCF_DIR}/${REF}-${CHR}.ann.vcf.gz --status_file ${DISEASE_STATUS}"
	perl ${SCRIPTS}/../perl/vcf2excel.pl --default --vcf ${VCF_DIR}/${REF}-${CHR}.ann.vcf.gz --status_file ${DISEASE_STATUS} --seg_score ${SEG_SCORE} --effect_score ${EFFECT_SCORE}
fi
