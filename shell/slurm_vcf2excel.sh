#!/bin/bash

## Command to Run :  bash slurm_vcf2excel.sh <Disease Status File> [<CHR>]


SCRIPTS=`dirname $0`

DISEASE_STATUS=$1
CHR=$2
[[ -z "$DISEASE_STATUS" ]] && { echo "ERROR: No disease status file provided for this run"; exit 1; }

EFFECT_SCORE=1
SEG_SCORE=0

[[ -z "${ACCOUNT}" ]] && slurmAccount='MELLERSH-SL3-CPU' || slurmAccount="${ACCOUNT}"

VCF_FILES='/rds/project/rds-9sJA7YGzZRc/VCF'
printf "Which set of VCF files do you want to use?\n"
ls -1 $VCF_FILES
# Assign input value into a variable
echo ""
read answer

VCF_DIR=${VCF_FILES}/$answer
CFG=${VCF_DIR}/${answer}.config
echo $CFG

[[ ! -e "$CFG" ]] && { echo "ERROR: No CONFIG file exists for the selected set of VCF files - moan to Ellen!"; exit 1; }
source ${CFG}

DIR=`echo $RANDOM | md5sum | head -c 10`
mkdir -p $DIR/logs; cd $DIR
cp ../$DISEASE_STATUS .

if [[ -s ${VCF_DIR}/${GDB_DATASET}-chr1.ann.vcf.gz ]]; then
	count=`ls ${VCF_DIR}/${GDB_DATASET}-chr*.ann.vcf.gz | wc -l`               # total number of VCF chr files available - should be 41 for CF3, 42 for CF4!
else 
	count=`ls ${VCF_DIR}/${REF}-chr*.ann.vcf.gz | wc -l`               # total number of VCF chr files available - should be 41 for CF3, 42 for CF4!
fi

#count=`ls ${VCF_DIR}/${GDB_DATASET}-chr*.ann.vcf.gz | wc -l`               # total number of VCF chr files available - should be 41 for CF3, 42 for CF4!
if [ $count -lt 39 ]; then
  echo "ERROR - Unable to find chromosome specific VCF files. Please check and try again - ${VCF_DIR}";
  exit 1;
fi

if [ "$CHR" ]; then
  if [[ ${#CHR} -lt 4 ]] ; then
    CHR="chr"${CHR}
  fi
  LINE=$(grep -n "^${CHR}$" ${FASTA}/intervals/gdb-chromsomes.intervals | cut -f 1 -d":")
  ARRAY="${LINE}-${LINE}"
else
  ARRAY="1-${count}"
fi

dos2unix ${DISEASE_STATUS}
jid1=$(sbatch -A ${slurmAccount} --array=${ARRAY} --export=DISEASE_STATUS=${DISEASE_STATUS},VCF_DIR=${VCF_DIR},SCRIPTS=${SCRIPTS},CONFIG=${CFG},EFFECT_SCORE=${EFFECT_SCORE},SEG_SCORE=${SEG_SCORE} ${SCRIPTS}/../slurm/vcf2excel.sh);
echo $jid1;

sbatch -A ${slurmAccount} --export=DISEASE_STATUS=${DISEASE_STATUS} --dependency=afterok:${jid1##* } ${SCRIPTS}/../slurm/vcf2excel-finish.sh
