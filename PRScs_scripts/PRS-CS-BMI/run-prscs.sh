#!/bin/bash
#### submit_job.sh START ####
#$ -cwd
# error = Merged with joblog
#$ -o /u/scratch/l/lixinzhe/job-log/joblog.$JOB_ID
#$ -j y
#$ -t 1-22
#$ -l h_data=8G,h_rt=5:00:00
# Email address to notify
#$ -M $USER@mail
# Notify when
#$ -m bea

CHROM=$SGE_TASK_ID
. /u/local/Modules/default/init/modules.sh
module load python

REF=/u/project/pasaniuc/rmandla/prscs/ldblk_1kg_eur
BIM=/u/project/pasaniuc/rmandla/prscs/bim_rsid/AoU_ACAF_HM3_hg19_chr${CHROM}_RSID
SST=/u/project/pasaniuc/lixinzhe/data/BMI-GWAS/GCST90179150/processed/GCST90179150_buildGRCh37_chr${CHROM}.txt
OUT=/u/project/pasaniuc/lixinzhe/data/BMI-GWAS/GCST90179150/prscs-out/BMI_${CHROM}_psteff
echo $CHROM
#--write_pst=True \
python /u/project/pasaniuc/lixinzhe/software/PRScs/PRScs-master/PRScs.py \
    --ref_dir=${REF} \
    --bim_prefix=${BIM} \
    --sst_file=${SST} \
    --n_gwas=694649 \
    --chrom=${CHROM} \
    --out_dir=${OUT} \
    --n_iter=2000 \
    --write_pst=True \
    --n_burnin=1000