#!/bin/bash
## This script is used to run PRS-CS for T2D on the UCLA Hoffman Cluster

. /u/local/Modules/default/init/modules.sh
module load python

N_THREADS=4

export MKL_NUM_THREADS=$N_THREADS
export NUMEXPR_NUM_THREADS=$N_THREADS
export OMP_NUM_THREADS=$N_THREADS

CHROM=${SGE_TASK_ID}

REF=ldblk_1kg_eur
BIM=bim_rsid/AoU_ACAF_HM3_hg19_chr${CHROM}_RSID
SST=sst/T2DGGI_EUR_SST_hg19_withRSID_chr${CHROM}.txt
OUT=psteff/eur_${CHROM}_T2D_iter2000_psteff_witers

#--write_pst=True \
python /u/home/r/rmandla/scripts/PRScs/PRScs.py \
	--ref_dir=${REF} \
	--bim_prefix=${BIM} \
	--sst_file=${SST} \
	--n_gwas=751755 \
	--chrom=${CHROM} \
	--out_dir=${OUT} \
	--n_iter=2000 \
        --write_pst=True \
	--n_burnin=1000
