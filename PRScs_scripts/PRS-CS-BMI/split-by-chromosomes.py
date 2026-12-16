### split-by-chromosomes.py #######################################################################
# purpose: split the chromosomes in the summary statisitcs
# adapted from Zhuozheng's GWAS_PRS-CS.ipynb

### PREAMBLE ######################################################################################
# load in packages:
import pandas as pd
import numpy as np

# load in the summary statistics itself
sst = pd.read_table('/u/project/pasaniuc/lixinzhe/data/BMI-GWAS/GCST90179150/GCST90179150_buildGRCh37.tsv').dropna(subset=['beta'])

### PROCESS #######################################################################################
# create a new set of ID for SNPs:
sst['ID1'] = sst['chromosome'].astype(str)+':'+sst['base_pair_location'].astype(str)+':'+sst['effect_allele'].str.upper()+':'+sst['other_allele'].str.upper()
sst['ID2'] = sst['chromosome'].astype(str)+':'+sst['base_pair_location'].astype(str)+':'+sst['other_allele'].str.upper()+':'+sst['effect_allele'].str.upper()

# for each of the chromosome, split the summary statisitcs by chromosome and output the data:
for i in range(1,23):
    print(i)
    tsst = sst[sst['chromosome']==i]
    bim = pd.read_table(f'/u/project/pasaniuc/rmandla/prscs/bim_rsid/AoU_ACAF_HM3_hg19_chr{i}_RSID.bim',header=None,delim_whitespace=True).dropna()
    bim['ID1'] = bim[0].astype(str)+':'+bim[3].astype(int).astype(str)+':'+bim[4]+':'+bim[5]
    tsst1 = tsst[tsst['ID1'].isin(bim['ID1'])].set_index('ID1')
    tsst2 = tsst[tsst['ID2'].isin(bim['ID1'])].set_index('ID2')
    bim = bim.set_index('ID1')
    tsst1['RSID'] = bim[1]
    tsst2['RSID'] = bim[1]
    tsst = pd.concat([tsst1,tsst2])
    tsst = tsst[['RSID','effect_allele','other_allele','beta','standard_error']].dropna()
    tsst.columns = ['SNP','A1','A2','BETA','SE'] 
    tsst["A1"] = tsst["A1"].str.upper()
    tsst["A2"] = tsst["A2"].str.upper()
    tsst.to_csv(f'/u/project/pasaniuc/lixinzhe/data/BMI-GWAS/GCST90179150/processed/GCST90179150_buildGRCh37_chr{i}.txt',sep='\t',index=None)

# 