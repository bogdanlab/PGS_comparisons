### get-GWAS.sh ###################################################################################
# purpose: download GWAS summary statisitcs
# from the GWAS catalogue, we serached for BMI trait and exlcuded child trait data
# I identified the GWAS with the greatest number of discovery sample number that contain only European
# the summary statistics is then downloaded
cd /u/project/pasaniuc/lixinzhe/data/BMI-GWAS/GCST009004/
wget https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009004/readme.txt
wget https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009004/md5sum.txt
wget https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009004/fat-distn.giant.ukbb.meta-analysis.bmi.combined.tbl.gz

# we also downloaded another GWAS that has 60K individuals and has more usable columns:
# this GWAS is the second largest and newer GWAS
cd /u/project/pasaniuc/lixinzhe/data/BMI-GWAS/GCST90179150
wget https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90179001-GCST90180000/GCST90179150/GCST90179150_buildGRCh37.tsv

