### Compute-mean.R ################################################################################
# purpose: from the posterior draw of the PRS-CS output, compute the mean of posterior draws:

### PREAMBLE ######################################################################################
# load in libraries:
library(data.table)

# specify paths:
prscs.dir <- '/u/project/pasaniuc/lixinzhe/data/BMI-GWAS/GCST90179150/prscs-out/'
prscs.mean.dir <- '/u/project/pasaniuc/lixinzhe/data/BMI-GWAS/GCST90179150/prscs-out-mean/'

### PROCESSING ####################################################################################
# read in the prs-cs per chromosome:
prs.mean <- vector('list')
for (chr in seq(1, 22)){
    # first we would have to load in the computed prscs:
    prscs.file <- paste0(prscs.dir, 'BMI_', chr, '_psteff_pst_eff_a1_b0.5_phiauto_chr', chr, '.txt')
    prs.result <- fread(
        file = prscs.file,
        sep = '\t',
        data.table = FALSE
        )
    posterior.draws = 200
    colnames(prs.result) <- c('chromosome', 'RSID', 'base_position', 'A1', 'A2', paste0('posterior', seq(1, posterior.draws)))

    # next compute the posterior mean:
    prs.result$posterior_mean <- rowMeans(prs.result[, grep('posterior', colnames(prs.result))])
    prs.mean[[chr]] <- prs.result[, c('chromosome', 'RSID', 'base_position', 'A1', 'A2', 'posterior_mean')]
    
    # output that prs.mean file:
    fwrite(
        prs.mean[[chr]],
        file = paste0(prscs.mean.dir, 'BMI_', chr, '_psteff_pst_eff_a1_b0.5_phiauto_chr', chr, '.txt'),
        sep = '\t',
        row.names = FALSE,
        col.names = FALSE
        )
    }


