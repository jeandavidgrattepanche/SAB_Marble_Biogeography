#==========
# LIBRARY
#=========
library(vegan)
library(dplyr)


source("00_parameters.R")
source("01_core_functions.R")
source("02_sensitivity_tests.R")

pipeline_summary()

# 01 Import
otu <- read.delim(OTU_FILE, row.names = 1, check.names = FALSE)
meta <- read.delim(META_FILE)

dat <- subset_data(
    otu,
    meta,
    filters = FILTERS,
    min_reads = MIN_READS
)
rare_alpha <- repeat_rarefy(dat$otu, depth = RARE_DEPTH, nrep = N_RAREFACTIONS, seed = RANDOM_SEED)

alpha <- calculate_alpha(rare_alpha, meta = dat$meta, group = GROUP)
write.table(alpha$sample, file = "alpha_table.tsv",sep = "\t",quote = FALSE, row.names = FALSE)
write.table(alpha$summary, file = "alpha_summary_table.tsv",sep = "\t",quote = FALSE, row.names = FALSE)

x <- run_core(dat, group = GROUP, max_abs = MAX_ABSENCES, threshold = CORE_THRESHOLD)

stratified <- x$stratified
rare <- x$rare
occ <- x$occ
classified <- x$core

alpha <- calculate_alpha(rare, meta = stratified$meta, group = GROUP)
write.table(alpha$sample, file = "alpha_table_strat.tsv",sep = "\t",quote = FALSE, row.names = FALSE)
write.table(alpha$summary, file = "alpha_summary_table_strat.tsv",sep = "\t",quote = FALSE, row.names = FALSE)

core_OTUs <- core_table(classified,occ = occ,otu = stratified$otu)

sumcore <- summary_core(classified)
print(sumcore$coretype)
print(sumcore$pattern)

cat("\nAnalysis completed successfully.\n")
