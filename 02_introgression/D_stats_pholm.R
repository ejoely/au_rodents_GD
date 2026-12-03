# Holm-Bonferroni correction of Dsuite p-values
# Run from the folder containing the combined Dsuite results.

rm(list = ls())

d <- read.csv("vcfucsc_combined_dsuite.csv") # combined Dsuite results

d$p_holm <- p.adjust(d$p, method = "holm")
write.csv(d, "vcfucsc_combined_dsuite_pholm.csv", row.names = FALSE)
