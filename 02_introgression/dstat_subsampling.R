#####Modified Singhal et al. (2021) D-stat subsampling 

rm(list = ls()) 

library(tidyr)
library(dplyr)
library(ggplot2)
library(cowplot)
theme_set(theme_cowplot())

# Run from the folder containing the input files.
# Output folders subsampling_figures/ and subsampling_results/ must exist.

set.seed(1) # makes bootstraps and subsampling reproducible


calc_dstat <- function(df) {
  d = table(df$sitetype)
  Dstat = (d['ABBA'] - d['BABA']) / (d['ABBA'] + d['BABA'])
  return(Dstat)
}

calc_dstat_af <- function(df) {
  Dstat = (sum(df$abba) - sum(df$baba)) / (sum(df$abba) + sum(df$baba))
  return(Dstat)
}

read_file <- function(x, subsample = FALSE, af = FALSE) {
  x = read.csv(x, stringsAsFactors = F)
  cts = table(x$locus)
  drop = names(cts[cts > 5])
  x1 = x[!x$locus %in% drop, ]
  
  locnum = length(unique(x1$locus))
  snpnum = nrow(x1)
  
  # get species
  sps = strsplit(x$species[1], ":")[[1]]
  
  # calc number of snps
  if (subsample) {
    if (nrow(x1) > subsample) {
      x1 = x1[sample(1:nrow(x1), subsample), ]
    }
  }
  
  
  # calc bootstrap
  boots = lapply(1:100, function(x) {x1[sample(1:nrow(x1), nrow(x1), replace =  T), ]})
  if (af) {
    dboots = unlist(lapply(boots, calc_dstat_af))
  } else {
    dboots = unlist(lapply(boots, calc_dstat))
  }
  
  if (snpnum > 0) {
    if (af) {
      D = calc_dstat_af(x1)
    } else {
      D = calc_dstat(x1)
    }
    
    # should this be standard error?
    # see both in the literature
    d_sd = sd(dboots)
    d_z = abs(D) / d_sd
    d_p <- 2*pnorm(-abs(d_z))
    vals = c(sps, nrow(x), snpnum, locnum, subsample, D, d_z, d_p) #added "subsample"
  } else {
    vals = c(sps, nrow(x), snpnum, locnum, subsample, NA, NA, NA)
  }
  names(vals) = NULL
  return(vals)
}

make_data_frame <- function(res) {
  res2 = as.data.frame(do.call(rbind, res))
  names(res2) = c("sp1", "sp2", "sp3", "out", 
                  "prefilter_num_snps",
                  "num_snps", "num_loci", "subsample_size", "D", "Z", "p")
  for (i in 5:11) {
    res2[ , i] =  as.numeric(res2[ , i])  
  }
  return(res2)
}
#added subsample_size, hence NA coerced when uploading folder

##############################
# allele frequency approach
##############################
d_b = list.files("31dstat_hap_AF", full.names = T) #add file
nrows = unlist(lapply(d_b, function(x) { nrow(read.csv(x)) }))

res = lapply(d_b, read_file, af = TRUE)
res2 = make_data_frame(res)

res3 = res2 %>% filter(complete.cases(res2$Z), is.finite(res2$Z))

cor.test(res3$num_snps, res3$Z, method = "spearman")
res3$sig = ifelse(res3$p < 0.05, TRUE, FALSE)
aa = aov(res3$sig ~ res3$num_snps)
# there is a low correlation of Z score and number of snps

a = ggplot(res3, aes(num_snps, Z)) + 
  geom_point(col = "gray60", alpha = 0.5) + 
  xlab("num. of sites") +
  geom_smooth(fill = NA, col = "navyblue")
b = ggplot(res3, aes(sig, num_snps)) + 
  geom_boxplot() +
  xlab("significant D-stat") +
  ylab("num. of sites")
ab = plot_grid(a, b, nrow = 1, rel_widths = c(0.6, 0.4),
               labels = c("A", "B"))
save_plot("subsampling_figures/effect_of_SNP_num.pdf", ab, 
          base_width = 7, base_height = 3)
print(ab)

a = ggplot(res3) + 
  geom_histogram(aes(num_snps)) +
  geom_vline(xintercept = 250, col = "red")
b = ggplot(res3) + 
  geom_histogram(aes(num_loci))
ab = plot_grid(a, b, nrow = 1, labels = c("A", "B"))
save_plot("subsampling_figures/snp_loci.png",
          ab, base_width = 7, base_height = 3)
print(ab)

num_snps = c(50, 100, 200)
for (i in num_snps) {
  res = lapply(d_b, read_file, af = TRUE, subsample = i)
  res3 = make_data_frame(res)
  res3 = res3 %>% filter(num_snps >= i)
  outf = paste0("subsampling_results/dstat_af_subsample", i, ".csv")
  write.csv(res3, outf, row.names = F, quote = F)
}

res23 = inner_join(res2, res3, by = c("sp1" = "sp1",
                                      "sp2" = "sp2",
                                      "sp3" = "sp3"))
cor.test(res23$D.x, res23$D.y)
cor.test(res23$Z.x, res23$Z.y)
res23 %>% filter(p.x > 0.005, p.y < 0.005)

res3$sig = FALSE
res3[which(res3$p < 0.0005), "sig"] = TRUE
dval = ggplot(res3, aes(D)) + geom_histogram(aes(fill = sig))
save_plot("subsampling_figures/Dstat.pdf", 
          dval)
print(dval)

num_snps = c(50, 100, 200)
res_list = list()

for (i in num_snps) {
  res = lapply(d_b, read_file, af = TRUE, subsample = i)
  res3 = make_data_frame(res)
  res_list[[as.character(i)]] = res3
}

#100 vs 200 SNPs
res23_100_200 = inner_join(res_list[["100"]], res_list[["200"]],
                           by = c("sp1"="sp1","sp2"="sp2","sp3"="sp3"),
                           suffix = c(".100",".200"))


ggplot(res23_100_200, aes(D.100, D.200)) +
  geom_point(alpha=0.6, col="navy") +
  geom_smooth(method="lm", se=FALSE, col="red") +
  xlab("D (100 SNPs)") + ylab("D (200 SNPs)") +
  ggtitle("Subsampling 100 vs 200 SNPs")

cor.test(res23_100_200$D.100, res23_100_200$D.200)
cor.test(res23_100_200$Z.100, res23_100_200$Z.200)

#50 vs 100 SNPs
res23_50_100 = inner_join(res_list[["50"]], res_list[["100"]],
                           by = c("sp1"="sp1","sp2"="sp2","sp3"="sp3"),
                           suffix = c(".50",".100"))


ggplot(res23_50_100, aes(D.50, D.100)) +
  geom_point(alpha=0.6, col="navy") +
  geom_smooth(method="lm", se=FALSE, col="red") +
  xlab("D (50 SNPs)") + ylab("D (100 SNPs)") +
  ggtitle("Subsampling 50 vs 100 SNPs")

cor.test(res23_50_100$D.50, res23_50_100$D.100)
cor.test(res23_50_100$Z.50, res23_50_100$Z.100)

#50 vs 200 SNPs
res23_50_200 = inner_join(res_list[["50"]], res_list[["200"]],
                          by = c("sp1"="sp1","sp2"="sp2","sp3"="sp3"),
                          suffix = c(".50",".200"))


ggplot(res23_50_200, aes(D.50, D.200)) +
  geom_point(alpha=0.6, col="navy") +
  geom_smooth(method="lm", se=FALSE, col="red") +
  xlab("D (50 SNPs)") + ylab("D (200 SNPs)") +
  ggtitle("Subsampling 50 vs 200 SNPs")

cor.test(res23_50_200$D.50, res23_50_200$D.200)
cor.test(res23_50_200$Z.50, res23_50_200$Z.200)

###################All sites vs subsampled
res_full_af = lapply(d_b, read_file, af = TRUE, subsample = FALSE)
df_full_af = make_data_frame(res_full_af)

#Comparison with 50 SNP
df50_af = res_list[["50"]]

# Join full dataset with 50 SNP subsample
df_compare_af50 = inner_join(df_full_af, df50_af,
                           by = c("sp1","sp2","sp3"),
                           suffix = c(".full",".50"))

# Scatter plot D
ggplot(df_compare_af50, aes(D.full, D.50)) +
  geom_point(alpha=0.6, col="navy") +
  geom_smooth(method="lm", se=FALSE, col="red") +
  xlab("D (all sites)") + ylab("D (50 SNPs)") +
  ggtitle("Full AF dataset vs 50 SNPs subsample")

# Correlations
cor.test(df_compare_af50$D.full, df_compare_af50$D.50)
cor.test(df_compare_af50$Z.full, df_compare_af50$Z.50)

# Comparison 100 SNP
df100_af = res_list[["100"]]

# Join full dataset with 100 SNP subsample
df_compare_af100 = inner_join(df_full_af, df100_af,
                           by = c("sp1","sp2","sp3"),
                           suffix = c(".full",".100"))

# Scatter plot D
ggplot(df_compare_af100, aes(D.full, D.100)) +
  geom_point(alpha=0.6, col="navy") +
  geom_smooth(method="lm", se=FALSE, col="red") +
  xlab("D (all sites)") + ylab("D (100 SNPs)") +
  ggtitle("Full AF dataset vs 100 SNPs subsample")

# Correlations
cor.test(df_compare_af100$D.full, df_compare_af100$D.100)
cor.test(df_compare_af100$Z.full, df_compare_af100$Z.100)

# Comparison 200 SNP
df200_af = res_list[["200"]]

# Join full dataset with 200 SNP subsample
df_compare_af200 = inner_join(df_full_af, df200_af,
                              by = c("sp1","sp2","sp3"),
                              suffix = c(".full",".200"))

# Scatter plot D
ggplot(df_compare_af200, aes(D.full, D.200)) +
  geom_point(alpha=0.6, col="navy") +
  geom_smooth(method="lm", se=FALSE, col="red") +
  xlab("D (all sites)") + ylab("D (200 SNPs)") +
  ggtitle("Full AF dataset vs 200 SNPs subsample")

# Correlations
cor.test(df_compare_af200$D.full, df_compare_af200$D.200)
cor.test(df_compare_af200$Z.full, df_compare_af200$Z.200)

###################Corr with Dsuite results
ds_f <- read.csv("all31_combined_dsuite_snpfilt.csv") #add Dsuite file

ds_f2 <- ds_f %>%
  rename(
    D_ds = D,
    Z_ds = Z,
    p_ds = p
  )

df_compare_F <- inner_join(df_full_af, ds_f2,
                         by = c("sp1", "sp2", "sp3", "out"))
nrow(df_compare_F)
df_compare_F$p <- as.numeric(df_compare_F$p)

table(sign(df_compare_F$D), sign(df_compare_F$D_ds))

cor.test(df_compare_F$D, df_compare_F$D_ds)
cor.test(df_compare_F$Z, df_compare_F$Z_ds)
cor.test(df_compare_F$p, df_compare_F$p_ds) 

ggplot(df_compare_F, aes(D, D_ds)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE, col = "red") +
  xlab("D") +
  ylab("D (Dsuite)")


#Bonferroni-Holm corr
ds_f2$p_holm <- p.adjust(ds_f2$p_ds, method = "holm")
df_full_af$p_holm      <- p.adjust(df_full_af$p, method = "holm")

df_compare_pholm <- inner_join(ds_f2, df_full_af,
                          by = c("sp1", "sp2", "sp3", "out"))
cor.test(df_compare_pholm$p_holm.x, df_compare_pholm$p_holm.y) 

