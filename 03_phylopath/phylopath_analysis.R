####Phylopath Singhal et al. 2021
####modified for Australasian rodents


# ILS2 LOGIT TRANSFORMATION "dlogit"

#install.packages("phylopath")

rm(list = ls()) 
library(phylopath)
library(ggplot2)
library(cowplot)
library(ape)

# Run from the folder containing the input files. Output folder figures/ must exist.
t = read.tree("148Fgenetree.nex.treefile")
n = "full"
t$node.label <- NULL
t <- root(t, outgroup = "EC1_Rattus_fuscipes_GI02R01", resolve.root = TRUE)
is.rooted(t) #TRUE

d1 = read.csv("20260429_Ch1_phylopath_24n_F.csv", stringsAsFactors = F)

dim(d1)
num_vars = c("Z", "D", "p","Dxy", 
             "divtime2", "divtime3", "internode",
             "length_to_out", "ils2", "ils3",
             "ils4",  "Het_diff", "weight_diff", "het_average")
bin_vars = c("eco_dist", "microhab_dist")

# check that species are unique
sps = table(d1$sp1)
sps[ sps > 1]



#####################################
#ILS2 LOGIT TRANSFORMATION "dlogit"
#####################################

#############
#transform variables
##############

d1$eco_dist       <- as.factor(d1$eco_dist)
d1$microhab_dist  <- as.factor(d1$microhab_dist)

dlogit1_t = d1
logvals = c("internode","Het_diff",
            "Z", "divtime2",  "divtime3",
            "weight_diff", "Dxy", "het_average")
for (i in 1:length(logvals)) {
  if (logvals[i] == "weight_diff") {
    dlogit1_t[, logvals[i]] =  log(dlogit1_t[, logvals[i]] + 1)
  } else {
    dlogit1_t[, logvals[i]] =  log(dlogit1_t[, logvals[i]] )
  }
  
}

dlogit1_t$ils2_logit <- log(dlogit1_t$ils2 / (1 - dlogit1_t$ils2))

################
#Models
################
m_logit <- define_model_set(
  null = c(),
  ils_full = c(ils2_logit ~ het_average + internode),
  hyb_full = c(ils2_logit ~ Z,
               Z ~  divtime3 + eco_dist + microhab_dist + weight_diff),
  all = c(ils2_logit ~ het_average + internode,
          ils2_logit ~ Z,
          Z ~ divtime3 + eco_dist + microhab_dist + weight_diff)
)


pdf("figures/model_set_hyp1_F_logit.pdf", height = 4, width = 10)
plot_model_set(m_logit, algorithm = "kk")
dev.off()

#remove missing values and inf values
dlogit4 = dlogit1_t[complete.cases(dlogit1_t[, c(num_vars, bin_vars)]), ]
dlogit4 <- dlogit4[!is.infinite(rowSums(dlogit4[, num_vars])), ]

# make downsampled tree
tlogit1 = keep.tip(t, dlogit4$sp1)

dlogit5 = dlogit4[match(tlogit1$tip.label, dlogit4$sp1), ]
rownames(dlogit5) = dlogit5$sp1

#format binary variables for phylopath
dlogit5$eco_dist <- factor(dlogit5$eco_dist, labels = c("same","different"))
dlogit5$microhab_dist <- factor(dlogit5$microhab_dist, labels = c("same","different"))

dlogit5$eco_dist <- as.character(dlogit5$eco_dist)
dlogit5$microhab_dist <- as.character(dlogit5$microhab_dist)

#run phylopath
p_logit <- phylo_path(m_logit, dlogit5, tlogit1, lower.bound = 0, upper.bound = 1)
p_logit
s_logit <- summary(p_logit)
s_logit
plot(s_logit)
(best_model_logit <- best(p_logit))

# plot model choice
slogit1 = as.data.frame(s_logit)
models = c("all", "ils_full", "hyb_full", "null")
modelnames = c("ILS & hyb.", "ILS only", "hyb. only", "null")
names(modelnames) = models
slogit1$modelnames = modelnames[ slogit1$model ]

slogit1$weight = slogit1$w
slogit1[slogit1$weight < 0.001, "weight"] = 0.001
wplt = ggplot(slogit1, aes(x = reorder(modelnames, w), y = weight)) + 
  geom_bar(stat = "identity") +
  coord_flip() + xlab("") +
  ylab("model weight")
save_plot(paste0("figures/weight_hyp1_F_logit", n, ".pdf"), wplt, 
          base_height = 3, base_width = 4)

# plot best model
pdf(paste0("figures/best_model_hyp1_F_logit", n, ".pdf"), height = 4, width = 8)
plot(best_model_logit, text_size=3.5)
dev.off()

# plot correlations
dv = c("Z", "ils2_logit") 
coef = best_model_logit$coef[, dv]
se = best_model_logit$se[ , dv]
sig = abs(coef) > se
sig
sig2 = sig[apply(sig, 1, function(x) {sum(x)}) > 0, ]
sig2

a = ggplot(dlogit4, aes(internode, ils2_logit)) +
  geom_point(alpha = 0.4, color = "gray40") +
  geom_smooth(method = "lm", fill = NA, col = "navyblue") + 
  ylab("gene tree discordance") +
  xlab("Log internode distance")
b = ggplot(dlogit4, aes(het_average, ils2_logit)) +
  geom_point(alpha = 0.4, color = "gray40") +
  geom_smooth(method = "lm", fill = NA, col = "navyblue") + 
  ylab("gene tree discordance") +
  xlab("Log average heterozygosity")
ab = plot_grid(a, b, ncol = 2, 
               labels = c("A", "B"))
save_plot(paste0("figures/correlations_hyp1_F_logit", n, ".pdf"), ab,
          base_height = 5, base_width = 6.5)

# coefficients, if desired
a = coef_plot(best_model_logit, error_bar = "se", 
              order_by="strength", 
              to="ils2_logit")
save_plot(paste0("figures/coef_hyp1_F_logit", n, ".pdf"), a,
          base_height = 4, base_width = 14)

dots <- phylopath:::combine_dots(p_logit$dots)
do.call(phylopath:::est_DAG, c(list(m_logit[["all"]], p_logit$data, 
                                    p_logit$tree, 
                                    p_logit$model, p_logit$method),
                               dots))
#average coefficients top 2 models
avg_model_logit <- average(p_logit, cut_off = 5, avg_method = "conditional")
avg_model_logit
plot(avg_model_logit)
coef_plot(avg_model_logit)
coef_plot(average(p_logit, avg_method = "full"))

pdf(paste0("figures/average_model_hyp1_logit", n, ".pdf"), 
    height = 4, width = 8)
# Plot the averaged DAG with coefficients
plot(avg_model_logit, text_size = 3.5)
dev.off()

dv = c("Z", "ils2_logit") 
coef_avg_logit = avg_model_logit$coef[, dv]
se_avg_logit = avg_model_logit$se[ , dv]
sig_avg_logit = abs(coef_avg_logit) > se_avg_logit
sig_avg_logit
sig_avg2_logit = sig_avg_logit[apply(sig_avg_logit, 1, function(x) {sum(x)}) > 0, ]
sig_avg2_logit

