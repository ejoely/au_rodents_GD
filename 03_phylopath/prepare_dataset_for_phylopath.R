###modified from Singhal et al. (2021) for Australasian rodents

rm(list = ls())

library(ape)
library(corrplot)
library(cowplot)
library(dplyr)
library(ggplot2)
library(phangorn)
library(phytools)
#library(rgdal)
#library(rgeos)
library(sf)
library(tidyr)
theme_set(theme_cowplot())

##############################
# define the data set
##############################

# load data
# Run from the folder containing the input files.
d = read.csv("Dstat_24n.csv", stringsAsFactors = F) #add D-statistic csv file

# define the hybridizing species
d$hyb_sp1 = d$sp3
# positive D - introgression btn 2 & 3
# negative D - introgression btn 1 & 3
d$hyb_sp2 = ifelse(d$D > 0, d$sp2, d$sp1)

##############################
# read in the div time data
##############################

t = read.tree("148Fgenetree.nex.treefile")
times = branching.times(t)
class(t)
length(t)

# divtime btn 2
get_time2 <- function(row, tree) {
  return(getMRCA(tree, as.character(row[c("sp1", "sp2")])))
}
nodes2 = apply(d, 1, get_time2, t)
d$divtime2 = times[nodes2 - Ntip(t)]

# divtime btn 3
# time between hybridizing pairs
# so perhaps the most relevant?
get_time3 <- function(row, tree) {
  return(getMRCA(tree, as.character(row[c("sp1", "sp2", "sp3")])))
}
nodes3 = apply(d, 1, get_time3, t)
d$divtime3 = times[nodes3 - Ntip(t)]

# internode
d$internode = d$divtime3 - d$divtime2

# len to outgroup
get_time4 <- function(row, tree) {
  return(getMRCA(tree, as.character(row[c("sp1", "sp2", "sp3", "out")])))
}
nodes4 = apply(d, 1, get_time4, t)
d$length_to_out = times[nodes4 - Ntip(t)] - d$divtime3

##############################
# read in the ILS data
##############################

ils = read.tree("148Fsp_tree.tre") #add tree file
# conc
con = ils[[1]]
con$node.label = as.numeric(con$node.label)
cf = ils[[2]]
cf$node.label = as.numeric(cf$node.label)

# a tree with levels of conflict
cf$node.label = (cf$node.label) / (con$node.label + cf$node.label)
mean(cf$node.label, na.rm = T)
cfnodes = cf$node.label

# ILS at node 1
nodes2 = apply(d, 1, get_time2, cf)
d$ils2 = cfnodes[nodes2 - Ntip(t)]

# ILS at node 2
nodes3 = apply(d, 1, get_time3, cf)
d$ils3 = cfnodes[nodes3 - Ntip(t)]

# ILS at node 3
nodes4 = apply(d, 1, get_time4, cf)
d$ils4 = cfnodes[nodes4 - Ntip(t)]

##############################
# read in the ecological data
##############################
###add biome, microhabitat, weight and heterozygosity data
d2 = read.csv("biome_microhab_weight_het.csv", stringsAsFactors = F) 
biome_matrix = read.csv("biome_matrix_binary.csv", row.names = 1, stringsAsFactors = F)
microhabitat_matrix = read.csv("microhabitat_matrix_binary.csv", row.names = 1, stringsAsFactors = F)

# make sure matrices are numeric
biome_matrix[] <- lapply(biome_matrix, as.numeric)
microhabitat_matrix[] <- lapply(microhabitat_matrix, as.numeric)

# make sure rownames and colnames of biome_matrix are characters
rownames(biome_matrix) <- as.character(rownames(biome_matrix))
colnames(biome_matrix) <- as.character(colnames(biome_matrix))

# Assuming:
# d = main dataframe with hyb_sp1 and hyb_sp2
# d2 = species metadata with columns: ID_name, Genus, species, Habitat, Microhabitat, etc.
# biome_matrix = rownames and colnames are habitat categories to generate a binary viariable 
# microhabitat_matrix = rownames and colnames are microhabitat categories to generate a binary viariable 

# First, make a lookup for species -> habitat
species_to_habitat <- setNames(d2$Habitat, d2$ID_Name)  # or use species column if ID_name doesn't match
species_to_microhab <- setNames(d2$Microhabitat, d2$ID_Name)

# Now calculate ecological distance based on biome_matrix
d$eco_dist <- mapply(function(sp1, sp2) {
  h1 <- species_to_habitat[sp1]
  h2 <- species_to_habitat[sp2]
  
  if(is.na(h1) | is.na(h2)) return(NA)
  
  as.numeric(biome_matrix[h1, h2])
}, d$hyb_sp1, d$hyb_sp2)

d$microhab_dist <- mapply(function(sp1, sp2) {
  mh1 <- species_to_microhab[sp1]
  mh2 <- species_to_microhab[sp2]
  
  # if either species missing in mapping, return NA
  if(length(mh1) != 1 | length(mh2) != 1 || is.na(mh1) || is.na(mh2)) return(NA)
  
  val <- microhabitat_matrix[mh1, mh2]
  
  # if the matrix entry is missing or length > 1, force NA
  if(length(val) != 1 || is.na(val)) return(NA)
  
  as.numeric(val)
}, d$hyb_sp1, d$hyb_sp2, SIMPLIFY = TRUE)


# Biome (Habitat)
d$hybsp1_biome <- species_to_habitat[d$hyb_sp1]
d$hybsp2_biome <- species_to_habitat[d$hyb_sp2]

# Microhabitat
d$hybsp1_microhab <- species_to_microhab[d$hyb_sp1]
d$hybsp2_microhab <- species_to_microhab[d$hyb_sp2]
##################################
###Difference and average heterozygosity between hybridasing taxa
##################################

# create vector 
het_lookup <- setNames(d2$Het, d2$ID_Name)  
# add Het_diff to d
d$Het_diff <- mapply(function(sp1, sp2) {
  abs(het_lookup[sp1] - het_lookup[sp2])
}, d$hyb_sp1, d$hyb_sp2)

#average H
d$het_average <- mapply(function(sp1, sp2) {
  mean(c(het_lookup[sp1], het_lookup[sp2]), na.rm = TRUE)
}, d$hyb_sp1, d$hyb_sp2)

#############################################
###Difference in weight between hybridasing taxa
#############################################

# create vector 
weight_lookup <- setNames(d2$Average_weight, d2$ID_Name) 
# add weight_diff to d
d$weight_diff <- mapply(function(sp1, sp2) {
  abs(weight_lookup[sp1] - weight_lookup[sp2])
}, d$hyb_sp1, d$hyb_sp2)

#####################
#export hybrising pairs for Dxy using Roycroft script
#####################

# Select only the two columns
hyb_sp_Dxy <- d[, c("hyb_sp1", "hyb_sp2")]
# Write to CSV
write.csv(hyb_sp_Dxy, "hybrid_pairs_24n_F.csv", row.names = FALSE)
#run Roycroft script (https://github.com/eroycroft/genome_scripts)

#verify variables
str(d)
# Save to CSV 
write.csv(d, "rodents_for_phylopath24n_F.csv", row.names = FALSE)

#add Dxy column in the csv document and load complete spreadsheet
d_full = read.csv("20260429_Ch1_phylopath_24n_F.csv", stringsAsFactors = F)
str(d_full)
d_full$D <- as.numeric(d_full$D)


##############################
# Variable correlations and filtering
##################################

# divtime2, divtime3, internode, length_to_out
# eco_dist, microhab_dist, weight_diff
# Het_diff, weight_diff, Dxy
# ils2, ils3, ils4
# D, Z

vars1 = c("divtime2", "divtime3", "internode","length_to_out")
vars2 = c("eco_dist", "microhab_dist","weight_diff")
vars3 = c("Het_diff", "het_average", "Dxy")
vars4 = c("ils2", "ils3", "ils4")
vars5 = c("D", "Z")

d3 = d_full %>% dplyr::select(all_of(vars1)) %>% drop_na(any_of(vars1))
m1 = cor(d3)
corrplot.mixed(m1, upper='ellipse', lower="number",
               tl.col="black", tl.cex=0.5, tl.srt=45)
# divtime3 is very correlated with internode 0.8 and mild correlated to divtime2 0.53

d4 = d_full %>% dplyr::select(all_of(vars2)) %>% drop_na(any_of(vars2))
m2 = cor(d4)
corrplot.mixed(m2, upper='ellipse', lower="number",
               tl.col="black", tl.cex=0.5, tl.srt=45)
tab <- table(d_full$eco_dist, d_full$microhab_dist)
tab
phi <- (tab[1,1]*tab[2,2] - tab[1,2]*tab[2,1]) / sqrt(prod(rowSums(tab))*prod(colSums(tab)))
phi
# shouldn't drop anything

d5 = d_full %>% dplyr::select(all_of(vars3)) %>% drop_na(any_of(vars3))
m3 = cor(d5)
corrplot.mixed(m3, upper='ellipse', lower="number",
               tl.col="black", tl.cex=0.5, tl.srt=45)
# should choose either Het_diff or het_average

d6 = d_full %>% dplyr::select(vars4) %>% drop_na(any_of(vars4))
m4 = cor(d6)
corrplot.mixed(m4, upper='ellipse', lower="number",
               tl.col="black", tl.cex=0.5, tl.srt=45)
# shouldn't drop any of them 

d7 = d_full %>% dplyr::select(vars5) %>% drop_na(any_of(vars5))
m5 = cor(d7)
corrplot.mixed(m5, upper='ellipse', lower="number",
               tl.col="black", tl.cex=0.5, tl.srt=45)
cor.test(abs(d_full$D), abs(d_full$Z))
# highly correlated, keep Z

###Filtering
# drop all rows with at least one NA
d_clean <- d_full %>% tidyr::drop_na()  # or drop_na(everything()) if you want all columns
# save as new CSV if dropped any
#write.csv(d_clean, "2026_Ch1_all_complete_clean.csv", row.names = FALSE)
num_vars = c("divtime2", "divtime3", "internode","length_to_out", "weight_diff", "Het_diff", "het_average", "Dxy","ils2", "ils3", "ils4","D", "Z")

cor(d_full[, num_vars], use = "complete.obs")


