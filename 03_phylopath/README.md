# 3. Phylogenetic path analysis

Tests whether gene tree discordance is better explained by incomplete lineage sorting, introgression or both, using [phylopath](https://cran.r-project.org/package=phylopath). Modified from Singhal et al. (2021).

1. `prepare_dataset_for_phylopath.R`: builds the table of variables per test (divergence times, discordance, ecology, body weight, heterozygosity) and exports the hybridising pairs.
2. Dxy for each hybridising pair, with `pairwise_differences_ER.py` from [eroycroft/genome_scripts](https://github.com/eroycroft/genome_scripts) (requires biopython):

   ```bash
   python3 pairwise_differences_ER.py \
     -a 270RF.fas \
     -p hybrid_pairs_24n_F.csv \
     -o hybrid_pairs_24n_F_out.csv
   ```

   The Dxy values were added as a new column to the table, saved as `20260429_Ch1_phylopath_24n_F.csv`.
3. `phylopath_analysis.R`: defines the models, runs phylopath and plots the results.

`148Fsp_tree.tre` is the PhyParts concordance/conflict tree output from `01_discordance/`.

