##### NORMALISATIONS #####

#### Access OTU tree from Open Tree of Life, perform philr and clr normalisations
#### and create subsets for further analysis

################
#### SET UP ####
################

library(dplyr)
library(phyloseq)
library(tidyr)
library(tibble)
library(readr)
library(ape)
library(phytools)
library(ggtree)
library(ggtreeExtra)
library(microbiome)
library(stringr)
library(philr)
library(microbiome)
library(vegan)

#### VARIABLES AND WORKING DIRECTORY ####

# Directory and file paths paths
indir <- normalizePath(file.path("..", "..", "input")) # Directory with phyloseq output and sample metadata 
outdir <- normalizePath(file.path("..", "..", "output", "community_analysis"))
phydir <- normalizePath(file.path(outdir, "phyloseq_objects")) # Directory with phyloseq objects

## Set up for plotting
source(file.path("..", "plot_setup.R"))
plot_setup(file.path("..", "..", "input", "palettes"))
theme_set(custom_theme())

#######################
#####  LOAD INPUT #####
#######################

# Load phy
phy_sp_f <- readRDS(file.path(phydir, "phy_sp_f.RDS"))

# Links to download GTDB tree
url <- "https://data.gtdb.ecogenomic.org/releases/release220/220.0/"

# Download tree and metadata
options(timeout = 600)

download.file(paste0(url, "bac120_r220.tree.gz"), file.path(outdir, "bac120_r220.tree.gz"))
download.file(paste0(url, "bac120_taxonomy_r220.tsv.gz"), file.path(outdir, "bac120_taxonomy_r220.tsv.gz"))

download.file(paste0(url, "ar53_r220.tree.gz"), file.path(outdir, "ar53_r220.tree.gz"))
download.file(paste0(url, "ar53_taxonomy_r220.tsv.gz"), file.path(outdir, "ar53_taxonomy_r220.tsv.gz"))

bac_tree <- read.tree(gzfile(file.path(outdir, "bac120_r220.tree.gz")))
bac_meta <- read_tsv(file.path(outdir, "bac120_taxonomy_r220.tsv.gz"), col_names = FALSE)

ar_tree <- read.tree(gzfile(file.path(outdir, "ar53_r220.tree.gz")))
ar_meta <- read_tsv(file.path(outdir, "ar53_taxonomy_r220.tsv.gz"), col_names = FALSE)

#######################
#### GET TAXA TREE ####
#######################

# Bacterial tree
# Keep only metadata in tree
bac_meta_f <- bac_meta %>% filter(X1 %in% bac_tree$tip.label)

# Split taxonomy column
bac_meta_f <- bac_meta_f %>% separate(X2, into = c("d", "p", "c", "o", "f", "g", "s"), sep = ";") %>%
  mutate(species = str_remove(s, "s__"))

# Filter metadata to only include taxa in phyloseq object
bac_taxa <- data.frame(taxa_names = taxa_names(subset_taxa(phy_sp_f, superkingdom != "Archaea")))
bac_taxa$fix_names <- str_remove(bac_taxa$taxa_names, "\\*")

cat('Taxa that are not found in the bac120_taxonomy_r220 table:\n')
bac_taxa[!bac_taxa$fix_names %in% bac_meta_f$species]

# Extract tip labels from the species in the dataset
bac_meta_f <- filter(bac_meta_f, species %in% bac_taxa$fix_names) %>% ungroup()

# Add phyname
bac_meta_f$phyname <- bac_taxa$taxa_names[match(bac_meta_f$species, bac_taxa$fix_names)]

# Subset tree
bac_tree$tip.label <- bac_meta_f$phyname[match(bac_tree$tip.label, bac_meta_f$X1)]
bac_tree_f <- drop.tip(bac_tree, setdiff(bac_tree$tip.label, bac_meta_f$phyname))

## Archaeal tree
# Keep only metadata in tree
ar_meta_f <- ar_meta %>% filter(X1 %in% ar_tree$tip.label)

# Split taxonomy column
ar_meta_f <- ar_meta_f %>% separate(X2, into = c("d", "p", "c", "o", "f", "g", "s"), sep = ";") %>%
  mutate(species = str_remove(s, "s__"))

# Filter metadata to only include taxa in phyloseq object
ar_taxa <- data.frame(taxa_names = taxa_names(subset_taxa(phy_sp_f, superkingdom == "Archaea")))
ar_taxa$fix_names <- str_remove(ar_taxa$taxa_names, "\\*")

cat('Taxa that are not found in the ar53_taxonomy_r220 table:\n')
ar_taxa[!ar_taxa$fix_names %in% ar_meta_f$species]

# Extract tip labels from the species in the dataset
ar_meta_f <- filter(ar_meta_f, species %in% ar_taxa$fix_names) %>% ungroup()

# Add phyname
ar_meta_f$phyname <- ar_taxa$taxa_names[match(ar_meta_f$species, ar_taxa$fix_names)]

# Subset tree
ar_tree$tip.label <- ar_meta_f$phyname[match(ar_tree$tip.label, ar_meta_f$X1)]
ar_tree_f <- drop.tip(ar_tree, setdiff(ar_tree$tip.label, ar_meta_f$phyname))

#### Give nodes more informative names ####

get_node_labels <- function(tree, metadata) {
    node_labels <- data.frame(node=integer(), old_label = character(), new_label=character())
    for (i in 1:tree$Nnode + Ntip(tree)) {
        # Keep old labels when present
        old_label <- tree$node.label[i-Ntip(tree)]
        if (grepl("__", old_label)) {
          new_label <- old_label
        } else {
          # Get the descendants of this node
          desc <- tree$tip.label[getDescendants(tree, i)]
          new_label <- metadata %>% filter(phyname %in% desc) %>%
                      select(s:d) %>% select_if(~ !all(is.na(.))) %>%
                      pivot_longer(cols=everything(), names_to="rank", values_to="taxon") %>% group_by(rank) %>%
                      mutate(unique_values = n_distinct(taxon)) %>% filter(unique_values == 1) %>% pull(taxon) %>% head(1)
        }
        node_labels <- rbind(node_labels, data.frame(node=i, old_label=old_label, new_label=new_label))
    }
    node_labels$new_label <- make.unique(node_labels$new_label) %>% str_replace_all(" ", "_") %>% str_remove_all("'")
    tree$node.label <- node_labels$new_label[match(1:tree$Nnode + Ntip(tree), node_labels$node)]
    return(tree)
}

bac_tree_f <- get_node_labels(bac_tree_f, bac_meta_f)

write.tree(bac_tree_f, file = file.path(phydir, "bac_tree.tree"))

ar_tree_f <- get_node_labels(ar_tree_f, ar_meta_f)

write.tree(ar_tree_f, file = file.path(phydir, "ar_tree.tree"))

# Combine trees

# First create a single bifurcation splitting the bacterial and archaeal trees
base_tree <- read.tree(text = "(Bacteria, Archaea);")

# Add Bacteria tree
phy_tree <- bind.tree(base_tree, bac_tree_f, where = which(base_tree$tip.label == "Bacteria"), position = 0)

# Add Archaea tree
phy_tree <- bind.tree(phy_tree, ar_tree_f, where = which(phy_tree$tip.label == "Archaea"), position = 0)

write.tree(phy_tree, file = file.path(phydir, "phy_tree.tree"))

###################
#### PLOT TREE ####
###################

# Plot microbial tree and colour tips by phylum
tree_meta <- rbind(bac_meta_f, ar_meta_f) %>% filter(species %in% phy_tree$tip.label) %>% rename(tip.label = species) %>%
  mutate(p = case_when(d == "d__Archaea" ~ "Other Archaea",
                       TRUE ~ str_remove(str_remove(p, "p__"), "_.*"))) %>%
  select(tip.label, p)

p <- ggtree(phy_tree, layout = "fan")  %<+% tree_meta +
  geom_tiplab(size = 1, aes(colour = p), name = "Phylum") +
  scale_color_manual(values = phylum_palette) +
  ggtitle("Bacterial and Archaeal phylogenetic tree for OTUs in dataset") +
  theme(legend.position = "top") +
  guides(colour = guide_legend(nrow = 3, override.aes = list(size=3)))

# Add average abundance as barplot 
abund_df <- as.data.frame(otu_table(phy_sp_f)) %>%
  rownames_to_column("OTU") %>%
  pivot_longer(-OTU, names_to = "Sample", values_to = "Abundance") %>%
  group_by(OTU) %>%
  summarise(Mean_Abundance = mean(Abundance)) %>%
  rename(tip.label = OTU)

p <- p + geom_fruit(data = abund_df, geom = geom_bar,
                    mapping = aes(x = Mean_Abundance, y = tip.label),
                    orientation = "y", stat = "identity",
                    pwidth = 0.3, size = 0.1, fill = "darkgrey")

ggsave(p, filename = file.path(outdir, "phy_tree.png"), width = 20, height = 20, units = "in", dpi = 300)

#################################
#### CREATE PHYLOSEQ OBJECTS ####
#################################

#### CLR transformation ####

# Try a few pseudocounts for CLR transformation
unique_relabs <- unique(as.vector(otu_table(transform(phy_sp_f, "compositional"))))
default_pseudocount <- min(unique_relabs[unique_relabs > 0]) / 2

pseudocounts <- c(default_pseudocount/10000, default_pseudocount/1000, default_pseudocount/100, default_pseudocount/10, default_pseudocount, 0)

# Compare permanova R2 for species, orders and dietary categories
permanova_df <- data.frame(pseudocount = numeric(), group = character(), R2 = numeric(), signif = factor())
plot_list <- list()

for (ps in pseudocounts) {
  cat("Trying pseudocount:", ps, "\n")
  phy_test <- phy_sp_f %>% microbiome::transform("compositional")
  phy_test@otu_table <- phy_test@otu_table + ps
  phy_test <- phy_test %>% microbiome::transform("clr")
  # PCA
  pca <- prcomp(t(otu_table(phy_test)))
  pca_df <- as.data.frame(pca$x) %>% select(PC1, PC2) %>%
    cbind(as.data.frame(sample_data(phy_test))) %>% rownames_to_column("Sample")
  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Species)) +
    geom_point(size = 3) +
    scale_color_manual(values = species_palette) +
    labs(title = paste("PCA of CLR-transformed data with pseudocount =", ps),
         x = "PC1", y = "PC2") +
    custom_theme()
  plot_list[[paste0("pseudocount_", ps)]] <- p
  # permanovas
  perm <- adonis2(t(otu_table(phy_test)) ~ phy_test@sam_data$diet.general + phy_test@sam_data$Order + phy_test@sam_data$Species, method = "euclidean", permutations = 999, by = "term")
  permanova_df <- rbind(permanova_df, data.frame(pseudocount = ps, group = c("Diet category", "Order", "Species"), R2 = perm$R2[0:3], signif = factor(perm$`Pr(>F)`[0:3] < 0.05, levels = c(TRUE, FALSE))))
}

pdf(file.path(outdir, "test_clr_pseudocounts.pdf"), width = 8, height = 6)

for (pname in names(plot_list)) {
  print(plot_list[[pname]])
}

permanova_df <- permanova_df %>% filter(pseudocount > 0)

ggplot(permanova_df, aes(x = pseudocount, y = R2, color = group)) +
  geom_line() + geom_point(aes(shape = signif), size = 3) +
  scale_color_manual(values = c("Species" = "#A41B1B", "Order" = "#E35D5D", "Diet category" = "#2C9F2C")) +
  scale_x_log10(breaks = pseudocounts) +
  geom_vline(xintercept = default_pseudocount, linetype = "dashed", color = "grey") +
  geom_text(data = data.frame(x = default_pseudocount, y = 0.15, label = "Default pseudocount"), aes(x = x, y = y, label = label), color = "grey", angle = 90, vjust = -0.5) +
  labs(title = "R2 for different pseudocounts in CLR transformation",
       x = "Pseudocount (log scale)", y = "R2") +
  custom_theme()

dev.off()

# R2 values are more stable for lower pseudocounts, so I will select a pseudocount 100x smaller than default
# Need to transform to compositional first, then add pseudocount, then transform to CLR
phy_sp_f_comp <- phy_sp_f %>% microbiome::transform("compositional")
phy_sp_f_comp@otu_table <- phy_sp_f_comp@otu_table + default_pseudocount/100
phy_sp_f_clr <- phy_sp_f_comp %>% microbiome::transform("clr")

#### PhiLR transformation ####
phy_sp_philr <- phyloseq(otu_table(phy_sp_f), sample_data(phy_sp_f), tax_table(phy_sp_f), phy_tree(phy_tree))
philr_otu <- philr(phy_sp_philr, pseudocount=10^-5, ilr.weights = "uniform")

write.table(philr_otu, file = file.path(phydir, "phy_sp_philr_OTU.tsv"), sep = "\t", row.names = TRUE, quote = FALSE)

phy_sp_philr <- phyloseq(otu_table(philr_otu, taxa_are_rows = FALSE), sample_data(phy_sp_f))

# Save phyloseq objects
saveRDS(phy_sp_f, file.path(phydir, "phy_sp_f.RDS"))
saveRDS(phy_sp_f_clr, file.path(phydir, "phy_sp_f_clr.RDS"))
saveRDS(phy_sp_philr, file.path(phydir, "phy_sp_philr.RDS"))

########################
#### CREATE SUBSETS ####
########################

# Create function to mirror subset of phyloseq object on other transformed objects
mirror_subset <- function(phy_subset, phy_norm, taxa = FALSE) {
  phy_norm_new <- phy_norm %>% prune_samples(sample_names(phy_norm) %in% sample_names(phy_subset), .)
  if (taxa) {
    cat("Also subsetting taxa\n")
    phy_norm_new <- phy_norm_new %>% prune_taxa(taxa_names(phy_norm) %in% taxa_names(phy_subset), .)
  }
  return(phy_norm_new)
}

## Marine terrestrial comparisons
phy_habitat <- phy_sp_f %>%
  subset_samples(Species %in% c("Otaria flavescens", "Meles meles", "Ursus arctos", "Orcinus orca", "Hippopotamus amphibius", "Sus scrofa", "Dugong dugon", "Loxodonta africana"))
phy_habitat <- phy_habitat %>% subset_taxa(taxa_sums(phy_habitat) > 0)

phy_habitat_clr <- mirror_subset(phy_subset=phy_habitat, phy_norm=phy_sp_f_clr, TRUE)
phy_habitat_philr <- mirror_subset(phy_subset=phy_habitat, phy_norm=phy_sp_philr, FALSE)

# Artiodactyla
phy_artio <- phy_sp_f %>%
  subset_samples(Order == "Artiodactyla")
phy_artio <- phy_artio %>% subset_taxa(taxa_sums(phy_artio) > 0)

phy_artio_clr <- mirror_subset(phy_subset=phy_artio, phy_norm=phy_sp_f_clr, TRUE)
phy_artio_philr <- mirror_subset(phy_subset=phy_artio, phy_norm=phy_sp_philr, FALSE)

# Carnivora
phy_carni <- phy_sp_f %>%
  subset_samples(Order == "Carnivora")
phy_carni <- phy_carni %>% subset_taxa(taxa_sums(phy_carni) > 0)

phy_carni_clr <- mirror_subset(phy_subset=phy_carni, phy_norm=phy_sp_f_clr, TRUE)
phy_carni_philr <- mirror_subset(phy_subset=phy_carni, phy_norm=phy_sp_philr, FALSE)

# Primates
phy_prim <- phy_sp_f %>%
  subset_samples(Order == "Primates")
phy_prim <- phy_prim %>% subset_taxa(taxa_sums(phy_prim) > 0)

phy_prim_clr <- mirror_subset(phy_subset=phy_prim, phy_norm=phy_sp_f_clr, TRUE)
phy_prim_philr <- mirror_subset(phy_subset=phy_prim, phy_norm=phy_sp_philr, FALSE)

# Planned contrasts in more deeply sampled Order (Artiodactyla, Carnivora, Primates)
phy_deep <- phy_sp_f %>%
  subset_samples(Order %in% c("Artiodactyla", "Carnivora", "Primates", "Perissodactyla"))
phy_deep <- phy_deep %>% subset_taxa(taxa_sums(phy_deep) > 0)

phy_deep_clr <- mirror_subset(phy_subset=phy_deep, phy_norm=phy_sp_f_clr, TRUE)
phy_deep_philr <- mirror_subset(phy_subset=phy_deep, phy_norm=phy_sp_philr, FALSE)

# Save phyloseq objects
for (obj in c("phy_habitat", "phy_artio", "phy_carni", "phy_prim", "phy_deep",
               "phy_habitat_clr", "phy_artio_clr", "phy_carni_clr", "phy_prim_clr", "phy_deep_clr",
               "phy_habitat_philr", "phy_artio_philr", "phy_carni_philr", "phy_prim_philr", "phy_deep_philr")) {
  saveRDS(get(obj), file.path(phydir, paste0(obj, ".RDS")))
}

# Remove downloaded files to save space
file.remove(file.path(outdir, "bac120_r220.tree.gz"))
file.remove(file.path(outdir, "bac120_taxonomy_r220.tsv.gz"))
