##********************
##*
##*BINF 6210 Assignment 4
##*
##*Ashley Gifford
##*
##*December 5, 2025
##*
##********************

#Part 1: NCBI and creating phylogenetic trees based in multi-sequence alignment

#Packages used for obtaining data and for multiple alignment
library(BiocManager)
library(Biostrings)
library(tidyverse)
library(readr)
library(DECIPHER)
library(RSQLite)
library(rentrez)
library(msa)

#Packages used for creating trees
library(ape)       
library(seqinr) 
library(phangorn)  
library(ggplot2)

#obtaining ND2 data from NCBI for Sitta genus
search_results <- entrez_search(db = "nuccore", term = "ND2[Gene Name] AND Sitta[Genus]")
search_results

search_results$ids
#20 ids

gene_id <- search_results$ids
gene_id

nd2_ids <- c("1998563196", "1935446866", "1693289872", "1693289854", "685497245", "2274190044", "2274190042", "2274190040", "2274190038", "2274190036","2274190034", "2274190032", "2274190030", "2274190028", "2274190026","2274190024", "2274190022", "2274190020", "2274190018", "2274190016")

fasta_text <- entrez_fetch(
  db = "nuccore",
  id = nd2_ids,
  rettype = "fasta",
  retmode = "text"
)

write(fasta_text, file = "multi_gene.fasta")

#filtering sequences so that too short sequences are excluded
nd2_seqs <- readDNAStringSet("multi_gene.fasta")
min_len <- 1000
nd2_seqs <- nd2_seqs[width(nd2_seqs) >= min_len]
nd2_seqs

view(nd2_seqs)
#is now narrowed down to 5 sequences from 5 different nuthatch species
#Sitta europaea, Sitta villosa, Sitta nagaensis, Sitta himalayensis, Sitta carolinensis

#Multiple sequence alignment
alignment <- msa(nd2_seqs, method = "Muscle")
print(alignment)

#Converting data to create Neighbour-Joining and Maximum Likelihood Trees
alignment_char <- as.matrix(alignment)
alignment_dnabin <- as.DNAbin(alignment_char)

#Neighbour Joining Tree. 
dist_mat <- dist.dna(alignment_dnabin, model = "K80")
tree_nj <- nj(dist_mat)
plot(tree_nj, main = "Neighbor-Joining Tree")
add.scale.bar()

#Maxiumum Likelihood Tree
alignment_phydat <- phyDat(alignment_char, type = "DNA")

dm <- dist.ml(alignment_phydat)
tree_NJ <- NJ(dm)
fit_nj <- pml(tree_NJ, data = alignment_phydat)

fit <- pml(tree_NJ, data = alignment_phydat)

fit_ml <- optim.pml(fit, 
                     optNni = TRUE, 
                     optGamma = TRUE,
                     optInv = TRUE,
                     optBf = TRUE,
                     model = "GTR")

tree_ml <- fit_ml$tree

plot(tree_ml, cex = 0.8, main = "Maximum Likelihood Tree (GTR+Γ+I)")
add.scale.bar()

# Compare ML vs NJ trees using ANOVA
anova(fit_nj, fit_ml)
print(anova)

anova_res <- anova(fit_nj, fit_ml)

anova_df <- as.data.frame(anova_res)
anova_df$Tree <- rownames(anova_df)
rownames(anova_df) <- NULL
anova_df <- anova_df[, c("Tree", names(anova_df)[1:(ncol(anova_df)-1)])]
anova_df

ggtexttable(anova_df, rows = NULL, theme = ttheme("light"))


#Part 2: looking at Sitta distribution using BOLD Data

#Packages used for Part 2
library(maps)
world_map <- map_data("world")
library(dplyr)
library(phytools)

setwd("C:/Users/isagi/Downloads/BINF6210/BINFAssignment4/data")
read_tsv("Sitta.tsv")

Sitta <- read_tsv("Sitta.tsv")
Sitta

length(unique(Sitta$species))
#24 different species

unique(Sitta$species)
view(unique(Sitta$species))

#Histogram of how many samples of each species
ggplot(Sitta, aes(x = species, fill = species)) +
  geom_bar() +
  xlab("Species") +
  ylab("Number of Individuals") +
  ggtitle("Counts of Each Species") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  theme(legend.position = "none") 

#Creating a world map to show which countries samples were taken from
species_location <- Sitta %>%
  select("species", "country/ocean")
species_location

species_location_filtered <- species_location %>%
  filter(!is.na(`country/ocean`) & !is.na("species"))
species_location_filtered

species_long <- species_location_filtered %>%
  pivot_longer(-species, names_to = "location", values_to = "count")

country_counts <- species_location_filtered %>%
  group_by(`country/ocean`) %>%
  summarise(n = n()) %>%
  rename(region = `country/ocean`)

#Where BOLD Samples were collected
ggplot() +
  geom_map(data = world_map, map = world_map,
           aes(x = long, y = lat, map_id = region),
           fill = "lightgray", color = "white") +
  geom_map(data = country_counts, map = world_map,
           aes(fill = n, map_id = region),
           color = "white") +
  scale_fill_viridis_c(option = "C") +
  theme_minimal() +
  labs(title = "Number of Specimens per Country",
       fill = "Count")

####Narrowing down to the 5 NCBI species listed
nd2_species <- c("Sitta europaea", "Sitta villosa", "Sitta nagaensis", "Sitta himalayensis", "Sitta carolinensis")

nd2_species_filtered <- Sitta %>%
  filter(species %in% nd2_species)

view(nd2_species_filtered)

nd2_species_locations <- nd2_species_filtered %>%
  select(species, `country/ocean`) %>%
  filter(!is.na(`country/ocean`))

country_counts_nd2 <- nd2_species_locations %>%
  group_by(`country/ocean`) %>%
  summarise(n = n()) %>%
  rename(region = `country/ocean`)  

#world distribution for the 5 species samples
ggplot() +
  geom_map(data = world_map, map = world_map,
           aes(x = long, y = lat, map_id = region),
           fill = "lightgray", color = "white") +
  geom_map(data = country_counts_nd2, map = world_map,
           aes(fill = n, map_id = region),
           color = "white") +
  scale_fill_viridis_c(option = "C") +
  theme_minimal() +
  labs(
    title = "Specimen Locations for Selected Sitta Species",
    fill = "Count"
  )

#Finding which countries the 5 species were collected from

nd2_species <- c(
  "Sitta europaea",
  "Sitta villosa",
  "Sitta nagaensis",
  "Sitta himalayensis",
  "Sitta carolinensis"
)

nd2_species_filtered <- Sitta %>%
  filter(species %in% nd2_species)

nd2_species_locations <- nd2_species_filtered %>%
  select(species, `country/ocean`) %>%
  filter(!is.na(`country/ocean`))

species_country_list <- nd2_species_locations %>%
  group_by(species) %>%
  summarise(
    countries = paste(sort(unique(`country/ocean`)), collapse = ", "),
    n_countries = n_distinct(`country/ocean`)
  )
species_country_list

presence_table <- nd2_species_locations %>%
  mutate(value = 1) %>%
  distinct() %>%    # remove duplicates
  pivot_wider(
    names_from = `country/ocean`,
    values_from = value,
    values_fill = 0
  )
presence_table

presence_long <- presence_table %>%
  pivot_longer(
    cols = -species,
    names_to = "country",
    values_to = "presence"
  )

ggplot(presence_long, aes(x = country, y = species, fill = presence)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "white", high = "steelblue") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  ) +
  labs(title = "Presence/Absence of 5 Sitta Species across Countries")


