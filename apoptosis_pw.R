#PUNKEGGER

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("punKEGGer")
install.packages("remotes")
remotes::install_github("guillermodeandajauregui/punKEGGer")

library("punKEGGer")
library("tidyverse")
library("ggraph")
library("tidygraph")
library("tidyr")
library("xml2")
library("biomaRt")
library("dplyr")


#--- apoptosis ---
# Step 1: Fetch KGML from KEGG using KEGGREST
kgml_ap <- fetch_kegg_kgml("hsa04210")

# Step 2: Get original KEGG layout (coordinates)
layout_ap <- layout_kegg(kgml_ap)

# Step 3: Build raw network (non-expanded) and extract node info
g_ap <- combine_kegg_network(kgml_ap) # Nwtwork at KEGG entry level
node_info_ap <- extract_kegg_nodes(kgml_ap) #Info about each KEGG

# Visualize non-expanded network
set.seed(123)

plot(g_ap,
     layout = igraph::layout_with_fr(g),
     vertex.size = 8,
     vertex.color = "#ff74c3",
     vertex.frame.color = NA,
     vertex.label.cex = 0.5,
     vertex.label.color = "black",
     edge.arrow.size = 0.2,
     edge.color = "grey70",
     edge.width = 0.8,
     main = "Non-expanded network")

# Separate multiple molecular identifiers in the same KEGG entry
kegg_ids_ap <-
  node_info_ap |> 
  mutate(kegg_ids_ap = stringr::str_split(kegg_id, "\\+ | ")) |> 
  tidyr::unnest(kegg_ids_ap)

# Step 4: Expand group/multi-gene entries into individual genes
g_ex_ap <- expand_metagraph(g_ap, node_info_ap, node_types = c("gene", "compound"))

# Step 5: Create dictionary for gene annotation

# Connect to human Ensembl genes dataset
ensembl_ap <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

# Extract Entrez IDs from KEGG pathway
entrez_ids_ap <- sub("hsa:", "", kegg_ids_ap$kegg_id)

# Download gene dictionary with ensembl, hgnc and entrez identifiers

kegg_dict_ap <- biomaRt::getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol", "entrezgene_id"),
  filters = "entrezgene_id",
  values = entrez_ids_ap,
  mart = ensembl
)

# Adapt dictionary to punKEGGer format 
kegg_dict_ap <- kegg_dict_ap %>%
  rename(ensembl_id = ensembl_gene_id, entrez_id = entrezgene_id) %>%
  mutate(kegg_id = paste0("hsa:", entrez_id)) %>%
  distinct() %>% # remove duplicates
  as_tibble()

# Step 6: Annotate expanded network with HGNC

# Create dictionary linking KEGG entries to molecular identifiers
meta_dict_ap <- create_meta_dict(node_info_ap, kegg_dict_ap) 

# Add HGNC to the expanded netrork
g_annotated_ap <- annotate_kegg_graph(g_ex_ap, meta_dict_ap, identifiers = c("hgnc_symbol"))

# Step 7: Add layout and visualize
g_annotated_layout_ap <- add_kegg_layout(g_annotated_ap, layout_ap)

# Identify nodes with missing KEGG coordinates
nodes_without_layout_ap <- g_annotated_layout_ap |> 
  tidygraph::activate(nodes) |> 
  as_tibble() |> 
  filter(is.na(x) | is.na(y))

# Exclude nodes with missing coordinates for visualization
g_annotated_layout_ap <- g_annotated_layout_ap |> 
  tidygraph::activate(nodes) |> 
  filter(!is.na(x) & !is.na(y))

# Visualize expanded network using original KEGG coordinates
plot_kegg_graph(g_annotated_layout_ap, id = hgnc_symbol) +
  labs(title = "Expanded network", subtitle = "Insulin pathway") +
  theme_void() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 12),
    legend.position = "bottom",
    legend.text = element_text(size = 9)
  )


# -------------------------------------------
# COMMUNITY DETECTION

# Transform nw into tidygraph
g_annotated_ap <-
  as_tbl_graph(g_annotated_ap)

# Identify communities based on nw connectivity 
g_annotated_ap <-
  g_annotated_ap |>  
  mutate(infomap = group_infomap())


# DEGREE CENTRALITY
# Calculate number of connections per node
g_annotated_ap <-
  g_annotated_ap |> 
  mutate(degree = centrality_degree())

# Identify the node(s) with highest degree centrality per community 
df_ap <-
  g_annotated |> 
  as_tibble() |> 
  group_by(infomap) |> 
  filter(degree == max(degree)) |> 
  arrange(infomap)

print(df_ap)


# COMPARISON BETWEEN NON EXPANDED AND EXPANDED NETWORKS

# Total number of nodes before and after expansion

igraph::vcount(g_ap)
igraph::vcount(g_ex_ap)

igraph::ecount(g_ap)
igraph::ecount(g_ex_ap)


# Table comparing network before and after expansion
network_comparison <- data.frame(
  network = c("Non-expanded", "Expanded"),
  nodes = c(igraph::vcount(g_ap), igraph::vcount(g_ex_ap)),
  edges = c(igraph::ecount(g_ap), igraph::ecount(g_ex_ap)),
  mean_degree = c(mean(igraph::degree(g_ap)), mean(igraph::degree(g_ex_ap)))
)


# Data frame with degree of each node in both networks
degree_df_ap <- data.frame(degree = c(igraph::degree(g_ap), igraph::degree(g_ex_ap)),
                        network = rep(
                          c("Non-expanded", "Expanded"),
                          c(igraph::vcount(g_ap), igraph::vcount(g_ex_ap))
                        )) |> 
  arrange(desc(degree))
