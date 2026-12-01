# INSULIN PATHWAY WITH punKEGGer

library(punKEGGer)
library(xml2)
library(biomaRt)
library(dplyr)
library(tidygraph)
library(ggplot2)


# Step 1: Fetch KGML from KEGG using KEGGREST
kgml <- fetch_kegg_kgml("hsa04210")

# (or use the KEGG API directly)
# kgml <- read_xml("https://www.kegg.jp/pathway/hsa04910")

# Step 2: Get KEGG layout
mi_layout <- layout_kegg(kgml)

# Step 3: Build raw network and extract node info
g <- combine_kegg_network(kgml)
node_info <- extract_kegg_nodes(kgml)

kegg_ids <-
  node_info %>%
  mutate(kegg_ids = stringr::str_split(kegg_id, "\\+ | ")) %>%
  tidyr::unnest(kegg_ids)

# Step 4: Expand group/multi-gene entries
g_expanded <- expand_metagraph(g, node_info, node_types = c("gene", "compound"))


# Step 5: Create dictionary

# Connect to human Ensembl genes dataset

ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

# Extract Entrez IDs from KEGG pathway

entrez_ids <- sub("hsa:", "", kegg_ids$kegg_ids)

# Download gene dictionary

kegg_dict <- biomaRt::getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol", "entrezgene_id"),
  filters = "entrezgene_id",
  values = entrez_ids,
  mart = ensembl
)

# Adapt dictionary to punKEGGer format
kegg_dict <- kegg_dict %>%
  rename(ensembl_id = ensembl_gene_id, entrez_id = entrezgene_id) %>%
  mutate(kegg_id = paste0("hsa:", entrez_id)) %>%
  distinct() %>%
  as_tibble()

# Step 6: Annotate graph with HGNC, Entrez, Ensembl
meta_dict <- create_meta_dict(node_info, kegg_dict)
g_annotated <- annotate_kegg_graph(g_expanded,
                                   meta_dict,
                                   identifiers = c("hgnc_symbol"))

# Step 7: Add layout and visualize
g_annotated_layout <- add_kegg_layout(g_annotated, mi_layout)

# Identify nodes with missing coordinates
nodes_without_layout <- g_annotated_layout %>%
  tidygraph::activate(nodes) %>%
  as_tibble() %>%
  filter(is.na(x) | is.na(y))

nodes_without_layout # Inspect nodes with missing coordinates

# Exclude nodes with missing coordinates
g_annotated_layout <- g_annotated_layout %>%
  tidygraph::activate(nodes) %>%
  filter(!is.na(x) & !is.na(y))

plot_kegg_graph(g_annotated_layout, id = hgnc_symbol)



g_annotated <- 
  as_tbl_graph(g_annotated)

g_annotated <- 
  g_annotated |> 
  mutate(infomap = group_infomap())



#let's calculate degree centrality 
g_annotated <- 
  g_annotated |> 
  mutate(degree = centrality_degree())

# now, let's identify the gene(s) with highest centrality per module 

df <- 
  g_annotated |> 
  as_tibble() |> 
  group_by(infomap) |> 
  filter(degree == max(degree)) |> 
  arrange(infomap)

print(df)

igraph::vcount(g)
igraph::vcount(g_expanded)

igraph::ecount(g)
igraph::ecount(g_expanded)

igraph::degree(g)
igraph::degree(g_expanded)
