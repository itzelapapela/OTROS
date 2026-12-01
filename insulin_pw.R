# INSULIN PATHWAY WITH punKEGGer


# Library loading
library(punKEGGer)
library(xml2)
library(biomaRt)
library(dplyr)
library(tidygraph)
library(ggplot2)


# Step 1: Fetch KGML from KEGG using KEGGREST
  kgml <- fetch_kegg_kgml("hsa04910")

  # (or use the KEGG API directly)
  # kgml <- read_xml("https://www.kegg.jp/pathway/hsa04910")

# Step 2: Get original KEGG layout (coordinates)
  mi_layout <- layout_kegg(kgml)

# Step 3: Build raw network (non-expanded) and extract node info
  g <- combine_kegg_network(kgml) # Nwtwork at KEGG entry level
  node_info <- extract_kegg_nodes(kgml) #Info about each KEGG
  
  # Visualize non-expanded network
  
  set.seed(123)
  
  plot(g,
       layout = igraph::layout_with_fr(g),
       vertex.size = 8,
       vertex.color = "#FF1493",
       vertex.frame.color = NA,
       vertex.label.cex = 0.5,
       vertex.label.color = "black",
       edge.arrow.size = 0.2,
       edge.color = "grey70",
       edge.width = 0.8,
       main = "Non-expanded network")

  # Separate multiple molecular identifiers in the same KEGG entry
  kegg_ids <-
    node_info %>%
    mutate(kegg_ids = stringr::str_split(kegg_id, "\\+ | ")) %>%
    tidyr::unnest(kegg_ids)

# Step 4: Expand group/multi-gene entries into individual genes
  g_expanded <- expand_metagraph(g, node_info, node_types = c("gene", "compound"))


# Step 5: Create dictionary for gene annotation

  # Connect to human Ensembl genes dataset
  ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

  # Extract Entrez IDs from KEGG pathway
  entrez_ids <- sub("hsa:", "", kegg_ids$kegg_ids)

  # Download gene dictionary with ensembl, hgnc and entrez identifiers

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
    distinct() %>% # remove duplicates
    as_tibble()

# Step 6: Annotate expanded network with HGNC
  
  # Create dictionary linking KEGG entries to molecular identifiers
  meta_dict <- create_meta_dict(node_info, kegg_dict) 
  
  # Add HGNC to the expanded netrork
  g_annotated <- annotate_kegg_graph(g_expanded, meta_dict, identifiers = c("hgnc_symbol"))

# Step 7: Add layout and visualize
  
  g_annotated_layout <- add_kegg_layout(g_annotated, mi_layout)

  # Identify nodes with missing KEGG coordinates
  nodes_without_layout <- g_annotated_layout %>%
    tidygraph::activate(nodes) %>%
    as_tibble() %>%
    filter(is.na(x) | is.na(y))

  # Exclude nodes with missing coordinates for visualization
  g_annotated_layout <- g_annotated_layout %>%
    tidygraph::activate(nodes) %>%
    filter(!is.na(x) & !is.na(y))

  # Visualize expanded network using original KEGG coordinates
  
  plot_kegg_graph(g_annotated_layout, id = hgnc_symbol) +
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
  g_annotated <-
    as_tbl_graph(g_annotated)
  
  # Identify communities based on nw connectivity 
  g_annotated <-
    g_annotated %>% 
    mutate(infomap = group_infomap())

  
# DEGREE CENTRALITY
  # Calculate number of connections per node
  g_annotated <-
    g_annotated %>%
    mutate(degree = centrality_degree())

  # Identify the node(s) with highest degree centrality per community 

  df <-
    g_annotated %>%
    as_tibble() %>%
    group_by(infomap) %>%
    filter(degree == max(degree)) %>%
    arrange(infomap)
  
  print(df)

  
  


