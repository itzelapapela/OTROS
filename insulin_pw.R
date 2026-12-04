# INSULIN PATHWAY WITH punKEGGer


# Library loading
library(punKEGGer)
library(xml2)
library(biomaRt)
library(dplyr)
library(tidygraph)
library(ggplot2)


# Step 1: Fetch KGML from KEGG using KEGGREST
  kgml_ins <- fetch_kegg_kgml("hsa04910")
  
  # (or use the KEGG API directly)
  # kgml_ins <- read_xml("https://www.kegg.jp/pathway/hsa04910")
  
  # Step 2: Get original KEGG layout (coordinates)
  mi_layout_ins <- layout_kegg(kgml_ins)

# Step 3: Build raw network (non-expanded) and extract node info
  g_ins <- combine_kegg_network(kgml_ins) # Nwtwork at KEGG entry level
  node_info_ins <- extract_kegg_nodes(kgml_ins) #Info about each KEGG

  # Visualize non-expanded network

  set.seed(123)
  
  plot(g_ins,
       layout = igraph::layout_with_fr(g_ins),
       vertex.size = 12,
       vertex.color = "#B0E2FF",
       vertex.frame.color = NA,
       vertex.label.cex = 0.5,
       vertex.label.color = "black",
       edge.arrow.size = 0.2,
       edge.color = "#CAE1FF",
       edge.width = 0.8,
       main = "Non-expanded network")

  # Separate multiple molecular identifiers in the same KEGG entry
  kegg_ids_ins <-
    node_info_ins %>%
    mutate(kegg_ids = stringr::str_split(kegg_id, "\\+ | ")) %>%
    tidyr::unnest(kegg_ids)

# Step 4: Expand group/multi-gene entries into individual genes
  g_expanded_ins <- expand_metagraph(g_ins, node_info_ins, node_types = c("gene", "compound"))


# Step 5: Create dictionary for gene annotation

  # Connect to human Ensembl genes dataset
  ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
  
  # Extract Entrez IDs from KEGG pathway
  entrez_ids_ins <- sub("hsa:", "", kegg_ids_ins$kegg_ids)
  
  # Download gene dictionary with ensembl, hgnc and entrez identifiers
  
  kegg_dict_ins <- biomaRt::getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol", "entrezgene_id"),
    filters = "entrezgene_id",
    values = entrez_ids_ins,
    mart = ensembl
  )
  
  # Adapt dictionary to punKEGGer format 
  kegg_dict_ins <- kegg_dict_ins %>%
    rename(ensembl_id = ensembl_gene_id, entrez_id = entrezgene_id) %>%
    mutate(kegg_id = paste0("hsa:", entrez_id)) %>%
    distinct() %>% # remove duplicates
    as_tibble()

# Step 6: Annotate expanded network with HGNC

  # Create dictionary linking KEGG entries to molecular identifiers
  meta_dict_ins <- create_meta_dict(node_info_ins, kegg_dict_ins) 
  
  # Add HGNC to the expanded netrork
  g_annotated_ins <- annotate_kegg_graph(g_expanded_ins, meta_dict_ins, identifiers = c("hgnc_symbol"))

# Step 7: Add layout and visualize

  g_annotated_layout_ins <- add_kegg_layout(g_annotated_ins, mi_layout_ins)

  # Identify nodes with missing KEGG coordinates
  nodes_without_layout_ins <- g_annotated_layout_ins %>%
    tidygraph::activate(nodes) %>%
    as_tibble() %>%
    filter(is.na(x) | is.na(y))
  
  # Exclude nodes with missing coordinates for visualization
  g_annotated_layout_ins <- g_annotated_layout_ins %>%
    tidygraph::activate(nodes) %>%
    filter(!is.na(x) & !is.na(y))
  
  # Visualize expanded network using original KEGG coordinates
  

  plot_kegg_graph(g_annotated_layout_ins, id = hgnc_symbol) +
    labs(title = "Expanded network", subtitle = "Insulin pathway") +
    theme_void() +
    theme(
      plot.title = element_text(size = 16, face = "bold"),
      plot.subtitle = element_text(size = 12),
      legend.position = "bottom",
      legend.text = element_text(size = 9)
    )
  
  
# -------------------------------------------
# COMPARISON BETWEEN NON-EXPANDED AND EXPANDED NETWORKS
  
  # Total number of nodes before and after expansion
  
  igraph::vcount(g_ins)
  igraph::vcount(g_expanded_ins)
  
  # Total number of edges before and after expansion
  
  igraph::ecount(g_ins) 
  igraph::ecount(g_expanded_ins)
  
  
  # Comparrisson between network before and after expansion
  
  network_comparison <- data.frame(
    network = c("Non-expanded", "Expanded"),
    nodes = c(igraph::vcount(g_ins), igraph::vcount(g_expanded_ins)),
    edges = c(igraph::ecount(g_ins), igraph::ecount(g_expanded_ins)),
    mean_degree = c(mean(igraph::degree(g_ins)), mean(igraph::degree(g_expanded_ins)))
  )
  
  
  # Calculate fold change of expendades vs non-expanded network
  
  network_comparison <- network_comparison %>%
    mutate(
      nodes_foldch = nodes / first(nodes),
      edges_foldch = edges / first(edges),
      mean_degree_foldch = mean_degree / first(mean_degree)
    )
  
  
  
  # Data frame with degree of each node in both networks
  
  degree_df <- data.frame(degree = c(igraph::degree(g_ins), igraph::degree(g_expanded_ins)),
                          network = rep(
                            c("Non-expanded", "Expanded"),
                            c(igraph::vcount(g_ins), igraph::vcount(g_expanded_ins))
                          ))
  
  # Identify compounds in expanded network
  
  igraph::V(g_expanded_ins)$name[grepl("^cpd:", igraph::V(g_expanded_ins)$name)] 
  
  
  # Identify compounds in the network used that appear in the visualization
  
  igraph::V(g_annotated_layout_ins)$name[grepl("^cpd:", igraph::V(g_annotated_layout_ins)$name)]
  
  
  # Number of total and unique edges
  
  igraph::as_data_frame(g_expanded_ins, what = "edges") %>% 
    summarise(total_edges = n(),
              unique_edges = n_distinct(from, to),
              duplicated_edges = n() - n_distinct(from, to))


# ----------------------------
# NETWORK CONNECTIVITY
  
  
  # Number of connected components
  
  components_ins <- igraph::components(g_expanded_ins, mode = "weak")
  
  
  # Size of the largest connected component
  
  max(components_ins$csize)
  
  # Relative size of the largest connected component
  
  max(components_ins$csize) / igraph::vcount(g_expanded_ins)
  
  
  # -------------------------------------------
  # COMMUNITY DETECTION
  
  # Identify communities based on nw connectivity
  
  set.seed(123)
  
  g_annotated_ins_comm <- g_annotated_ins %>%
    activate(nodes) %>%
    mutate(infomap = group_infomap())
  
  View(as.data.frame(g_annotated_ins_comm))
  
  # Number and size of communities
  g_annotated_ins_comm %>%
    as.data.frame() %>%
    count(infomap, sort = TRUE)
  
  

# ------------------------------
# DEGREE CENTRALITY
  
  # Calculate number of connections per node
  g_annotated_ins_comm <- g_annotated_ins_comm %>%
    mutate(degree = centrality_degree(mode = "all"))

  
  # Identify the nodes with highest degree centrality per community
  
  df_ins <- g_annotated_ins_comm %>%
    as_tibble() %>%
    group_by(infomap) %>%
    filter(degree == max(degree)) %>%
    arrange(infomap)
  
  print(df_ins, n = 28)

  df_ins[df_ins$degree == max(df_ins$degree), ]
  
  # Rank nodes according to degree centrality
  
  g_annotated_ins_comm %>%
    as.data.frame() %>%
    arrange(desc(degree))
  