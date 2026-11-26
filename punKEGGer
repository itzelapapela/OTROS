#PUNKEGGER

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("punKEGGer")
library("punKEGGer")
library("tidyverse")ç
library("ggraph")
library("tidygraph")

#--- apoptosis ---
kgml_apoptosis <- system.file("extdata", "hsa04910.xml", package = "punKEGGer")
kgml1 <- xml2::read_xml(kgml_apoptosis)

g_apoptosis <- combine_kegg_network(kgml1)

node_info <- extract_kegg_nodes(kgml1)
dict_path <- system.file("extdata", "example_dict.hsa04210.csv", package = "punKEGGer")
kegg_dict <- read.csv(dict_path)
meta_dict <- create_meta_dict(node_info, kegg_dict)
g_exp <- expand_metagraph(g_apoptosis, node_info, node_types = "gene")
g_annot <- annotate_kegg_graph(g_exp, meta_dict, identifiers = "hgnc_symbol")
tidygraph::as_tibble(g_annot, active = "nodes") |>
  dplyr::select(name, meta_id, type, hgnc_symbol) |>
  head()

layout_tbl <- layout_kegg(kgml1)
g_layout <- add_kegg_layout(g_annot, layout_tbl)
plot_kegg_graph(g_layout, id = hgnc_symbol)


g_annot <- 
  g_annot |> 
  mutate(degree = centrality_degree())
ggraph(g_annot, layout = "fr") +
  geom_edge_link() +
  geom_node_label(aes(size = degree, 
                      label = hgnc_symbol),
                  fill = "#ffa0d0ff",
                  color = "white",
                  label.r = unit(0.15,"lines"),
                  label.padding = unit(0.25,"lines"),
                  label.size = 0.2,
                  repel = TRUE
  ) + 
  theme_void()

g_annot <- 
  as_tbl_graph(g_annot)

g_annot <- 
  g_annot |> 
  mutate(infomap = group_infomap())



#let's calculate degree centrality 
g_annot <- 
  g_annot |> 
  mutate(degree = centrality_degree())

# now, let's identify the gene(s) with highest centrality per module 

df <- 
  g_annot |> 
  as_tibble() |> 
  group_by(infomap) |> 
  filter(degree == max(degree)) |> 
  arrange(infomap)
print(df)

#---insulin---

kgml_glucose <- system.file("extdata", "map00010.xml", package = "punKEGGer")
kgml3 <- xml2::read_xml(kgml_glucose)

#ERROR 
