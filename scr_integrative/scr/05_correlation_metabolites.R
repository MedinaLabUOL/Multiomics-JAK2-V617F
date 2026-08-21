# libraries ---------------------------------------------------------------
library(tidyverse)
library(AnnotationDbi)
library(AnnotationHub)
library(corrplot)
library(ComplexHeatmap)
library(circlize)
library(cluster)
library(factoextra)

# correlation analysis metabolites ----------------------------------------
# pull the scaled expression values
MOFAobject <- readRDS(file = "../../out/object/new2/MOFA2_Sample_adj_top_featureScale_final.rds")

df_exp <- get_data(MOFAobject)

test <- cor(t(df_exp$metabolic$group1))
saveRDS(test,file = "../../out/object/new2/correlation_metabolites.rds")
write_tsv(test %>% 
            data.frame() %>% 
            rownames_to_column("rowname"),file = "../../out/table/new2/correlation_metabolites.tsv")

# Perform hierarchical clustering on the correlation matrix
dist_matrix <- as.dist(1 - test)  # Convert correlation matrix to distance matrix
hc_result <- hclust(dist_matrix)  # Hierarchical clustering

# -------------------------------------------------------------------------
# Determine the number of modules (clusters)
# reference: http://www.sthda.com/english/articles/29-cluster-validation-essentials/96-determiningthe-optimal-number-of-clusters-3-must-know-methods/
# Elbow method 
fviz_nbclust(test, kmeans, method = "wss") +
  # geom_vline(xintercept = 4, linetype = 2)+
  labs(subtitle = "Elbow method")

# Silhouette method
# fviz_nbclust(test, kmeans, method = "silhouette")+   labs(subtitle = "Silhouette method")

# Gap statistic # nboot = 50 to keep the function speedy.  # recommended value: nboot= 500 for your analysis. # Use verbose = FALSE to hide computing progression. 
set.seed(123)
fviz_nbclust(test, kmeans, nstart = 25,  method = "gap_stat", nboot = 50)+   labs(subtitle = "Gap statistic method")
# -------------------------------------------------------------------------
num_modules <- 8

# Cut the dendrogram to obtain modules
module_labels <- cutree(hc_result, k = num_modules)
module_labels_fix <- paste0("m_",module_labels)
# Convert module labels to colors
# module_colors <- colorRamp2(seq(min(module_labels), max(module_labels)),
#                             colors = c("red", "green", "blue"))(module_labels)

# build the annotation object 
# column_ha <- HeatmapAnnotation(treat = sample_ordered, 
#                                col = list(treat = c("VEH" = "green", "BMP9" = "gray")))  
column_ha <- HeatmapAnnotation(module = module_labels_fix)

# Create a heatmap with module assignments
hm <- Heatmap(t(test),
        name = "Correlation",
        col = colorRamp2(c(-1, 0, 1), colors = c("blue", "white", "red")),
        row_names_side = "left",
        row_names_gp = gpar(fontsize = 8),
        column_names_side = "top",
        column_names_gp = gpar(fontsize = 8),
        row_title = "Met",
        column_title = "Met",
        clustering_distance_rows = dist_matrix,
        clustering_distance_columns = dist_matrix,
        # clustering_method_rows = "none",
        # clustering_method_columns = "none",
        row_dend_reorder = FALSE,
        column_dend_reorder = FALSE,
        row_title_gp = gpar(fontsize = 10, fontface = "bold"),
        column_title_gp = gpar(fontsize = 10, fontface = "bold"),
        # row_annotation = anno_text(labels = module_labels,
        #                            col = module_colors,
        #                            fontface = "bold",
        #                            size = 8),
        # row_annotation_side = "left",
        # row_annotation_width = unit(1, "cm"),
        show_column_names = FALSE,
        show_row_names = FALSE,top_annotation = column_ha)

pdf("../../out/image/new2/05_correlation_metabolites.pdf",height = 5,width = 7)
draw(hm)
dev.off()

# read in the manual annotation
LUT_metabol <- read_tsv("../../out/table/new2/LUT_metabolites_tot_manual.tsv") %>% 
  # mutate(feature = paste0("m_",rowname))
  mutate(feature = rowname)

# pull the features belonging to the same module
df_modules <- data.frame(feature = names(module_labels),module = module_labels_fix) %>% 
  left_join(LUT_metabol,by = "feature") %>% 
  arrange(module)
# save the table with the module annotation
df_modules %>% 
  write_tsv("../../out/table/new2/05_correlation_metabolites_modules.tsv")

# -------------------------------------------------------------------------
# try to run enrichment analysis per module of metabolites
# read in the annotation
kegg_metabolites <- readRDS("../../out/object/kegg_t2m_multiGSEA_HMDB.rds")

# build the reference annotation
TERM2GENE_HMDB <- kegg_metabolites %>% 
  data.frame() %>% 
  rownames_to_column("term") %>% 
  pivot_longer(names_to = "feature",values_to = "presence",-term) %>% 
  dplyr::filter(presence == 1) 

# split the list of metabolites into modules
list_modules <- df_modules %>% 
  split(f=.$module)

df_ORA <- lapply(list_modules, function(df_module){
  res <- enricher(df_module$ID, TERM2GENE=TERM2GENE_HMDB,minGSSize = 2)
  return(summary(res))
}) %>% 
  bind_rows(.id = "module_id")

df_ORA %>%
  write_csv("../../out/table/new2/05_correlation_metabolites_modules_ORA.tsv")
