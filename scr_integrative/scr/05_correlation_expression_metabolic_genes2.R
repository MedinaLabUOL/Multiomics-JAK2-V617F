# libraries ---------------------------------------------------------------
library(tidyverse)
library(AnnotationDbi)
library(AnnotationHub)
library(corrplot)
library(ComplexHeatmap)
library(circlize)
library(cluster)
library(factoextra)
library(magick)
library(ensembldb)
library(clusterProfiler)
library(MOFA2)

# library(future)
# 
# # plan before planning
# plan()
# # change the planning
# plan("multisession", workers = 16)
# # confirm the planning
# plan()

# input -------------------------------------------------------------------
# read in the full table of scaled mrna expression
vsd <- readRDS("../../../bulkRNAseq_CancerCellLine_Varun/out/object/vds_filter.rds")
matrix_counts_SampleNorm_scaled <- assay(vsd)

# read in the scaled emtabolite expresssion
df_metabolic <- read_tsv("../../out/table/new2/df_metabolites_fix_adj_top_featureScale_Giulia.tsv") %>%
  column_to_rownames()

# wrangling ---------------------------------------------------------------
# rename the column of the sample to fix the naming
LUT <- data.frame(old_name = colnames(matrix_counts_SampleNorm_scaled)) %>% 
  mutate(treat = str_extract(old_name,pattern = "A|B|D")) %>% 
  mutate(replicate = str_extract(old_name,pattern = "1|2|3|4")) %>% 
  mutate(new_name = paste0("UT7",treat,"_",replicate))

colnames(matrix_counts_SampleNorm_scaled) <- LUT$new_name

# reorder the columns
matrix_counts_SampleNorm_scaled_reorder <- matrix_counts_SampleNorm_scaled[,c("UT7A_1","UT7A_2","UT7A_3","UT7A_4","UT7B_1","UT7B_2","UT7B_3","UT7B_4","UT7D_1","UT7D_2","UT7D_3","UT7D_4")]
test_rna <- t(scale(t(matrix_counts_SampleNorm_scaled_reorder), center=T, scale=T))

# shape the matrices before the correlation
test01 <- t(df_metabolic)
test02 <- t(test_rna)

# check the samples are ordered
sum(!rownames(test01) == rownames(test02))

test <- cor(test01,test02)
# test <- readRDS("../../out/object/new2/05_correlation_metabolites_modules_genes.rds")

dim(test)
rownames(test) %>% str_subset(pattern = "hospho")
# read in the module list of genes
# df_modules <- read_tsv("../../out/table/new2/05_correlation_metabolites_modules_genes.tsv")

# subset the matrices of interest
test_subset01 <- test[c("m_Pyruvic_acid","m_cis-Aconitic_acid","m_Glucose","m_Citric_acid","m_Mevalonic_acid-5P","m_2,3-Diphosphoglyceric_acid"),
     c("ANXA5", "CCDC50", "HLA-C", "IGF2BP3", "PRKD3", "TAP1", "TENT5A","UTRN")]

# ACO2, SDHC, G6PD, PFKM, ALDOA
test_subset02 <- test[c("m_Pyruvic_acid","m_cis-Aconitic_acid","m_Glucose","m_Citric_acid","m_Mevalonic_acid-5P","m_2,3-Diphosphoglyceric_acid"),
                      c("ACO2", "SDHC","G6PD", "PFKM", "ALDOA")]

# Against the top 12 up and 12 down regulated genes with mutation level.
GOI <- c("HLA-B", "HLA-C", "CCDC50", "SATB2", "PECAM1", "HLA-DPA1", "PAG1", "HLA-DRA", "APBB1IP", "TBXAS1", "GBP1", "H1-0", "RHEX", "AC092642.1", "TRIM29", "RHCE", "TSPAN13", "LMBRD2", "KAZN", "SLC38A8", "CDH1", "SAMD5", "SYCP1", "AFP")

test_subset03 <- test[c("m_Pyruvic_acid","m_cis-Aconitic_acid","m_Glucose","m_Citric_acid","m_Mevalonic_acid-5P","m_2,3-Diphosphoglyceric_acid"),
                      GOI]

# filter only the set of interest
# glucose, pyruvate, citric acid, cis-aconitate. Could you generate a correlation heatmap with this 4 metabolites against the top 9 genes ANXA5, CCDC50, HPK2, HLA-C, IGF2BP3, PRKD3, TAP1, TENT5A, and UTRN.

# Perform hierarchical clustering on the correlation matrix
# dist_matrix <- as.dist(1 - test)  # Convert correlation matrix to distance matrix
# hc_result <- hclust(dist_matrix)  # Hierarchical clustering

# Create a heatmap with module assignments
hm01 <- Heatmap(t(test_subset01),
              name = "Correlation",
              col = viridis::viridis(option = "turbo",n = 10),
              row_names_side = "left",
              row_names_gp = gpar(fontsize = 8),
              column_names_side = "bottom",
              column_names_gp = gpar(fontsize = 8),
              row_title = "mRNA",
              column_title = "Met",
              row_title_gp = gpar(fontsize = 10, fontface = "bold"),
              column_title_gp = gpar(fontsize = 10, fontface = "bold"),
              # row_annotation = anno_text(labels = module_labels,
              #                            col = module_colors,
              #                            fontface = "bold",
              #                            size = 8),
              # row_annotation_side = "left",
              # row_annotation_width = unit(1, "cm"),
              show_column_names = T,
              show_row_names = T)

pdf("../../out/image/new2/05_correlation_metabolites_genes_subset01.pdf",height = 4,width = 4)
draw(hm01)
dev.off()

hm02 <- Heatmap(t(test_subset02),
                name = "Correlation",
                # col = viridis::viridis(option = "turbo",n = 10),
                col = colorRamp2(c(-1, 0, 1), colors = c("blue", "white", "red")),
                row_names_side = "left",
                row_names_gp = gpar(fontsize = 8),
                column_names_side = "bottom",
                column_names_gp = gpar(fontsize = 8),
                row_title = "mRNA",
                column_title = "Met",
                row_title_gp = gpar(fontsize = 10, fontface = "bold"),
                column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                # row_annotation = anno_text(labels = module_labels,
                #                            col = module_colors,
                #                            fontface = "bold",
                #                            size = 8),
                # row_annotation_side = "left",
                # row_annotation_width = unit(1, "cm"),
                show_column_names = T,
                show_row_names = T)

pdf("../../out/image/new2/05_correlation_metabolites_genes_subset02.pdf",height = 4,width = 4)
draw(hm02)
dev.off()

hm03 <- Heatmap(t(test_subset03),
                name = "Correlation",
                # col = viridis::viridis(option = "turbo",n = 10),
                col = colorRamp2(c(-1, 0, 1), colors = c("blue", "white", "red")),
                row_names_side = "left",
                row_names_gp = gpar(fontsize = 8),
                column_names_side = "bottom",
                column_names_gp = gpar(fontsize = 8),
                row_title = "mRNA",
                column_title = "Met",
                row_title_gp = gpar(fontsize = 10, fontface = "bold"),
                column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                # row_annotation = anno_text(labels = module_labels,
                #                            col = module_colors,
                #                            fontface = "bold",
                #                            size = 8),
                # row_annotation_side = "left",
                # row_annotation_width = unit(1, "cm"),
                show_column_names = T,
                show_row_names = T)

pdf("../../out/image/new2/05_correlation_metabolites_genes_subset03.pdf",height = 8,width = 4)
draw(hm03)
dev.off()

hm04 <- Heatmap(test_subset03,
                name = "Correlation",
                # col = viridis::viridis(option = "turbo",n = 10),
                col = colorRamp2(c(-1, 0, 1), colors = c("blue", "white", "red")),
                row_names_side = "left",row_dend_side = "right",
                row_names_gp = gpar(fontsize = 16),
                column_names_side = "bottom",
                column_names_gp = gpar(fontsize = 16),
                row_title = "mRNA",
                column_title = "Met",
                row_title_gp = gpar(fontsize = 20, fontface = "bold"),
                column_title_gp = gpar(fontsize = 20, fontface = "bold"),
                # row_annotation = anno_text(labels = module_labels,
                #                            col = module_colors,
                #                            fontface = "bold",
                #                            size = 8),
                # row_annotation_side = "left",
                # row_annotation_width = unit(1, "cm"),
                show_column_names = T,
                show_row_names = T)

pdf("../../out/image/new2/05_correlation_metabolites_genes_subset03_2.pdf",height = 4,width = 12)
draw(hm04,padding = unit(c(2, 10, 2, 2), "mm"))
dev.off()
