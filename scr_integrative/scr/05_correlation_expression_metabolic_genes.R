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

# read in the data --------------------------------------------------------
# read in the list of metabolic genes
df <- read_csv("../../data/Metscape Metabolic enzyme list.csv")

# rename the columns
df_test <- df %>% 
  dplyr::rename(entrez = `Entrez ID Metabolic Genes/Enzymes Metscape`,
                kegg_enzyme_id = `KEGG Enzyme  code`)

# conver the gene names to gene symbols to pull the data from the MOFA object
ah <- AnnotationHub()
#query the database to identify the version of interest
query(ah, pattern = c("Homo Sapiens", "EnsDb"))

# copy the specific code ofr the database of interest
edb <- ah[["AH109606"]]
columns(edb)

# use the mapids function to pull the annotation of interest
df_tot <- 
  df_test %>%
  mutate(entrez = as.character(entrez)) %>% 
  mutate(biotype = mapIds(edb,
                          keys = entrez,
                          column = c("GENEBIOTYPE"),
                          keytype = "ENTREZID",
                          multiVals = "first")
         ) %>%
  mutate(symbol = mapIds(edb,
                         keys = entrez,
                         column = c("SYMBOL"),
                         keytype = "ENTREZID",
                         multiVals = "first")) %>%
  mutate(ensembl = mapIds(edb,
                         keys = entrez,
                         column = c("GENEID"),
                         keytype = "ENTREZID",
                         multiVals = "first")) 

# not all the entrez ids have been converted to gene symbols check the missing ones
df_tot %>% 
  dplyr::filter(is.na(symbol)) %>% 
  print(n=40)
# I have checked some of them and the are retired gene symbols

# correlation analysis metabolites ----------------------------------------
# pull the scaled expression values
MOFAobject <- readRDS(file = "../../out/object/new2/MOFA2_Sample_adj_top_featureScale_final.rds")

df_exp <- get_data(MOFAobject)

# pull the metabolic genes from the rna dataset
df_rna <- df_exp$mRNA$group1 %>% 
  data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::filter(rowname %in% df_tot$symbol)

# pull all the metabolites
df_met <- df_exp$metabolic$group1 %>% 
  data.frame() %>% 
  rownames_to_column()

# run samsple wise correlation
test01 <- t(df_exp$metabolic$group1)
test02 <- t(df_exp$mRNA$group1)

test <- cor(test01,test02)
saveRDS(test,file = "../../out/object/new2/correlation_metabolites_genes.rds")
write_tsv(test %>% 
            data.frame() %>% 
            rownames_to_column("rowname"),file = "../../out/table/new2/correlation_metabolites_genes.tsv")

# check the resulting matrix
dim(test)
test[1:5,1:5]

# Perform hierarchical clustering on the correlation matrix
# dist_matrix <- as.dist(1 - test)  # Convert correlation matrix to distance matrix
# hc_result <- hclust(dist_matrix)  # Hierarchical clustering
dist_matrix <- dist(test)
hc_result <- hclust(dist_matrix)

# -------------------------------------------------------------------------
# Determine the number of modules (clusters)
# reference: http://www.sthda.com/english/articles/29-cluster-validation-essentials/96-determiningthe-optimal-number-of-clusters-3-must-know-methods/
# Elbow method 
fviz_nbclust(test, kmeans, method = "wss",k.max = 20) +
  # geom_vline(xintercept = 4, linetype = 2)+
  labs(subtitle = "Elbow method")

# Silhouette method
# fviz_nbclust(test, kmeans, method = "silhouette")+   labs(subtitle = "Silhouette method")

# Gap statistic # nboot = 50 to keep the function speedy.  # recommended value: nboot= 500 for your analysis. # Use verbose = FALSE to hide computing progression. 
set.seed(123)
fviz_nbclust(test, kmeans, nstart = 25,  method = "gap_stat", nboot = 20,k.max = 30)+   labs(subtitle = "Gap statistic method")
# -------------------------------------------------------------------------
num_modules <- 7

# Cut the dendrogram to obtain modules
module_labels <- cutree(hc_result, k = num_modules)
module_labels_fix <- paste0("m_",module_labels)
# Convert module labels to colors
# module_colors <- colorRamp2(seq(min(module_labels), max(module_labels)),
#                             colors = c("red", "green", "blue"))(module_labels)

# set a seed for fixing the plot
set.seed(123)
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
        row_title = "mRNA",
        column_title = "Met",
        # clustering_distance_rows = dist_matrix2,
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
        show_row_names = FALSE,
        top_annotation = column_ha)

pdf("../../out/image/new2/05_correlation_metabolites_genes.pdf",height = 5,width = 7)
draw(hm)
dev.off()

# read in the manual annotation
LUT_metabol <- read_tsv("../../out/table/new2/LUT_metabolites_tot_manual.tsv") %>% 
  mutate(feature = paste0(rowname))

# pull the features belonging to the same module
df_modules <- data.frame(feature = names(module_labels),module = module_labels_fix) %>% 
  left_join(LUT_metabol,by = "feature") %>% 
  arrange(module)

# save the table with the module annotation
df_modules %>% 
  write_tsv("../../out/table/new2/05_correlation_metabolites_modules_genes.tsv")

# save the correlation matrix
saveRDS(test,"../../out/object/new2/05_correlation_metabolites_modules_genes.rds")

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
  write_tsv("../../out/table/new2/05_correlation_metabolites_modules_genes_ORA.tsv")

# check correlation modules -----------------------------------------------
# reinhold asked to check which one is the module that contains Glucose
df_module <- read_tsv("../../out/table/new2/05_correlation_metabolites_modules_genes.tsv")
df_module %>%
  dplyr::filter(str_detect(feature,pattern = "Glucose"))

# pull all the metabolites in m_6
df_module %>%
  dplyr::filter(module == "m_6") %>%
  print(n = 100)

# pull all the correlation values per gene across metabolites and see the distribution by module
cor_mat <- readRDS(file = "../../out/object/new2/correlation_metabolites_genes.rds")

cor_mat %>%
  as.data.frame() %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(names_to = "feature",values_to = "correlation",-metabolite) %>%
  # add the module info
  left_join(df_module,by = c("metabolite" = "feature")) %>%
  filter(feature %in% c("PFKM")) %>%
  ggplot(aes(x=module,y = correlation)) +geom_boxplot(outlier.shape = NA)+geom_point(position = position_jitter(width = 0.2),shape = 1) + theme_bw()

# sistematically run this for all the genes
df_test <- cor_mat %>%
  as.data.frame() %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(names_to = "feature",values_to = "correlation",-metabolite) %>%
  # add the module info
  left_join(df_module,by = c("metabolite" = "feature")) %>%
  # test a model where the correlations are tested for m6 vs all the others modules
  mutate(test = case_when(module == "m_6" ~ "m_6",
                          module != "m_6" ~ "other")) %>%
  mutate(test = factor(test,levels = c("other","m_6")))

# test the correlation for all the genes.
library(broom)
df_test2 <- df_test %>%
  group_by(feature) %>%
  nest() %>%
  mutate(summary_lm = map(data,function(x){
    list_lm <- lm(correlation ~ test, data = x) %>% 
      summary()
    df_lm <- tidy(list_lm)
    return(df_lm)
  })) %>%
  unnest(summary_lm) %>%
  ungroup()


df_test2 %>%
  filter(term == "testm_6") %>%
  filter(estimate>-0.05,estimate<0.05)

# sample plot the correlation
cor_mat %>%
  as.data.frame() %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(names_to = "feature",values_to = "correlation",-metabolite) %>%
  # add the module info
  left_join(df_module,by = c("metabolite" = "feature")) %>%
  mutate(test = case_when(module == "m_6" ~ "m_6",
                          module != "m_6" ~ "other")) %>%
  mutate(test = factor(test,levels = c("other","m_6"))) %>%
  filter(feature %in% "CD276") %>%
  ggplot(aes(x=test,y = correlation)) +geom_boxplot(outlier.shape = NA)+geom_point(position = position_jitter(width = 0.2),shape = 1) + theme_bw()+facet_wrap(~feature,scales = "free")+theme(strip.background = element_blank())

df_test2 %>%
  filter(term == "testm_6") %>%
  # adjust the p-values
  mutate(padj = p.adjust(p.value,method = "fdr")) %>%
  mutate(sig_MinLogPvalue = sign(estimate)*(-log(p.value))) %>%
  arrange(p.value) %>%
  filter(estimate < 0)

low_corr <- df_test2 %>%
  filter(term == "testm_6") %>%
  # adjust the p-values
  mutate(padj = p.adjust(p.value,method = "fdr")) %>%
  mutate(sig_MinLogPvalue = sign(estimate)*(-log(p.value))) %>%
  arrange(sig_MinLogPvalue) %>%
  # filter(estimate < 0) %>%
  slice(1:9) %>%
  pull(feature)

cor_mat %>%
  as.data.frame() %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(names_to = "feature",values_to = "correlation",-metabolite) %>%
  # add the module info
  left_join(df_module,by = c("metabolite" = "feature")) %>%
  mutate(test = case_when(module == "m_6" ~ "m_6",
                          module != "m_6" ~ "other")) %>%
  mutate(test = factor(test,levels = c("other","m_6"))) %>%
  filter(feature %in% low_corr) %>%
  ggplot(aes(x=test,y = correlation)) +geom_boxplot(outlier.shape = NA)+geom_point(position = position_jitter(width = 0.2),shape = 1) + theme_bw()+facet_wrap(~feature,scales = "free")+theme(strip.background = element_blank())
ggsave("../../out/image/new2/05_correlation_top_low.pdf",width = 10,height = 10)

high_corr <- df_test2 %>%
  filter(term == "testm_6") %>%
  # adjust the p-values
  mutate(padj = p.adjust(p.value,method = "fdr")) %>%
  mutate(sig_MinLogPvalue = sign(estimate)*(-log(p.value))) %>%
  arrange(desc(sig_MinLogPvalue)) %>%
  # filter(estimate < 0) %>%
  slice(1:9) %>%
  pull(feature)
  
# df_test2 %>%
#   filter(term == "testm_6") %>%
#   # adjust the p-values
#   mutate(padj = p.adjust(p.value,method = "fdr")) %>%
#   arrange(padj) %>%
#   filter(estimate > 0) %>%
#   slice(1:9) %>%
#   pull(feature)

cor_mat %>%
  as.data.frame() %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(names_to = "feature",values_to = "correlation",-metabolite) %>%
  # add the module info
  left_join(df_module,by = c("metabolite" = "feature")) %>%
  mutate(test = case_when(module == "m_6" ~ "m_6",
                          module != "m_6" ~ "other")) %>%
  mutate(test = factor(test,levels = c("other","m_6"))) %>%
  filter(feature %in% high_corr) %>%
  ggplot(aes(x=test,y = correlation)) +geom_boxplot(outlier.shape = NA)+geom_point(position = position_jitter(width = 0.2),shape = 1) + theme_bw()+facet_wrap(~feature,scales = "free")+theme(strip.background = element_blank())
ggsave("../../out/image/new2/05_correlation_top_high.pdf",width = 10,height = 10)

# pull also a sample of low correlation genes
no_corr <- df_test2 %>%
  filter(term == "testm_6") %>%
  # adjust the p-values
  mutate(padj = p.adjust(p.value,method = "fdr")) %>%
  mutate(sig_MinLogPvalue = (-log(p.value))) %>%
  arrange(sig_MinLogPvalue) %>%
  # filter(estimate < 0) %>%
  slice(1:9) %>%
  pull(feature)

cor_mat %>%
  as.data.frame() %>%
  rownames_to_column("metabolite") %>%
  pivot_longer(names_to = "feature",values_to = "correlation",-metabolite) %>%
  # add the module info
  left_join(df_module,by = c("metabolite" = "feature")) %>%
  mutate(test = case_when(module == "m_6" ~ "m_6",
                          module != "m_6" ~ "other")) %>%
  mutate(test = factor(test,levels = c("other","m_6"))) %>%
  filter(feature %in% no_corr) %>%
  ggplot(aes(x=test,y = correlation)) +geom_boxplot(outlier.shape = NA)+geom_point(position = position_jitter(width = 0.2),shape = 1) + theme_bw()+facet_wrap(~feature,scales = "free")+theme(strip.background = element_blank())
ggsave("../../out/image/new2/05_correlation_no_correlation.pdf",width = 10,height = 10)

# enrichR -----------------------------------------------------------------
# Reinhold suggested to pick the top 200 genes ranked by signed log p value.
# GOI_m6_high <- df_test2 %>%
#   filter(term == "testm_6") %>%
#   # adjust the p-values
#   mutate(padj = p.adjust(p.value,method = "fdr")) %>%
#   arrange(padj) %>%
#   filter(estimate > 0) %>%
#   slice(1:200) %>%
#   pull(feature)

# GOI_m6_low <- df_test2 %>%
#   filter(term == "testm_6") %>%
#   # adjust the p-values
#   mutate(padj = p.adjust(p.value,method = "fdr")) %>%
#   arrange(padj) %>%
#   filter(estimate < 0) %>%
#   slice(1:200) %>%
#   pull(feature)

GOI_m6_high <- df_test2 %>%
  filter(term == "testm_6") %>%
  # adjust the p-values
  mutate(padj = p.adjust(p.value,method = "fdr")) %>%
  mutate(sig_MinLogPvalue = sign(estimate)*(-log(p.value))) %>%
  arrange(desc(sig_MinLogPvalue)) %>%
  # filter(estimate > 0) %>%
  slice(1:200) %>%
  pull(feature)

GOI_m6_low <- df_test2 %>%
  filter(term == "testm_6") %>%
  # adjust the p-values
  mutate(padj = p.adjust(p.value,method = "fdr")) %>%
  mutate(sig_MinLogPvalue = sign(estimate)*(-log(p.value))) %>%
  arrange(sig_MinLogPvalue) %>%
  # filter(estimate > 0) %>%
  slice(1:200) %>%
  pull(feature)

list_res_tot <- list("GOI_m6_high" = GOI_m6_high,
                     "GOI_m6_low" = GOI_m6_low)

# libraries ---------------------------------------------------------------
library(enrichR)
library(tidyverse)

# DB selection ------------------------------------------------------------
dbs <- listEnrichrDbs()
#filter fo the db of interest
dbs %>%
  filter(str_detect(libraryName,pattern = "Rea"))

dbs %>%
  filter(str_detect(libraryName,pattern = "Azim"))

dbs_db <- c("KEGG_2021_Human","MSigDB_Hallmark_2020","Reactome_Pathways_2024")

# GENE SELECTION ----------------------------------------------------------

list <- lapply(list_res_tot,function(x){
  genes <- x
  out_enrich <- enrichr(genes, dbs_db)
  #
  out_enrich %>%
    bind_rows(.id = "annotation")
}) %>%
  bind_rows(.id = "comparison")

list %>%
  write_tsv("../../out/table/new2/enrichR_out_shr_top200_corr_m6.tsv")

# For the enrichR pathway analysis, the table uploaded has over 2K entries, could you help me simplify, by splitting in 3 by comparison (BvsA, DvsA, BvsD) and then subsetting by ranking using the adj p value the top 12 pathways per comparison
list <- read_tsv("../../out/table/new2/enrichR_out_shr_top200_corr_m6.tsv")

library(scales)
list_comparison <- split(list,f = list$comparison)

pmap(list(list_comparison,names(list_comparison)),function(x,y){
  x %>%
    group_by(annotation) %>%
    arrange(P.value) %>%
    dplyr::slice(1:20) %>%
    mutate(Term = str_sub(Term,start = 1,end = 30)) %>%
    mutate(Term = fct_reorder(Term, Combined.Score,.desc = F)) %>%
    ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() + facet_wrap(~annotation,ncol = 1,scales = "free")+
    theme_bw(base_size = 20) +
    scale_color_gradientn(colors = c("red","blue"),
                          values = rescale(c(0,1)),
                          limits = c(0,0.2))+
    scale_x_continuous(expand = expansion(mult = 0.1)) + 
    scale_y_discrete(expand = expansion(mult = 0.1)) +
    theme(strip.background = element_blank())
  # scale_color_gradient(low = "red",high = "blue")
  
  ggsave(paste0("../../out/image/new2/enrichR_out_",y,"_top200.pdf"),width = 9,height = 20)
})

# run GSEA using the same ranking -----------------------------------------
library(tidyverse)
library(fgsea)
library(msigdbr)
library(GSEABase)
library(patchwork)

# pull the gene set
msigdbr_collections() %>%
  print(n=30)

gene_sets <- msigdbr(species = "Homo sapiens", category = "H")
head(gene_sets)

# format in order to be accepted by GSEA
pathways <- split(x = gene_sets$gene_symbol, f = gene_sets$gs_name)

# as rank use the log signed p value
results <- list(m6_vs_all = df_test2 %>%
                  filter(term == "testm_6") %>%
                  # adjust the p-values
                  mutate(padj = p.adjust(p.value,method = "fdr")) %>%
                  mutate(sig_MinLogPvalue = sign(estimate)*(-log(p.value))) %>%
                  arrange(desc(sig_MinLogPvalue)))
# results$m6_vs_all %>% group_by(feature) %>% summarise(n = n()) %>% arrange(desc(n))

list_ranks <- lapply(results, function(x){
  
  x <- filter(x,!is.na(feature))
  
  ranks <- setNames(x$sig_MinLogPvalue, x$feature)
  ranks
}) 
glimpse(list_ranks)


# RUN GSEA ----------------------------------------------------------------
df_tables_GSEA_all <- lapply(list_ranks, function(x){
  fgsea(pathways, x, minSize=10, maxSize=500)  
}) %>%
  bind_rows(.id = "dataset") %>% 
  # the ladingEdge columns has to be re-arranged in order to save the file as a table (originally is a list) 
  mutate(leadingEdge = unlist(lapply(.$leadingEdge, function(x){
    paste0(x,collapse = "|")
  }))) %>%
  arrange(padj,-abs(NES)) 

dim(df_tables_GSEA_all)

head(df_tables_GSEA_all,n=20) 

# save the whole table
df_tables_GSEA_all %>%
  write_tsv("../../out/table/new2/05_df_tables_GSEA_all_HALLMARK_testCorrelation.tsv")

# COLLAPSE REDUNDANT ------------------------------------------------------
# collapsing the similar pathways 

# split the dataset per type
list_tables_GSEA_all <- split(df_tables_GSEA_all,f = df_tables_GSEA_all$dataset)
names(list_tables_GSEA_all)

list_collapsedPathways <- lapply(names(list_tables_GSEA_all),function(x){
  collapsePathways(list_tables_GSEA_all[[x]], pathways, list_ranks[[x]])
}) %>%
  setNames(names(list_tables_GSEA_all))

str(list_collapsedPathways)

list_mainPathways <- pmap(list(list_tables_GSEA_all,list_collapsedPathways),function(x,y){
  x %>%
    filter(pathway %in% y$mainPathways) %>%
    arrange(padj,-abs(NES)) %>%
    pull(pathway) 
})

str(list_mainPathways)

# check the order of the names is the same
sum(!names(list_tables_GSEA_all) == names(list_mainPathways))

# filter only the non redundant fro each comparison
df_tables_GSEA_all_non_redundant <- 
  pmap(list(list_tables_GSEA_all,list_mainPathways),function(x,y){
    x %>%
      filter(pathway %in% y)
  }) %>%
  bind_rows()

# save the table
df_tables_GSEA_all_non_redundant %>%
  write_tsv(file = "../../out/table/new2/05_table_GSEA_non_redundant_HALLMARK_testCorrelation.tsv")

test <- df_tables_GSEA_all_non_redundant %>%
  group_by(dataset) %>%
  top_n(wt = padj*(-1),n = 5)

# test plot to show the main terms in each dataset
library(ggrepel)

df_tables_GSEA_all_non_redundant %>%
  # shorten the label of the pathway
  mutate(pathway2 = str_remove(pathway,pattern = "HALLMARK_") %>%
           str_sub(start = 1,end = 35)) %>%
  # mutate(min_log10_padj = -log10(padj)) %>%
  ggplot(aes(y = -log10(padj),x = NES,label = pathway2)) + geom_point(aes(size = size),alpha = 0.2) + facet_wrap(~dataset) +
  theme_bw(base_size = 20,base_line_size = 1,base_rect_size = 2) +
  theme(strip.background = element_blank()) +
  geom_text_repel(size = 4,box.padding = 0.5,segment.alpha = 0.6,max.overlaps = 6,force = 10)
ggsave("../../out/image/new2/05_GSEA_non_redundant_HALLMARK_testCorrelation.pdf",width = 8,height = 8)

df_tables_GSEA_all %>%
  # shorten the label of the pathway
  mutate(pathway2 = str_remove(pathway,pattern = "HALLMARK_") %>%
           str_sub(start = 1,end = 35)) %>%
  # mutate(min_log10_padj = -log10(padj)) %>%
  ggplot(aes(y = -log10(padj),x = NES,label = pathway2)) + geom_point(aes(size = size),alpha = 0.2) + facet_wrap(~dataset) +
  theme_bw(base_size = 20,base_line_size = 1,base_rect_size = 2) +
  theme(strip.background = element_blank()) +
  geom_text_repel(size = 4,box.padding = 0.5,segment.alpha = 0.6,max.overlaps = 6,force = 10)
ggsave("../../out/image/new2/05_GSEA_all_HALLMARK_testCorrelation.pdf",width = 8,height = 8)

# pull all the significant ones
sig_path <- df_tables_GSEA_all %>% filter(padj < 0.05) %>%
  filter(pathway %in% list_mainPathways$m6_vs_all) %>%
  pull(pathway)

list_mainPathways

plotGseaTable(pathways[sig_path], list_ranks$m6_vs_all, df_tables_GSEA_all, 
              gseaParam=0.5)

# plot the specific enrichment from the INterferon gamma
plot_pathway <- lapply(sig_path,function(x){
  name <- str_sub(x,start = 10,end = -1)
  # pdf(file = paste0("HUVEC_BMP9_24h_",name,".pdf"),width = 3,height = 3)
  plotEnrichment(pathways[[x]], list_ranks$m6_vs_all) + labs(title = name)
})
wrap_plots(plot_pathway)

