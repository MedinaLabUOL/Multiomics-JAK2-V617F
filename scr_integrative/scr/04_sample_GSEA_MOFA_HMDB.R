# python version ----------------------------------------------------------
Sys.setenv(RETICULATE_PYTHON = "/home/edo/micromamba/envs/env_MOFA/bin/python")
library(reticulate)
reticulate::use_condaenv(condaenv = "/home/edo/micromamba/envs/env_MOFA")

py_config()

# 1Introduction -----------------------------------------------------------
# This vignette show how to use MOFA+ on the bulk multi-omics data set that was used in the first publication of MOFA and the original vignette of the MOFA package.

# Briefly, the data consists of four omics including DNA methylation, RNA-seq, somatic mutations and drug response data from blood for N=200 patients with Chronic Lymphocytic Leukemia (CLL). The data set is explained in detail in this article and is publicly available here

# 2Load libraries and data ------------------------------------------------
library(tidyverse)
library(msigdbr)
library(ggrepel)
library(MOFA2)
library(fgsea)
library(msigdbr)
library(GSEABase)
library(patchwork)

# -------------------------------------------------------------------------
# read in the MOFA object
MOFAobject <- readRDS(file = "../../out/object/new2/MOFA2_Sample_adj_top_featureScale_final_HMDB.rds")

# pull the weights
list_weights <- get_weights(MOFAobject)

# # get the expression data
# get_data(MOFAobject, views="mRNA", groups="all")
# read_tsv("../../out/table/new/df_rna_scale_adj_top_featureScale.tsv")

# use the FC dataset to create the ranked list of genes 
# Symbol or Entrez? 
test <- list_weights$mRNA %>% 
  data.frame() %>% 
  rownames_to_column("feature")

ranks <- setNames(test$Factor1, test$feature)
list_ranks_rna <- list(factor1_rna = ranks)

test2 <- list_weights$metabolic %>% 
  data.frame() %>% 
  rownames_to_column("feature")

ranks2 <- setNames(test2$Factor1, test2$feature)
list_ranks_metabolite <- list(factor1_metabolite = ranks2)

# score all the signatures in MsigDB from C2 category ---------------------
# read in the annotations matched for the different annotations
kegg_rna <- readRDS("../../out/object/kegg_t2g_multiGSEA.rds")
kegg_metabolites <- readRDS("../../out/object/kegg_t2m_multiGSEA_HMDB.rds")

# shape the annotation to be used by fgsea
pathway_rna <- kegg_rna %>% 
  data.frame() %>% 
  rownames_to_column("term") %>% 
  pivot_longer(names_to = "feature",values_to = "presence",-term) %>% 
  dplyr::filter(presence == 1) %>% 
  split(f = .$term) %>% 
  lapply(function(x){
    x %>%
      pull(feature)
  })

pathway_metabolite <- kegg_metabolites %>% 
  data.frame() %>% 
  rownames_to_column("term") %>% 
  pivot_longer(names_to = "feature",values_to = "presence",-term) %>% 
  dplyr::filter(presence == 1) %>% 
  split(f = .$term) %>% 
  lapply(function(x){
    x %>%
      pull(feature)
  })

# RUN GSEA ----------------------------------------------------------------
df_tables_GSEA_all_rna <- lapply(list_ranks_rna, function(x){
  fgsea(pathway_rna, x, minSize=5, maxSize=500)  
}) %>%
  bind_rows(.id = "dataset") %>% 
  # the ladingEdge columns has to be re-arranged in order to save the file as a table (originally is a list) 
  mutate(leadingEdge = unlist(lapply(.$leadingEdge, function(x){
    paste0(x,collapse = "|")
  }))) %>%
  arrange(padj,-abs(NES))

df_tables_GSEA_all_metabolite <- lapply(list_ranks_metabolite, function(x){
  fgsea(pathway_metabolite, x, minSize=2, maxSize=500)  
}) %>%
  bind_rows(.id = "dataset") %>% 
  # the ladingEdge columns has to be re-arranged in order to save the file as a table (originally is a list) 
  mutate(leadingEdge = unlist(lapply(.$leadingEdge, function(x){
    paste0(x,collapse = "|")
  }))) %>%
  arrange(padj,-abs(NES))

# save the whole table
df_tables_GSEA_all_rna %>%
  write_tsv("../../out/table/new2/df_tables_GSEAtest_all_multiGSEA_factor1_RNA.tsv")
# df_tables_GSEA_all_rna <- read_tsv("../../out/table/new/df_tables_GSEAtest_all_multiGSEA_factor1_RNA.tsv")

df_tables_GSEA_all_metabolite %>%
  write_tsv("../../out/table/new2/df_tables_GSEAtest_all_multiGSEA_factor1_METABOLITES.tsv")
# df_tables_GSEA_all_metabolite <- read_tsv("../../out/table/new/df_tables_GSEAtest_all_multiGSEA_factor1_METABOLITES.tsv")

# COLLAPSE REDUNDANT ------------------------------------------------------
# collapsing the similar pathways 

# split the dataset per type
list_tables_GSEA_all_rna <- split(df_tables_GSEA_all_rna,f = df_tables_GSEA_all_rna$dataset)
list_tables_GSEA_all_metabolites <- split(df_tables_GSEA_all_metabolite,f = df_tables_GSEA_all_metabolite$dataset)

names(list_tables_GSEA_all_rna)

list_collapsedPathways_rna <- lapply(names(list_tables_GSEA_all_rna),function(x){
  collapsePathways(list_tables_GSEA_all_rna[[x]], pathway_rna , list_ranks_rna[[x]])
}) %>%
  setNames(names(list_tables_GSEA_all_rna))

list_collapsedPathways_metabolite <- lapply(names(list_tables_GSEA_all_metabolites),function(x){
  collapsePathways(list_tables_GSEA_all_metabolites[[x]], pathway_metabolite , list_ranks_metabolite[[x]])
}) %>%
  setNames(names(list_tables_GSEA_all_metabolites))

# mainPathways 
list_mainPathways_rna <- pmap(list(list_tables_GSEA_all_rna,list_collapsedPathways_rna),function(x,y){
  x %>%
    dplyr::filter(pathway %in% y$mainPathways) %>%
    arrange(padj,-abs(NES)) %>%
    pull(pathway) 
})

list_mainPathways_metabolite <- pmap(list(list_tables_GSEA_all_metabolites,list_collapsedPathways_metabolite),function(x,y){
  x %>%
    dplyr::filter(pathway %in% y$mainPathways) %>%
    arrange(padj,-abs(NES)) %>%
    pull(pathway) 
})

# str(list_mainPathways)

# produce the plot 
# plotGseaTable(pathways[list_mainPathways$res_sen_final_shr],
#               list_ranks$res_sen_final_shr,
#               list_tables_GSEA_all$res_sen_final_shr, gseaParam = 0.5)

# save list of non redundant terms

# chackt the order of the names is the same
sum(!names(list_tables_GSEA_all_rna) == names(list_mainPathways_rna))

# filter only the non redundant fro each comparison
df_tables_GSEA_all_non_redundant_rna <- 
  pmap(list(list_tables_GSEA_all_rna,list_mainPathways_rna),function(x,y){
    x %>%
      dplyr::filter(pathway %in% y)
  }) %>%
  bind_rows()

df_tables_GSEA_all_non_redundant_metabolite <- 
  pmap(list(list_tables_GSEA_all_metabolites,list_mainPathways_metabolite),function(x,y){
    x %>%
      dplyr::filter(pathway %in% y)
  }) %>%
  bind_rows()

# save the table
df_tables_GSEA_all_non_redundant_rna %>%
  write_tsv(file = "../../out/table/new2/df_tables_GSEAtest_all_nonredundant_multiGSEA_factor1_RNA.tsv")

df_tables_GSEA_all_non_redundant_metabolite %>%
  write_tsv(file = "../../out/table/new2/df_tables_GSEAtest_all_nonredundant_multiGSEA_factor1_METABOLITE.tsv")

# df_tables_GSEA_all %>%
#   filter(dataset == "ENDO") %>%
#   filter(pathway %in% list_mainPathways$ENDO) %>%
#   write_tsv(file = "out/table_GSEA_non_redundant_REACTOME.tsv")

test <- df_tables_GSEA_all_non_redundant_rna %>%
  group_by(dataset) %>%
  top_n(wt = padj*(-1),n = 5)

test2 <- df_tables_GSEA_all_non_redundant_metabolite %>%
  group_by(dataset) %>%
  top_n(wt = padj*(-1),n = 5)

# test plot to show the main terms in each dataset
library(ggrepel)
df_tables_GSEA_all_non_redundant_rna %>%
  # shorten the label of the pathway
  mutate(pathway2 = str_remove(pathway,pattern = "\\(KEGG\\)") %>%
           str_sub(start = 1,end = 35)) %>%
  # mutate(min_log10_padj = -log10(padj)) %>%
  ggplot(aes(y = -log10(padj),x = NES,label = pathway2)) + geom_point(aes(size = size),alpha = 0.2) + facet_wrap(~dataset) + 
  theme_bw() + 
  theme(strip.background = element_blank()) +
  geom_text_repel(size = 2,box.padding = 0.5,segment.alpha = 0.6,max.overlaps = 10)
ggsave("../../out/image/new2/GSEAmulti_unbiased_nonredundant_KEGG_factor1_RNA.pdf",width = 20,height = 12)

df_tables_GSEA_all_non_redundant_metabolite %>%
  # shorten the label of the pathway
  mutate(pathway2 = str_remove(pathway,pattern = "\\(KEGG\\)") %>%
           str_sub(start = 1,end = 35)) %>%
  # mutate(min_log10_padj = -log10(padj)) %>%
  ggplot(aes(y = -log10(padj),x = NES,label = pathway2)) + geom_point(aes(size = size),alpha = 0.2) + facet_wrap(~dataset) +
  theme_bw() + 
  theme(strip.background = element_blank()) +
  geom_text_repel(size = 2,box.padding = 0.5,segment.alpha = 0.6,max.overlaps = 10)
ggsave("../../out/image/new2/GSEAmulti_unbiased_nonredundant_KEGG_factor1_METABOLITE.pdf",width = 20,height = 12)

# generate a scatter per tutti i plot
left_join(by = "pathway",suffix = c(".metabolite",".rna"),
          df_tables_GSEA_all_metabolite %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES),
          df_tables_GSEA_all_rna %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES)) %>%
  mutate(term2 = str_sub(pathway,start = 7,end = 37)) %>% 
  ggplot(aes(x=NES.rna,y=NES.metabolite,label=term2))+geom_point()+theme_bw()+geom_text_repel(segment.alpha=0.5)+ggtitle("multiGSEA KEGG testGSEA")+
  geom_vline(xintercept = 0,linetype = "dashed",col="gray")+
  geom_hline(yintercept = 0,linetype = "dashed",col="gray")
ggsave("../../out/image/new2/correlation_KEGG_terms_RNA_metabolic_testGSEA.pdf",width = 10,height = 10)

# add also the p value info
# generate a scatter per tutti i plot
left_join(by = "pathway",suffix = c(".metabolite",".rna"),
          df_tables_GSEA_all_metabolite %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES,padj),
          df_tables_GSEA_all_rna %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES,padj)) %>%
  mutate(term2 = str_sub(pathway,start = 7,end = 37)) %>% 
  ggplot(aes(x=NES.rna,y=NES.metabolite,label=term2))+geom_point(aes(size = -log(padj.rna),col=-log(padj.metabolite)))+theme_bw()+geom_text_repel(segment.alpha=0.5)+ggtitle("multiGSEA KEGG testGSEA")+
  geom_vline(xintercept = 0,linetype = "dashed",col="gray")+
  geom_hline(yintercept = 0,linetype = "dashed",col="gray")+scale_color_viridis_c(option = "plasma")
ggsave("../../out/image/new2/correlation_KEGG_terms_RNA_metabolic_testGSEA2.pdf",width = 10,height = 10)

# generate a scatter per tutti i plot
left_join(by = "pathway",suffix = c(".metabolite",".rna"),
          df_tables_GSEA_all_metabolite %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES,padj),
          df_tables_GSEA_all_rna %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES,padj)) %>%
  mutate(term2 = str_sub(pathway,start = 7,end = 37)) %>% 
  ggplot(aes(x=NES.rna,y=NES.metabolite,label=term2))+geom_point(aes(size = -log(padj.rna),col=-log(padj.metabolite)))+
  theme_bw(base_rect_size = 3)+
  geom_text_repel(segment.alpha=0.5)+
  ggtitle("multiGSEA KEGG testGSEA")+
  theme(axis.ticks.length = unit(2,units = "mm"),
        axis.ticks=element_line(size=1.5, linetype="solid", colour="black"))+
  geom_vline(xintercept = 0,linetype = "dashed",col="gray")+
  geom_hline(yintercept = 0,linetype = "dashed",col="gray")+scale_color_viridis_c(option = "plasma")
ggsave("../../out/image/new2/correlation_KEGG_terms_RNA_metabolic_testGSEA2.pdf",width = 9,height = 7)

# do not print the labels
left_join(by = "pathway",suffix = c(".metabolite",".rna"),
          df_tables_GSEA_all_metabolite %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES,padj),
          df_tables_GSEA_all_rna %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES,padj)) %>%
  mutate(term2 = str_sub(pathway,start = 7,end = 37)) %>% 
  ggplot(aes(x=NES.rna,y=NES.metabolite,label=term2))+geom_point(aes(size = -log(padj.rna),col=-log(padj.metabolite)))+
  theme_bw(base_rect_size = 3)+
  # geom_text_repel(segment.alpha=0.5)+
  ggtitle("multiGSEA KEGG testGSEA")+
  theme(axis.ticks.length = unit(2,units = "mm"),
        axis.ticks=element_line(size=1.5, linetype="solid", colour="black"))+
  geom_vline(xintercept = 0,linetype = "dashed",col="gray")+
  geom_hline(yintercept = 0,linetype = "dashed",col="gray")+scale_color_viridis_c(option = "plasma")
ggsave("../../out/image/new2/correlation_KEGG_terms_RNA_metabolic_testGSEA2_noLab.pdf",width = 9,height = 7)

# only the most extreme labels
df_plot1 <- left_join(by = "pathway",suffix = c(".metabolite",".rna"),
          df_tables_GSEA_all_metabolite %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES,padj),
          df_tables_GSEA_all_rna %>% 
            data.frame() %>% 
            dplyr::select(pathway,NES,padj)) %>%
  mutate(term2 = str_sub(pathway,start = 7,end = 37)) 

df_plot1 %>%
  ggplot(aes(x=NES.rna,y=NES.metabolite,label=term2))+geom_point(aes(size = -log(padj.rna),col=-log(padj.metabolite)))+
  theme_bw(base_rect_size = 3)+
  geom_text_repel(data = df_plot1 %>% mutate(quadr = case_when(NES.rna>0 & NES.metabolite>0~"qI",
                                                               NES.rna<0 & NES.metabolite>0~"qII",
                                                               NES.rna<0 & NES.metabolite<0~"qIII",
                                                               NES.rna>0 & NES.metabolite<0~"qIV")) %>%
                    mutate(dist = sqrt((NES.rna)^2 + (NES.metabolite)^2)) %>%
                    group_by(quadr) %>%
                    arrange(desc(dist)) %>%
                    dplyr::slice(1:4),aes(label=term2),segment.alpha=0.5)+
  ggtitle("multiGSEA KEGG testGSEA")+
  theme(axis.ticks.length = unit(2,units = "mm"),
        axis.ticks=element_line(size=1.5, linetype="solid", colour="black"))+
  geom_vline(xintercept = 0,linetype = "dashed",col="gray")+
  geom_hline(yintercept = 0,linetype = "dashed",col="gray")+scale_color_viridis_c(option = "plasma")
ggsave("../../out/image/new2/correlation_KEGG_terms_RNA_metabolic_testGSEA2_fewLab.pdf",width = 9,height = 7)

# PLOT PROFILE ------------------------------------------------------------ 
# library("patchwork")
# plot_pathway_rna <- lapply(list_mainPathways_rna$factor1_rna[1:9],function(x){ 
#   name <- str_sub(x,start = 1,end = -4) 
#   # pdf(file = paste0("HUVEC_BMP9_24h_",name,".pdf"),width = 3,height = 3) 
#   plotEnrichment(pathway_rna[[x]], list_ranks_rna$factor1_rna) + labs(title = name) 
# })
# 
# wrap_plots(plot_pathway_rna)
# ggsave(filename = "out/image/GSEA_plot_profile_REACTOME_res_B_vs_A_shr.pdf",width = 15,height = 10)

# plot_pathway_metabolite <- lapply(list_mainPathways_metabolite$factor1_metabolite[1:5],function(x){
#   name <- str_sub(x,start = 1,end = -4)
#   # pdf(file = paste0("HUVEC_BMP9_24h_",name,".pdf"),width = 3,height = 3)
#   plotEnrichment(pathway_metabolite[[x]], list_ranks_metabolite$factor1_metabolite) + labs(title = name)
# })
# 
# wrap_plots(plot_pathway_metabolite)
# ggsave(filename = "out/image/GSEA_plot_profile_REACTOME_res_B_vs_A_shr.pdf",width = 15,height = 10)

# # -------------------------------------------------------------------------
# # filter the stress genes
# mat <- df_tables_GSEA_all %>%
#   filter(str_detect(pathway,pattern = "STRESS|OXIDATIVE")) %>%
#   dplyr::select(dataset,pathway,NES) %>%
#   pivot_wider(names_from = dataset,values_from = NES) %>%
#   column_to_rownames("pathway")
# 
# hm <- Heatmap(mat,
#               # add annotation for the columns
#               # hide columns labels
#               # show_column_names = F,
#               # fix width of the lables
#               row_names_max_width = max_text_width(
#                 rownames(mat),
#                 gp = gpar(fontsize = 12)
#               ))
# 
# pdf(file = "out/image/heatmap_GSEA_stress_terms.pdf", width = 15, height = 4)
# draw(hm,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(2, 2, 2, 80), "mm"))
# dev.off()
# 
# # plot profile
# 
# 
# # query prof lappin -------------------------------------------------------
# # read in the table of annotation
# df_tables_GSEA_all_non_redundant <- read_tsv(file = "out/table/table_GSEA_non_redundant_REACTOME_shr.tsv")
# 
# list_INF <- df_tables_GSEA_all_non_redundant %>% 
#   split(f = .$dataset) %>% 
#   lapply(function(x){
#     x %>% 
#       filter(pathway == "REACTOME_INTERFERON_SIGNALING") %>% 
#       pull(leadingEdge) %>% 
#       str_split(pattern = "\\|") %>% 
#       unlist()
#   })
# 
# # read in the table fo DE
# file <- dir("out/table/") %>%
#   str_subset(pattern = "res_") %>%
#   str_subset(pattern = ".txt") %>%
#   str_subset(pattern = "shr",negate = F) %>% 
#   str_subset(pattern = "gatom",negate = T)
# file 
# 
# # load the results 
# results <- lapply(paste0("out/table/",file),function(x){
#   read_tsv(x) 
# }) %>%
#   setNames(str_remove_all(file,pattern = ".txt"))
# 
# # confirm the order is the same
# names(list_INF)
# names(results)
# 
# # filter and check the stats
# pmap(list(results,list_INF),function(x,y){
#   x %>% 
#     filter(symbol %in% y) %>% 
#     mutate(sig = case_when(padj<0.05 & log2FoldChange>1~"sig_up",
#                            padj<0.05 & log2FoldChange<(-1)~"sig_down",
#                            T~"non_sig")) %>% 
#     group_by(sig) %>% 
#     summarise(n = n())
# })
# # -------------------------------------------------------------------------
# # -------------------------------------------------------------------------
# # -------------------------------------------------------------------------
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# str(list_GSEA_metabolic$res.positive)
# 
# pdf("../../out/image/correlation_KEGG_terms_RNA_metabolic.pdf",width = 10,height = 10)
# left_join(list_GSEA_RNA$res.positive$set.statistics %>% 
#             data.frame() %>% 
#             rownames_to_column("term") %>% 
#             dplyr::select(1,2),
#           list_GSEA_metabolic$res.positive$set.statistics %>% 
#             data.frame() %>% 
#             rownames_to_column("term") %>% 
#             dplyr::select(1,2),by = "term",suffix = c(".RNA",".metabolite")) %>%
#   mutate(term2 = str_sub(term,start = 7,end = 37)) %>% 
#   ggplot(aes(x=Factor1.RNA, y=Factor1.metabolite,label=term2))+geom_point()+theme_bw()+geom_text_repel(segment.alpha=0.5)+ggtitle("KEGG positive")
# 
# left_join(list_GSEA_RNA$res.negative$set.statistics %>% 
#             data.frame() %>% 
#             rownames_to_column("term") %>% 
#             dplyr::select(1,2),
#           list_GSEA_metabolic$res.negative$set.statistics %>% 
#             data.frame() %>% 
#             rownames_to_column("term") %>% 
#             dplyr::select(1,2),by = "term",suffix = c(".RNA",".metabolite")) %>%
#   mutate(term2 = str_sub(term,start = 7,end = 37)) %>% 
#   ggplot(aes(x=Factor1.RNA, y=Factor1.metabolite,label=term2))+geom_point()+theme_bw()+geom_text_repel(segment.alpha=0.5)+ggtitle("KEGG negative")
# 
# left_join(list_GSEA_RNA$res.all$set.statistics %>% 
#             data.frame() %>% 
#             rownames_to_column("term") %>% 
#             dplyr::select(1,2),
#           list_GSEA_metabolic$res.all$set.statistics %>% 
#             data.frame() %>% 
#             rownames_to_column("term") %>% 
#             dplyr::select(1,2),by = "term",suffix = c(".RNA",".metabolite")) %>%
#   mutate(term2 = str_sub(term,start = 7,end = 37)) %>% 
#   ggplot(aes(x=Factor1.RNA, y=Factor1.metabolite,label=term2))+geom_point()+theme_bw()+geom_text_repel(segment.alpha=0.5)+ggtitle("KEGG all")
# dev.off()
