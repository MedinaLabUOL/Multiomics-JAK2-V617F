# python version ----------------------------------------------------------
Sys.setenv(RETICULATE_PYTHON = "/home/edo/micromamba/envs/env_MOFA/bin/python")
library(reticulate)
reticulate::use_condaenv(condaenv = "/home/edo/micromamba/envs/env_MOFA")

py_config()

# 1Introduction -----------------------------------------------------------
# This vignette show how to use MOFA+ on the bulk multi-omics data set that was used in the first publication of MOFA and the original vignette of the MOFA package.

# Briefly, the data consists of four omics including DNA methylation, RNA-seq, somatic mutations and drug response data from blood for N=200 patients with Chronic Lymphocytic Leukemia (CLL). The data set is explained in detail in this article and is publicly available here

# libraries ---------------------------------------------------------------
library(tidyverse)
library(MOFA2)
library(pathview)
library(AnnotationDbi) 
library(AnnotationHub)
library(metaboliteIDmapping)

# read in the data --------------------------------------------------------
# read in the compounds IDs from all the comparisons
# file_id <- dir("../../data/metabolic/") %>%
#   str_subset(pattern = "res_")
# 
# LUT_metabolites <- lapply(file_id,function(x){
#   read_csv(paste0("../../data/metabolic/",x)) %>%
#     # pull only the data of interest
#     dplyr::select(ID,label,KEGG_ID) %>%
#     # fix the format of the labels to match the one used in the dataset
#     mutate(label = str_replace_all(label,pattern = "\\s+",replacement = "_"))
# }) %>%
#   bind_rows() %>%
#   group_by(ID,label,KEGG_ID) %>%
#   summarise() %>% 
#   mutate(label2 = paste0("m_",label))
LUT_metabolites <- read_csv("../../data/metabolic/new2/LUT_metabolites.csv") %>%
  mutate(label = paste0("m_",str_replace_all(label_id,pattern = "\\s+",replacement = "_")))
  
# load the table of metabolites measured
df_metabolites <- read_tsv("../../out/table/new2/df_metabolites_fix_adj_top_featureScale_Giulia.tsv") %>%
  dplyr::select(rowname)

LUT_metabolites_tot <- left_join(df_metabolites,LUT_metabolites,c("rowname"="label")) %>%
  # filter(is.na(ID))
  arrange(ID)

# save the table for manual annotation of the missing genes
write_tsv(LUT_metabolites_tot,file = "../../out/table/new2/LUT_metabolites_tot.tsv")

# save the table and attempt a manual annotation
df_missing <- LUT_metabolites_tot %>% 
  filter(is.na(ID))

# in this case there is no missing
# save the table for manual annotation of the missing genes
write_tsv(LUT_metabolites_tot,file = "../../out/table/new2/LUT_metabolites_tot_manual.tsv")

# read in the manual annotation
LUT_metabol <- read_tsv("../../out/table/new2/LUT_metabolites_tot_manual.tsv")

# read in the pathway annotation build from dimitros
ref_path_annotation <- read_tsv("../../data/path_metadata.tsv")

# how many metabolites are matching
# left_join(ref_path_annotation %>% 
#             dplyr::select(biochemical,super_pathway,sub_pathway,kegg,group_hmdb) %>% 
#             dplyr::filter(!is.na()),
#           LUT_metabol,by = c("group_hmdb" = "ID"))
