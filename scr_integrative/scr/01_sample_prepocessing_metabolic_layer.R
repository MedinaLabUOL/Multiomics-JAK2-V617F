# python version ----------------------------------------------------------
Sys.setenv(RETICULATE_PYTHON = "/home/edo/micromamba/envs/env_MOFA/bin/python")
library(reticulate)
reticulate::use_condaenv(condaenv = "/home/edo/micromamba/envs/env_MOFA")

py_config()

# 1Introduction -----------------------------------------------------------
# This vignette show how to use MOFA+ on the bulk multi-omics data set that was used in the first publication of MOFA and the original vignette of the MOFA package.

# Briefly, the data consists of four omics including DNA methylation, RNA-seq, somatic mutations and drug response data from blood for N=200 patients with Chronic Lymphocytic Leukemia (CLL). The data set is explained in detail in this article and is publicly available here

# 2Load libraries and data ------------------------------------------------
library(MOFA2)
library(MOFAdata)
library(data.table)
library(ggplot2)
library(tidyverse)
library(Seurat)

# read in the data --------------------------------------------------------
# wrangling of the raw data. This is taken from Dimitrios
# test <- read_csv("../../data/metabolic/new2/UT7_ABD_checked_100324_fix.csv") %>%
#   filter(!is.na(Compound)) %>%
#   dplyr::select(!contains("QC")) %>%
#   # remove the C samples
#   dplyr::select(!contains("UT7C")) %>%
#   # do not keep the sample 5 and 6
#   dplyr::select(!contains(c("_5","_6"))) %>%
#   mutate(Compound = str_replace_all(Compound,pattern = "\\s+",replacement = "_")) %>%
#   dplyr::filter(str_detect(Compound,pattern = "m/z",negate = T)) %>%
#   column_to_rownames("Compound") %>%
#   # log and add a fake count to avoid Inf
#   log1p() %>%
#   rownames_to_column("metabolites")
# write_tsv(test,"../../out/table/new2/metabolites_preprocess.tsv")

# read in the preprocessed data
df_metabolites <- read_tsv("../../out/table/new2/metabolites_preprocess.tsv") %>% 
  # fix the metabolites name
  mutate(metabolites = paste0("m_",metabolites))

# # read in the total metadata
# LUT_sample <- read_tsv("data/metabolomic/cellratio_preprocess.tsv")

# wrangling ---------------------------------------------------------------
# extract the meta from the table and wrangle the table
df_meta <- data.frame(sample = colnames(df_metabolites)[-1]) %>% 
  mutate(treat = str_extract(sample,pattern = "A|B|D")) %>% 
  mutate(replicate = str_extract(sample,pattern = "1|2|3|4")) %>%
  # from the bulk data analysis there seems to be  a batch between replicate 2 and 4 vs batch 1 and 3
  mutate(batch = case_when(replicate %in% c(1,3)~"batch_odd",
                           T~"batch_even"))

# save the meta of the metabolomic data
df_meta %>% 
  write_tsv("../../out/table/new2/df_meta.tsv")

# the table should be a matrix, with samples in the column and metabolites in the townames
df_metabolites_fix <- df_metabolites

# check the distribution of the samples (impute log value)
# boxplot(df_metabolites_fix[,-1])
df_metabolites_fix %>% 
  data.frame() %>% 
  # rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "exp",-metabolites) %>%
  ggplot(aes(x=sample,y=exp))+geom_boxplot()+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))

# skip sample normalization -----------------------------------------------
# after chatting with Giulia she recommended skipping the normalization per sample.
# df_metabolites_scale <- scale(df_metabolites_fix %>% column_to_rownames("metabolites"), center=T, scale=T)
# dim(df_metabolites_scale)

# check the distribution of the features
# distribution of avg metabolites expression per metabolites
# hist(apply(df_metabolites_fix[,-1],MARGIN = 1,FUN = mean))
df_metabolites_fix %>% 
  # data.frame() %>% 
  # rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "exp",-metabolites) %>% 
  group_by(metabolites) %>% 
  summarise(avg = mean(exp)) %>% 
  ggplot(aes(x=avg))+geom_histogram()+theme_bw()

# distribution of sd metabolites expression per metabolites
# hist(apply(df_metabolites_fix[,-1],MARGIN = 1,FUN = sd))
df_metabolites_fix %>% 
  # data.frame() %>% 
  # rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "exp",-metabolites) %>% 
  group_by(metabolites) %>% 
  summarise(sd = sd(exp)) %>% 
  ggplot(aes(x=sd))+geom_histogram()+theme_bw()

# distribution of avg metabolites expression per sample
# hist(apply(df_metabolites_fix[,-1],MARGIN = 2,FUN = mean))
df_metabolites_fix %>% 
  # data.frame() %>% 
  # rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-metabolites) %>% 
  group_by(sample) %>% 
  summarise(avg = mean(zscore)) %>% 
  ggplot(aes(x=avg))+geom_histogram()+theme_bw()

# distribution of sd metabolites expression per sample
# hist(apply(df_metabolites_fix[,-1],MARGIN = 2,FUN = sd))
df_metabolites_fix %>% 
  # data.frame() %>% 
  # rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-metabolites) %>% 
  group_by(sample) %>% 
  summarise(sd = sd(zscore)) %>% 
  ggplot(aes(x=sd))+geom_histogram()+theme_bw()

# show the distribution of the expression values per sample
# boxplot(df_metabolites_fix[,-1])
df_metabolites_fix %>% 
  # data.frame() %>%
  # rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-metabolites) %>%
  ggplot(aes(x=sample,y=zscore))+geom_boxplot()+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))

# adjust for the preprocessing
df_metabolites_fix2 <- df_metabolites_fix %>% 
  column_to_rownames("metabolites")

# sample preprocessing recommended by Giulia ------------------------------
# Removing features with null variance
var <- apply(df_metabolites_fix2, 1, var); 
df_metabolites_fix_adj <-  df_metabolites_fix2[var>0,]

dim(df_metabolites_fix_adj)

# It is strongly recommended that you select highly variable features per assay before fitting the model
# For data modalities that have very different dimensionalities we suggest a stronger feature selection for the bigger views, with the aim of reducing the feature imbalance between data modalities.
# Considering the top 5000 most variable genes
var2 <- apply(df_metabolites_fix_adj, 1, var)
# names(var2) = rownames(df_metabolites_fix_adj)
sorted_var2 <- sort(var2, decreasing=T)
# pick the most variable features. for metabolites pick all of them
df_metabolites_fix_adj_top <- df_metabolites_fix_adj[names(sorted_var2[1:length(sorted_var2)]),]

# show the distribution of the filtered dataset
# boxplot(df_metabolites_fix_adj_top)
df_metabolites_fix_adj_top %>% 
  data.frame() %>%
  rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-metabolites) %>%
  ggplot(aes(x=sample,y=zscore))+geom_boxplot()+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))

# save the input table of the metabolomic data before feature normalization
write_tsv(df_metabolites_fix_adj_top %>% data.frame() %>% rownames_to_column(),file = "../../out/table/new2/df_metabolites_fix_adj_top_Giulia.tsv")

# scale the features recommended by Giulia --------------------------------
test_metabolic <- t(scale(t(df_metabolites_fix_adj_top), center=T, scale=T))
dim(test_metabolic)

# hist(apply(test_metabolic,MARGIN = 1,FUN = mean))
test_metabolic %>% 
  data.frame() %>% 
  rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-metabolites) %>% 
  group_by(metabolites) %>% 
  summarise(avg = mean(zscore)) %>% 
  ggplot(aes(x=avg))+geom_histogram()+theme_bw()

# hist(apply(test_metabolic,MARGIN = 1,FUN = sd))
test_metabolic %>% 
  data.frame() %>% 
  rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-metabolites) %>% 
  group_by(metabolites) %>% 
  summarise(sd = sd(zscore)) %>% 
  ggplot(aes(x=sd))+geom_histogram()+theme_bw()

# boxplot(test_metabolic)
test_metabolic %>% 
  data.frame() %>%
  rownames_to_column("metabolites") %>% 
  pivot_longer(names_to = "sample",values_to = "exp",-metabolites) %>%
  ggplot(aes(x=sample,y=exp))+geom_boxplot()+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))

# save the input table of the metabolomic data after feature normalization
write_tsv(test_metabolic %>% data.frame() %>% rownames_to_column(),file = "../../out/table/new2/df_metabolites_fix_adj_top_featureScale_Giulia.tsv")
