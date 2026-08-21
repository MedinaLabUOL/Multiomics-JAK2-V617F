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
library(DESeq2)

# read in the data --------------------------------------------------------
# read in the scaled vst data. this is taken from the regular bulk analysis
vsd <- readRDS("/media/edo/sandiskSSD/work/Belfast/project_varun/RNAseq/220227_Varun_CancerCellLines/analysis/GitHub/bulkRNAseq_CancerCellLine_Varun/out/object/vds_filter.rds")

matrix_counts_SampleNorm_scaled <- assay(vsd)

# rename the column of the sample to fix the naming
LUT <- data.frame(old_name = colnames(matrix_counts_SampleNorm_scaled)) %>% 
  mutate(treat = str_extract(old_name,pattern = "A|B|D")) %>% 
  mutate(replicate = str_extract(old_name,pattern = "1|2|3|4")) %>% 
  mutate(new_name = paste0("UT7",treat,"_",replicate))

colnames(matrix_counts_SampleNorm_scaled) <- LUT$new_name

# save the matrix as object
matrix_counts_SampleNorm_scaled %>%
  saveRDS("../../out/object/new2/mRNA_matrix_counts_Sample_norm_scaled.rds")

# save the total table
matrix_counts_SampleNorm_scaled %>%
  data.frame() %>%
  rownames_to_column("gene") %>% 
  write_tsv("../../out/table/new2/mRNA_matrix_counts_Sample_norm_scaled.tsv")

# preprocessing for MOFA --------------------------------------------------
# check the distribution of the samples (scaled data)
# boxplot(df_metabolites_fix[,-1])
matrix_counts_SampleNorm_scaled %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "exp",-gene) %>%
  ggplot(aes(x=sample,y=exp))+geom_boxplot()+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))

# df_rna_scale <- scale(matrix_counts_SampleNorm_scaled, center=T, scale=T)
df_rna_scale <- matrix_counts_SampleNorm_scaled
dim(df_rna_scale)

# check the distribution of the features
# hist(apply(df_rna_scale,MARGIN = 1,FUN = mean))
df_rna_scale %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-gene) %>% 
  group_by(gene) %>% 
  summarise(avg = mean(zscore)) %>% 
  ggplot(aes(x=avg))+geom_histogram()+theme_bw()

# hist(apply(df_rna_scale,MARGIN = 1,FUN = sd))
df_rna_scale %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-gene) %>% 
  group_by(gene) %>% 
  summarise(sd = sd(zscore)) %>% 
  ggplot(aes(x=sd))+geom_histogram()+theme_bw()

# hist(apply(df_rna_scale,MARGIN = 2,FUN = mean))
df_rna_scale %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-gene) %>% 
  group_by(sample) %>% 
  summarise(avg = mean(zscore)) %>% 
  ggplot(aes(x=avg))+geom_histogram()+theme_bw()

# hist(apply(df_rna_scale,MARGIN = 2,FUN = sd))
df_rna_scale %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-gene) %>% 
  group_by(sample) %>% 
  summarise(sd = sd(zscore)) %>% 
  ggplot(aes(x=sd))+geom_histogram()+theme_bw()

# show the distribution of the normalized values
# boxplot(df_rna_scale)
df_rna_scale %>% 
  data.frame() %>%
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-gene) %>%
  ggplot(aes(x=sample,y=zscore))+geom_boxplot()+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))

# sample preprocessing recommended by Giulia ------------------------------
# Removing features with null variance
var <- apply(df_rna_scale, 1, var); 
df_rna_scale_adj <-  df_rna_scale[var>0,]

dim(df_rna_scale)
dim(df_rna_scale_adj)

# It is strongly recommended that you select highly variable features per assay before fitting the model
# For data modalities that have very different dimensionalities we suggest a stronger feature selection for the bigger views, with the aim of reducing the feature imbalance between data modalities.
# Considering the top 5000 most variable genes
var2 <- apply(df_rna_scale_adj, 1, var)
# names(var2) = rownames(df_rna_scale_adj)
sorted_var2 <- sort(var2, decreasing=T)
# pick the most variable features. for metabolites pick all of them
df_rna_scale_adj_top <- df_rna_scale_adj[names(sorted_var2[1:5000]),]

# show the distribution of the filtered dataset
# boxplot(df_rna_scale_adj_top)
df_rna_scale_adj_top %>% 
  data.frame() %>%
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-gene) %>%
  ggplot(aes(x=sample,y=zscore))+geom_boxplot()+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))

# save the input table of the transcriptomic data before feature normalization
write_tsv(df_rna_scale_adj_top %>% data.frame() %>% rownames_to_column(),file = "../../out/table/new2/df_rna_scale_adj_top.tsv")

# scale the features recommended by Giulia --------------------------------
test_rna <- t(scale(t(df_rna_scale_adj_top), center=T, scale=T))
dim(test_rna)

# hist(apply(test_rna,MARGIN = 1,FUN = mean))
test_rna %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-gene) %>% 
  group_by(gene) %>% 
  summarise(avg = mean(zscore)) %>% 
  ggplot(aes(x=avg))+geom_histogram()+theme_bw()

# hist(apply(test_rna,MARGIN = 1,FUN = sd))
test_rna %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "zscore",-gene) %>% 
  group_by(gene) %>% 
  summarise(sd = sd(zscore)) %>% 
  ggplot(aes(x=sd))+geom_histogram()+theme_bw()

# boxplot(test_rna)
test_rna %>% 
  data.frame() %>%
  rownames_to_column("gene") %>% 
  pivot_longer(names_to = "sample",values_to = "exp",-gene) %>%
  ggplot(aes(x=sample,y=exp))+geom_boxplot()+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))

# save the input table of the metabolomic data after feature normalization
write_tsv(test_rna %>% data.frame() %>% rownames_to_column(),file = "../../out/table/new2/df_rna_scale_adj_top_featureScale.tsv")
