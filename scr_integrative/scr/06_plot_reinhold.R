# libraries ---------------------------------------------------------------
library(tidyverse)
library(ComplexHeatmap)
library(ggrepel)

# read in the data --------------------------------------------------------
# read in the mofa object
MOFAobject <- readRDS(file = "../../out/object/new2/MOFA2_Sample_adj_top_featureScale_final_HMDB.rds")

# read in the metabolites annotation
LUT_metabol <- read_tsv("../../out/table/new2/LUT_metabolites_tot_manual.tsv")

# read in the GSEA results
df_rna <- read_tsv("../../out/table/new2/df_tables_GSEAtest_all_multiGSEA_factor1_RNA.tsv") |> 
  filter(str_detect(pathway,pattern="Glycolysis / Gluconeogenesis")) %>%
  pull(leadingEdge) %>%
  str_split(pattern = "\\|") %>%
  unlist() %>%
  data.frame(feature = .)

df_metabol <- read_tsv("../../out/table/new2/df_tables_GSEAtest_all_multiGSEA_factor1_METABOLITES.tsv") %>%
  mutate(rank = 1:nrow(.)) %>%
  filter(str_detect(pathway,pattern="Glycolysis / Gluconeogenesis")) %>%
  pull(leadingEdge) %>%
  str_split(pattern = "\\|") %>%
  unlist() %>%
  data.frame(feature = .) %>%
  # add the metabolites annotation
  left_join(LUT_metabol,by = c("feature" = "ID"))

# wringling ---------------------------------------------------------------
# get the expression values
exp_rna_wide <- get_data(MOFAobject, views="mRNA", groups="all")[[1]]$group %>%
  data.frame() %>%
  rownames_to_column("feature") %>%
  filter(feature %in% df_rna$feature) %>%
  column_to_rownames("feature")

exp_metabol_wide <- get_data(MOFAobject, views="metabolic", groups="all")[[1]]$group %>%
  data.frame() %>%
  rownames_to_column("feature") %>%
  filter(feature %in% df_metabol$feature) %>%
  left_join(LUT_metabol,by = c("feature" = "ID")) %>%
  column_to_rownames("rowname") %>%
  select(UT7A_1:UT7D_4)

# plotting ----------------------------------------------------------------
# plot volcano like per annotation
df_plot_mrna <- read_tsv("../../out/table/new2/df_tables_GSEAtest_all_multiGSEA_factor1_RNA.tsv") %>%
  mutate(color = case_when(pathway %in% c("(KEGG) Glycolysis / Gluconeogenesis")~"red",
                           T~"black")) %>%
  mutate(color = factor(color)) %>%
  mutate(pathway2 = str_remove(pathway,pattern = "\\(KEGG\\) "))

df_plot_mrna %>%   
  # shorten the label of the pathway
  mutate(pathway2 = str_remove(pathway,pattern = "(KEGG)") %>%
           str_sub(start = 1,end = 35)) %>%
  # mutate(min_log10_padj = -log10(padj)) %>%
  ggplot(aes(y = -log10(padj),x = NES,label = pathway2,col=color)) + geom_point(aes(size = size),alpha = 0.2) + facet_wrap(~dataset) +
  theme_bw()+
  theme(strip.background = element_blank(),legend.position = "none")+
  geom_text_repel(size = 2,box.padding = 0.5,segment.alpha = 0.6,max.overlaps = 10)+
  geom_text_repel(data = df_plot_mrna %>% filter(color=="red"),size = 2,box.padding = 0.5,segment.alpha = 0.6,max.overlaps = 10)+
  geom_hline(yintercept = -log10(0.05),linetype="dashed",col="gray",alpha=0.8)+
  scale_color_manual(values = levels(df_plot_mrna$color))
ggsave("../../out/image/new2/volcano_GSEA_KEGG_Glycolysis_mrna.pdf",width = 8,height = 5)

df_plot_metabol <- read_tsv("../../out/table/new2/df_tables_GSEAtest_all_multiGSEA_factor1_METABOLITES.tsv") %>%
  mutate(color = case_when(pathway %in% c("(KEGG) Glycolysis / Gluconeogenesis")~"red",
                           T~"black")) %>%
  mutate(color = factor(color)) %>%
  mutate(pathway2 = str_remove(pathway,pattern = "\\(KEGG\\) "))

df_plot_metabol %>%   
  # shorten the label of the pathway
  mutate(pathway2 = str_remove(pathway,pattern = "\\(KEGG\\)") %>%
           str_sub(start = 1,end = 35)) %>%
  # mutate(min_log10_padj = -log10(padj)) %>%
  ggplot(aes(y = -log10(padj),x = NES,label = pathway2,col=color)) + geom_point(aes(size = size),alpha = 0.2) + facet_wrap(~dataset) +
  theme_bw()+
  theme(strip.background = element_blank(),legend.position = "none")+
  geom_text_repel(size = 2,box.padding = 0.5,segment.alpha = 0.6,max.overlaps = 10)+
  # geom_text_repel(data = df_plot_metabol %>% filter(color=="red"),size = 2,box.padding = 0.5,segment.alpha = 0.6,max.overlaps = 10)+
  geom_hline(yintercept = -log10(0.05),linetype="dashed",col="gray",alpha=0.8)+
  scale_color_manual(values = levels(df_plot_metabol$color))
ggsave("../../out/image/new2/volcano_GSEA_KEGG_Glycolysis_metabol.pdf",width = 8,height = 5)

# heatmap expression of the leading edges
# order of the samples 
sample_ordered_mrna <- str_extract(colnames(exp_rna_wide),pattern = "A|B|D")

# build the annotation object 
column_ha_mrna <- HeatmapAnnotation(treat = sample_ordered_mrna,
                                    col = list(treat = c("A" = "green", "B" = "gray","D" = "black")))  
hm_rna <- Heatmap(exp_rna_wide,name = "mRNA",
                  column_title = "leading edges Glycolysis / Gluconeogenesis",
                  top_annotation = column_ha_mrna)

pdf("../../out/image/new2/heatmap_leadingEdges_glycolysis_mRNA.pdf",width = 5,height = 5)
draw(hm_rna,
     heatmap_legend_side = "left",
     annotation_legend_side = "left")
dev.off()

# update, remove column clustering
hm_rna2 <- Heatmap(exp_rna_wide,name = "mRNA",
                   column_title = "leading edges Glycolysis / Gluconeogenesis",
                   top_annotation = column_ha_mrna,cluster_columns = F)

pdf("../../out/image/new2/heatmap_leadingEdges_glycolysis_mRNA2.pdf",width = 5,height = 4)
draw(hm_rna2,
     heatmap_legend_side = "left",
     annotation_legend_side = "left")
dev.off()

sample_ordered_metabol <- str_extract(colnames(exp_metabol_wide),pattern = "A|B|D")

# build the annotation object 
column_ha_metabol <- HeatmapAnnotation(treat = sample_ordered_metabol,
                                       col = list(treat = c("A" = "green", "B" = "gray","D" = "black")))  
hm_metabol <- Heatmap(exp_metabol_wide,name = "metabolic",
                      column_title = "leading edges Glycolysis / Gluconeogenesis",
                      top_annotation = column_ha_metabol)

pdf("../../out/image/new2/heatmap_leadingEdges_glycolysis_metabol.pdf",width = 7,height = 3)
draw(hm_metabol,
     heatmap_legend_side = "left",
     annotation_legend_side = "left")
dev.off()

# update following reinhold request
hm_metabol2 <- Heatmap(exp_metabol_wide,name = "metabolic",
                       column_title = "leading edges Glycolysis / Gluconeogenesis",
                       top_annotation = column_ha_metabol,cluster_columns = F)

pdf("../../out/image/new2/heatmap_leadingEdges_glycolysis_metabol2.pdf",width = 7,height = 2.5)
draw(hm_metabol2,
     heatmap_legend_side = "left",
     annotation_legend_side = "left")
dev.off()

# correlation scatterplots genes vs metabolites
full_join(exp_metabol_wide %>%
            rownames_to_column("feature_metabol") %>%
            pivot_longer(names_to = "sample",values_to = "exp_metabol",-feature_metabol),
          exp_rna_wide %>%
            rownames_to_column("feature_mrna") %>%
            pivot_longer(names_to = "sample",values_to = "exp_mrna",-feature_mrna),by = "sample") %>%
  ggplot(aes(x=exp_metabol,y=exp_mrna)) +
  geom_point() +
  facet_grid(feature_mrna~feature_metabol)+geom_smooth(method = "lm")+
  theme_bw()+
  theme(strip.background = element_blank())
ggsave("../../out/image/new2/scatter_plot_metabolVsmrna_glycolysis.pdf",width = 10,height = 15)

# update the plot
full_join(exp_metabol_wide %>%
            rownames_to_column("feature_metabol") %>%
            pivot_longer(names_to = "sample",values_to = "exp_metabol",-feature_metabol),
          exp_rna_wide %>%
            rownames_to_column("feature_mrna") %>%
            pivot_longer(names_to = "sample",values_to = "exp_mrna",-feature_mrna),by = "sample") %>%
  filter(feature_mrna %in% c("ALDH3A2","GAPDH","LDHA","PKM","TPI1")) %>%
  ggplot(aes(x=exp_metabol,y=exp_mrna)) +
  geom_point() +
  facet_grid(feature_mrna~feature_metabol)+geom_smooth(method = "lm")+
  theme_bw(base_size = 20)+
  theme(strip.background = element_blank())
ggsave("../../out/image/new2/scatter_plot_metabolVsmrna_glycolysis2.pdf",width = 10,height = 12.5)

# privide the correlation values
library(broom)
df_nested <- full_join(exp_metabol_wide %>%
            rownames_to_column("feature_metabol") %>%
            pivot_longer(names_to = "sample",values_to = "exp_metabol",-feature_metabol),
          exp_rna_wide %>%
            rownames_to_column("feature_mrna") %>%
            pivot_longer(names_to = "sample",values_to = "exp_mrna",-feature_mrna),by = "sample") %>%
  filter(feature_mrna %in% c("ALDH3A2","GAPDH","LDHA","PKM","TPI1")) %>%
  group_by(feature_metabol,feature_mrna) %>%
  nest()

cor.test(df_nested %>%
  filter(feature_metabol == "m_2,3-Diphosphoglyceric_acid",
         feature_mrna == "ALDH3A2") %>%
  unnest() %>%
  pull(exp_metabol),
  df_nested %>%
  filter(feature_metabol == "m_2,3-Diphosphoglyceric_acid",
         feature_mrna == "ALDH3A2") %>%
  unnest() %>%
  pull(exp_mrna)) %>%
  tidy()

# df_nested %>%
#   filter(feature_metabol == "m_2,3-Diphosphoglyceric_acid",
#          feature_mrna == "ALDH3A2") %>%
#   unnest() %>%
#   summarise(cor.test(exp_metabol,exp_mrna) %>% tidy())

# run on all
df_cor_summary <- df_nested %>%
  mutate(summary_cor = map(data,function(x){
    
    df_lm <- x %>%
      summarise(cor.test(exp_metabol,exp_mrna) %>% tidy())
    
    return(df_lm)
  })) %>%
  unnest(summary_cor) %>%
  ungroup()
df_cor_summary %>%
  write_tsv("../../out/table/new2/06_summary_correlation_table.tsv")

# plot the scaled expression of malic acid glucose and pyruvic acid across conditions
id_metabol <- LUT_metabol %>%
  filter(label_id %in% c("Malic acid","Glucose","Pyruvic acid")) %>%
  pull(ID)

get_data(MOFAobject, views="metabolic", groups="all")[[1]]$group %>%
  data.frame() %>%
  rownames_to_column("feature") %>%
  filter(feature %in% id_metabol) %>%
  left_join(LUT_metabol,by = c("feature" = "ID")) %>%
  column_to_rownames("rowname") %>%
  select(UT7A_1:UT7D_4) %>%
  rownames_to_column("feature_metabol") %>%
  pivot_longer(names_to = "sample",values_to = "exp_metabol",-feature_metabol) %>%
  separate(sample,into=c("treat","rep"),sep = "_",remove = F) %>%
  ggplot(aes(x=treat,y=exp_metabol))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.2),shape=1)+
  facet_wrap(~feature_metabol)+
  theme_bw()+
  theme(strip.background = element_blank())
