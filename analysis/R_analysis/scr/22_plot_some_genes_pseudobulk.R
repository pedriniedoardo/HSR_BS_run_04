# libraries ---------------------------------------------------------------
library(tidyverse)
library(DESeq2)
library(ComplexHeatmap)
library(UpSetR)
library(gplots)

# plot genes dotplot ------------------------------------------------------
# save the filtered object
# read_tsv("../../out/table/DE_treatvsCSFctrl_pseudobulk_MG_shr.tsv") %>%
#   filter(conditionVsCSFctrl == "CSF.MS.24h_shr") %>%
#   filter(symbol %in% c("CSF1R","CTSA","CTSB","TREM2"))

data <- readRDS("../../out/object/20_ddsHTSeq_pseudobulk_MG_refCSFMS_MGsubcluster.rds")

lut <- colData(data) %>%
  data.frame()

# GOI <- c(sig_B$symbol,sig_D$symbol)
GOI <- c("TLR4","CSF1R","IL17RA","CCR1")
# GOI <- subset_genes

# check the stats
read_tsv("../../out/table/20_DE_treatvsCSFMS_pseudobulk_MG_MGsubcluster_shr.tsv") %>%
  filter(symbol %in% GOI) %>%
  filter(conditionVsCSFMS == "BASELINE_shr")

read_tsv("../../out/table/20_DE_treatvsBASELINE_pseudobulk_MG_MGsubcluster_shr.tsv") %>%
  filter(symbol %in% GOI) %>%
  filter(conditionVsBASELINE == "CSF.MS_shr")

MR <- counts(data,normalized=T)%>%
  data.frame()%>%
  rownames_to_column("symbol") %>%
  pivot_longer(names_to = "sample",values_to = "exp",-symbol)%>%
  group_by(sample)%>%
  summarise(MR = sum(exp)/10^6)

# plot the data following the methods implemented in the plotCounts funciton from DESeq2
# Normalized counts plus a pseudocount of 0.5 are shown by default.
counts(data,normalized=T)%>%
  data.frame()%>%
  rownames_to_column("symbol") %>%
  filter(symbol %in% GOI) %>%
  pivot_longer(names_to = "sample",values_to = "count",-symbol) %>%
  # add the milion reads per sample
  left_join(MR,by = "sample") %>%
  left_join(lut,by = c("sample" = "samples")) %>%
  mutate(count_norm_adj = count + 0.5)%>%
  ggplot(aes(x=treat_full,y = count_norm_adj))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha=0.6)+facet_wrap(~symbol,scales = "free")+scale_y_log10()+ theme_bw()+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA)) +
  theme(axis.text.x = element_text(angle = 45,hjust = 1))
# ggsave("../../out/image/boxplot_GOI.pdf",width = 6,height = 6)


counts(data,normalized=T)%>%
  data.frame()%>%
  rownames_to_column("symbol") %>%
  filter(symbol %in% GOI) %>%
  pivot_longer(names_to = "sample",values_to = "count",-symbol) %>%
  # add the milion reads per sample
  left_join(MR,by = "sample") %>%
  left_join(lut,by = "sample") %>%
  mutate(count_norm_adj = count + 0.5)%>%
  ggplot(aes(x=treat,y = count_norm_adj,label=clone))+
  geom_boxplot(outlier.shape = NA,alpha=0.5)+
  geom_point(position = position_jitter(width = 0.1),alpha=0.6)+facet_wrap(~symbol,scales = "free")+scale_y_log10()+ theme_bw()+
  geom_text_repel()+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))
ggsave("../../out/image/boxplot_GOI_label.pdf",width = 6,height = 6)

# -------------------------------------------------------------------------
# are they significant in the comparison?
file <- dir("../../out/table/") %>%
  str_subset(pattern = "res_") %>%
  str_subset(pattern = ".txt") %>%
  str_subset(pattern = "shr",negate = F)
file 

# load the results 
results <- lapply(paste0("../../out/table/",file),function(x){
  read_tsv(x) 
}) %>%
  setNames(str_remove_all(file,pattern = ".txt")) %>% 
  bind_rows(.id = "comparison")

results %>% 
  filter(symbol %in% GOI)

# plot volcano ------------------------------------------------------------
df_res_shr <- read_tsv("../../out/table/20_DE_treatvsBASELINE_pseudobulk_MG_MGsubcluster_shr.tsv")

#
plot_volcano_shr <- df_res_shr %>%
  # add a clor variable in case significant
  mutate(col=ifelse(((padj<0.05)&abs(log2FoldChange)>1&!is.na(symbol)),yes = 1,no = 0)) %>% 
  filter(!is.na(col)) %>% filter(conditionVsBASELINE == "CSF.MS_shr")

GOI2 <- c("IL7","LAMP3","MT2A","ARL4A","VCAM1","AUTS2","SRI","PFKP","EGR1","NMB","PTPRS","HSPD1")

plot_volcano_shr %>%
  ggplot(aes(x=log2FoldChange,y=-log(padj)))+
  # geom_point()
  geom_point(data = plot_volcano_shr[plot_volcano_shr$col==0,],aes(x=log2FoldChange,y=-log(padj),col=factor(col)),alpha=0.05)+
  geom_point(data = plot_volcano_shr[plot_volcano_shr$col==1,],aes(x=log2FoldChange,y=-log(padj),col=factor(col)),alpha=0.5)+
  geom_vline(xintercept = c(-1,1),col="red",linetype="dashed")+
  geom_hline(yintercept = (-log(0.05)),col="red",linetype="dashed")+
  scale_color_manual(values = c("black","red"))+theme(legend.position = "none")+
  # ggrepel::geom_text_repel(
  #   data = plot_volcano_shr %>% group_by(conditionVsBASELINE) %>% arrange(padj) %>% dplyr::slice(1:10),
  #   aes(label = symbol),segment.alpha=0.4) +
  ggrepel::geom_text_repel(
    data = plot_volcano_shr %>% group_by(conditionVsBASELINE) %>% arrange(padj) %>% filter(symbol %in% GOI2),
    aes(label = symbol),segment.alpha=0.4) +
  facet_wrap(~conditionVsBASELINE)+
  theme_bw()+
  theme(strip.background = element_blank())+
  theme(legend.position = "none")
#ggsave("../../out/plot/20_vulcano_plot_pseudobulk_MG_refCSFMS_MGsubcluster_shr.pdf",width = 20,height = 20)

df_tables_GSEA_all <- read_tsv("../../out/table/GSEA_REACTOME_DE_treatvsBASELINE_pseudobulk_MG_shr.tsv")
df_tables_GSEA_all %>%
  filter(str_detect(pathway,"FLAM")) %>%
  filter(dataset == "CSF.MS_shr")

df_tables_GSEA_all %>%
  filter(str_detect(pathway,"INTER")) %>%
  filter(dataset == "CSF.MS_shr")

df_tables_GSEA_all2 <- read_tsv("../../out/table/GSEA_KEGG_DE_treatvsBASELINE_pseudobulk_MG_shr.tsv")
df_tables_GSEA_all2 %>%
  filter(str_detect(pathway,"INTER")) %>%
  filter(dataset == "CSF.MS_shr")

list_enrichr_UP <- read_tsv("../../out/table/20_enrichR_DE_treatvsBASELINE_pseudobulk_MG_UP_MGsubset_shr.tsv")
list_enrichr_DOWN <- read_tsv("../../out/table/20_enrichR_DE_treatvsBASELINE_pseudobulk_MG_UP_MGsubset_shr.tsv")

list_enrichr_UP %>%
  filter(str_detect(Term,"terf")) %>%
  filter(comparison == "CSF.MS_shr") %>%
  dplyr::select(comparison,Term,Genes)
