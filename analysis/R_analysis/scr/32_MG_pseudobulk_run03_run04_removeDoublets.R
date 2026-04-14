# AIM ---------------------------------------------------------------------
# rerun the full pseudobulk analysis with a focus on the removal of doublets
# remove the TBHP condition

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(scales)
library(ggrepel)
library(cowplot)
library(DESeq2)
library(RNAseqQC)
library(limma)
library(ashr)
library(magick)
library(UpSetR)
library(ComplexHeatmap)
library(pals)
library(scales)
library(patchwork)

# produce the table for run 04 --------------------------------------------
# read in run 04
scobj_run04 <- readRDS("../../out/object/sobj_processed_donor.rds")
DimPlot(scobj_run04,label = T,raster = T,group.by = "seurat_clusters")
DimPlot(scobj_run04,label = T,raster = T,group.by = "expertAnno.l1")
DimPlot(scobj_run04,label = T,raster = T,group.by = "treat_full")

# wrangling
# explore the full meta
scobj_run04@meta.data

# fix some of the column of the metadata to have a better separator
scobj_run04@meta.data$id_donor_sample <- str_replace_all(scobj_run04@meta.data$id_donor_sample,pattern = "_","\\.")
scobj_run04@meta.data$treat_full <- str_replace_all(scobj_run04@meta.data$treat_full,pattern = "_","\\.")
scobj_run04@meta.data$run <- "run04"

# aggregate the expression per sample per treatment, donor and cell type
cts_sample_all_run04 <- AggregateExpression(object = scobj_run04,
                                            group.by = c("id_donor_sample","harmonized_donor2","treat_full", "expertAnno.l1","run"),
                                            assays = 'RNA',
                                            slot = "counts",
                                            return.seurat = FALSE)
# remove the sc object not needed anymore
remove(scobj_run04)
gc()

# produce the table for run 04 --------------------------------------------
# read in run 03
scobj_run03 <- readRDS("/beegfs/scratch/ric.cosr/pedrini.edoardo/scRNAseq_Brainsphere_Absinta/BS_batch_2023/out/object/sobj_processed_donor.rds")
DimPlot(scobj_run03,label = T,raster = T,group.by = "seurat_clusters")
DimPlot(scobj_run03,label = T,raster = T,group.by = "expertAnno.l1")
DimPlot(scobj_run03,label = T,raster = T,group.by = "treat_full")

# wrangling
# explore the full meta
scobj_run03@meta.data

# fix some of the column of the metadata to have a better separator
scobj_run03@meta.data$run <- "run03"

# aggregate the expression per sample per treatment, donor and cell type
cts_sample_all_run03 <- AggregateExpression(object = scobj_run03,
                                            group.by = c("id_sample_short","harmonized_donor2","treat_full", "expertAnno.l1","run"),
                                            assays = 'RNA',
                                            slot = "counts",
                                            return.seurat = FALSE)

# remove the sc object not needed anymore
remove(scobj_run03)
gc()

# MG processing -----------------------------------------------------------
# focus on the immune cells
# 1. Get counts matrix
counts_MG_run03 <- cts_sample_all_run03$RNA %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  # pull only the MG cells
  dplyr::select("gene",contains("MG")) %>% 
  # remove the unassigned donors
  dplyr::select(-contains(c("unassigned","doublet","TBHP"))) %>% 
  column_to_rownames("gene")
# add the label to track the run
colnames(counts_MG_run03) <- paste0(colnames(counts_MG_run03),"_run03")

counts_MG_run04 <- cts_sample_all_run04$RNA %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  # pull only the MG cells
  dplyr::select("gene",contains("MG")) %>% 
  # remove the unassigned donors
  dplyr::select(-contains(c("unassigned","doublet"))) %>% 
  column_to_rownames("gene")
# add the label to track the run
colnames(counts_MG_run04) <- paste0(colnames(counts_MG_run04),"_run04")

# join the two tables make an inner join to so drop the non common genes
counts_MG_full <- inner_join(counts_MG_run03 %>%
                               rownames_to_column("gene"),
                             counts_MG_run04 %>%
                               rownames_to_column("gene"),by = "gene") %>%
  column_to_rownames("gene")

# compare the dimensions
dim(counts_MG_run03)
dim(counts_MG_run04)
dim(counts_MG_full)

# 2. generate sample level metadata
colData_MG_full <- data.frame(samples = colnames(counts_MG_full)) %>%
  separate(samples,into = c("id_sample","harmonized_donor2","treat_full", "expertAnno.l1","run"),remove = F,sep = "_") %>%
  mutate(treat_full = factor(treat_full) %>%
           fct_relevel("BASELINE"))

# perform DESeq2 ----------------------------------------------------------
# build the model
treat_full <- colData_MG_full$treat_full
batch <- colData_MG_full$run
design_MG <- model.matrix(~ batch + treat_full)
colnames(design_MG)[1] <- c("intercept")
# save the disign
saveRDS(design_MG,"../../out/object/32_design_MG_refBASELINE_run03_run04_DoubletsRemove.rds")

# Create DESeq2 object   
dds_MG <- DESeqDataSetFromMatrix(countData = counts_MG_full,
                                 colData = colData_MG_full,
                                 design = design_MG)

# filter
# filter at least 10 read per gene per sample
keep_MG <- edgeR::filterByExpr(counts(dds_MG), group = colData_MG_full$treat_full)
# keep_MG <- rowSums(counts(dds_MG)) >=10
dds_MG_filter <- dds_MG[keep_MG,]

dim(dds_MG)
dim(dds_MG_filter)

# scale the data
vds_MG_filter <- vst(dds_MG_filter, blind = F)

# clustering samples ------------------------------------------------------
# set seed to control random annotation colors
pdf("../../out/plot/32_heatmap_SampleCluster_pseudobulk_MG_refBASELINE_run03_run04_DoubletsRemove.pdf",width = 20,height = 12)
set.seed(26)
hm_MG <- plot_sample_clustering(vds_MG_filter,
                                anno_vars = c("treat_full","harmonized_donor2","run"),
                                distance = "euclidean")
draw(hm_MG,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(2, 2, 2, 40), "mm"))
dev.off()

# PCA ---------------------------------------------------------------------
plot_vsd_MG <- plotPCA(vds_MG_filter,
                       intgroup = c("treat_full","harmonized_donor2","run")) +
  theme_bw()

# fix the labels according to martina indication
df_plot_PCA <- plot_vsd_MG$data %>%
  mutate(treat_martina = case_when(treat_full %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat_full %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat_full %in% c("CYTOlow","cytokine") ~ "cytokine",
                                   T ~ treat_full))
# fix the colors
# set the costum colors
myColors <- alphabet(length(unique(df_plot_PCA$treat_martina)))
names(myColors) <- unique(df_plot_PCA$treat_martina)
show_col(myColors)
custom_scale_color <- scale_color_manual(values = myColors)

# df_LUT_color <- data.frame(color_id,treat_martina = unique(df_plot_PCA$treat_martina))
# 
# df_plot_PCA_full <- left_join(df_plot_PCA,df_LUT_color,by = "treat_martina")

# all sample no batch correction
p1 <- df_plot_PCA %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2]) +
  custom_scale_color +
  ggtitle("All")

# make one with only the stimuli
p2 <- df_plot_PCA %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","Fe","IgG","myelin")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  custom_scale_color +
  ggtitle("Stimuli")

# make one CSF and drugs
p3 <- df_plot_PCA %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","IgG","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.TOLE","IgG.TOLE")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  custom_scale_color +
  ggtitle("Drug")

# plot the panel
p1 + p2 + p3 + plot_annotation("No batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_DoubelRemove.pdf",width = 21,height = 6)

# try to remove the batch
vds_MG_filter_batch <- vds_MG_filter

mat <- assay(vds_MG_filter)
mat_batch <- limma::removeBatchEffect(mat, vds_MG_filter$run)
assay(vds_MG_filter_batch) <- mat_batch
# plotPCA(vsd)

plot_vsd_MG_batch <- plotPCA(vds_MG_filter_batch,
                             intgroup = c("treat_full","harmonized_donor2","run")) +
  theme_bw()

df_plot_PCA_batch <- plot_vsd_MG_batch$data %>%
  mutate(treat_martina = case_when(treat_full %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat_full %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat_full %in% c("CYTOlow","cytokine") ~ "cytokine",
                                   T ~ treat_full))

# all sample no batch correction
p11 <- df_plot_PCA_batch %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2]) +
  custom_scale_color +
  ggtitle("All")

# make one with only the stimuli
p21 <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","Fe","IgG","myelin")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  custom_scale_color +
  ggtitle("Stimuli")

# make one CSF and drugs
p31 <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","IgG","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.TOLE","IgG.TOLE")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  custom_scale_color +
  ggtitle("Drug")

# plot the panel
p11 + p21 + p31 + plot_annotation("batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_DoubelRemoveBatchCorrection.pdf",width = 21,height = 6)

# martina asked to produce another plot
pSTIMULI <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  custom_scale_color +
  ggtitle("STIMULI")

pSTIMULI_DRUG <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.TOLE")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  custom_scale_color +
  ggtitle("STIMULI AND DRUGS")

# plot the panel
pSTIMULI + pSTIMULI_DRUG + plot_annotation("batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_DoubelRemoveBatchCorrection_Martina.pdf",width = 14,height = 6)

