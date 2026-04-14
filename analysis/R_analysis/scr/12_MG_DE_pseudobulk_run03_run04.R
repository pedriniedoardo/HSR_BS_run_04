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
  dplyr::select(-contains("unassigned")) %>% 
  column_to_rownames("gene")
# add the label to track the run
colnames(counts_MG_run03) <- paste0(colnames(counts_MG_run03),"_run03")

counts_MG_run04 <- cts_sample_all_run04$RNA %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  # pull only the MG cells
  dplyr::select("gene",contains("MG")) %>% 
  # remove the unassigned donors
  dplyr::select(-contains("unassigned")) %>% 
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
saveRDS(design_MG,"../../out/object/design_MG_refBASELINE_run03_run04.rds")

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
pdf("../../out/plot/heatmap_SampleCluster_pseudobulk_MG_refBASELINE_run03_run04.pdf",width = 20,height = 12)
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

# fix the colors
color_id <- alphabet(length(unique(plot_vsd_MG$data$treat_full)))
# check the colors
show_col(color_id)

plot_vsd_MG$data %>%
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_full,shape=run)) +
  geom_point(size =3,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  scale_colour_manual(values = unname(color_id))
ggsave("../../out/plot/PCA_pseudobulk_MG_refBASELINE_run03_run04.pdf",width = 8,height = 6)


# try to remove the batch
vds_MG_filter_batch <- vds_MG_filter

mat <- assay(vds_MG_filter)
mat_batch <- limma::removeBatchEffect(mat, vds_MG_filter$run)
assay(vds_MG_filter_batch) <- mat_batch
# plotPCA(vsd)

plot_vsd_MG_batch <- plotPCA(vds_MG_filter_batch,
                             intgroup = c("treat_full","harmonized_donor2","run")) +
  theme_bw()

plot_vsd_MG_batch$data %>%
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_full,shape=run)) +
  geom_point(size =3,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  scale_colour_manual(values = unname(color_id))
ggsave("../../out/plot/PCA_pseudobulk_MG_refBASELINE_run03_run04_removeBatch.pdf",width = 8,height = 6)
