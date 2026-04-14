# AIM ---------------------------------------------------------------------
# the aim is to plot the data after integration.
# this integration was run by skipping the seurat integration (by merging the matrices) and running Harmony

# libraries ---------------------------------------------------------------
library(harmony)
library(Seurat)
library(dplyr)
library(cowplot)
library(tidyverse)
library(ggrepel)
library(scales)
library(RColorBrewer)
library(SeuratWrappers)
library(dittoSeq)
library(clustree)

# # read in the data --------------------------------------------------------
data.combined <- readRDS("../../out/object/13_subcluster_MG.rds")
Idents(data.combined)<-"RNA_snn_res.0.4"

# plots -------------------------------------------------------------------
# define the best resolution
clustree::clustree(data.combined@meta.data[,grep("RNA_snn_res", colnames(data.combined@meta.data))],
                   prefix = "RNA_snn_res.")
ggsave("../../out/plot/UMAPCluster_tree_MGsubcluster.pdf",width = 10,height = 10)

# plot the UMAP with all the resolutions runs
id_resolution <- str_subset(colnames(data.combined@meta.data),pattern = "RNA_snn_res") %>%
  sort()

list_plot <- lapply(id_resolution,function(x){
  plot <- DimPlot(data.combined,
                  reduction = "umap",
                  group.by = x,
                  label = T,
                  raster = F)
  return(plot)
})

wrap_plots(list_plot)
ggsave("../../out/plot/UMAPCluster_resolutions_MGsubcluster.pdf",width = 25,height = 15)

# main umap
plot03 <- DimPlot(data.combined, reduction = "umap", group.by = "RNA_snn_res.0.4",label = T,raster = F)
ggsave(plot=plot03,"../../out/plot/13_UMAPCluster_MGsubcluster.pdf",width = 6,height = 5)

plot03a <- DimPlot(data.combined, reduction = "umap", group.by = "RNA_snn_res.0.4",label = T,raster = F,split.by = "ID",ncol = 3)
ggsave(plot=plot03a,"../../out/plot/13_UMAPClusterSplit_MGsubcluster.pdf",width = 13,height = 12)

# main umap cell cycle
plot04 <- DimPlot(data.combined, reduction = "umap", group.by = "Phase",raster = F)
ggsave(plot=plot04,"../../out/plot/13_UMAPPhase_MGsubcluster.pdf",width = 5,height = 4)

# split by sample
df_meta <- data.combined@meta.data %>%
  rownames_to_column("barcode")
df_UMAP <- data.combined@reductions$umap@cell.embeddings %>%
  data.frame() %>%
  rownames_to_column("barcode")

data2 <- left_join(df_UMAP,df_meta,"barcode")
data2_avg <- data2 %>% group_by(seurat_clusters) %>% dplyr::select(UMAP_1, UMAP_2) %>% summarize_all(mean)

# single plot
plot05 <- data2 %>%
  mutate(orig.ident = factor(orig.ident)) %>%
  # arrange(signature_score1) %>%
  # mutate(gene = "Ptx3") %>%
  ggplot() + 
  geom_point(aes(x=UMAP_1,y=UMAP_2,col=seurat_clusters),alpha=0.5,size=0.1)+
  geom_text_repel(data = data2_avg,aes(x = UMAP_1, y = UMAP_2,label = seurat_clusters)) +
  guides(colour = guide_legend(override.aes = list(size=5,alpha=1),ncol=2))+
  theme(strip.background = element_blank(), 
        panel.border = element_rect(colour = "black", fill = NA))+
  theme_bw()
# ggsave(plot=plot05,"../../out/plot/UMAPClusterggplot_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 6,height = 4)
# ggsave(plot=plot05,"../../out/plot/UMAPClusterggplot_harmonySkipIntegration_AllSoupX_01000_06000_15.png",width = 6,height = 4)

# # save the same with theme cowplot
# plot05_alt <- data2 %>%
#   mutate(orig.ident = factor(orig.ident)) %>%
#   # arrange(signature_score1) %>%
#   # mutate(gene = "Ptx3") %>%
#   ggplot() + 
#   geom_point(aes(x=UMAP_1,y=UMAP_2,col=seurat_clusters),alpha=0.5,size=0.1)+
#   geom_text_repel(data = data2_avg,aes(x = UMAP_1, y = UMAP_2,label = seurat_clusters)) +
#   guides(colour = guide_legend(override.aes = list(size=5,alpha=1),ncol=2))+
#   theme(strip.background = element_blank(), 
#         panel.border = element_rect(colour = "black", fill = NA))+
#   theme_cowplot()
# ggsave(plot=plot05_alt,"../../out/plot/UMAPClusterggplot2_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 6,height = 4)
# ggsave(plot=plot05_alt,"../../out/plot/UMAPClusterggplot2_harmonySkipIntegration_AllSoupX_01000_06000_15.png",width = 6,height = 4)

list_plot_technical <- lapply(c("nFeature_RNA","percent.mt","percent.ribo","percent.globin"),function(x){
  plot <- FeaturePlot(data.combined,features = x,order = T,
                      reduction = "umap",
                      raster = F) + scale_color_viridis_c(option = "turbo")
  return(plot)
})

wrap_plots(list_plot_technical)
ggsave("../../out/plot/13_UMAPCluster_technical_MGsubcluster.pdf",width = 10,height = 8)


# proportion of cell per cluster
df_summary <- df_meta %>%
  group_by(treat_full,RNA_snn_res.0.4) %>%
  summarise(n = n()) %>%
  group_by(treat_full) %>%
  mutate(tot=sum(n)) %>%
  ungroup() %>%
  mutate(prop=n/tot)
write_tsv(df_summary,"../../out/table/summary_13_MGsubcluster.tsv")

color_id <- alphabet(length(unique(df_summary$RNA_snn_res.0.4)))
# check the colors
show_col(color_id)

df_summary %>%
  ggplot() +
  geom_col(aes(x=treat_full,y=prop,fill=RNA_snn_res.0.4))+theme_cowplot()+
  theme(axis.text.x = element_text(hjust = 1,angle = 90)) +
  scale_fill_manual(values = unname(color_id))
ggsave("../../out/plot/13_Barplot_summary_MGsubcluster.pdf",width = 7,height = 6)

df_summary2 <- df_meta %>%
  group_by(id_donor_sample,treat_full,RNA_snn_res.0.4) %>%
  summarise(n = n()) %>%
  group_by(id_donor_sample) %>%
  mutate(tot=sum(n)) %>%
  ungroup() %>%
  mutate(prop=n/tot)
write_tsv(df_summary2,"../../out/table/summary_13_MGsubcluster_sample.tsv")

color_id2 <- alphabet(length(unique(df_summary2$RNA_snn_res.0.4)))
# check the colors
show_col(color_id2)

df_summary2 %>%
  ggplot() +
  geom_col(aes(x=id_donor_sample,y=prop,fill=RNA_snn_res.0.4))+theme_cowplot()+
  theme(axis.text.x = element_text(hjust = 1,angle = 90)) +
  scale_fill_manual(values = unname(color_id2))
ggsave("../../out/plot/13_Barplot_summary_MGsubcluster_sample.pdf",width = 15,height = 6)

# render the same plot as an heatmap
sample_prop_wide <- df_summary %>%
  # scale by rows
  group_by(RNA_snn_res.0.4) %>%
  mutate(zscore = (prop-mean(prop))/sd(prop)) %>%
  # make it long
  dplyr::select(treat_full,RNA_snn_res.0.4,zscore) %>%
  pivot_wider(names_from = treat_full,values_from = zscore,values_fill = 0) %>%
  column_to_rownames("RNA_snn_res.0.4")

rowSums(sample_prop_wide)
colSums(sample_prop_wide)

# plot the data as heatmap
meta_sample_prop <- data.frame(colname = colnames(sample_prop_wide)) %>%
  left_join(df_meta %>%
              group_by(treat_full) %>%
              summarise(),by=c("colname" = "treat_full"))

# give a color to the treatments
color_id3 <- alphabet(length(unique(meta_sample_prop$colname)))
# check the colors
show_col(color_id3)
names(color_id3) <- unique(meta_sample_prop$colname)

column_meta_sample_prop <- HeatmapAnnotation(treat = meta_sample_prop$colname,
                                             # location = meta_sample_prop$location,
                                             # diagnosis = meta_sample_prop$diagnosis,
                                             col = list(treat = color_id3))

ht2_shr_MG2 <- Heatmap(sample_prop_wide, show_column_names = T,raster_by_magick = T,show_row_dend = F, use_raster = T,
                       name = "zscore \nprop_cell_type \nscale cluster",
                       column_title = "sample",
                       # col = viridis::viridis(option = "turbo",n = 10),
                       
                       # row_names_gp = gpar(fontsize = 3),
                       top_annotation = column_meta_sample_prop,show_row_names = T
                       # cluster_rows = F,
                       # right_annotation = row_ha,
                       # row_split = rep(c(1,2,3,4),c(2,3,4,7))
                       
)
pdf("../../out/plot/13_HeatmapCluster_summary_MGsubcluster.pdf",width = 8,height = 6)
draw(ht2_shr_MG2,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(30,2,2, 2), "mm"))
dev.off()

# Identify conserved cell type markers ------------------------------------
# data
DefaultAssay(data.combined) <- "RNA"
# notice that in this case the data object of the RNA slot is already filled with the normalzied data, therefore in this case (following the Normalize workfloe for the integration) there is no need to run the NormalizeData on the RNA slot of the integrated object
# sobj_total_h@assays$RNA@data[20:50,1:10]
# dim(sobj_total_h@assays$RNA@data)
# 
# # scale the data see the note on evernote on why this can be done also at this point. this is needed because the scale.data is empty
# sobj_total_h@assays$RNA@scale.data
# all.genes <- rownames(sobj_total_h)
# sobj_total_h <- ScaleData(sobj_total_h,vars.to.regress = c("percent.mt","nCount_RNA","S.Score","G2M.Score"))
# # confirm now the slot is loaded
# sobj_total_h@assays$RNA@scale.data[1:10,1:10]

# find markers for every cluster compared to all remaining cells, report only the positive
# ones
Idents(data.combined) <- "RNA_snn_res.0.4"

sobj_total_h.markers <- RunPrestoAll(data.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
# save the table of all markers
sobj_total_h.markers %>%
  write_tsv("../../out/table/13_FindAllMarkers_MGsubcluster.tsv")

# sobj_total_h.markers <- read_tsv("../../out/table/FindAllMarkers_harmonySkipIntegration_AllSoupX_01000_06000_15.tsv")

# save the top 100
sobj_total_h.markers %>%
  group_by(cluster) %>%
  dplyr::slice(1:100) %>%
  write_tsv("../../out/table/13_FindAllMarkers_MGsubcluster_top100.tsv")

# try plotting the top markers
top_specific_markers <- sobj_total_h.markers %>%
  # filter ribosomal and mt genes
  filter(str_detect(gene,pattern = "^MT-",negate=T)) %>%
  filter(str_detect(gene,pattern = "^RP[SL][[:digit:]]|^RPLP[[:digit:]]|^RPSA",negate=T)) %>%
  filter(str_detect(gene,pattern = "^HB[^(P)]",negate=T)) %>%
  group_by(cluster) %>%
  top_n(3, avg_log2FC)

# And generate e.g. a dotplot:
dittoSeq::dittoDotPlot(data.combined,
                       vars = unique(top_specific_markers$gene), 
                       group.by = "seurat_clusters")+scale_color_viridis_c(option = "turbo",name="relative \nexpression")

shortlist_features_list_long2 <- list(
  IMMUNE = c("LYVE1","CD163","MRC1","LINGO1","HSPA1A","MOBP","CD22","CD83","HIF1A","VEGFA","SOD1","TREM2","CX3CR1","P2RY12","C3","CSF1R", "CD74", "RUNX1","C1QB","PTPRC"),
  B_CELLS = c("IGHG1", "CD38"),
  T_CELLS =  c("SKAP1", "CD8A", "CD2"),
  OLIGOLINEAGE = c("PLP1","MOG","PPP1R16B","TNS3","HMGB1","CD81","B2M","C1QL1","HLA-A","HLA-C","NLGN4X","OLIG1","OLIG2","CSPG4", "PDGFRA", "SOX6", "SOX10", "MBP","MAG"),
  ASTRO = c("AQP4", "GFAP", "CD44", "AQP1", "VIM","APOE", "VCAN", "STAT3", "ABCA1", "TNC", "SDC4","SLC1A2","S100B"),
  NEURONS = c("GAD2", "PVALB", "SV2C", "VIP", "TLE4", "CUX2", "THY1", "SLC17A7", "NRGN", "SATB2", "RORB", "SST", "STX1A", "STX1B", "SYP", "TH", "NEFL","SYT1"),
  ENDO = c("VWF","CDH5","TEK","PECAM1","FLT1","KDR","NOS3","MCAM","MMRN1","CLDN5","BMX","ANGPT2","GJA4","TIE1","ROBO4","ECSCR"),
  PERICYTE = c("PDGFRB","DES","ACTA2","ANPEP","RGS5","ABCC9","KCNJ8","CD248","DLK1","NT5E","ANGPT1"),
  SCHWANN = c("PMP22","MPZ","PRX"),
  EPENDYMA = c("CFAP299","DNAH7","DNAH9"),
  STROMAL = c("LAMA2","RBMS3","CEMIP","GPC6")
)

# # make a shortlist of the markers
# shortlist_features_list_short <- list(
#   IMMUNE = c("CX3CR1","P2RY12","C3","CSF1R", "CD74","C1QB"),
#   B_CELLS = c("IGHG1", "CD38"),
#   T_CELLS =  c("SKAP1", "CD8A", "CD2"),
#   OLIGO = c("MOG","MBP","MAG"),
#   OPC = c("NLGN4X","OLIG1","OLIG2"),
#   ASTRO = c("AQP4", "GFAP", "CD44", "AQP1"),
#   NEURONS = c("CUX2","SYP", "NEFL","SYT1"),
#   VAS = c("VWF","FLT1","CLDN5","PDGFRB"),
#   SCHWANN = c("PMP22","MPZ","PRX"),
#   EPENDYMA = c("CFAP299","DNAH7","DNAH9"),
#   STROMAL = c("LAMA2","RBMS3","CEMIP","GPC6")
# )

# plot the shortlisted feature per cluster
# notice that this is done only on the subset of the young (control) cells
test_long01 <- DotPlot(data.combined,
                       features = shortlist_features_list_long2,
                       dot.scale = 8,
                       cluster.idents = T,
                       group.by = "RNA_snn_res.0.4") +
  RotatedAxis() +
  labs(title = "RNA_snn_res.0.4")+
  theme(strip.text = element_text(angle = 90))
ggsave(plot=test_long01,"../../out/plot/manualClean/DotplotLong_harmonySkipIntegration_AllSoupX_00500_07000_05_res0.1.pdf",width = 30,height = 6)

