suppressWarnings(suppressMessages({
    library(Seurat)
    library(tidyverse)
    library(enrichplot)
    library(patchwork)
    library(dplyr)
    library(clusterProfiler)
    library(org.Mm.eg.db)
    library(argparser)
}))

color_protocol <- c("#0067AA","#FF7F00","#00A23F","#FF1F1D","#A763AC","#B45B5D","#FF8AB6","#B6B800","#01C1CC","#85D5F8","#FFC981","#C8571B","#727272","#EFC800","#8A5626","#502E91","#59A4CE","#344B2B","#FBE29D","#FDD6E6","#849C8C","#F07C6F","#000101")

theme_update(
  text = element_text(family = "Arial")
)

theme1 <- theme(
    legend.position = "right",
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 15),
    legend.key.size = unit(0.8, "cm"))

# args --
argv <- arg_parser('')
argv <- add_argument(argv, "--rds", help = "rds")
argv <- add_argument(argv, "--name", help = "name")
argv <- add_argument(argv, "--biotype_gene_stat", help = "biotype_gene_stat")
argv <- add_argument(argv, "--image_alpha", default = 0.5, help = "image_alpha")
argv <- parse_args(argv)

rds <- argv$rds
name <- argv$name
biotype_gene_stat <- argv$biotype_gene_stat
image_alpha <- argv$image_alpha

if(!dir.exists(str_glue("{name}/outs/tag"))){
    dir.create(str_glue("{name}/outs/tag"), recursive = TRUE)
}
if(!dir.exists(str_glue("{name}/outs/qc"))){
    dir.create(str_glue("{name}/outs/qc"), recursive = TRUE)
}


function_ggsave <- function(plot_name, p){
    ggsave(str_glue("{plot_name}.pdf"), plot = p)
    ggsave(str_glue("{plot_name}.png"), plot = p)
}

data_space <- readRDS(rds)

# tag plot
p <- SpatialFeaturePlot(data_space, features = "Chole", image.alpha = image_alpha) +
    theme1
function_ggsave(str_glue("{name}/outs/tag/{name}_Chole"), p)
p <- SpatialFeaturePlot(data_space, features = "LacNAc", image.alpha = image_alpha) +
    theme1
function_ggsave(str_glue("{name}/outs/tag/{name}_LacNAc"), p)

data_cancer <- subset(data_space, subset = cluster == "CancerCells")
p <- SpatialFeaturePlot(data_cancer, features = "Chole", image.alpha = image_alpha) +
    theme1
function_ggsave(str_glue("{name}/outs/tag/{name}_cancer_Chole"), p)
p <- SpatialFeaturePlot(data_cancer, features = "LacNAc", image.alpha = image_alpha) +
    theme1
function_ggsave(str_glue("{name}/outs/tag/{name}_cancer_LacNAc"), p)


# tag group plot
SpatialDimPlot(data_space, group.by = "tag_group", pt.size.factor = 1.2, cols = color_protocol) +
    labs(fill = "cluster") +
    theme1 +
    guides(fill = guide_legend(
           override.aes = list(size = 4)))

ggsave(str_glue("{name}/outs/tag/{name}_tag_group.png"), width = 11, height = 8.5, dpi = 300)
ggsave(str_glue("{name}/outs/tag/{name}_tag_group.pdf"), width = 11, height = 8.5, dpi = 300)


SpatialDimPlot(data_space, group.by = "tag_group2", pt.size.factor = 1.2, cols = color_protocol) +
    labs(fill = "cluster") +
    theme1 +
    guides(fill = guide_legend(
           override.aes = list(size = 4)))
ggsave(str_glue("{name}/outs/tag/{name}_tag_group2.png"), width = 10, height = 8, dpi = 300)
ggsave(str_glue("{name}/outs/tag/{name}_tag_group2.pdf"), width = 10, height = 8, dpi = 300)


# nCount
data_space$log2_nCount_Spatial <- log2(data_space$nCount_Spatial + 1)

p <- SpatialFeaturePlot(data_space, c("log2_nCount_Spatial")) +
    theme(plot.title = element_text(hjust=0.5)) + 
    theme1
function_ggsave(str_glue("{name}/outs/qc/{name}_featureplot_log2_nCount_Spatial"), p)


# VlnPlot
table(data_space$cluster)
cnt <- table(data_space$cluster)
all_clusters <- names(cnt)
# 给全部cluster按顺序分配颜色，颜色不够就循环
all_cols <- setNames(
  rep(color_protocol, length.out = length(all_clusters)),
  all_clusters
)

keep_types <- names(cnt)[cnt >= 2]
data_space <- subset(data_space, subset = cluster %in% keep_types)
table(data_space$cluster)

# 按keep_types顺序取出对应的颜色
vln_cols <- all_cols[keep_types]

VlnPlot(data_space, features = "Chole", group.by = "cluster", cols = vln_cols, pt.size = 0)
ggsave(str_glue("{name}/outs/tag/{name}_vlnplot_Chole.png"), width = 10, height = 5)
ggsave(str_glue("{name}/outs/tag/{name}_vlnplot_Chole.pdf"), width = 10, height = 5)

VlnPlot(data_space, features = "LacNAc", group.by = "cluster", cols = vln_cols, pt.size = 0)
ggsave(str_glue("{name}/outs/tag/{name}_vlnplo_LacNAc.png"), width = 10, height = 5)
ggsave(str_glue("{name}/outs/tag/{name}_vlnplo_LacNAc.pdf"), width = 10, height = 5)

VlnPlot(data_space, features = "log2_nCount_Spatial", group.by = "cluster", cols = vln_cols, pt.size = 0)
ggsave(str_glue("{name}/outs/qc/{name}_vlnplot_log2_nCount_Spatial.png"), width = 10, height = 5)
ggsave(str_glue("{name}/outs/qc/{name}_vlnplot_log2_nCount_Spatial.pdf"), width = 10, height = 5)


## biotype
function_test <- function(rds, biotype, subset_biotype){
    umi_matrix <- rds@assays$Spatial@counts
    print(dim(umi_matrix))
    subset_genes <- intersect(row.names(umi_matrix), biotype$gene_symbol[ biotype$gene_biotype == subset_biotype])

    rds@meta.data[, paste0(subset_biotype, "_UMI")] <- log1p(colSums(umi_matrix[subset_genes, ]) / rds$nCount_Spatial* 10000)
    #rds@meta.data[, paste0(subset_biotype, "_total_UMI")] <- colSums(umi_matrix[subset_genes, ])
    #rds@meta.data[, paste0(subset_biotype, "_log2UMI")] <- log2(rds@meta.data[, paste0(subset_biotype, "_total_UMI")] + 1)
    return(rds)
}

biotype <- read.table(biotype_gene_stat, sep=",", header = T)
ncRNA <- c("lncRNA","snoRNA","snRNA","misc_RNA","miRNA","scaRNA")

for (i in ncRNA){
    data_space <- function_test(data_space, biotype, i)
}

ncRNA_info <- list(
    list(feat = "lncRNA_UMI", low = "white", high = "#1f78b4"),
    list(feat = "snoRNA_UMI", low = "white", high = "#7a0177"),
    list(feat = "snRNA_UMI", low = "white", high = "#8c510a"),
    list(feat = "misc_RNA_UMI", low = "white", high = "#ffb300"),
    list(feat = "miRNA_UMI", low = "white", high = "#238b45"),
    list(feat = "scaRNA_UMI", low = "white", high = "#e6550d")
)
plot_list <- list()
for (item in ncRNA_info) {
    p <- SpatialFeaturePlot(data_space, features = item$feat, alpha = c(0.1, 1), pt.size.factor = 1.6, image.alpha = image_alpha) +
        ggtitle(item$feat)+
        scale_fill_gradientn(colors = c(item$low, item$high)) +
        theme(legend.position = "right", plot.title=element_text(size = 23, hjust = 0.5), legend.title=element_blank())
    plot_list[[item$feat]] <- p
}
final_plot <- wrap_plots(plot_list, ncol = 3)
ggsave(str_glue("{name}/outs/qc/{name}_featureplot_ncRNA_UMI.png"), width = 15, height = 9)
ggsave(str_glue("{name}/outs/qc/{name}_featureplot_ncRNA_UMI.pdf"), width = 15, height = 9)