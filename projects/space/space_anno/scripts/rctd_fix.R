suppressWarnings(suppressMessages({
    library(Seurat)
    library(tidyverse)
    library(argparser)
}))
theme_update(
  text = element_text(family = "Arial")
)

color_protocol <- c("#0067AA","#FF7F00","#00A23F","#FF1F1D","#A763AC","#B45B5D","#FF8AB6","#B6B800","#01C1CC","#85D5F8","#FFC981","#C8571B","#727272","#EFC800","#8A5626","#502E91","#59A4CE","#344B2B","#FBE29D","#FDD6E6","#849C8C","#F07C6F","#000101")


# args --
argv <- arg_parser('')
argv <- add_argument(argv, "--data_space", help = "transfer spatial rds")
argv <- add_argument(argv, "--rctd_meta", help = "rctd meta")
argv <- add_argument(argv, "--name", help="name")
argv <- parse_args(argv)

data_space <- argv$data_space
rctd_meta <- argv$rctd_meta
name <- argv$name

outdir <- str_glue("{name}/rctd_fix")
if(!dir.exists(outdir)){
    dir.create(outdir, recursive = TRUE)
}


#
data_space <- readRDS(data_space)
data_space$barcode <- colnames(data_space)

rctd_meta <- data.table::fread(rctd_meta)
if(!identical(colnames(data_space), rctd_meta$barcode)){
    data_space <- subset(data_space, subset = barcode %in% rctd_meta$barcode)
}

data_space$cluster <- rctd_meta$celltype

SpatialDimPlot(data_space, group.by = "cluster", cols = color_protocol, pt.size.factor = 1.2) + 
  theme(
    legend.position = "right",
    legend.title = element_text(size = 23),   # legend标题 cluster
    legend.text = element_text(size = 18),                   # 各个细胞类型名字
    legend.key.size = unit(0.8, "cm")                        # 图例色块大小
  )+
  guides(
    fill = guide_legend(
    override.aes = list(size = 4)
  )
)

ggsave(str_glue("{outdir}/{name}_space_cluster.png"), width = 8, height = 6)
ggsave(str_glue("{outdir}/{name}_space_cluster.pdf"), width = 8, height = 6)

saveRDS(data_space, str_glue("{outdir}/data_space.rds"))
