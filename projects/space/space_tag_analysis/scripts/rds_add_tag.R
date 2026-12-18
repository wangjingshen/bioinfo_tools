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

# args --
argv <- arg_parser('')
argv <- add_argument(argv, "--rds", help = "rds")
argv <- add_argument(argv, "--name", help = "name")
argv <- add_argument(argv, "--df_Chole", help = "Chole")
argv <- add_argument(argv, "--df_LacNAc", help = "LacNAc")
argv <- add_argument(argv, "--percent", default = 0.2, help = "percent")
argv <- parse_args(argv)

rds <- argv$rds
name <- argv$name
df_Chole <- argv$df_Chole
df_LacNAc <- argv$df_LacNAc
percent <- argv$percent

if(!dir.exists(name)){
    dir.create(name, recursive = TRUE)
}

function_read_tag <- function(df){
    df <- read.table(df, sep="\t", header=T)
    row.names(df) <- df$X
    df <- df[ colnames(data_space),]
    identical(colnames(data_space), row.names(df))
    return(df)
}


data_space <- readRDS(rds)
df_Chole <- function_read_tag(df_Chole)
data_space$Chole <- log1p(df_Chole$DGC/data_space$nCount_Spatial* 10000)

df_LacNAc <- function_read_tag(df_LacNAc)
data_space$LacNAc <- log1p(df_LacNAc$ProMo/data_space$nCount_Spatial* 10000)


# tag group
print(paste0("subset ", percent))
data_cancer <- subset(data_space, subset = cluster == "CancerCells")
subset_n <- round(ncol(data_cancer) * percent)

bc_cancer <- data_cancer$barcode
Chole_high <- bc_cancer %in% bc_cancer[order(data_cancer$Chole, decreasing = TRUE)[seq_len(subset_n)]]
Chole_low  <- bc_cancer %in% bc_cancer[order(data_cancer$Chole)[seq_len(subset_n)]]
LacNAc_high <- bc_cancer %in% bc_cancer[order(data_cancer$LacNAc, decreasing = TRUE)[seq_len(subset_n)]]
LacNAc_low  <- bc_cancer %in% bc_cancer[order(data_cancer$LacNAc)[seq_len(subset_n)]]

tag <- rep("other_cancer", length(bc_cancer))
tag[Chole_high & LacNAc_high] <- "Chole_high_LacNAc_high_cancer"
tag[Chole_high & LacNAc_low]  <- "Chole_high_LacNAc_low_cancer"
tag[Chole_low  & LacNAc_high] <- "Chole_low_LacNAc_high_cancer"
tag[Chole_low  & LacNAc_low]  <- "Chole_low_LacNAc_low_cancer"
data_cancer$tag_group <- tag

# 用命名向量一次性映射到 data_space
tag_map <- setNames(data_cancer$tag_group, data_cancer$barcode)
idx <- match(data_space$barcode, names(tag_map))

data_space$tag_group <- as.character(data_space$cluster)
hit <- !is.na(idx)
data_space$tag_group[hit] <- unname(tag_map[idx[hit]])

# factor levels：四类 + other_cancer，再补 data_space 里独有的 cluster
lv <- sort(unique(data_cancer$tag_group))
lv <- c(lv, sort(setdiff(unique(data_space$tag_group), lv)))
data_space$tag_group <- factor(data_space$tag_group, levels = lv)

table(data_cancer$tag_group)
table(data_space$tag_group)

#
data_space$tag_group2 <- as.character(data_space$tag_group)
data_space$tag_group2[ data_space$tag_group2 %in% unique(data_space$cluster)] <- "other_cells"
data_space$tag_group2 <- factor(data_space$tag_group2, levels = sort(unique(data_space$tag_group2)))

saveRDS(data_space, str_glue("{name}/data_space_tag.rds"))