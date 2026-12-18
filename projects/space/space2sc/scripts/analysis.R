suppressWarnings(suppressMessages({
    library(Seurat)
    library(argparser)
    library(tidyverse)
}))


# args --
argv <- arg_parser('')
argv <- add_argument(argv, "--rds", help = "space rds")
argv <- add_argument(argv, "--name", help = "name")
argv <- add_argument(argv, "--outdir", default = "outdir", help="outdir, Default: outdir")
argv <- parse_args(argv)

rds <- argv$rds
name <- argv$name
outdir <- argv$outdir


if(!dir.exists(outdir)){
    dir.create(outdir, recursive = TRUE)
}

rds <- readRDS(rds)
rds[["RNA"]] <- rds[["Spatial"]]
Idents(rds) <- rds$cluster
DefaultAssay(rds) <- "RNA"
rds$sample <- name
rds$group <- name

saveRDS(rds, str_glue("{outdir}/{name}.rds"))