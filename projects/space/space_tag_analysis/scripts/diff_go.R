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


# args --
argv <- arg_parser('')
argv <- add_argument(argv, "--rds", help = "rds")
argv <- add_argument(argv, "--name", help = "name")
argv <- add_argument(argv, "--biotype_gene_stat", help = "biotype_gene_stat")
argv <- parse_args(argv)

rds <- argv$rds
name <- argv$name
biotype_gene_stat <- argv$biotype_gene_stat

if(!dir.exists(str_glue("{name}/outs/diff_go"))){
    dir.create(str_glue("{name}/outs/diff_go"), recursive = TRUE)
}


data_space <- readRDS(rds)
DefaultAssay(data_space) <- "SCT"
Idents(data_space) <- data_space$tag_group

# diff
markers2 <- FindMarkers(data_space, ident.1 = "Chole_high_LacNAc_high_cancer", ident.2 = "Chole_low_LacNAc_low_cancer", logfc.threshold = 0)
markers2$gene <- rownames(markers2)
markers2 <- markers2 %>%
  mutate(
    is_mt = grepl("^mt-", gene, ignore.case = TRUE),
    is_rp = grepl("^Rp[sl]", gene)
  ) %>%
  filter(!is_mt, !is_rp) %>%
  dplyr::select(-is_mt, -is_rp)

dim(markers2)
sum(markers2$p_val_adj < 0.05)


log2fc_cut <- 0.25
padj_cut <- 0.05
markers2 <- markers2 %>%
    mutate(
        sig = case_when(
            avg_log2FC > log2fc_cut & p_val_adj < padj_cut ~ "Up in Chole_high_LacNAc_high_cancer",
            avg_log2FC < -log2fc_cut & p_val_adj < padj_cut ~ "Up in Chole_low_LacNAc_low_cancer",
            TRUE ~ "Not significant"
        )
    )

table(markers2$sig)

df <- read.table(biotype_gene_stat, sep=",", header=T)
row.names(df) <- df$gene_symbol
df <- df[ markers2$gene, ]
print(identical(row.names(df), row.names(markers2)))
markers2$gene_biotype <- df$gene_biotype
write.table(markers2, str_glue("{name}/outs/diff_go/{name}_cancer_tag_group_markers.tsv"), sep="\t", quote=F, row.names =F)

#markers2$p_val_adj[markers2$p_val_adj == 0] <- 1e-290
#markers2$p_val_adj[markers2$p_val_adj < 1e-290] <- 1e-290
#print(max(-log10(markers2$p_val_adj)))


top_gene <- bind_rows(
  markers2 %>% filter(sig == "Up in Chole_high_LacNAc_high_cancer") %>% slice_max(n=5, avg_log2FC),
  markers2 %>% filter(sig == "Up in Chole_low_LacNAc_low_cancer") %>% slice_min(n=5, avg_log2FC)
)

x_lim <- max(abs(markers2$avg_log2FC)) + 0.2
ggplot(markers2, aes(x = avg_log2FC, y = -log10(p_val_adj), color = sig)) +
    geom_point(data = markers2, alpha = 0.7, size = 1) +
    geom_vline(xintercept = c(-log2fc_cut, log2fc_cut), linetype = 2, colour = "gray40") +
    geom_hline(yintercept = -log10(padj_cut), linetype = 2, colour = "gray40") +
    ggrepel::geom_text_repel(data = top_gene, aes(label = gene), size = 3, max.overlaps = 20, show.legend = FALSE) +
    scale_color_manual(values = c(
        "Up in Chole_high_LacNAc_high_cancer" = "#E64B35",
        "Up in Chole_low_LacNAc_low_cancer" = "#3182BD",
        "Not significant" = "#999999")
    ) +
    coord_cartesian(xlim = c(-x_lim, x_lim)) +
    labs(x = "log2(Fold Change)", y = "-log10(adjusted p-value)", color = "Significance") +
    theme_bw() + theme(panel.grid = element_blank(), legend.position = "right")

ggsave(str_glue("{name}/outs/diff_go/{name}_volcano.png"), width = 6, height = 3)
ggsave(str_glue("{name}/outs/diff_go/{name}_volcano.pdf"), width = 6, height = 3)



function_go <- function(analysis_group, width, height){
    marker_gene_sym <- markers2 %>%
        dplyr::filter(sig == paste0("Up in ", analysis_group), p_val_adj < 0.05) %>%
        dplyr::pull(gene)

    go_all_df <- tibble(ont = c("BP","CC","MF")) %>%
        dplyr::mutate(go_res = purrr::map(ont, ~enrichGO(
            gene = marker_gene_sym, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", 
            ont = .x, pAdjustMethod = "fdr", qvalueCutoff = 0.05
        ))) %>%
    dplyr::mutate(go_df = purrr::map(go_res, ~as.data.frame(.x))) %>%
    tidyr::unnest(go_df) %>%
    dplyr::select(-go_res)

    go_top <- go_all_df %>%
        dplyr::group_by(ont) %>%
        slice_min(p.adjust, n = 10, with_ties = FALSE) %>%
        dplyr::ungroup() %>%
        tidyr::separate(GeneRatio, c("num","den"), sep="/", convert = TRUE) %>%
        dplyr::mutate(GeneRatio = num / den) %>%
        dplyr::group_by(ont) %>%
        dplyr::arrange(p.adjust, .by_group = TRUE) %>%
        # rev() 反转，p最小条目到子图顶端
        dplyr::mutate(Description = factor(Description, levels = rev(unique(Description)))) %>%
        dplyr::ungroup()

    # 校验：查看factor levels
    #levels(go_top$Description)

    p_go <- ggplot(go_top, aes(x = GeneRatio, y = Description)) +
        geom_point(aes(size = Count, color = -log10(p.adjust))) +
        facet_grid(ont ~ ., scales = "free_y", space = "free_y") +
        scale_color_gradient(low = "#4444ff", high = "#ff2222") +
        scale_size_continuous(range = c(2, 8)) +
        scale_x_continuous(breaks = seq(0, max(go_top$GeneRatio, na.rm = TRUE), by = 0.05)) +
        labs(x="GeneRatio", y=NULL, color="-log10(p.adjust)", size="Count") +
        theme_bw(base_size = 11) +
        theme(axis.text.y = element_text(size = 18),
            strip.text.y.right = element_text(size = 13, angle = 0),
            strip.placement = "right",
            panel.grid = element_line(color = "grey90"),
            legend.position = "right") +
        theme(
            legend.position = "right",
            legend.title = element_text(size = 20),
            legend.text = element_text(size = 18),
            legend.key.size = unit(0.8, "cm")
        )

    ggsave(str_glue("{name}/outs/diff_go/{name}_GO_cluster_{analysis_group}.png"), plot = p_go, height = height, width = width)
    ggsave(str_glue("{name}/outs/diff_go/{name}_GO_cluster_{analysis_group}.png"), plot = p_go, height = height, width = width)
}

function_go("Chole_high_LacNAc_high_cancer", width = 13.5, height = 7)
function_go("Chole_low_LacNAc_low_cancer", width = 13.5, height = 7)