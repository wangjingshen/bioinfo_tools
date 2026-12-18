source activate r4.1_env


python /SGRNJ06/randd/USER/wangjingshen/bioinfo_tools/projects/space/space_tag_analysis/scripts/space_tag_analysis.py \
    --space_dir /SGRNJ06/randd/PROJECT/R25030501_Spatial_FFPE_tgx/20261212_NJU_DGC_promo/ST_D4promo_G7P_1/ \
    --sc /SGRNJ07/Standard_Analysis/celelens2local/202611171755_RD24012902_B1/majordataset/RD24012902_B1_major_dataset.rds \
    --name ST_D4promo_G7P_1 \
    --gtf /SGRNJ06/randd/public/genome/rna/mmu/mmu_ensembl_110_nofilter/Mus_musculus.GRCm39.110.gtf \
    --df_Chole /SGRNJ06/randd/PROJECT/R25030501_Spatial_FFPE_tgx/20261212_NJU_DGCTAG/ST_D4Tag_G7P_1/03.count_tag/ST_D4Tag_G7P_1_umi_tag.tsv \
    --df_LacNAc /SGRNJ06/randd/PROJECT/R25030501_Spatial_FFPE_tgx/20261212_NJU_ProMoTAG/ST_D4promo_G7P_1/03.count_tag/ST_D4promo_G7P_1_umi_tag.tsv \





#Rscript /SGRNJ06/randd/USER/wangjingshen/bioinfo_tools/projects/space/space_tag_analysis/scripts/rds_add_tag.R \
#    --rds /SGRNJ06/randd/USER/wangjingshen/rd_project/2026/space_tag/r8/space_anno/ST_D4promo_G7P_1/rctd_fix/data_space.rds \
#    --name ST_D4promo_G7P_1 \
#    --df_Chole /SGRNJ06/randd/PROJECT/R25030501_Spatial_FFPE_tgx/20261212_NJU_DGCTAG/ST_D4Tag_G7P_1/03.count_tag/ST_D4Tag_G7P_1_umi_tag.tsv \
#    --df_LacNAc /SGRNJ06/randd/PROJECT/R25030501_Spatial_FFPE_tgx/20261212_NJU_ProMoTAG/ST_D4promo_G7P_1/03.count_tag/ST_D4promo_G7P_1_umi_tag.tsv


#Rscript /SGRNJ06/randd/USER/wangjingshen/bioinfo_tools/projects/space/space_tag_analysis/scripts/plot.R \
#    --rds ST_D4promo_G7P_1/data_space_tag.rds \
#    --name ST_D4promo_G7P_1 \
#    --biotype_gene_stat /SGRNJ06/randd/USER/wangjingshen/rd_project/2026/space_tag/r8/biotype/stat/ST_D4promo_G7P_1_gene_stats.csv
