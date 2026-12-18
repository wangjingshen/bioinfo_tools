source activate r4.1_env

Rscript /SGRNJ06/randd/USER/wangjingshen/bioinfo_tools/projects/2022/seurat/scripts/seurat.R \
    --matrix_10X /SGRNJ06/randd/PROJECT/RD20102301_DZH/Gemany_CHIP/20230129_JCZL/germany_chip_2ZL/05.count/germany_chip_2ZL_filtered_feature_bc_matrix/ \
    --spname germany_chip_2ZL \
    --gname germany_chip_2ZL \
    --resolution 0.3 \
    --species human \
    --outdir outdir
