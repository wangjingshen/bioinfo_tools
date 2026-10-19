#!/bin/bash
# Usage: bash prep_circtools_startsolo_prefix.sh [STARsolo_dir] [DEST_DIR] [sample_prefix]
# example: bash prep_circtools_startsolo_prefix.sh mouse-testicle/01.starsolo circtools_outs mouse-testicle
if [ ! $# == 3 ]; then
  echo "Usage: $0 [STARsolo source dir] [circtools destination dir] [sample prefix]"
  exit
fi
SRC=${1}
DEST=${2}
SAMPLE=${3}

mkdir -p "$DEST"

# 源文件，匹配你带前缀的命名
SRC_JUNC="${SRC}/${SAMPLE}_Chimeric.out.junction"
SRC_BAM="${SRC}/${SAMPLE}_Aligned.noS.bam"
SRC_BAI="${SRC}/${SAMPLE}_Aligned.noS.bam.bai"
SRC_SJ="${SRC}/${SAMPLE}_SJ.out.tab"

# 检查文件
for f in "$SRC_JUNC" "$SRC_BAM" "$SRC_BAI" "$SRC_SJ"; do
  if [ ! -f "$f" ]; then
    echo "ERROR missing file: $f"
    exit 1
  fi
done

# 软链接到circtools_outs，去掉前缀，circtools期望标准命名
ln -s $(realpath "$SRC_JUNC") "$DEST/${SAMPLE}.Chimeric.out.junction"
ln -s $(realpath "$SRC_BAM") "$DEST/${SAMPLE}.bam"
ln -s $(realpath "$SRC_BAI") "$DEST/${SAMPLE}.bam.bai"
ln -s $(realpath "$SRC_SJ") "$DEST/${SAMPLE}.SJ.out.tab"

# 生成circtools需要的列表文件
ls "$DEST"/*.bam | grep -v bai > "$DEST"/bam_files.txt
ls "$DEST"/*.Chimeric.out.junction > "$DEST"/samplesheet

echo "=== Done ==="
echo "bam_files.txt:"
cat "$DEST"/bam_files.txt
echo -e "\nsamplesheet:"
cat "$DEST"/samplesheet
