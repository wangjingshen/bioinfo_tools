#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Usage:
    python prep_circtools_startsolo_prefix.py --starsolo_dir STARsolo_dir --dest_dir DEST_DIR --sample_prefix SAMPLE_PREFIX

Example:
    python prep_circtools_startsolo_prefix.py \
        --starsolo_dir mouse-testicle/01.starsolo \
        --dest_dir circtools_outs \
        --sample_prefix mouse-testicle

Function:
    Create symlinks for STARsolo output files and generate bam_files.txt / samplesheet for circtools
"""
import argparse
from pathlib import Path
import subprocess

def prep_circtools(starsolo_dir, dest_dir, sample_prefix):
    dest_dir = Path(dest_dir)
    sample_prefix = sample_prefix

    dest_dir.mkdir(parents=True, exist_ok=True)

    src_junc = f"{starsolo_dir}/{sample_prefix}_Chimeric.out.junction"
    src_sj = f"{starsolo_dir}/{sample_prefix}_SJ.out.tab"

    dst_junc = f"{dest_dir}/{sample_prefix}.Chimeric.out.junction"
    dst_sj = f"{dest_dir}/{sample_prefix}.SJ.out.tab"

    src_list = [src_junc, src_sj]
    dst_list = [dst_junc, dst_sj]

    for src, dst in zip(src_list, dst_list):
        subprocess.run(["cp", src, dst], check=True)


    # Generate bam_files.txt
    bam_txt = f"{dest_dir}/bam_files.txt"
    bam_paths = sorted(dest_dir.glob("*.bam"))
    with open(bam_txt, "w") as fh:
        for p in bam_paths:
            if not p.name.endswith(".bai"):
                fh.write(f"{p}\n")

    # Generate samplesheet
    sheet_txt = f"{dest_dir}/samplesheet"
    junc_paths = sorted(dest_dir.glob("*.Chimeric.out.junction"))
    with open(sheet_txt, "w") as fh:
        for p in junc_paths:
            fh.write(f"{p}\n")

    print("=== Done ===")

def main():
    parser = argparse.ArgumentParser(description="Prepare STARsolo files and symlinks for circtools")
    parser.add_argument("--starsolo_dir", required=True, help="Directory of STARsolo outputs, containing *_Aligned.noS.bam / *_Chimeric.out.junction etc.")
    parser.add_argument("--dest_dir", required=True, help="Working directory for circtools; symlinks and list files will be created here")
    parser.add_argument("--sample_prefix", required=True, help="Sample prefix, consistent with the prefix of STARsolo output files")
    args = parser.parse_args()

    prep_circtools(args.starsolo_dir, args.dest_dir, args.sample_prefix)


if __name__ == "__main__":
    main()
