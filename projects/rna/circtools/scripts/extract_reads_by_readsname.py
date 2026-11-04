#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import pysam
import argparse
import subprocess
from pathlib import Path
import sys

def add_root():
    root = Path(__file__).resolve().parent
    while not (root / "utils").exists():
        parent = root.parent
        if parent == root:
            raise FileNotFoundError("utils not found!")
        root = parent
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    return root

bioinfo_root = add_root()
from utils.utils import find_file, mkdir, logger, execute_cmd


def extract_reads_by_readsname(celescope_dir, name):

    cmd = f'cut -f10 {celescope_dir}/01.starsolo/{name}_Chimeric.out.junction > circtools/{name}/01.chimeric/bsj_readnames.txt'
    execute_cmd(cmd)

    bam_in_path = f'{celescope_dir}/outs/{name}_Aligned.sortedByCoord.out.bam'
    readname_list_path = f'circtools/{name}/01.chimeric/bsj_readnames.txt'
    bam_out_path = f'circtools/{name}/01.chimeric/{name}_Chimeric_unsorted.bam'
    sort_bam_out_path = f'circtools/{name}/01.chimeric/{name}_Chimeric.out.bam'
    bam_files = f'circtools/{name}/bam_files.txt'

    # load target read names into set
    target_reads = set()
    with open(readname_list_path, "r") as f:
        for line in f:
            rn = line.strip()
            if rn:
                target_reads.add(rn)
    print(f"Loaded {len(target_reads)} read names")

    inbam = pysam.AlignmentFile(bam_in_path, "rb")
    outbam = pysam.AlignmentFile(bam_out_path, "wb", header=inbam.header)

    count = 0
    for read in inbam:
        if read.query_name in target_reads:
            outbam.write(read)
            count += 1
    inbam.close()
    outbam.close()
    print(f"Wrote {count} reads to output bam")


    cmd1 = f'samtools sort -o {sort_bam_out_path}  {bam_out_path}'
    cmd2 = f'samtools index {sort_bam_out_path}'
    execute_cmd(cmd1)
    execute_cmd(cmd2)

    with open(bam_files, "w", encoding="utf-8") as f:
        f.write(f"{sort_bam_out_path}\n")


def parse_args():
    parser = argparse.ArgumentParser(description="Add separate CB/UB columns, split matched/unmatched into independent junction files")
    parser.add_argument("--celescope_dir", required=True, help="celescope dir")
    parser.add_argument("--name", required=True, help="sample name")
    args = parser.parse_args()
    return args

if __name__ == "__main__":
    args = parse_args()
    extract_reads_by_readsname(args.celescope_dir, args.name)