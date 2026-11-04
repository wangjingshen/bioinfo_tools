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

def chim_add_barcode_umi(celescope_dir, name):
    mkdir(f'circtools/{name}/01.chimeric/')
    input_bam = f'{celescope_dir}/outs/{name}_Aligned.sortedByCoord.out.bam'
    input_chim = f'{celescope_dir}/01.starsolo/{name}_Chimeric.out.junction'
    # out_chim = f'circtools/{name}/01.chimeric/{name}_Chimeric.out.junction'
    out_matched = f'circtools/{name}/01.chimeric/{name}_Chimeric.out.junction'
    out_unmatched = f'circtools/{name}/01.chimeric/{name}_Chimeric.unmatched.junction'
    
    bam_files = f'circtools/{name}/bam_files.txt'
    samplesheet = f'circtools/{name}/samplesheet'
    stat = f'circtools/{name}/01.chimeric/{name}_Chimeric_junction.stat'

    # Step1: collect all read names from chim junction file
    need_reads = set()
    with open(input_chim, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            readname = cols[9]
            need_reads.add(readname)
    total_need = len(need_reads)
    print(f"[INFO] Total unique readnames in input chim: {total_need}", file=sys.stderr)

    # Step2: scan BAM file, store cb and ub as tuple
    read_map = {}
    with pysam.AlignmentFile(input_bam, "rb") as bam:
        for aln in bam:
            rn = aln.query_name
            if rn in need_reads and rn not in read_map:
                cb = aln.get_tag("CB") if aln.has_tag("CB") else "."
                ub = aln.get_tag("UB") if aln.has_tag("UB") else "."
                read_map[rn] = (cb, ub)
                if len(read_map) == total_need:
                    print("[INFO] All required reads found, stop scanning BAM early", file=sys.stderr)
                    break
    extracted = len(read_map)
    print(f"[INFO] Extracted CB/UMI for {extracted} / {total_need} readnames", file=sys.stderr)

    # Step3: write two output files: matched / unmatched
    matched = 0
    unmatched = 0
    with open(input_chim, "r") as fin, \
         open(out_matched, "w") as fout_match, \
         open(out_unmatched, "w") as fout_unmatch:
        # open(out_chim, "w") as fout_all,
        for line in fin:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            rn = cols[9]
            cb, ub = read_map.get(rn, (".", "."))
            # Write all records to global file
            # fout_all.write(f"{line}\t{cb}\t{ub}\n")
            # Judge whether barcode and UMI are matched
            if cb != "." and ub != ".":
                fout_match.write(f"{line}\t{cb}\t{ub}\n")
                matched += 1
            else:
                fout_unmatch.write(f"{line}\t{cb}\t{ub}\n")
                unmatched += 1

    with open(samplesheet, "w", encoding="utf-8") as f:
        f.write(f"{out_matched}\n")


    # Write statistics file
    with open(stat, "w") as fstat:
        fstat.write(f"total_chim_lines\t{matched + unmatched}\n")
        fstat.write(f"matched_with_CB_UMI\t{matched}\n")
        fstat.write(f"no_CB_UMI\t{unmatched}\n")
        fstat.write(f"match_rate\t{matched/(matched+unmatched):.4f}\n")
        fstat.write(f"unique_read_in_chim\t{total_need}\n")
        fstat.write(f"unique_read_extracted_from_bam\t{extracted}\n")

    # print(f"[DONE] Full chim file: {out_chim}", file=sys.stderr)
    print(f"[DONE] Matched CB+UB chim: {out_matched}", file=sys.stderr)
    print(f"[DONE] Unmatched chim: {out_unmatched}", file=sys.stderr)
    print(f"[DONE] Statistics saved to: {stat}", file=sys.stderr)

def parse_args():
    parser = argparse.ArgumentParser(description="Add separate CB/UB columns, split matched/unmatched into independent junction files")
    parser.add_argument("--celescope_dir", required=True, help="celescope dir")
    parser.add_argument("--name", required=True, help="sample name")
    args = parser.parse_args()
    return args

if __name__ == "__main__":
    args = parse_args()
    chim_add_barcode_umi(args.celescope_dir, args.name)
