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
"""
Merge CB/UB from Chimeric.out.junction into CircCoordinates and CircRNACount
1. 输出4个基础文件：全部 / valid
2. valid文件中BSJ_total_reads使用过滤后的实际reads数（重新统计）
3. 额外输出umi汇总表：circ+CB合并，UMI去重
4. CircRNACount.withCBUB.valid 去掉原始计数列(第4列 mouse-testicle_Chimeric.out.junction)
"""
def circ_add_barcode_umi(name):
    mkdir(f'circtools/{name}/outs/')
    # ===================== CONFIG: MODIFY PATHS HERE =====================
    chim_path = f"circtools/{name}/01.chimeric/{name}_Chimeric.out.junction"
    coord_path = f"circtools/{name}/02.circtools/CircCoordinates"
    count_path = f"circtools/{name}/02.circtools/CircRNACount"

    out_coord_all = f"circtools/{name}/outs/CircCoordinates.withCBUB"
    out_coord_valid = f"circtools/{name}/outs/CircCoordinates.withCBUB.valid"

    out_count_all = f"circtools/{name}/outs/CircRNACount.withCBUB"
    out_count_valid = f"circtools/{name}/outs/CircRNACount.withCBUB.valid"
    out_umi_table = f"circtools/{name}/outs/circ_umi_table.tsv"
    # =====================================================================
    # Step 1: build dictionary (chr, circS, circE) -> list of (CB, UB)
    circ_dict = {}
    with open(chim_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            chrA = cols[0]
            bsj_end = int(cols[1])
            chrB = cols[3]
            bsj_start = int(cols[4])
            # only intra-chromosomal circRNA
            if chrA != chrB:
                continue
            # circtools coordinate conversion
            circS = bsj_start + 1
            circE = bsj_end - 1
            key = (chrA, circS, circE)
            cb = cols[14]
            ub = cols[15]
            if key not in circ_dict:
                circ_dict[key] = []
            circ_dict[key].append((cb, ub))

    # 预统计valid集合信息：circ_key -> valid_reads_list，用于重计数+umi汇总
    circ_valid_info = {}
    umi_merge_dict = {} # key=(chr, s, e, cb) -> set(umi)
    for key, cbub_list in circ_dict.items():
        valid_cbub = []
        for cb, ub in cbub_list:
            if cb not in ("-", ".") and ub not in ("-", "."):
                valid_cbub.append((cb, ub))
                umi_key = (key[0], key[1], key[2], cb)
                if umi_key not in umi_merge_dict:
                    umi_merge_dict[umi_key] = set()
                umi_merge_dict[umi_key].add(ub)
        circ_valid_info[key] = valid_cbub

    # Step2: process CircCoordinates, generate all and valid
    with open(coord_path, "r") as fin, \
         open(out_coord_all, "w") as fout_all, \
         open(out_coord_valid, "w") as fout_valid:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            if cols[0] == "Chr":
                fout_all.write(line + "\tCB\tUB\n")
                fout_valid.write(line + "\tCB\tUB\n")
                continue
            chr_c = cols[0]
            s_c = int(cols[1])
            e_c = int(cols[2])
            key = (chr_c, s_c, e_c)
            cbub_list = circ_dict.get(key, [(".", ".")])
            valid_cbub_list = circ_valid_info.get(key, [])
            for cb, ub in cbub_list:
                row = f"{line}\t{cb}\t{ub}\n"
                fout_all.write(row)
            for cb, ub in valid_cbub_list:
                row = f"{line}\t{cb}\t{ub}\n"
                fout_valid.write(row)
    logger.info(f"[1/4] Finished all CircCoordinates: {out_coord_all}")
    logger.info(f"[2/4] Finished valid CB+UB CircCoordinates: {out_coord_valid}")

    # Step3: process CircRNACount，BSJ_total_reads 使用过滤后valid的reads数量
    with open(count_path, "r") as fin, \
         open(out_count_all, "w") as fout_all, \
         open(out_count_valid, "w") as fout_valid:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            if cols[0] == "Chr":
                fout_all.write(line + "\tCB\tUB\tBSJ_total_reads\n")
                # valid表头：去掉第4列
                fout_valid.write("Chr\tStart\tEnd\tCB\tUB\tBSJ_total_reads\n")
                continue
            chr_c = cols[0]
            s_c = int(cols[1])
            e_c = int(cols[2])
            orig_count = cols[3]
            key = (chr_c, s_c, e_c)
            cbub_list = circ_dict.get(key, [(".", ".")])
            valid_cbub_list = circ_valid_info.get(key, [])
            new_valid_count = str(len(valid_cbub_list))

            # all文件：保留原始count（完整line）
            for cb, ub in cbub_list:
                row = f"{line}\t{cb}\t{ub}\t{orig_count}\n"
                fout_all.write(row)
            # valid文件：去掉第4列，只保留 Chr Start End CB UB BSJ_total_reads
            for cb, ub in valid_cbub_list:
                row = f"{chr_c}\t{s_c}\t{e_c}\t{cb}\t{ub}\t{new_valid_count}\n"
                fout_valid.write(row)
    logger.info(f"[3/4] Finished all CircRNACount: {out_count_all}")
    logger.info(f"[4/4] Finished valid CB+UB CircRNACount: {out_count_valid}")

    # Step4: 输出UMI汇总表 circ_umi_table.tsv
    with open(out_umi_table, "w") as f_umi:
        f_umi.write("Chr\tStart\tEnd\tCB\tUMI_list\tUMI_count\n")
        for umi_key, umi_set in umi_merge_dict.items():
            chr_c, s_c, e_c, cb = umi_key
            umi_list_str = ",".join(sorted(umi_set))
            umi_cnt = str(len(umi_set))
            f_umi.write(f"{chr_c}\t{s_c}\t{e_c}\t{cb}\t{umi_list_str}\t{umi_cnt}\n")
    logger.info(f"[5/5] Finished circ+CB UMI table: {out_umi_table}")
    logger.info("All files generated!")

def parse_args():
    parser = argparse.ArgumentParser(description="Add CB/UB to circRNA tables, re-count valid BSJ reads, export circ-cell UMI table")
    parser.add_argument("-n", "--name", required=True, help="sample name")
    args = parser.parse_args()
    return args

if __name__ == "__main__":
    args = parse_args()
    circ_add_barcode_umi(args.name)
