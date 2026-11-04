#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import pysam
import argparse
import subprocess
from pathlib import Path
import sys
import gzip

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

def open_file_auto_gz(filepath):
    """Automatically open plain or gzipped text file"""
    if str(filepath).endswith(".gz"):
        return gzip.open(filepath, "rt", encoding="utf-8")
    else:
        return open(filepath, "r", encoding="utf-8")

"""
Extract CB/UB from Chimeric.out.junction and associate with circRNA loci
locus_stats.tsv sorted by Detected_Cells descending, then Total_UMI descending
Metric names follow standard bioinformatics convention
Internal variables annotated_circ_locus_junction / annotated_valid_cbub_reads are calculated but NOT exported to summary
【Modification: skip output of CircCoordinates.withCBUB / CircRNACount.withCBUB】
Output files only:
circ_umi_table.tsv
locus_stats.tsv
locus_barcode_matrix.tsv
summary.stats.txt
"""
def circ_add_barcode_umi(name, barcode_file):
    mkdir(f'circtools/{name}/outs/')
    # ===================== CONFIG =====================
    chim_path = f"circtools/{name}/01.chimeric/{name}_Chimeric.out.junction"
    coord_path = f"circtools/{name}/02.circtools/CircCoordinates"
    count_path = f"circtools/{name}/02.circtools/CircRNACount"
    # Removed: out_coord, out_count
    out_umi_table = f"circtools/{name}/outs/circ_umi_table.tsv"
    out_summary = f"circtools/{name}/outs/summary.stats.txt"
    out_locus_stats = f"circtools/{name}/outs/locus_stats.tsv"
    out_locus_matrix = f"circtools/{name}/outs/locus_barcode_matrix.tsv"
    # ==================================================

    with open_file_auto_gz(barcode_file) as f:
        valid_barcode_set = {line.strip() for line in f if line.strip()}
    total_cells = len(valid_barcode_set)
    logger.info(f"Loaded CeleScope valid barcodes, total cells = {total_cells}")

    circ_dict = {}
    total_chim_lines = 0
    with open(chim_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            total_chim_lines +=1
            cols = line.split("\t")
            chrA = cols[0]
            bsj_end = int(cols[1])
            chrB = cols[3]
            bsj_start = int(cols[4])
            if chrA != chrB:
                continue
            circ_key = (chrA, bsj_start + 1, bsj_end -1)
            cb = cols[-2]
            ub = cols[-1]
            if circ_key not in circ_dict:
                circ_dict[circ_key] = []
            circ_dict[circ_key].append((cb, ub))
    total_circ_locus_junction = len(circ_dict)
    logger.info(f"Total chimeric reads: {total_chim_lines}, total unique circ locus from junction: {total_circ_locus_junction}")

    total_valid_cbub_reads = 0
    umi_merge_dict = {}
    for circ_key, cbub_list in circ_dict.items():
        for cb, ub in cbub_list:
            if cb not in ("-", ".") and ub not in ("-", "."):
                total_valid_cbub_reads +=1
                umi_key = (circ_key[0], circ_key[1], circ_key[2], cb)
                if umi_key not in umi_merge_dict:
                    umi_merge_dict[umi_key] = set()
                umi_merge_dict[umi_key].add(ub)

    key2gene = dict()
    with open(coord_path, "r") as f:
        next(f)
        for line in f:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            chr_c = cols[0]
            s_c = int(cols[1])
            e_c = int(cols[2])
            gene = cols[3]
            key2gene[(chr_c, s_c, e_c)] = gene

    # ========= Internal statistics (not written to summary) =========
    annotated_circ_locus_junction = 0
    annotated_valid_cbub_reads = 0
    annotated_locus_set = set()
    for circ_key, cbub_list in circ_dict.items():
        gene = key2gene.get(circ_key, "not_annotated")
        if gene != "not_annotated":
            annotated_locus_set.add(circ_key)
            for cb, ub in cbub_list:
                if cb not in ("-", ".") and ub not in ("-", "."):
                    annotated_valid_cbub_reads +=1
    annotated_circ_locus_junction = len(annotated_locus_set)

    # ========= Metric: annotated circ loci with at least one valid CB/UB read =========
    locus_has_valid_cbub = set()
    for circ_key, cbub_list in circ_dict.items():
        for cb, ub in cbub_list:
            if cb not in ("-", ".") and ub not in ("-", "."):
                locus_has_valid_cbub.add(circ_key)
                break
    target_locus_set = set()
    for circ_key in locus_has_valid_cbub:
        gene = key2gene.get(circ_key, "not_annotated")
        if gene != "not_annotated":
            target_locus_set.add(circ_key)
    annotated_circ_locus_with_valid_cbub = len(target_locus_set)

    # Skip output of CircCoordinates and CircRNACount with CB/UB
    logger.info(f"Skipped output of CircCoordinates.withCBUB and CircRNACount.withCBUB")

    # Step 1: Generate UMI summary table
    with open(out_umi_table, "w") as f_umi:
        f_umi.write("Chr\tStart\tEnd\tGene\tCB\tUMI_list\tUMI_count\n")
        for umi_key, ub_set in umi_merge_dict.items():
            chr_c, s_c, e_c, cb = umi_key
            circ_key = (chr_c, s_c, e_c)
            gene = key2gene.get(circ_key, "not_annotated")
            if gene == "not_annotated":
                continue
            ub_list = ",".join(sorted(ub_set))
            f_umi.write(f"{chr_c}\t{s_c}\t{e_c}\t{gene}\t{cb}\t{ub_list}\t{len(ub_set)}\n")
    logger.info(f"[1/4] Finished circ umi table")

    # Filter by valid cell barcodes and aggregate UMI per locus
    locus_barcode_umi = dict()
    circ_umi_in_valid_cells = 0
    for umi_key, ub_set in umi_merge_dict.items():
        chr_c, s_c, e_c, cb = umi_key
        if cb not in valid_barcode_set:
            continue
        circ_key = (chr_c, s_c, e_c)
        gene = key2gene.get(circ_key, "not_annotated")
        if gene == "not_annotated":
            continue
        if circ_key not in locus_barcode_umi:
            locus_barcode_umi[circ_key] = dict()
        if cb not in locus_barcode_umi[circ_key]:
            locus_barcode_umi[circ_key][cb] = set()
        locus_barcode_umi[circ_key][cb].update(ub_set)
        circ_umi_in_valid_cells += len(ub_set)

    # Compile locus-level statistics, sort by Detected_Cells DESC, then Total_UMI DESC
    locus_stat_rows = []
    for locus_key, cb_dict in locus_barcode_umi.items():
        chr_c, s_c, e_c = locus_key
        gene = key2gene.get(locus_key, "not_annotated")
        locus_str = f"{gene}|{chr_c}:{s_c}-{e_c}"
        total_umi = sum(len(us) for us in cb_dict.values())
        detected_cells = len(cb_dict)
        detect_rate = 100 * detected_cells / total_cells if total_cells >0 else 0
        locus_stat_rows.append((locus_str, total_umi, detected_cells, detect_rate, locus_key, cb_dict))
    locus_stat_rows.sort(key=lambda x: (x[2], x[1]), reverse=True)

    # Export locus stats table
    with open(out_locus_stats, "w") as fstat:
        fstat.write("locus\tTotal_UMI\tDetected_Cells\tDetection_Rate(%)\n")
        for locus_str, total_umi, detected_cells, detect_rate, _, _ in locus_stat_rows:
            fstat.write(f"{locus_str}\t{total_umi}\t{detected_cells}\t{detect_rate:.2f}%\n")
    logger.info(f"[2/4] Finished locus stats table")

    # Export locus × barcode count matrix, same order as locus_stats
    sorted_barcodes = sorted(valid_barcode_set)
    with open(out_locus_matrix, "w") as fmat:
        fmat.write("locus\t" + "\t".join(sorted_barcodes) + "\n")
        for locus_str, _, _, _, _, cb_dict in locus_stat_rows:
            row = [locus_str]
            for bc in sorted_barcodes:
                row.append(str(len(cb_dict.get(bc, set()))))
            fmat.write("\t".join(row)+"\n")
    logger.info(f"[3/4] Finished locus-barcode matrix")

    # ========= Write summary metrics =========
    with open(out_summary, "w") as fsum:
        fsum.write(f"total_chimeric_junction_reads\t{total_chim_lines}\n")
        fsum.write(f"total_circ_locus_junction\t{total_circ_locus_junction}\n")
        fsum.write(f"total_valid_cbub_reads\t{total_valid_cbub_reads}\n")
        fsum.write(f"annotated_circ_locus_with_valid_cbub\t{annotated_circ_locus_with_valid_cbub}\n")
        fsum.write(f"total_valid_cells\t{total_cells}\n")
        fsum.write(f"circ_umi_in_valid_cells\t{circ_umi_in_valid_cells}\n")
    logger.info(f"[4/4] Summary stats saved to {out_summary}")
    logger.info("==== Pipeline finished ====")

def parse_args():
    parser = argparse.ArgumentParser(description="Extract CB/UB from chimeric junction file; output UMI table, locus stats, count matrix and summary only")
    parser.add_argument("-n", "--name", required=True, help="Sample name")
    parser.add_argument("--barcode_file", required=True, help="CeleScope filtered cell barcode list, gzip supported")
    args = parser.parse_args()
    return args

if __name__ == "__main__":
    args = parse_args()
    circ_add_barcode_umi(args.name, args.barcode_file)
