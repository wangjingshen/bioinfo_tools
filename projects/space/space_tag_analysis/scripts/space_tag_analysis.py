import subprocess
import pandas as pd
import argparse
import os
import sys
from pathlib import Path
import time


def add_root():
    root = Path(__file__).resolve().parent
    while not (root / "utils").exists():
        parent = root.parent
        if parent == root:
            raise FileNotFoundError("utils not found！")
        root = parent
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    return root

bioinfo_root = add_root()
pipeline_root = Path(__file__).resolve().parents[1]

from utils.utils import find_file, mkdir, logger, execute_cmd, tmp_chdir, timer


class SpaceTagAnalysis():
    def __init__(self, space_dir:str, sc:str, name:str, gtf:str, df_Chole:str, df_LacNAc:str, step:str):
        self.space_dir = Path(f'{space_dir}/')
        self.sc= sc
        self.name = name
        self.gtf = gtf
        self.df_Chole = df_Chole
        self.df_LacNAc = df_LacNAc
        self.step = step.strip().split(',')


    @timer
    def run_anno(self) -> None:
        mkdir(f"{self.name}/space_anno/")
        cmd = (
            f'python /SGRNJ06/randd/USER/wangjingshen/bioinfo_tools/projects/space/space_anno/scripts/pipeline.py '
            f'--space_dir {self.space_dir} '
            f'--sc {self.sc} '
            f'--name {self.name} '
        )
        with tmp_chdir(f"{self.name}/space_anno/"):
            execute_cmd(cmd)
    
    @timer
    def run_biotype(self) -> None:
        mkdir(f"{self.name}/biotype/")
        cmd = (
            f'python /SGRNJ06/randd/USER/zhouyiqi/work/repo/sccore/sccore/cli/biotype_percent.py '
            f'--gtf {self.gtf} '
            f'-c {self.space_dir} '
        )
        with tmp_chdir(f"{self.name}/biotype/"):
            execute_cmd(cmd)

    @timer
    def run_rds_add_tag(self) -> None:
        cmd = (
            f'Rscript {pipeline_root}/scripts/rds_add_tag.R '
            f'--rds {self.name}/space_anno/{self.name}/rctd_fix/data_space.rds '
            f'--name {self.name} '
            f'--df_Chole {self.df_Chole} '
            f'--df_LacNAc {self.df_LacNAc} '
        )
        execute_cmd(cmd)
    
    @timer
    def run_qc_tag_plot(self) -> None:
        cmd = (
            f'Rscript {pipeline_root}/scripts/qc_tag_plot.R '
            f'--rds {self.name}/data_space_tag.rds '
            f'--name {self.name} '
            f'--biotype_gene_stat {self.name}/biotype/{self.name}_gene_stats.csv '
        )
        execute_cmd(cmd)
    
    @timer
    def run_diff_go(self) -> None:
        cmd = (
            f'Rscript {pipeline_root}/scripts/diff_go.R '
            f'--rds {self.name}/data_space_tag.rds '
            f'--name {self.name} '
            f'--biotype_gene_stat {self.name}/biotype/{self.name}_gene_stats.csv '
        )
        execute_cmd(cmd)

    @timer
    def run(self) -> None:
        logger.info(f'{self.name} start...')
        step_order = ['run_anno', 'run_biotype', 'run_rds_add_tag', 'run_qc_tag_plot', 'run_diff_go']
        for step in step_order:
            if step in self.step:
                getattr(self, step)()
        logger.info(f'{self.name} completed.')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--space_dir', help='space_dir', required=True)
    parser.add_argument('--sc', help='sc', required=True)
    parser.add_argument('--name', help='name', required=True)
    parser.add_argument('--gtf', help='gtf', required=True)
    parser.add_argument('--df_Chole', help='df_Chole', required=True)
    parser.add_argument('--df_LacNAc', help='df_LacNAc', required=True)
    parser.add_argument('--step', default='run_anno,run_biotype,run_rds_add_tag,run_qc_tag_plot,run_diff_go', help='comma-separated step')

    args = parser.parse_args()
    runner = SpaceTagAnalysis(args.space_dir, args.sc, args.name, args.gtf, args.df_Chole, args.df_LacNAc, args.step) 
    runner.run()

if __name__ == '__main__':
    main()
