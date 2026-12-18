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

from utils.utils import find_file, mkdir, logger, execute_cmd, make_space_input


class SpaceAnno():
    def __init__(self, space_dir:str, sc:str, score_filter:float, image_alpha:float, resolution:float, name:str, step:str):
        self.space_dir = space_dir
        self.spatial = Path(f'{space_dir}/outs/spatial')
        self.filter_h5 = Path(f'{space_dir}/outs/filtered_feature_bc_matrix.h5')
        self.sc = sc
        self.score_filter = score_filter
        self.image_alpha = image_alpha
        self.resolution = resolution
        self.name = name
        self.step = step.strip().split(',')


    def get_space_input(self) -> None:
        self.space_input = make_space_input(self.space_dir, self.name)

    def transfer_anno(self) -> None:
        cmd = (f'Rscript {pipeline_root}/scripts/space_anno.R '
              f'--space_input {self.space_input}  '
              f'--sc {self.sc} '
              f'--score_filter {self.score_filter} '
              f'--image_alpha {self.image_alpha} '
              f'--resolution {self.resolution} '
              f'--name {self.name} ')
        execute_cmd(cmd)

    def rctd_anno(self) -> None:
        mkdir(f"{self.name}/rctd")
        cmd1 = (f'/SGRNJ/Public/Software/conda_env/Seuratv5/bin/Rscript {pipeline_root}/scripts/Seurat_cluster_standard.R '
              f'--h5 {self.filter_h5} '
              f'--spatial {self.spatial} '
              f'--name {self.name} '
              f'--group {self.name} '
              f'--outdir {self.name}/rctd_rds ' )

        cmd2 = (f'/SGRNJ/Public/Software/conda_env/Seuratv5/bin/Rscript {pipeline_root}/scripts/visium_RCTDscript2.r '
            f'--sc {self.sc} '
            f'--sp {self.name}/rctd_rds/0.Rds/{self.name}.rds '
            f'--slot Spatial '
            f'--prefix {self.name} '
            f'--outdir {self.name}/rctd ' )
        execute_cmd(cmd1)
        execute_cmd(cmd2)

    def clean_dirs(self) -> None:
        cmd = (f'Rscript {pipeline_root}/scripts/rctd_fix.R '
            f'--data_space {self.name}/transfer/data_space.rds '
            f'--rctd_meta {self.name}/rctd/{self.name}_meta.tsv '
            f'--name {self.name} ')
        execute_cmd(cmd)

        execute_cmd(f'rm -rf {self.name}/rctd_rds/  {self.name}/space_input/')

    def run(self) -> None:
        step_order = ['get_space_input','transfer_anno','rctd_anno','clean_dirs']
        for step in step_order:
            if step in self.step:
                getattr(self, step)()

def main():
    parsers = argparse.ArgumentParser()
    parsers.add_argument('--space_dir', help='space_dir', required=True)
    parsers.add_argument('--sc', help='sc', required=True)
    parsers.add_argument('--score_filter', help='score_filter', default=0)
    parsers.add_argument('--image_alpha', help='image_alpha', default=0.5)
    parsers.add_argument('--resolution', help='resolution', default=0.3)
    parsers.add_argument('--name', help='name', required=True)
    parsers.add_argument('--step', default='get_space_input,transfer_anno,rctd_anno,clean_dirs', help='comma-separated step')


    args = parsers.parse_args()
    runner = SpaceAnno(args.space_dir, args.sc, args.score_filter, args.image_alpha, args.resolution, args.name, args.step) 
    runner.run()

if __name__ == '__main__':
    main()
