import subprocess
import pandas as pd
import argparse
import os
import sys
from pathlib import Path
import time


sys.path.append("/SGRNJ06/randd/USER/wangjingshen/bioinfo_tools/")
from utils.utils import find_file, mkdir, logger, execute_cmd, make_space_input
pipeline_root = Path(__file__).resolve().parents[1]
from merge_circ_annotation import merge_circ_annotation
from build_circ_matrix import build_circ_matrix

class Circexplorer2():
    def __init__(self, chimeric:str, barcode:str, name:str, chimMultimapNmax:int, refFlat:str, reference_fa:str, match_window:int, no_fix:bool = False):
        self.chimeric = chimeric
        self.barcode = barcode
        self.name = name
        self.chimMultimapNmax = chimMultimapNmax
        self.refFlat = refFlat
        self.reference_fa = reference_fa
        self.match_window = match_window
        self.no_fix = no_fix


    def get_bc_umi_chimeric(self) -> None:
        mkdir(f'circexplorer2/{self.name}/01.chimeric/')
        if(self.chimMultimapNmax == 0):
            cmd1 = f'python {pipeline_root}/scripts/chim_add_barcode_umi.py --name {self.name}'
            execute_cmd(cmd1)
            self.chimeric = f'circexplorer2/{self.name}/01.chimeric/{self.name}_Chimeric.out.junction'
            cmd = [
                f'awk "NF==16" {self.chimeric} > circexplorer2/{self.name}/01.chimeric/{self.name}_valid_Chimeric.out.junction'
            ]
        else:
            cmd = [
                f'tail -n +2 {self.chimeric} | awk "NF==22" > circexplorer2/{self.name}/01.chimeric/{self.name}_valid_Chimeric.out.junction'
            ]
        execute_cmd(cmd)
    
    def circexplorer_parse(self) -> None:
        mkdir(f'circexplorer2/{self.name}/02.parse/')
        cmd = (f'/SGRNJ06/randd/USER/wangjingshen/soft/miniforge3/envs/circexplorer2_env/bin/CIRCexplorer2 parse '
               f'-t STAR '
               f'-b circexplorer2/{self.name}/02.parse/{self.name}_back_spliced_junction.bed '
               f'circexplorer2/{self.name}/01.chimeric/{self.name}_valid_Chimeric.out.junction ')
        execute_cmd(cmd)

    def circexplorer_anno(self) -> None:
        mkdir(f'circexplorer2/{self.name}/03.annotate/')
        cmd = (f'/SGRNJ06/randd/USER/wangjingshen/soft/miniforge3/envs/circexplorer2_env/bin/CIRCexplorer2 annotate '
               f'-r {self.refFlat} '
               f'-g {self.reference_fa} '
               f'-b circexplorer2/{self.name}/02.parse/{self.name}_back_spliced_junction.bed '
               f'-o circexplorer2/{self.name}/03.annotate/{self.name}_circularRNA_known.txt ')
        if self.no_fix:
            cmd += " --no-fix"
        execute_cmd(cmd)

    def build_mtx(self) -> None:
        mkdir(f'circexplorer2/{self.name}/04.matrix/')
        merge_circ_annotation(self.name, self.match_window)
        build_circ_matrix(self.name, self.barcode)

    def run(self) -> None:
        self.get_bc_umi_chimeric()
        self.circexplorer_parse()
        self.circexplorer_anno()
        self.build_mtx()

def main():
    parsers = argparse.ArgumentParser()
    parsers.add_argument('--chimeric', help='chimeric', required=True)
    parsers.add_argument('--barcode', help='barcode', required=True)
    parsers.add_argument('--name', help='name', required=True)
    parsers.add_argument('--chimMultimapNmax', default = 0, type =int, help='chimMultimapNmax')
    parsers.add_argument('--refFlat', help='refFlat', required=True)
    parsers.add_argument('--reference_fa', help='reference_fa', required=True)
    parsers.add_argument('--match_window', default = 10, type =int, help='match_window')
    parsers.add_argument("--no_fix", action="store_true", help="CIRCexplorer2 annotate --no-fix, disable BSJ coordinate correction")

    args = parsers.parse_args()
    runner = Circexplorer2(args.chimeric, args.barcode, args.name, args.chimMultimapNmax, args.refFlat, args.reference_fa, args.match_window, args.no_fix) 
    runner.run()

if __name__ == '__main__':
    main()
