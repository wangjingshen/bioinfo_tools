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

from chim_add_barcode_umi import chim_add_barcode_umi
from extract_reads_by_readsname import extract_reads_by_readsname
from prep_circtools import prep_circtools
from circ_add_barcode_umi import circ_add_barcode_umi


class Circtools():
    def __init__(self, celescope_dir:str, name:str, reference_fa:str, reference_gtf:str, repeats_gtf:str, outdir:str):
        self.celescope_dir = celescope_dir
        self.starsolo = f'{self.celescope_dir}/01.starsolo/'
        self.barcode = f'{self.celescope_dir}/outs/filtered/barcodes.tsv.gz'
        self.name = name
        self.reference_fa = reference_fa
        self.reference_gtf = reference_gtf
        self.repeats_gtf = repeats_gtf
        self.outdir = outdir
        self.outs = f'{self.outdir}/{self.name}/'


    def circtools_prep(self) -> None:
        mkdir(f'{self.outs}/01.chimeric/')
        chim_add_barcode_umi(self.celescope_dir, self.name)
        extract_reads_by_readsname(self.celescope_dir, self.name)
        
        #cmd1 = (f'samtools sort -o '
        #       f'{self.outs}/01.chimeric/{self.name}_Chimeric.out.bam '
        #       f'{self.outs}/01.chimeric/{self.name}_Chimeric_unsorted.bam ')
        #cmd2 = f'samtools index {self.outs}/01.chimeric/{self.name}_Chimeric.out.bam'
        #execute_cmd(cmd1)
        #execute_cmd(cmd2)
    
        #prep_circtools(self.starsolo, self.outs, self.name)

    def circtools_detect(self) -> None:
        cmd = (f'circtools detect @circtools/{self.name}/samplesheet '
              f'-B @circtools/{self.name}/bam_files.txt '
              f'-D '
              f'-R {self.repeats_gtf} '
              f'-an {self.reference_gtf} '
              f'-F '
              f'-M '
              f'-Nr 1 1 '
              f'-fg '
              f'-G '
              f'-A {self.reference_fa} '
              f'-O {self.outs}/02.circtools ')
        execute_cmd(cmd)

    def circtools_umi(self) -> None:
        circ_add_barcode_umi(self.name, self.barcode)

    def run(self) -> None:
        self.circtools_prep()
        self.circtools_detect()
        self.circtools_umi()


def main():
    parsers = argparse.ArgumentParser()
    parsers.add_argument('--celescope_dir', help='celescope_dir', required=True)
    parsers.add_argument('--name', help='name', required=True)
    parsers.add_argument('--reference_fa', help='reference_fa', required=True)
    parsers.add_argument('--reference_gtf', help='reference_gtf', required=True)
    parsers.add_argument('--repeats_gtf', help='repeats_gtf', required=True)
    parsers.add_argument('--outdir', help='outdir', required=True)

    args = parsers.parse_args()
    runner = Circtools(args.celescope_dir, args.name, args.reference_fa, args.reference_gtf, args.repeats_gtf, args.outdir) 
    runner.run()

if __name__ == '__main__':
    main()