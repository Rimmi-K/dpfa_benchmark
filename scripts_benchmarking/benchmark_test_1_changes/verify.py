from pathlib import Path
import sys,argparse
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'DPFA').is_dir() and (p/'scripts_benchmarking').is_dir())
common=Path(__file__).resolve().parent.parent/'check.py'
if not common.exists():common=ROOT/'scripts_benchmarking/final_comparison/check.py'
sys.path.insert(0,str(common.parent))
from check import main
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path);a=p.parse_args();main('benchmark_test_1_changes',a.output)
