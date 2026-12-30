from pathlib import Path
import argparse,shutil,hashlib
HERE=Path(__file__).resolve().parent
ROOT=next(p for p in HERE.parents if (p/'DPFA').is_dir() and (p/'scripts_benchmarking').is_dir())
def main(axis):
 source=HERE/'saved_supplements'/axis;out=ROOT/'results_benchmarking/b1'/axis.split('_')[-1]/'supplement';out.mkdir(parents=True,exist_ok=True)
 for p in source.iterdir():
  if p.is_file():
   shutil.copyfile(p,out/p.name)
   assert hashlib.sha256(p.read_bytes()).digest()==hashlib.sha256((out/p.name).read_bytes()).digest()
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('axis',choices=['benchmark_test_1_changes']);main(p.parse_args().axis)
