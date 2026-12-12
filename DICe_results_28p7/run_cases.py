"""Run DICe CLI for each image pair from the local data directory."""
import csv
import hashlib
from pathlib import Path
import subprocess
import argparse
import sys
import shutil
import os

here=Path(__file__).resolve().parent
def read(name):
    with (here/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def main():
    pairs=[p['case'] for p in read('pairs.csv')]
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dice', default=shutil.which("dice"),help="Path to the DICe CLI")
    parser.add_argument('cases',nargs='*',help='Optional subset of pairs from pairs.csv')
    args=parser.parse_args()
    if not args.dice:
        parser.error('Supply --dice with the path to the command-line executable.')
    exe=Path(shutil.which(args.dice) or args.dice).resolve(strict=True)
    for src in read('sources.csv'):
        if hashlib.sha256((here/'images'/src['image']).read_bytes()).hexdigest()!=src['sha256']:
            raise ValueError(f"Image hash changed: {src['image']}")
    (here/'logs').mkdir(exist_ok=True)
    failed=[]
    for case in args.cases or pairs:
        if case not in pairs:
            parser.error('Unknown case '+case)
        dest=here/'results'/case
        dest.mkdir(exist_ok=True,parents=True)
        if any('COORDINATE_X' in f.read_text(errors='ignore').upper() for f in dest.glob('*') if f.suffix.lower() in ['.txt','.csv']):
            print('Existing export, skipping',case)
            continue
        print('Running',case,flush=True)
        env=os.environ.copy()
        env['OMP_NUM_THREADS']='1'
        cmd=[str(exe),'-i','jobs/'+case+'.xml']
        result=subprocess.run(cmd,cwd=here,capture_output=True,timeout=240,env=env)
        log=result.stdout+b'\n'+result.stderr
        (here/'logs'/(case+'.log')).write_bytes(log)
        print(case,'exit:',result.returncode,'output:',[f.name for f in dest.glob('*')])
        if result.returncode or not any(dest.glob('*')):
            print(log.decode(errors='replace')[-1400:])
            failed.append(case)
    if failed:
        sys.exit('Check '+str(failed))
    subprocess.run([sys.executable,'-B','compare.py'],cwd=here,check=True)
if __name__=='__main__':
    main()
