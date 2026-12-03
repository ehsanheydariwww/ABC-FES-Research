"""Reproduce supplementary IAP comparison without modifying archived outputs."""
from pathlib import Path
import argparse, os, subprocess, sys
import pandas as pd
root=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--primary-root',type=Path,default=root);p.add_argument('--output',type=Path,default=root/'reproduced_iap');p.add_argument('--threads',type=int,default=4);p.add_argument('--compiler',default='g++');a=p.parse_args()
primary=a.primary_root.resolve();out=a.output.resolve()
if out.exists():raise SystemExit('Output already exists; choose a fresh --output directory.')
if a.threads<1:raise SystemExit('Threads must be positive.')
r=pd.read_csv(primary/'results/all_runs.csv',usecols=['seed','evaluations']);seeds=sorted(r.seed.unique());B=int(r.evaluations.iloc[0]);assert seeds==list(range(100,100+len(seeds))) and (r.evaluations==B).all();assert B==40000 and len(seeds)==30,'Use complete primary results, not the quick run.'
res=out/'supplemental/results';res.mkdir(parents=True);exe=out/('iap.exe' if os.name=='nt' else 'iap');env=dict(os.environ,OMP_NUM_THREADS=str(a.threads))
subprocess.run([a.compiler,'-std=c++17','-O3','-fopenmp',str(root/'src/iap.cpp'),'-o',str(exe)],check=True,env=env)
subprocess.run([str(exe),str(B),str(len(seeds)),str(res),'test'],check=True,env=env)
subprocess.run([str(exe),str(B),str(len(seeds)),str(res)],check=True,env=env)
subprocess.run([sys.executable,str(root/'src/analyze_iap.py'),'--root',str(out),'--primary-root',str(primary)],check=True,env=env)
