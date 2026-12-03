from pathlib import Path
import argparse,os,subprocess,sys,shutil,json,platform
import numpy,scipy,pandas,matplotlib
p=argparse.ArgumentParser(description='ABC/FES benchmark and statistical analysis')
p.add_argument('--mode',choices=['quick','full'],default='quick');p.add_argument('--threads',type=int,default=4);p.add_argument('--output');a=p.parse_args()
root=Path(__file__).resolve().parent;out=Path(a.output).resolve() if a.output else root/('quick_demo' if a.mode=='quick' else 'reproduced_full')
if out==root or out in [root/'results',root/'figures',root/'reports',root/'originals'] or (out/'results'/'all_runs.csv').exists():raise SystemExit('Choose a new output directory; existing results are preserved.')
out.mkdir(parents=True,exist_ok=True);res=out/'results';res.mkdir(exist_ok=True)
c=shutil.which(os.environ.get('CXX','g++'))
if not c:raise SystemExit('GCC/g++ with C++17 and OpenMP is required.')
B,R=(40000,30) if a.mode=='full' else (1000,3);env=dict(os.environ,OMP_NUM_THREADS=str(max(1,a.threads)))
def run(cmd):subprocess.run(list(map(str,cmd)),check=True,env=env)
for name in ['experiment','sensitivity']:
 exe=out/(name+('.exe' if os.name=='nt' else ''));run([c,'-O3','-std=c++17','-fopenmp',root/'src'/f'{name}.cpp','-o',exe]);
 if name=='experiment':
  run([exe,B,R,res,'test']);run([exe,B,R,res])
 else:run([exe,res/'sal_sensitivity.csv',B,R])
run([sys.executable,root/'src'/'analyze.py','--root',out]);run([sys.executable,root/'src'/'zero_audit.py',out]);
s=pandas.read_csv(res/'sal_sensitivity.csv');assert len(s)==18*R and (s.evaluations==B).all();s.groupby(['problem','W','delta']).agg(mean=('score','mean'),std=('score','std'),mean_scouts=('scouts','mean'),mean_limit=('mean_limit','mean')).reset_index().to_csv(res/'sal_sensitivity_summary.csv',index=False)
settings={'mode':a.mode,'compiler':subprocess.check_output([c,'--version'],text=True).splitlines()[0],'platform':platform.platform(),'python':sys.version.split()[0],'numpy':numpy.__version__,'scipy':scipy.__version__,'pandas':pandas.__version__,'matplotlib':matplotlib.__version__,'budget':B,'runs_per_combination':R,'seeds':[100,99+R],'main_problems':30,'configurations':12,'main_runs':30*12*R,'main_evaluations':30*12*R*B,'sensitivity_runs':18*R,'sensitivity_evaluations':18*R*B,'population':10,'threads':max(1,a.threads),'FES_alpha':[.25,.5,.75]};(res/'run_settings.json').write_text(json.dumps(settings,indent=2));print('Saved:',out)
