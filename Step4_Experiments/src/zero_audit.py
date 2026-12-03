from pathlib import Path
from decimal import Decimal as D, localcontext
import pandas as pd

def audit(root):
 out=Path(root)/'results';r=pd.read_csv(out/'all_runs.csv',float_precision='round_trip');rows=[]
 with localcontext() as ctx:
  ctx.prec=120
  for q in r[r.score<=1e-323].itertuples():
   x=[D(v) for v in q.x.split(';')];name=q.problem.replace('Step2_','');v=None
   if name=='Sphere':v=sum(t*t for t in x)
   elif name=='Quartic':v=sum(D(i+1)*t**4 for i,t in enumerate(x))
   elif name=='SumSquares':v=sum(D(i+1)*t*t for i,t in enumerate(x))
   elif name=='BentCigar':v=x[0]**2+D('1e6')*sum(t*t for t in x[1:])
   elif name=='Discus':v=D('1e6')*x[0]**2+sum(t*t for t in x[1:])
   elif name=='Matyas':v=D('.26')*(x[0]**2+x[1]**2)-D('.48')*x[0]*x[1]
   elif name=='ThreeHumpCamel':a,b=x;v=2*a*a-D('1.05')*a**4+a**6/6+a*b+b*b
   elif name=='Schwefel222':
    z=D(1)
    for t in x:z*=abs(t)
    v=sum(abs(t) for t in x)+z
   elif name=='Schwefel12':
    v=D(0);t=D(0)
    for a in x:t+=a;v+=t*t
   elif name=='Schwefel221':v=max(abs(t) for t in x)
   if v is not None:
    rows.append([q.problem,q.algorithm,q.seed,q.score,str(v),bool(D(0)<v<D('1e-323'))])
 a=pd.DataFrame(rows,columns=['problem','algorithm','seed','recorded_score','recomputed_error_decimal','positive_below_1e_323']);a.to_csv(out/'zero_audit.csv',index=False);return a
if __name__=='__main__':
 import sys
 audit(sys.argv[1] if len(sys.argv)>1 else 'full')
