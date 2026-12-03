from pathlib import Path
import argparse,json,itertools
import numpy as np,pandas as pd
from scipy.stats import friedmanchisquare,wilcoxon,rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--root',default='full');root=Path(p.parse_args().root);out=root/'results';fig=root/'figures';fig.mkdir(exist_ok=True)
r=pd.read_csv(out/'all_runs.csv',float_precision='round_trip');tr=pd.read_csv(out/'traces.csv',float_precision='round_trip');pr=pd.read_csv(out/'problems.csv');problems=pr.problem.tolist();classical=problems[:23];eng=problems[23:25];bridge=problems[25:];alg=r.algorithm.unique().tolist();fes=['FES-ABC-25','FES-ABC-50','FES-ABC-75'];focus=['ABC']+fes+['DIV-ABC','SAL-ABC'];R=r.seed.nunique();B=int(r.evaluations.max());keys=['problem','algorithm','seed'];assert not r.duplicated(keys).any() and len(r)==len(problems)*len(alg)*R and (r.evaluations==B).all();assert np.isfinite(r[['score','objective','violation']]).all().all() and (r.score>=0).all() and (r.violation>=0).all();assert np.array_equal(r[keys].values,tr[keys].values);y=tr.iloc[:,3:].to_numpy();assert (np.diff(y,axis=1)<=0).all() and np.array_equal(y[:,-1],r.score.to_numpy())
for name,g in r.groupby('problem'):
 b=np.array([list(map(float,x.split(':'))) for x in pr.set_index('problem').loc[name,'bounds'].split(';')]);x=np.array([list(map(float,v.split(';'))) for v in g.x]);assert ((x>=b[:,0])&(x<=b[:,1])).all()
 if name=='PressureVessel':
  a,b,c,d=x.T;a=np.floor(a+.5)*.0625;b=np.floor(b+.5)*.0625;raw=.6224*a*c*d+1.7781*b*c*c+3.1661*a*a*d+19.84*a*a*c;v=np.maximum(0,.0193*c-a)/6.1875+np.maximum(0,.00954*c-b)/6.1875+np.maximum(0,1-(np.pi*c*c*d+4/3*np.pi*c**3)/1296000);assert np.allclose(raw,g.objective) and np.allclose(v,g.violation,atol=1e-12)
 if name=='Spring':
  a,b,c=x.T;assert np.allclose((c+2)*b*a*a,g.objective);ok=g.violation.to_numpy()==0;a,b,c=a[ok],b[ok],c[ok];assert (b>a).all();assert (np.array([1-b**3*c/(71785*a**4),(4*b*b-a*b)/(12566*(b*a**3-a**4))+1/(5108*a*a)-1,1-140.45*a/(b*b*c),(a+b)/1.5-1])<=1e-12).all()
def mean(v):
 v=np.asarray(v);m=np.max(np.abs(v));return float(np.mean(v/m)*m) if m else 0.
def sd(v):
 v=np.asarray(v);m=np.max(np.abs(v));return float(np.std(v/m,ddof=1)*m) if m else 0.
def stat(v):return [mean(v),sd(v),float(np.min(v)),float(np.max(v)),float(np.median(v))] if len(v)>1 else ([float(v[0]),np.nan,float(v[0]),float(v[0]),float(v[0])] if len(v) else [np.nan]*5)
s=[];e=[]
for (name,a),g in r.groupby(['problem','algorithm'],sort=False):
 s.append([name,a,len(g),*stat(g.score.to_numpy()),g.scouts.mean(),g.mean_limit.mean(),g.wall_ms.median(),int((g.score==0).sum())]);
 if name in eng:
  f=g[g.violation==0];best=f.loc[f.objective.idxmin()] if len(f) else None;e.append([name,a,len(f),len(g),*stat(f.objective.to_numpy()),mean(g.violation),best.seed if best is not None else None,best.x if best is not None else ''])
s=pd.DataFrame(s,columns=['problem','algorithm','runs','mean','std','best','worst','median','mean_scouts','mean_limit','median_wall_ms','zero_count']);s.to_csv(out/'summary.csv',index=False);e=pd.DataFrame(e,columns=['problem','algorithm','feasible_runs','runs','mean_cost','std_cost','best_cost','worst_cost','median_cost','mean_violation','best_seed','best_encoded_x']);e.to_csv(out/'engineering.csv',index=False)
def w(x,y):
 d=np.asarray(x)-np.asarray(y);d=d[d!=0];n=len(d)
 if n==0:return 0.,1.,0.
 # Scale to prevent numerical problems for subnormal differences; preserve ranks.
 rr=rankdata(np.abs(d)); signed=np.sign(d)*rr;wp=rr[d>0].sum();wn=rr[d<0].sum();res=wilcoxon(signed,alternative='two-sided',method='auto');return float(res.statistic),float(res.pvalue),float((wp-wn)/(wp+wn))
def holm(p):
 a=np.asarray(p);o=np.argsort(a);b=np.empty(len(a));b[o]=np.minimum(1,np.maximum.accumulate(a[o]*(len(a)-np.arange(len(a)))));return b
rows=[]
for name in problems:
 z=r[r.problem==name].pivot(index='seed',columns='algorithm',values='score')
 for m in fes:
  for a in [x for x in alg if x!=m]:
   x,y=z[m].values,z[a].values;rows.append([name,m,a,*w(x,y),int((x<y).sum()),int((x==y).sum()),int((x>y).sum())])
 # SAL historical comparison retained separately in same family
 x,y=z['SAL-ABC'].values,z['ABC'].values;rows.append([name,'SAL-ABC','ABC',*w(x,y),int((x<y).sum()),int((x==y).sum()),int((x>y).sum())])
wdf=pd.DataFrame(rows,columns=['problem','method','comparator','W','p_raw','rank_biserial','wins','ties','losses']);wdf['p_holm']=holm(wdf.p_raw);wdf.to_csv(out/'wilcoxon.csv',index=False)
means=s[s.problem.isin(classical)].pivot(index='problem',columns='algorithm',values='mean').reindex(classical)[alg];ranks=means.rank(axis=1,method='average');ranks.to_csv(out/'ranks_by_problem.csv');ranking=ranks.mean().sort_values();ranking.rename('average_rank').to_csv(out/'friedman_ranks.csv');fr=friedmanchisquare(*[means[a] for a in alg]);rows=[]
for a,b in itertools.combinations(alg,2):rows.append([a,b,*w(ranks[a],ranks[b])])
post=pd.DataFrame(rows,columns=['method','comparator','W','p_raw','rank_biserial']);post['p_holm']=holm(post.p_raw);post.to_csv(out/'posthoc.csv',index=False)
# Bootstrap paired comparison of preselected alpha=.50 on the original Griewank setting.
z=r[r.problem=='Step2_Griewank'].pivot(index='seed',columns='algorithm',values='score');h=r[r.problem=='Step2_Griewank'].pivot(index='seed',columns='algorithm',values='hit');a=z.ABC.values;b=z['FES-ABC-50'].values;ix=np.random.default_rng(2026).integers(0,R,(10000,R));md=b[ix].mean(1)-a[ix].mean(1);ss=b[ix].std(1,ddof=1)-a[ix].std(1,ddof=1);d=h['FES-ABC-50'].values-h.ABC.values;hp=1. if np.all(d==0) else float(wilcoxon(d,alternative='less').pvalue);hyp={'runs':len(r),'evaluations':int(r.evaluations.sum()),'B':B,'R':R,'friedman_chi2':float(fr.statistic),'friedman_p':float(fr.pvalue),'wilcoxon_tests':len(wdf),'posthoc_tests':len(post),'ABC_success':int((h.ABC<=B).sum()),'FES_success':int((h['FES-ABC-50']<=B).sum()),'ABC_hit_mean':float(h.ABC.mean()),'FES_hit_mean':float(h['FES-ABC-50'].mean()),'H1_p':hp,'H2_delta':mean(b)-mean(a),'H2_CI':np.quantile(md,[.025,.975]).tolist(),'H3_delta':sd(b)-sd(a),'H3_CI':np.quantile(ss,[.025,.975]).tolist()};(out/'analysis.json').write_text(json.dumps(hyp,indent=2));s[s.algorithm.isin(focus+['FixedHalf','Fixed75'])].to_csv(out/'ablation.csv',index=False)
for name in problems:
 t=tr[tr.problem==name];g=r[r.problem==name];pos=np.r_[t.iloc[:,3:].values.ravel(),g.score.values];pos=pos[pos>0];floor=max(np.nextafter(0.,1.),float(pos.min())/10) if len(pos) else 1e-16
 def lg(x):return np.log10(np.where(x>0,x,floor))
 f,ax=plt.subplots(figsize=(6,3.2));
 for a in focus:
  v=t[t.algorithm==a].iloc[:,3:].values;avg=np.array([mean(v[:,i]) for i in range(v.shape[1])]);ax.plot(np.asarray(t.columns[3:],int),lg(avg),label=a,linewidth=1.5)
 ax.set(title=name,xlabel='Objective evaluations',ylabel='log10(mean score)' if name in eng else 'log10(mean error)');ax.legend(fontsize=7,ncol=2);ax.grid(alpha=.2);f.tight_layout();f.savefig(fig/f'{name}_convergence.png',dpi=145);plt.close(f)
 f,ax=plt.subplots(figsize=(6,3.2));vals=[g[(g.algorithm==a)&(g.violation==0)].objective.values if name in eng else lg(g[g.algorithm==a].score.values) for a in focus];ax.boxplot(vals,tick_labels=[a.replace('FES-ABC-','FES-') for a in focus],showfliers=True);ax.set(title=name,ylabel='Feasible cost' if name in eng else 'log10(final error)');ax.tick_params(axis='x',labelsize=8,rotation=20);ax.grid(axis='y',alpha=.2);f.tight_layout();f.savefig(fig/f'{name}_boxplot.png',dpi=145);plt.close(f)
 with (out/'plot_floors.csv').open('a' if name!=problems[0] else 'w') as f:f.write(('problem,zero_display_floor\n' if name==problems[0] else '')+f'{name},{floor:.17g}\n')
print(json.dumps(hyp,indent=2));print(ranking)
