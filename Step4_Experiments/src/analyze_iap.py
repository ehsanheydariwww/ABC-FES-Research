"""Supplementary comparison, preserving all previously recorded primary results."""
from pathlib import Path
import argparse,json,itertools
import numpy as np,pandas as pd
from scipy.stats import friedmanchisquare,wilcoxon,rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--root',default=str(Path(__file__).resolve().parents[1]));p.add_argument('--primary-root',default=None);a=p.parse_args();root=Path(a.root);primary=Path(a.primary_root) if a.primary_root else root;out=root/'supplemental'/'results';fig=root/'supplemental'/'figures';fig.mkdir(parents=True,exist_ok=True)
read=lambda f:pd.read_csv(f,float_precision='round_trip')
r0=read(primary/'results/all_runs.csv');t0=read(primary/'results/traces.csv');r=read(out/'iap_runs.csv');t=read(out/'iap_traces.csv');pr=read(primary/'results/problems.csv');problems=pr.problem.tolist();classical=problems[:23];eng=problems[23:25];R=r0.seed.nunique();B=int(r0.evaluations.max());keys=['problem','algorithm','seed'];assert not r.duplicated(keys).any() and len(r)==len(problems)*R and (r.evaluations==B).all();assert set(r.algorithm)=={'IAP-ABC'} and set(r.seed)==set(r0.seed);assert np.isfinite(r[['score','objective','violation']]).all().all() and (r.score>=0).all() and (r.violation>=0).all();assert np.array_equal(r[keys].values,t[keys].values);y=t.iloc[:,3:].to_numpy();assert (np.diff(y,axis=1)<=0).all() and np.array_equal(y[:,-1],r.score.to_numpy());assert list(t.columns)==list(t0.columns)
for name,g in r.groupby('problem'):
 b=np.array([list(map(float,x.split(':'))) for x in pr.set_index('problem').loc[name,'bounds'].split(';')]);x=np.array([list(map(float,v.split(';'))) for v in g.x]);assert ((x>=b[:,0])&(x<=b[:,1])).all()
 if name=='PressureVessel':
  a,b,c,d=x.T;a=np.floor(a+.5)*.0625;b=np.floor(b+.5)*.0625;raw=.6224*a*c*d+1.7781*b*c*c+3.1661*a*a*d+19.84*a*a*c;v=np.maximum(0,.0193*c-a)/6.1875+np.maximum(0,.00954*c-b)/6.1875+np.maximum(0,1-(np.pi*c*c*d+4/3*np.pi*c**3)/1296000);assert np.allclose(raw,g.objective) and np.allclose(v,g.violation,atol=1e-12)
 if name=='Spring':
  a,b,c=x.T;raw=(c+2)*b*a*a;assert np.allclose(raw,g.objective);ok=g.violation.to_numpy()==0;a,b,c=a[ok],b[ok],c[ok];assert (b>a).all();assert (np.array([1-b**3*c/(71785*a**4),(4*b*b-a*b)/(12566*(b*a**3-a**4))+1/(5108*a*a)-1,1-140.45*a/(b*b*c),(a+b)/1.5-1])<=1e-12).all()
full=pd.concat([r0,r],ignore_index=True);tr=pd.concat([t0,t],ignore_index=True);methods=full.algorithm.unique().tolist()
focus=['ABC','FES-ABC-25','FES-ABC-50','FES-ABC-75','DIV-ABC','SAL-ABC']; plot_focus=['ABC','FES-ABC-50','IAP-ABC']
def mean(v):
 v=np.asarray(v);m=np.max(np.abs(v));return float(np.mean(v/m)*m) if m else 0.
def sd(v):
 v=np.asarray(v);m=np.max(np.abs(v));return float(np.std(v/m,ddof=1)*m) if m else 0.
def stat(v):return [mean(v),sd(v),float(np.min(v)),float(np.max(v)),float(np.median(v))] if len(v)>1 else ([float(v[0]),np.nan,float(v[0]),float(v[0]),float(v[0])] if len(v) else [np.nan]*5)
def w(x,y):
 d=np.asarray(x)-np.asarray(y);d=d[d!=0];n=len(d)
 if n==0:return 0.,1.,0.
 rr=rankdata(np.abs(d));signed=np.sign(d)*rr;wp=rr[d>0].sum();wn=rr[d<0].sum();res=wilcoxon(signed,alternative='two-sided',method='auto');return float(res.statistic),float(res.pvalue),float((wp-wn)/(wp+wn))
def holm(p):
 a=np.asarray(p);o=np.argsort(a);b=np.empty(len(a));b[o]=np.minimum(1,np.maximum.accumulate(a[o]*(len(a)-np.arange(len(a)))));return b
rows=[];er=[];comparisons=[];plotfloors=[]
for name in problems:
 g=r[r.problem==name];rows.append([name,len(g),*stat(g.score.values),g.scouts.mean(),int((g.score==0).sum())]);
 if name in eng:
  f=g[g.violation==0];best=f.loc[f.objective.idxmin()] if len(f) else None;er.append([name,len(f),len(g),*stat(f.objective.values),mean(g.violation),best.seed if best is not None else None,best.x if best is not None else ''])
 z=full[full.problem==name].pivot(index='seed',columns='algorithm',values='score')
 for m in focus:
  x,y=z[m].values,z['IAP-ABC'].values;comparisons.append([name,m,'IAP-ABC',*w(x,y),int((x<y).sum()),int((x==y).sum()),int((x>y).sum())])
 # Comparisons displayed for the same three methods, with identical plot floors.
 g=full[(full.problem==name)&full.algorithm.isin(plot_focus)];tt=tr[(tr.problem==name)&tr.algorithm.isin(plot_focus)];pos=np.r_[tt.iloc[:,3:].values.ravel(),g.score.values];pos=pos[pos>0];floor=max(np.nextafter(0.,1.),float(pos.min())/10) if len(pos) else 1e-16;plotfloors.append([name,floor]);
 def lg(x):return np.log10(np.where(x>0,x,floor))
 f,ax=plt.subplots(figsize=(6,3.2));
 for m in plot_focus:
  v=tt[tt.algorithm==m].iloc[:,3:].values;avg=np.array([mean(v[:,i]) for i in range(v.shape[1])]);ax.plot(np.asarray(tt.columns[3:],int),lg(avg),label=m,linewidth=1.5)
 ax.set(title=name,xlabel='Objective evaluations',ylabel='log10(mean score)' if name in eng else 'log10(mean error)');ax.legend(fontsize=8);ax.grid(alpha=.2);f.tight_layout();f.savefig(fig/f'{name}_convergence.png',dpi=145);plt.close(f)
 f,ax=plt.subplots(figsize=(6,3.2));vals=[g[(g.algorithm==m)&(g.violation==0)].objective.values if name in eng else lg(g[g.algorithm==m].score.values) for m in plot_focus];ax.boxplot(vals,tick_labels=plot_focus,showfliers=True);ax.set(title=name,ylabel='Feasible cost' if name in eng else 'log10(final error)');ax.tick_params(axis='x',labelsize=9);ax.grid(axis='y',alpha=.2);f.tight_layout();f.savefig(fig/f'{name}_boxplot.png',dpi=145);plt.close(f)
s=pd.DataFrame(rows,columns=['problem','runs','mean','std','best','worst','median','mean_scouts','zero_count']);s.to_csv(out/'iap_summary.csv',index=False);pd.DataFrame(er,columns=['problem','feasible_runs','runs','mean_cost','std_cost','best_cost','worst_cost','median_cost','mean_violation','best_seed','best_encoded_x']).to_csv(out/'iap_engineering.csv',index=False);pd.DataFrame(plotfloors,columns=['problem','zero_display_floor']).to_csv(out/'iap_plot_floors.csv',index=False)
wdf=pd.DataFrame(comparisons,columns=['problem','method','comparator','W','p_raw','rank_biserial','wins','ties','losses']);wdf['p_holm']=holm(wdf.p_raw);wdf.to_csv(out/'iap_wilcoxon.csv',index=False)
means=full[full.problem.isin(classical)].groupby(['problem','algorithm']).score.agg(mean).unstack().reindex(classical)[methods];ranks=means.rank(axis=1,method='average');ranks.to_csv(out/'joint_ranks_by_problem.csv');ranking=ranks.mean().sort_values();ranking.rename('average_rank').to_csv(out/'joint_friedman_ranks.csv');fr=friedmanchisquare(*[means[m] for m in methods]);rows=[]
for a,b in itertools.combinations(methods,2):rows.append([a,b,*w(ranks[a],ranks[b])])
post=pd.DataFrame(rows,columns=['method','comparator','W','p_raw','rank_biserial']);post['p_holm']=holm(post.p_raw);post.to_csv(out/'joint_posthoc.csv',index=False)
z=means; win_summary={m:{'wins':int((z[m]<z['IAP-ABC']).sum()),'ties':int((z[m]==z['IAP-ABC']).sum()),'losses':int((z[m]>z['IAP-ABC']).sum())} for m in focus};j={'additional_runs':len(r),'additional_evaluations':int(r.evaluations.sum()),'primary_runs':len(r0),'combined_runs':len(full),'combined_evaluations':int(full.evaluations.sum()),'wilcoxon_tests':len(wdf),'posthoc_tests':len(post),'friedman_chi2':float(fr.statistic),'friedman_p':float(fr.pvalue),'classical_mean_comparison_vs_iap':win_summary};(out/'iap_analysis.json').write_text(json.dumps(j,indent=2));print(json.dumps(j,indent=2));print(ranking);print(s[s.problem.isin(['Griewank','Step2_Griewank'])].to_string(index=False));print(pd.read_csv(out/'iap_engineering.csv').to_string(index=False));print(wdf.groupby('method').p_holm.agg(lambda x:(x<.05).sum()))
