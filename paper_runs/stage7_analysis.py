import pandas as pd, numpy as np, sys
from scipy.stats import wilcoxon
B='/mnt/user-data/uploads/BiExo_Paper/mt_exo_bilevel-paper/results_paper/'
E=pd.read_csv(B+'figdata/evals_unpowered.csv'); E=E[E.converged==1]
bl=pd.read_csv(B+'figdata/baselines.csv'); sim2=dict(zip(bl.participant,bl.sim2.astype(float)))
T=pd.read_csv(B+'analysis/stage7_results.csv'); T=T[T.converged==1]
cost=dict(zip(T.jobId,T.metCost))
Ps=['P%d'%i for i in range(1,8)]
red=lambda ref,c: 100*(ref-c)/ref
rows=[]; setrows=[]
for p in Ps:
    g=E[E.participant==p]; d=g[g.jobId==p+'_default']
    cD0=d.metCost.iloc[0] if len(d) else np.nan; cO0=g.metCost.min()
    r=dict(participant=p, sim2=sim2[p], def_orig=cD0, pers_orig=cO0,
           def_igSim2=cost.get(p+'_default_igSim2',np.nan), pers_igSim2=cost.get(p+'_personal_igSim2',np.nan))
    for k in ['def_orig','pers_orig','def_igSim2','pers_igSim2']: r['red_'+k]=red(sim2[p],r[k])
    rows.append(r)
    # parameter sets: 0 = nominal
    for s in range(0,5):
        if s==0: s2,cd,co=sim2[p],cD0,cO0
        else: s2,cd,co=[cost.get(f'{p}_{x}_rand{s}',np.nan) for x in ('sim2','default','personal')]
        setrows.append(dict(participant=p,set=s,sim2=s2,default=cd,personal=co,red_def=red(s2,cd),red_pers=red(s2,co)))
R=pd.DataFrame(rows).set_index('participant'); S=pd.DataFrame(setrows)
pd.set_option('display.width',250); pd.set_option('display.max_columns',40)
print('=== Step 2: initial guess (Sim3/own solution vs Sim2)'); print(R.round(3))
for c in ['def','pers']:
    m=R[[f'red_{c}_orig',f'red_{c}_igSim2']].dropna(); d=m.iloc[:,1]-m.iloc[:,0]
    print(f'{c}: n={len(d)} orig {m.iloc[:,0].mean():.2f} igSim2 {m.iloc[:,1].mean():.2f}  diff {d.mean():+.2f} ± {d.std():.2f}  per-p {d.round(2).to_dict()}')
print('\n=== Step 3: parameter sets'); print(S.round(3).to_string())
agg=[]
for p,g in S.groupby('participant'):
    for c,col in [('def','default'),('pers','personal')]:
        ok=g.dropna(subset=['sim2',col])
        a=dict(participant=p,ctrl=c,n_sets=len(ok),nominal=g[g.set==0]['red_'+c].iloc[0],
               mean_of_set_reductions=ok['red_'+c].mean(), sd_across_sets=ok['red_'+c].std(),
               reduction_of_mean_costs=red(ok.sim2.mean(),ok[col].mean()) if len(ok) else np.nan,
               min_set=ok['red_'+c].min(), max_set=ok['red_'+c].max())
        agg.append(a)
A=pd.DataFrame(agg); print(A.round(2).to_string())
for c in ['def','pers']:
    a=A[A.ctrl==c]
    print(f'{c}: nominal {a.nominal.mean():.2f} ± {a.nominal.std():.2f} (n={a.nominal.notna().sum()}) | 5-set avg (BioRob-style, reduction of mean costs) {a.reduction_of_mean_costs.mean():.2f} ± {a.reduction_of_mean_costs.std():.2f} (n={a.reduction_of_mean_costs.notna().sum()}) | within-participant SD across sets {a.sd_across_sets.mean():.2f}')
    both=a.dropna(subset=['nominal','reduction_of_mean_costs']); d=both.reduction_of_mean_costs-both.nominal
    print(f'   paired 5-set minus nominal: {d.mean():+.2f} ± {d.std():.2f} (n={len(d)})')
print('\nSim2 spread across sets (% of nominal):', S.groupby('participant').apply(lambda g: round(100*(g.sim2.max()-g.sim2.min())/g.sim2.iloc[0],1)).to_dict())
R.to_csv('stage7_ig_summary.csv'); S.to_csv('stage7_sets_long.csv',index=False); A.to_csv('stage7_sets_agg.csv',index=False)
