import pandas as pd, numpy as np
B='/mnt/user-data/uploads/BiExo_Paper/mt_exo_bilevel-paper/results_paper/'
E=pd.read_csv(B+'figdata/evals_unpowered.csv'); E=E[E.converged==1]
bl=pd.read_csv(B+'figdata/baselines.csv'); sim2=dict(zip(bl.participant,bl.sim2.astype(float)))
T=pd.read_csv(B+'analysis/stage8_results.csv'); print(T[['jobId','metCost','converged','peakExoTorque','exoNetWork','exoPosWork','message']].to_string())
T=T[T.converged==1]; c=dict(zip(T.jobId,T.metCost))
S7=pd.read_csv('stage7_ig_summary.csv',index_col=0)
rows=[]
for p in ['P%d'%i for i in range(1,8)]:
    g=E[E.participant==p]; d=g[g.jobId==p+'_default']
    cD=d.metCost.iloc[0] if len(d) else S7.loc[p,'def_igSim2']   # P3 default from Sim2 IG (as in stage5)
    cO=g.metCost.min(); s2w=c.get(p+'_sim2_wreg',np.nan)
    r=dict(participant=p,sim2=sim2[p],sim2_wreg=s2w,default=cD,default_wreg=c.get(p+'_default_wreg',np.nan),personal=cO,personal_wreg=c.get(p+'_personal_wreg',np.nan))
    r['red_def']=100*(r['sim2']-cD)/r['sim2']; r['red_def_wreg']=100*(s2w-r['default_wreg'])/s2w
    r['red_pers']=100*(r['sim2']-cO)/r['sim2']; r['red_pers_wreg']=100*(s2w-r['personal_wreg'])/s2w
    rows.append(r)
R=pd.DataFrame(rows).set_index('participant'); pd.set_option('display.width',250)
print(R.round(3))
for k in ['def','pers']:
    m=R[[f'red_{k}',f'red_{k}_wreg']].dropna(); dd=m.iloc[:,1]-m.iloc[:,0]
    print(f'{k}: n={len(m)} nominal {m.iloc[:,0].mean():.2f} ± {m.iloc[:,0].std():.2f} | Wreg1e-4 {m.iloc[:,1].mean():.2f} ± {m.iloc[:,1].std():.2f} | paired {dd.mean():+.2f} ± {dd.std():.2f} {dd.round(2).to_dict()}')
print('Sim2 change with Wreg (%):', (100*(R.sim2_wreg/R.sim2-1)).round(2).to_dict())
R.to_csv('stage8_summary.csv')
