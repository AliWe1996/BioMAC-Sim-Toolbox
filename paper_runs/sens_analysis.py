import pandas as pd, numpy as np
B='/mnt/user-data/uploads/BiExo_Paper/mt_exo_bilevel-paper/results_paper/'
D=B+'figdata/'
s6=pd.read_csv(B+'analysis/stage6_results.csv'); s6b=pd.read_csv(B+'analysis/stage6b_results.csv')
geo=pd.read_csv(B+'analysis/stage6_geometry.csv')
S=pd.concat([s6,s6b]); S=S[S.converged==1]
E=pd.read_csv(D+'evals_unpowered.csv'); E=E[E.converged==1]
bl=pd.read_csv(D+'baselines.csv'); sim2=dict(zip(bl.participant,bl.sim2.astype(float)))
Ps=['P%d'%i for i in range(1,8)]
rows=[]
for p in Ps:
    g=E[E.participant==p]
    d=g[g.jobId==p+'_default']; c_def=d.metCost.iloc[0] if len(d) else np.nan
    c_opt=g.metCost.min()
    s2n=S[S.jobId.str.startswith(p+'_sim2_noMass')].metCost.min()
    def get(j):
        r=S[S.jobId==j]; return r.metCost.min() if len(r) else np.nan
    rows.append(dict(participant=p, sim2_mass=sim2[p], sim2_noMass=s2n,
        default_mass=c_def, personal_mass=c_opt,
        default_noMass=get(p+'_default_noMass'), personal_noMass=get(p+'_personal_noMass'),
        default_onset30=get(p+'_default_onset30'), personal_onset30=get(p+'_personal_onset30')))
R=pd.DataFrame(rows).set_index('participant')
R['massPenalty_pct']=100*(R.sim2_mass-R.sim2_noMass)/R.sim2_noMass
for c in ['default','personal']:
    R[f'red_{c}_base']=100*(R.sim2_mass-R[f'{c}_mass'])/R.sim2_mass
    R[f'red_{c}_noMass']=100*(R.sim2_noMass-R[f'{c}_noMass'])/R.sim2_noMass
    R[f'red_{c}_onset30']=100*(R.sim2_mass-R[f'{c}_onset30'])/R.sim2_mass
    R[f'red_{c}_vsNoExoWorn']=100*(R.sim2_noMass-R[f'{c}_mass'])/R.sim2_noMass   # device incl. mass vs same trial without device mass
pd.set_option('display.width',250); pd.set_option('display.max_columns',30)
print(R.round(3).T)
print('\npaired means (only participants with both values):')
for c in ['default','personal']:
    for cond in ['noMass','onset30']:
        m=R[[f'red_{c}_base',f'red_{c}_{cond}']].dropna()
        dd=m.iloc[:,1]-m.iloc[:,0]
        print(f'{c:8s} {cond:8s} n={len(m)}  base {m.iloc[:,0].mean():5.2f}  cond {m.iloc[:,1].mean():5.2f}  diff {dd.mean():+5.2f} ± {dd.std():.2f}  per-p {dd.round(2).to_dict()}')
print('\nmass penalty same-trial:', R.massPenalty_pct.round(2).to_dict(), 'mean', round(R.massPenalty_pct.mean(),2))
print(geo)
R.to_csv('sens_summary.csv')
print(S[['jobId','metCost','peakExoTorque','exoNetWork','exoPosWork']].sort_values('jobId').to_string())
