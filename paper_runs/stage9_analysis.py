import pandas as pd, numpy as np
from scipy.stats import wilcoxon, spearmanr
B='/mnt/user-data/uploads/BiExo_Paper/mt_exo_bilevel-paper/results_paper/'
T=pd.read_csv(B+'analysis/stage9_results.csv'); T=T[T.converged==1]
c={j.replace('_igB2',''):v for j,v in zip(T.jobId,T.metCost)}
# measured BioRob savings (met_cost_per_trial.xlsx, baseline T1 vs first adaptation T3)
meas={'B1':(5.10,4.32),'B2':(4.18,3.92),'B4':(4.84,3.96),'B5':(4.81,3.99),'B6':(4.64,4.02),'B7':(4.56,3.63),'B8':(3.90,3.88)}
rows=[]
for b in ['B1','B2','B4','B5','B6','B7','B8']:
    r=dict(participant=b, measured=100*(meas[b][0]-meas[b][1])/meas[b][0])
    for cn in ['bioRob','pipeSD','pipeVar']:
        s2=c.get(f'{b}_sim2_{cn}',np.nan); d=c.get(f'{b}_default_{cn}',np.nan)
        r[f'sim2_{cn}']=s2; r[f'def_{cn}']=d; r[f'red_{cn}']=100*(s2-d)/s2
    rows.append(r)
BR=pd.DataFrame(rows).set_index('participant')
pd.set_option('display.width',250); pd.set_option('display.max_columns',30)
print('=== BioRob cohort'); print(BR.round(3))
for k in ['measured','red_bioRob','red_pipeSD','red_pipeVar']:
    v=BR[k].dropna(); print(f'{k:12s} {v.mean():6.2f} ± {v.std():.2f} (n={len(v)})')
m=BR[['red_pipeSD','red_pipeVar']].dropna(); print('pipeVar - pipeSD paired: %.2f ± %.2f (n=%d)'%((m.red_pipeVar-m.red_pipeSD).mean(),(m.red_pipeVar-m.red_pipeSD).std(),len(m)))
m=BR[['red_bioRob','red_pipeSD']].dropna(); print('pipeSD - bioRob paired: %.2f ± %.2f (n=%d)'%((m.red_pipeSD-m.red_bioRob).mean(),(m.red_pipeSD-m.red_bioRob).std(),len(m)))
# thesis cohort
E=pd.read_csv(B+'figdata/evals_unpowered.csv'); E=E[E.converged==1]
bl=pd.read_csv(B+'figdata/baselines.csv'); sim2=dict(zip(bl.participant,bl.sim2.astype(float)))
S7=pd.read_csv('stage7_ig_summary.csv',index_col=0)
rows=[]
for p in ['P%d'%i for i in range(1,8)]:
    g=E[E.participant==p]; d=g[g.jobId==p+'_default']
    cD=d.metCost.iloc[0] if len(d) else S7.loc[p,'def_igSim2']; cO=g.metCost.min()
    s2=c.get(p+'_sim2_thesisSD',np.nan)
    rows.append(dict(participant=p,sim2=sim2[p],sim2_SD=s2,red_def=100*(sim2[p]-cD)/sim2[p],red_def_SD=100*(s2-c.get(p+'_default_thesisSD',np.nan))/s2,
                     red_pers=100*(sim2[p]-cO)/sim2[p],red_pers_SD=100*(s2-c.get(p+'_personal_thesisSD',np.nan))/s2))
TH=pd.DataFrame(rows).set_index('participant'); print('\n=== Thesis cohort'); print(TH.round(3))
for k in ['def','pers']:
    m=TH[[f'red_{k}',f'red_{k}_SD']].dropna(); d=m.iloc[:,1]-m.iloc[:,0]
    print(f'{k}: n={len(m)} variance {m.iloc[:,0].mean():.2f} ± {m.iloc[:,0].std():.2f} | SD {m.iloc[:,1].mean():.2f} ± {m.iloc[:,1].std():.2f} | paired {d.mean():+.2f} ± {d.std():.2f}')
print('Sim2 change with SD tracking (%):',(100*(TH.sim2_SD/TH.sim2-1)).round(1).to_dict())
BR.to_csv('stage9_biorob.csv'); TH.to_csv('stage9_thesis.csv')
