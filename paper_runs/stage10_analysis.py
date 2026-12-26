import pandas as pd, numpy as np
from scipy.stats import wilcoxon
B='/mnt/user-data/uploads/BiExo_Paper/mt_exo_bilevel-paper/results_paper/'
T=pd.read_csv(B+'analysis/stage10_results.csv'); print(T[['jobId','metCost','converged','peakExoTorque','exoNetWork','exoPosWork','message']].to_string())
T=T[T.converged==1]; c=dict(zip(T.jobId,T.metCost))
TH=pd.read_csv('stage9_thesis.csv',index_col=0); S8=pd.read_csv('stage8_summary.csv',index_col=0)
rows=[]
for p in TH.index:
    s2=c.get(p+'_sim2_bioStyle',np.nan)
    rows.append(dict(participant=p, sim2_cur=TH.loc[p,'sim2'], sim2_bio=s2,
        def_cur=TH.loc[p,'red_def'], def_wreg=S8.loc[p,'red_def_wreg'], def_sd=TH.loc[p,'red_def_SD'], def_bio=100*(s2-c.get(p+'_default_bioStyle',np.nan))/s2,
        pers_cur=TH.loc[p,'red_pers'], pers_wreg=S8.loc[p,'red_pers_wreg'], pers_sd=TH.loc[p,'red_pers_SD'], pers_bio=100*(s2-c.get(p+'_personal_bioStyle',np.nan))/s2))
R=pd.DataFrame(rows).set_index('participant'); pd.set_option('display.width',250); print(R.round(2))
for k in ['def','pers']:
    for v in ['cur','wreg','sd','bio']:
        x=R[f'{k}_{v}'].dropna(); print(f'{k}_{v:4s} {x.mean():6.2f} ± {x.std():.2f} (n={len(x)})')
    m=R[[f'{k}_cur',f'{k}_bio']].dropna(); d=m.iloc[:,1]-m.iloc[:,0]
    print(f'  paired bio - cur: {d.mean():+.2f} ± {d.std():.2f} (n={len(d)}), positive {int((d>0).sum())}/{len(d)}, Wilcoxon p={wilcoxon(d).pvalue:.3f}')
g=(R.pers_bio-R.def_bio).dropna(); print('personal - default (bioStyle): %.2f ± %.2f (n=%d) min %.2f'%(g.mean(),g.std(),len(g),g.min()))
print('Sim2 change bio vs current (%):',(100*(R.sim2_bio/R.sim2_cur-1)).round(1).to_dict())
R.to_csv('stage10_summary.csv')
