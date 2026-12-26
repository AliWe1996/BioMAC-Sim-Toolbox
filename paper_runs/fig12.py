import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
BR=pd.read_csv('stage9_biorob.csv',index_col=0); TH=pd.read_csv('stage9_thesis.csv',index_col=0)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
BLUE='#2a78d6'; ORANGE='#eb6834'; AQUA='#1baf7a'; GREY='#9a9a9a'; INK='#2b2b2b'
cols=[('Thesis cohort\ncurrent pipeline',TH['red_def'],BLUE),
      ('BioRob cohort\ncurrent pipeline\n(var = SD)',BR['red_pipeSD'],ORANGE),
      ('BioRob cohort\nBioRob settings\n(no mass, Wreg 1e-4)',BR['red_bioRob'],ORANGE),
      ('BioRob cohort\ncurrent pipeline\n(var = SD²)',BR['red_pipeVar'],ORANGE),
      ('BioRob 2024\nmeasured',BR['measured'],AQUA)]
fig,ax=plt.subplots(figsize=(7.4,3.9))
for i,(lab,v,colr) in enumerate(cols):
    vv=v.dropna(); x=np.full(len(vv),i)+np.linspace(-0.12,0.12,len(vv))
    ax.scatter(x,vv,s=16,color=GREY,edgecolor='white',linewidth=0.5,zorder=2)
    ax.errorbar(i+0.25,vv.mean(),yerr=vv.std(),fmt='o',color=colr,ms=6,capsize=3,lw=1.4,zorder=3)
    ax.text(i+0.33,vv.mean(),f'{vv.mean():.1f}\nn={len(vv)}',fontsize=7.5,color=colr,va='center')
# paired lines within the BioRob cohort (pipeline SD vs BioRob settings)
for p in BR.index:
    a,b=BR.loc[p,'red_pipeSD'],BR.loc[p,'red_bioRob']
    if np.isfinite(a) and np.isfinite(b): ax.plot([1,2],[a,b],color=GREY,lw=0.6,alpha=0.5,zorder=1)
ax.axhline(12.6,color=ORANGE,lw=1,ls='--'); ax.text(-0.45,12.8,'BioRob 2024 simulated (12.6 %)',fontsize=7,color=ORANGE,va='bottom',ha='left')
ax.axhline(0,color=INK,lw=0.6)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[0] for c in cols],fontsize=7.5)
ax.set_ylabel('Metabolic reduction with the\ndefault controller (%)'); ax.set_xlim(-0.5,len(cols)-0.3)
fig.text(0.01,0.005,'Predicted reductions vs each participant\'s unpowered simulation; measured = baseline vs first adaptation trial. Converged solves only.',fontsize=6.5,color='#666')
fig.tight_layout(rect=(0,0.03,1,1))
for ext in ('png','pdf'): fig.savefig(f'fig12_biorob_cohort.{ext}',dpi=200)
