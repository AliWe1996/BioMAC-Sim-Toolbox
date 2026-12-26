import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=pd.read_csv('stage10_summary.csv',index_col=0)
invalid={('pers_bio','P4')}   # peak exo torque 2672 Nm (torque extrapolation exploited)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
BLUE='#2a78d6'; ORANGE='#eb6834'; GREY='#9a9a9a'; INK='#2b2b2b'
conds=[('cur','Current\npipeline'),('wreg','Wreg 1e-4\nonly'),('sd','SD tracking\nonly'),('bio','BioRob-style\n(SD + Wreg 1e-4)\n+ exo mass')]
fig,axs=plt.subplots(1,2,figsize=(7.6,3.8),sharey=True)
for ax,k,title in zip(axs,['def','pers'],['Default controller','Personal optimum (from current pipeline)']):
    for p in R.index:
        y=[R.loc[p,f'{k}_{c}'] for c,_ in conds]; ok=[np.isfinite(v) and (f'{k}_{c}',p) not in invalid for v,(c,_) in zip(y,conds)]
        xs=[i for i in range(4) if ok[i]]; ys=[y[i] for i in xs]
        ax.plot(xs,ys,color=GREY,lw=0.7,alpha=0.6,zorder=1); ax.scatter(xs,ys,s=14,color=GREY,edgecolor='white',linewidth=0.4,zorder=2)
        for i,(c,_) in enumerate(conds):
            if (f'{k}_{c}',p) in invalid: ax.scatter(i,y[i],s=22,facecolor='none',edgecolor=ORANGE,zorder=3); ax.annotate(f'{p}: invalid\n(peak torque 2672 Nm)',(i,y[i]),xytext=(-6,-14),textcoords='offset points',fontsize=6.5,color=ORANGE,ha='right')
    for i,(c,_) in enumerate(conds):
        v=R[f'{k}_{c}'].copy()
        for (col,p) in invalid:
            if col==f'{k}_{c}': v[p]=np.nan
        v=v.dropna(); colr=ORANGE if c=='bio' else BLUE
        ax.errorbar(i+0.2,v.mean(),yerr=v.std(),fmt='o',color=colr,ms=5,capsize=3,lw=1.2,zorder=4)
        ax.text(i+0.27,v.mean(),f'{v.mean():.1f}\nn={len(v)}',fontsize=7.5,color=colr,va='center')
    ax.axhline(12.6,color=ORANGE,lw=0.9,ls='--'); ax.axhline(0,color=INK,lw=0.6)
    ax.set_xticks(range(4)); ax.set_xticklabels([l for _,l in conds],fontsize=7.5); ax.set_xlim(-0.4,3.7)
    ax.set_title(title,fontsize=10,loc='left',color=INK)
axs[0].text(-0.35,12.8,'BioRob 2024 simulated (12.6 %)',fontsize=7,color=ORANGE,va='bottom')
axs[0].set_ylabel('Predicted metabolic reduction\nvs unpowered simulation (%)')
fig.text(0.01,0.005,'Thesis cohort. Grey: participants; mean ± SD of converged, valid solves. Controller geometry from the current Sim2 in all conditions.',fontsize=6.5,color='#666')
fig.tight_layout(rect=(0,0.03,1,1))
for ext in ('png','pdf'): fig.savefig(f'fig13_biorobstyle_thesis.{ext}',dpi=200)
