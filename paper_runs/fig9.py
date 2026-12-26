import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=pd.read_csv('sens_summary.csv',index_col=0)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
BLUE='#2a78d6'; GREY='#9a9a9a'; INK='#2b2b2b'
fig,axs=plt.subplots(1,2,figsize=(7.2,3.3),sharey=True)
conds=[('base','Coded geometry\nwith exo mass'),('noMass','No exo mass'),('onset30','Onset at 30% GC\n(with mass)')]
for ax,c,title in zip(axs,['default','personal'],['Default controller','Personal optimum']):
    X=np.arange(3)
    for p,r in R.iterrows():
        y=[r[f'red_{c}_{k}'] for k,_ in conds]
        base=y[0]
        for j in (1,2):
            if np.isfinite(base) and np.isfinite(y[j]):
                ax.plot([0,j],[base,y[j]],color=GREY,lw=0.8,alpha=0.6,zorder=1)
        for j in range(3):
            if np.isfinite(y[j]): ax.scatter(X[j],y[j],s=18,color=GREY,zorder=2,edgecolor='white',linewidth=0.5)
        if np.isfinite(base): ax.annotate(p,(0,base),xytext=(-6,0),textcoords='offset points',ha='right',va='center',fontsize=7,color=GREY)
    for j,(k,_) in enumerate(conds):
        if j==0: continue
        m=R[[f'red_{c}_base',f'red_{c}_{k}']].dropna(); d=m.iloc[:,1]-m.iloc[:,0]
        ax.text(j,21.5,f'paired change\n{d.mean():+.1f} ± {d.std():.1f} pp\n(n={len(d)})',ha='center',va='top',fontsize=7.5,color=BLUE)
    ax.axhline(0,color=INK,lw=0.6)
    ax.set_xticks(X); ax.set_xticklabels([l for _,l in conds],fontsize=8); ax.set_xlim(-0.6,2.5); ax.set_ylim(-9,22)
    ax.set_title(title,fontsize=10,loc='left',color=INK)
axs[0].set_ylabel('Predicted metabolic reduction vs\nunpowered reference (%)')
fig.text(0.01,0.005,'Grey: participants (lines pair each condition with the coded baseline). Blue: mean ± SD of the paired change (converged solves only).\n'
         'Onset 30% undefined for P3, P4.',fontsize=6.5,color='#666')
fig.tight_layout(rect=(0,0.03,1,1))
for ext in ('png','pdf'): fig.savefig(f'fig9_sensitivity_mass_onset.{ext}',dpi=200)
