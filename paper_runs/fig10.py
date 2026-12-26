import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=pd.read_csv('stage7_ig_summary.csv',index_col=0); S=pd.read_csv('stage7_sets_long.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
BLUE='#2a78d6'; GREY='#9a9a9a'; INK='#2b2b2b'
fig,axs=plt.subplots(2,2,figsize=(7.4,6.4),gridspec_kw={'height_ratios':[1,1.05]})
for j,(c,title) in enumerate([('def','Default controller'),('pers','Personal optimum')]):
    ax=axs[0,j]
    for p,r in R.iterrows():
        a,b=r[f'red_{c}_orig'],r[f'red_{c}_igSim2']
        if np.isfinite(a) and np.isfinite(b): ax.plot([0,1],[a,b],color=GREY,lw=0.9,zorder=1)
        for x,v in ((0,a),(1,b)):
            if np.isfinite(v): ax.scatter(x,v,s=18,color=GREY,edgecolor='white',linewidth=0.5,zorder=2)
        if np.isfinite(a): ax.annotate(p,(0,a),xytext=(-6,0),textcoords='offset points',ha='right',va='center',fontsize=7,color=GREY)
        elif np.isfinite(b): ax.annotate(p,(1,b),xytext=(6,0),textcoords='offset points',ha='left',va='center',fontsize=7,color=GREY)
    m=R[[f'red_{c}_orig',f'red_{c}_igSim2']].dropna(); d=m.iloc[:,1]-m.iloc[:,0]
    ax.text(0.5,0.98,f'paired change {d.mean():+.1f} ± {d.std():.1f} pp (n={len(d)})',transform=ax.transAxes,ha='center',va='top',fontsize=8,color=BLUE)
    ax.axhline(0,color=INK,lw=0.6); ax.set_xticks([0,1]); ax.set_xticklabels(['Initial guess:\npowered-default sim\n(current pipeline)','Initial guess:\nunpowered baseline sim\n(BioRob)'],fontsize=8)
    ax.set_xlim(-0.5,1.5); ax.set_ylim(-7,21); ax.set_title(('A  ' if j==0 else '')+title,fontsize=10,loc='left',color=INK)
    ax=axs[1,j]; col='red_'+c
    Ps=sorted(S.participant.unique())
    for i,p in enumerate(Ps):
        g=S[S.participant==p]
        rs=g[g.set>0][col].dropna(); nom=g[g.set==0][col].iloc[0]
        ax.scatter(np.full(len(rs),i)+np.linspace(-0.12,0.12,len(rs)) if len(rs) else [],rs,s=14,color=GREY,zorder=2,edgecolor='white',linewidth=0.4)
        if np.isfinite(nom): ax.scatter(i,nom,marker='D',s=26,color=INK,zorder=3)
        allv=g[col].dropna(); ok=g.dropna(subset=['sim2',{'red_def':'default','red_pers':'personal'}[col]])
        if len(ok):
            k={'red_def':'default','red_pers':'personal'}[col]
            v=100*(ok.sim2.mean()-ok[k].mean())/ok.sim2.mean()
            ax.plot([i-0.28,i+0.28],[v,v],color=BLUE,lw=2,zorder=4)
    ax.axhline(0,color=INK,lw=0.6); ax.set_xticks(range(len(Ps))); ax.set_xticklabels(Ps); ax.set_ylim(-7,21); ax.set_xlim(-0.6,len(Ps)-0.4)
    ax.set_title(('B  ' if j==0 else '')+title+': 5 muscle-parameter sets',fontsize=10,loc='left',color=INK)
axs[0,0].set_ylabel('Predicted reduction vs\nunpowered reference (%)'); axs[1,0].set_ylabel('Predicted reduction vs\nunpowered reference (%)')
from matplotlib.lines import Line2D
h=[Line2D([],[],marker='D',ls='',color=INK,ms=5,label='nominal parameters'),Line2D([],[],marker='o',ls='',color=GREY,ms=4,label='randomised set (SD 10%)'),Line2D([],[],color=BLUE,lw=2,label='BioRob-style average over sets')]
axs[1,1].legend(handles=h,fontsize=7,frameon=False,loc='lower left')
fig.text(0.01,0.005,'Converged solves only. P1 default never converged with the exo mass; P6 personal converged for the nominal set only.',fontsize=6.5,color='#666')
fig.tight_layout(rect=(0,0.02,1,1))
for ext in ('png','pdf'): fig.savefig(f'fig10_initialguess_paramsets.{ext}',dpi=200)
