import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
S6=pd.read_csv('sens_summary.csv',index_col=0); S7=pd.read_csv('stage7_ig_summary.csv',index_col=0)
A7=pd.read_csv('stage7_sets_agg.csv'); S8=pd.read_csv('stage8_summary.csv',index_col=0)
def diffs(k):
    out={}
    kk={'def':'default','pers':'personal'}[k]
    out['No exo mass']=(S6[f'red_{kk}_noMass']-S6[f'red_{kk}_base']).dropna()
    out['Onset at 30% GC']=(S6[f'red_{kk}_onset30']-S6[f'red_{kk}_base']).dropna()
    out['Initial guess = baseline sim']=(S7[f'red_{k}_igSim2']-S7[f'red_{k}_orig']).dropna()
    a=A7[A7.ctrl==k].set_index('participant'); out['Average of 5 muscle-parameter sets']=(a.reduction_of_mean_costs-a.nominal).dropna()
    out['Regularisation weight 1e-4']=(S8[f'red_{k}_wreg']-S8[f'red_{k}']).dropna()
    return out
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
BLUE='#2a78d6'; GREY='#9a9a9a'; INK='#2b2b2b'; ORANGE='#eb6834'
fig,axs=plt.subplots(1,2,figsize=(7.4,3.4),sharey=True)
for ax,k,title,gap in zip(axs,['def','pers'],['Default controller','Personal optimum'],[12.6-4.6,None]):
    D=diffs(k); names=list(D)
    for i,n in enumerate(names):
        y=len(names)-1-i; v=D[n]
        ax.scatter(v.values,np.full(len(v),y)+np.linspace(-0.12,0.12,len(v)),s=12,color=GREY,zorder=2,edgecolor='white',linewidth=0.4)
        ax.errorbar(v.mean(),y+0.3,xerr=v.std(),fmt='o',color=BLUE,ms=5,capsize=3,lw=1.2,zorder=3)
        ax.text(18.5,y+0.3,f'{v.mean():+.1f} (n={len(v)})',fontsize=7.5,color=BLUE,va='center',ha='right')
    ax.axvline(0,color=INK,lw=0.7)
    if gap: 
        ax.axvline(gap,color=ORANGE,lw=1.2,ls='--'); ax.text(gap+0.3,2.68,'gap to BioRob\n(12.6 − 4.6 = 8 pp)',fontsize=7,color=ORANGE,va='center',ha='left')
    ax.set_yticks(range(len(names))); ax.set_yticklabels(names[::-1]); ax.set_xlim(-13,19)
    ax.set_xlabel('Change in predicted reduction (pp)'); ax.set_title(title,fontsize=10,loc='left',color=INK)
fig.text(0.01,0.005,'Paired change vs the current pipeline. Grey: participants; blue: mean ± SD. Converged solves only.',fontsize=6.5,color='#666')
fig.tight_layout(rect=(0,0.03,1,1))
for ext in ('png','pdf'): fig.savefig(f'fig11_sensitivity_summary.{ext}',dpi=200)
