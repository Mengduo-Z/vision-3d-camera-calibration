"""Produce slide-ready charts from measured pairs, without smoothing."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from compare import read, ROOT

data=ROOT/'analysis'
s={r['case']:r for r in read(ROOT/'comparison.csv')}
pool=read(data/'pooled_zero.csv')[0]
profiles=read(ROOT/'profiles.csv')
blue='#154e7b'
rust='#c64c1d'
teal='#087568'
ink='#162f40'
grey='#496479'
grid='#d9e3eb'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
    'axes.spines.right':False,'axes.labelcolor':ink,'axes.edgecolor':grid,'ytick.color':grey,
    'xtick.color':grey,'text.color':ink,'axes.titlecolor':ink,'axes.titleweight':'bold',
    'axes.labelsize':10,'axes.linewidth':.8,'xtick.major.size':0,'ytick.major.size':0,
    'xtick.major.pad':6,'ytick.major.pad':6})
def style(ax):
    ax.grid(axis='y',color=grid,linewidth=.7)
    ax.set_axisbelow(True)
def output(fig,name):
    fig.savefig(data/(name+'.png'),dpi=180,facecolor='white')
    plt.close(fig)
def header(fig,title,sub,handles):
    fig.text(.067,.93,title,fontsize=19,weight='bold')
    fig.text(.067,.875,sub,color=grey,fontsize=11)
    fig.legend(handles=handles,loc='upper right',bbox_to_anchor=(.978,.982),frameon=False,ncol=2,
               fontsize=11,handlelength=2.3,columnspacing=1.5)
def water():
    fig,axes=plt.subplots(2,3,figsize=(13.6,6.85),gridspec_kw={'height_ratios':[2.05,1]})
    fig.subplots_adjust(left=.068,right=.977,top=.75,bottom=.18,wspace=.16,hspace=.22)
    header(fig,'Water load   /   Relative deflection',
           'Shared frontal reference    •    85 columns, 3 layers    •    Downward positive    •    Shaded bands define the end baseline and center',
           [Line2D([],[],color=blue,lw=2.5,label='Custom DIC'),Line2D([],[],color=rust,lw=1.8,ls='--',label='DICe')])
    for j,(view,title) in enumerate([('front','Front'),('left','Left oblique'),('right','Right oblique')]):
        key='water_'+view
        rows=[r for r in profiles if r['case']==key]
        x,a,b=np.array([[float(r[k]) for k in ['position_pct','custom_bend_mm','dice_bend_mm']] for r in rows]).T
        hi,lo=axes[:,j]
        for ax in (hi,lo):
            style(ax)
            ax.set(xlim=(0,100),xticks=[0,25,50,75,100])
            for start in [5,45,85]:
                ax.axvspan(start,start+10,facecolor='#eaf0f4',zorder=-1)
            ax.axhline(0,color='#98acba',lw=.8)
        hi.set_title(title,loc='left',pad=11)
        hi.set(ylim=(-1.5,4.35),yticks=[-1,0,1,2,3,4],xticklabels=[])
        hi.plot(x,a,color=blue,lw=2.65)
        hi.plot(x,b,color=rust,lw=1.85,dashes=(4,2.4))
        for i,k,col in [(0,'custom',blue),(1,'dice',rust)]:
            hi.text(.04,.90-i*.105,f"{float(s[key][k+'_bend_mm']):.3f} mm",color=col,
                    transform=hi.transAxes,weight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=1.0,alpha=.89))
        lo.plot(x,b-a,color=teal,lw=1.5)
        lo.set(ylim=(-.056,.056),yticks=[-.05,0,.05])
        lo.text(.5,-.43,f"Profile RMSE  {float(s[key]['bend_profile_rmse_mm']):.4f} mm",ha='center',color=teal,
                weight='bold',transform=lo.transAxes)
    axes[0,0].set_ylabel('Relative deflection (mm)')
    axes[1,0].set_ylabel('DICe minus custom\n(mm)')
    fig.text(.52,.027,'Position along the visible front edge (%)',ha='center',color=grey,fontsize=11)
    output(fig,'water_profiles')
def zero():
    fig,axes=plt.subplots(1,2,figsize=(13.6,5.75))
    fig.subplots_adjust(left=.07,right=.976,top=.72,bottom=.24,wspace=.19)
    header(fig,'Unloaded board   /   Camera motion',
        'G1 is a repeat at the same pose. The pooled result combines all six moved views (G2–G7).',
        [Line2D([],[],color=blue,lw=7,label='Custom DIC'),Line2D([],[],color=rust,lw=7,label='DICe')])
    x=np.arange(7)
    for ax,k,title,limit,unit in zip(axes,['vector_rms_mm','exx_rms_pct'],
                   ['Residual displacement RMS','Apparent axial strain RMS'],[.249,.91],['mm','%']):
        style(ax)
        ax.axvspan(-.5,.5,color='#edf3f7',zorder=-1)
        ax.set_title(title,loc='left',pad=12)
        ax.set(ylim=(0,limit),xlim=(-.5,6.5),xticks=x,xticklabels=['G'+str(i+1) for i in x],ylabel=unit)
        for offset,method,color in [(-.175,'custom',blue),(.175,'dice',rust)]:
            vals=[float(s['zero_g'+str(i+1)][method+'_'+k]) for i in x]
            ax.bar(x+offset,vals,.32,color=color)
        msg=f"G2–G7 pooled     {float(pool['custom_'+k]):.4f} {unit}   /   {float(pool['dice_'+k]):.4f} {unit}"
        ax.text(.5,-.23,msg,ha='center',transform=ax.transAxes,fontsize=11,weight='bold',color=ink)
    fig.text(.52,.038,'G1  Front repeat      G2  Left      G3  Right      G4  Low front      G5  High front      G6  High right      G7  High left',
             ha='center',color=grey,fontsize=10)
    output(fig,'zero_comparison')
if __name__=='__main__':
    water()
    zero()
