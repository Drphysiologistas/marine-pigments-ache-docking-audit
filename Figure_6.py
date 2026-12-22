import re,glob,statistics as st
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
d={}
for f in glob.glob('/home/claude/res/PRENAP_results/*.log'):
    m=re.match(r'(.+)_seed(\d+)\.log$',f.split('/')[-1])
    d.setdefault(m.group(1),{})[int(m.group(2))]=float(
        re.search(r'^\s*1\s+(-?\d+(?:\.\d+)?)',open(f).read(),re.M).group(1))
OK=['#E69F00','#56B4E9','#009E73','#0072B2','#D55E00','#CC79A7']
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['DejaVu Sans'],
 'font.size':8,'axes.labelsize':9,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'axes.linewidth':0.8})
keys=['Fucoxanthinol_conf11','Fucoxanthin_conf06','Astaxanthin_3S3S_conf08',
      'Phycocyanobilin_conf02','Donepezil_neutral','Donepezil_protonated']
lab=['Fucoxanthinol','Fucoxanthin','Astaxanthin','Phycocyanobilin','Donepezil\n(neutral)','Donepezil\n(protonated)']
seeds=sorted(d[keys[0]])
fig=plt.figure(figsize=(7.28,3.5))
gs=fig.add_gridspec(1,2,width_ratios=[1.42,1],wspace=0.32)
ax=fig.add_subplot(gs[0,0]); ax2=fig.add_subplot(gs[0,1])
data=[list(d[k].values()) for k in keys]
bp=ax.boxplot(data,widths=0.55,patch_artist=True,showfliers=False,
    medianprops=dict(color='black',lw=1.1),whiskerprops=dict(lw=0.8),
    capprops=dict(lw=0.8),boxprops=dict(lw=0.8))
for b,c in zip(bp['boxes'],OK): b.set(facecolor=c,alpha=0.35,edgecolor='black')
rng=np.random.default_rng(7)
for i,v in enumerate(data,1):
    ax.scatter(rng.normal(i,0.055,len(v)),v,s=9,color='black',alpha=0.6,zorder=3,linewidths=0)
ax.invert_yaxis(); ax.set_ylim(-8.88,-12.78)
for i,v in enumerate(data,1):
    ax.text(i,0.025,f"SD\n{st.stdev(v):.3f}",transform=ax.get_xaxis_transform(),
            ha='center',va='bottom',fontsize=6.2,color='#333333',linespacing=1.1)
ax.set_xticks(range(1,7)); ax.set_xticklabels(lab,rotation=30,ha='right')
ax.set_ylabel('Vina score (kcal/mol)')
ax.set_title('A   Seed dispersion under one identical protocol',fontsize=8.5,fontweight='bold',loc='left',pad=7)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.yaxis.grid(True,ls=':',lw=0.5,color='#bbbbbb'); ax.set_axisbelow(True)
A,B='Fucoxanthinol_conf11','Fucoxanthin_conf06'
a=[d[A][s] for s in seeds]; b=[d[B][s] for s in seeds]
x=np.arange(len(seeds)); inv=[b[i]<a[i] for i in x]
for i in x:
    if inv[i]: ax2.axvspan(i-0.42,i+0.42,color='#D55E00',alpha=0.12,lw=0,zorder=0)
    ax2.plot([i,i],[a[i],b[i]],color=('#D55E00' if inv[i] else '#b8b8b8'),
             lw=1.7 if inv[i] else 0.9,zorder=1)
ax2.plot(x,a,'o',ms=4.6,color=OK[0],mec='black',mew=0.4,label='Fucoxanthinol',zorder=3)
ax2.plot(x,b,'s',ms=4.3,color=OK[1],mec='black',mew=0.4,label='Fucoxanthin',zorder=3)
ax2.invert_yaxis(); ax2.set_ylim(-11.44,-12.70); ax2.set_xlim(-0.6,len(seeds)-0.4)
ax2.set_xticks(x); ax2.set_xticklabels([str(s) for s in seeds],rotation=90,fontsize=6.5)
ax2.set_xlabel('Random seed',labelpad=2); ax2.set_ylabel('Vina score (kcal/mol)')
ax2.set_title('B   Rank inversion between the two top-ranked pigments',fontsize=8.5,fontweight='bold',loc='left',pad=7)
h,l=ax2.get_legend_handles_labels()
h.append(Patch(facecolor='#D55E00',alpha=0.12)); l.append('Fucoxanthin ranks first (3/10)')
ax2.legend(h,l,frameon=False,fontsize=6.4,ncol=1,loc='lower left',
           bbox_to_anchor=(0.01,0.0),handletextpad=0.4,labelspacing=0.3)
ax2.spines['top'].set_visible(False); ax2.spines['right'].set_visible(False)
ax2.yaxis.grid(True,ls=':',lw=0.5,color='#bbbbbb'); ax2.set_axisbelow(True)
fig.savefig('Figure_6.png',dpi=600,bbox_inches='tight',facecolor='white')
fig.savefig('Figure_6.pdf',bbox_inches='tight',facecolor='white')
from PIL import Image
im=Image.open('Figure_6.png'); print(im.size, round(im.size[0]/600*25.4),'mm @600dpi')
