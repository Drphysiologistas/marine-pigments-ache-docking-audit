"""Figures 1-4, rebuilt to match the Figure 6 house style.
Values transcribed from manuscript Tables 2 and 3 and from
S6_Donepezil_RMSD.csv; no value is estimated."""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, Patch

OK=['#E69F00','#56B4E9','#009E73','#0072B2','#D55E00','#CC79A7']
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['DejaVu Sans'],
 'font.size':8,'axes.labelsize':9,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
 'axes.linewidth':0.8,'pdf.fonttype':42,'hatch.linewidth':0.5})
W=7.28
def style(ax,axis='y'):
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.set_axisbelow(True); ax.grid(axis=axis,ls=':',lw=0.5,color='#bbbbbb')
def save(fig,n):
    for e in ('png','pdf'):
        fig.savefig(f'Figure_{n}.{e}',dpi=600,bbox_inches='tight',
                    facecolor='white',pad_inches=0.05)
    plt.close(fig)

# ---------------- Figure 1: workflow ----------------
fig,ax=plt.subplots(figsize=(W,2.45)); ax.set_xlim(0,10); ax.set_ylim(0,3.2); ax.axis('off')
blocks=[("Conformer screen","44 runs · v1.2.5\nseed 3101\nbox 28 × 20 × 25 Å",'#eef5f9',OK[3],1.0,'solid'),
        ("Box sensitivity","16 runs · v1.2.5\nseeds 3102–3103\n2 boxes × 4 ligands",'#eef5f9',OK[3],1.0,'solid'),
        ("Preliminary rerun\n(archived)","12 runs\nbuild f458505-mod\nseeds 4101–4102",'#f0f0f0','#888888',1.0,'dashed'),
        ("Extended-seed cohort\n(primary)","60 runs · v1.2.5\nseeds 4101–4110\n6 states × 10 seeds",'#fdf3e3',OK[0],1.9,'solid')]
xs=[]
for i,(head,det,fc,ec,lw,ls) in enumerate(blocks):
    x=0.10+i*2.47; xs.append(x)
    ax.add_patch(FancyBboxPatch((x,1.05),2.20,1.55,boxstyle="round,pad=0.02,rounding_size=0.06",
                 facecolor=fc,edgecolor=ec,lw=lw,linestyle=ls))
    ax.text(x+1.10,2.33,head,ha='center',va='center',weight='bold',fontsize=7.4,linespacing=1.2)
    ax.text(x+1.10,1.55,det,ha='center',va='center',fontsize=6.4,linespacing=1.45)
    if i<3:
        ax.annotate('',xy=(x+2.44,1.83),xytext=(x+2.24,1.83),
                    arrowprops={'arrowstyle':'-|>','color':'#666666','lw':1.2})
ax.annotate('',xy=(xs[3]+1.10,2.78),xytext=(xs[2]+1.10,2.78),
            arrowprops={'arrowstyle':'-|>','color':'#999999','lw':1.0,'linestyle':'dashed'})
ax.text((xs[2]+xs[3])/2+1.10,2.92,'superseded by',ha='center',fontsize=6.4,
        style='italic',color='#666666')
ax.add_patch(FancyBboxPatch((0.10,0.30),9.77,0.56,boxstyle="round,pad=0.02,rounding_size=0.06",
             facecolor='#f4f4f4',edgecolor='#888888',lw=0.9))
ax.text(5.0,0.665,'Independent quality-assurance checks',ha='center',va='center',
        weight='bold',fontsize=7.8)
ax.text(5.0,0.45,'donepezil pose recovery  ·  stereochemical signed-volume audit  ·  '
        'residue-contact descriptors  ·  chemical-identity checks',ha='center',va='center',fontsize=6.3)
ax.text(5.0,0.06,'Quality-assurance checks are analyses of archived outputs, not additional docking runs.',
        ha='center',va='center',fontsize=6.3,style='italic',color='#555555')
save(fig,1)

# ---------------- Figure 2: archived two-seed rerun ----------------
names=['Fucoxanthinol','Fucoxanthin','Astaxanthin','Phycocyanobilin',
       'Donepezil, neutral\n(reference)','Donepezil, protonated\n(reference)']
mean=[-12.285,-11.960,-10.485,-9.431,-11.990,-11.650]
rng =[0.150,0.240,0.110,0.012,0.020,0.040]
cols=OK[:4]+['#9e9e9e','#9e9e9e']
fig,ax=plt.subplots(figsize=(W,3.15))
y=np.arange(6)
for i in y:
    ax.barh(i,mean[i],height=0.62,color=cols[i],edgecolor='#333333',lw=0.5,
            hatch=('//' if i>=4 else None),
            xerr=rng[i]/2,error_kw={'ecolor':'#333333','elinewidth':0.9,'capsize':2.5,'capthick':0.9})
    ax.text(mean[i]-rng[i]/2-0.22,i,f'{mean[i]:.3f}',va='center',ha='left',fontsize=7.2)
ax.set_yticks(y); ax.set_yticklabels(names,fontsize=7.0,linespacing=1.3); ax.invert_yaxis()
ax.set_xlim(0,-14.3)                       # more negative to the right
ax.set_xlabel('Mean Vina score (kcal/mol); error bars show the range between two seeds')
style(ax,axis='x')
save(fig,2)

# ---------------- Figure 3: search-box sensitivity ----------------
comp=['Astaxanthin','Fucoxanthin','Fucoxanthinol','Phycocyanobilin']
orig=[-9.892,-11.899,-12.271,-9.399]; expd=[-11.182,-11.819,-12.367,-9.396]
delta=[-1.290,0.080,-0.096,0.003]; drange=[0.560,0.675,0.090,0.059]
fig,axes=plt.subplots(1,2,figsize=(W,3.2),gridspec_kw={'width_ratios':[1.3,1],'wspace':0.33})
a=axes[0]; x=np.arange(4); w=0.36
a.bar(x-w/2,orig,w,color=OK[1],edgecolor='#333333',lw=0.5,label='Original 28 × 20 × 25 Å')
a.bar(x+w/2,expd,w,color=OK[4],edgecolor='#333333',lw=0.5,hatch='//',label='Expanded 36 × 28 × 33 Å')
a.set_xticks(x); a.set_xticklabels(comp,rotation=20,ha='right',fontsize=7.0)
a.set_ylim(0,-15.6)
a.set_ylabel('Mean Vina score (kcal/mol)')
a.set_title('A   Paired box conditions',fontsize=8.5,fontweight='bold',loc='left',pad=7)
a.legend(frameon=False,fontsize=6.6,loc='upper right',bbox_to_anchor=(1.0,1.0)); style(a)
b=axes[1]; yy=np.arange(4)
for i in yy:
    b.barh(i,delta[i],height=0.5,color=(OK[4] if delta[i]<0 else OK[1]),
           edgecolor='#333333',lw=0.5,
           xerr=drange[i]/2,error_kw={'ecolor':'#333333','elinewidth':0.9,'capsize':2.5,'capthick':0.9})
    off=-(drange[i]/2+0.10) if delta[i]<0 else (drange[i]/2+0.10)
    b.text(delta[i]+off,i,f'{delta[i]:+.3f}',va='center',
           ha='right' if delta[i]<0 else 'left',fontsize=7.2)
b.axvline(0,color='#444444',lw=0.8)
b.set_yticks(yy); b.set_yticklabels(comp,fontsize=7.2); b.invert_yaxis()
b.set_xlim(-2.75,0.95)
b.set_xlabel('Expanded − original (kcal/mol)')
b.set_title('B   Mean paired difference',fontsize=8.5,fontweight='bold',loc='left',pad=7)
style(b,axis='x')
fig.text(0.5,-0.105,'Error bars show the observed range across two seeds per condition; '
         'no inferential uncertainty is implied.',ha='center',fontsize=6.4,
         style='italic',color='#555555')
save(fig,3)

# ---------------- Figure 4: geometric audits ----------------
fig,axes=plt.subplots(1,2,figsize=(W,3.0),gridspec_kw={'width_ratios':[1.25,1],'wspace':0.33})
a=axes[0]
prot=[0.931727,0.910490,0.940932]; neut=[0.982971,0.999163,0.995533]
a.plot([0,1,2],prot,'o',ms=6,color=OK[5],mec='black',mew=0.5,label='Protonated',zorder=3)
a.plot([3,4,5],neut,'s',ms=5.6,color=OK[3],mec='black',mew=0.5,label='Neutral',zorder=3)
a.axhline(2.0,ls='--',color=OK[4],lw=1.2)
a.text(5.45,1.96,'2.0 Å pose-recovery criterion',ha='right',va='top',fontsize=6.6,color=OK[4])
a.set_ylim(0,2.3); a.set_xlim(-0.6,5.6)
a.set_xticks(range(6)); a.set_xticklabels(['3101','3102','3103','3101','3102','3103'],fontsize=6.8)
a.set_xlabel('Random seed',labelpad=2)
a.set_ylabel('Unaligned symmetry-aware RMSD (Å)')
a.set_title('A   Donepezil pose recovery',fontsize=8.5,fontweight='bold',loc='left',pad=7)
a.legend(frameon=False,fontsize=6.8,loc='upper left',ncol=2,columnspacing=1.0)
style(a)
b=axes[1]
lab=['Fucoxanthin','Fucoxanthinol','All tested\ncentres']
b.barh([0,1,2],[100,100,100],height=0.52,color=[OK[2],OK[2],'#7fbfa6'],edgecolor='#333333',lw=0.5)
for i,t in enumerate(['24/24','22/22','46/46']):
    b.text(97,i,t,va='center',ha='right',fontsize=7.4,color='white',weight='bold')
b.set_yticks([0,1,2]); b.set_yticklabels(lab,fontsize=7.0,linespacing=1.3); b.invert_yaxis()
b.set_xlim(0,104); b.set_xticks([0,25,50,75,100])
b.set_xlabel('Centres retaining signed-volume\norientation (%)')
b.set_title('B   Stereochemical audit',fontsize=8.5,fontweight='bold',loc='left',pad=7)
style(b,axis='x')
save(fig,4)

from PIL import Image
for n in range(1,5):
    im=Image.open(f'Figure_{n}.png')
    print(f'Figure_{n}: {im.size[0]}x{im.size[1]} px -> {im.size[0]/600*25.4:.1f} mm at 600 dpi')
