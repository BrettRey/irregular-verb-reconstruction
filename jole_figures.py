"""Render the seven figures and Table S8 inputs from the project root."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'axes.labelsize':12,'xtick.labelsize':12,'ytick.labelsize':12,'legend.fontsize':12})
import csv
import numpy as np
from scipy.optimize import minimize
from matplotlib.lines import Line2D
base=Path('results')
blue,red,ink,gray='#24557C','#AC402C','#202B36','#566571'
from matplotlib import font_manager
width=178/25.4
for font in Path('figure-fonts').glob('SourceSans*-*.ttf'):
    font_manager.fontManager.addfont(font)
family='Source Sans Pro'
plt.rcParams.update({'font.family':family,'font.sans-serif':[family],'font.size':12,
    'mathtext.fontset':'custom','mathtext.rm':family,'mathtext.it':family+':italic',
    'mathtext.cal':'Source Sans 3:italic','mathtext.sf':family,'mathtext.fallback':None,'pdf.fonttype':42,
    'text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,
    'axes.grid':False,'savefig.bbox':None,'savefig.facecolor':'white','savefig.transparent':False})
def rows(path):
    with open(path) as f:return list(csv.DictReader(f))
def clean(ax):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=7)
    ax.set_axisbelow(True)
    ax.grid(axis='x',color='#dce3e8',linewidth=.7)
def save(fig,tag):
    for ext in ['pdf','png']:
        fig.savefig(base/f'jole-{tag}.{ext}',dpi=300)
    plt.close(fig)
def number(x):return f'{x:.3f}'.replace('-','−')
sources=['CELEX','BNC0','BNC0.5']
ledger=rows('jole-class-counts.csv')
switch={r['source']:r for r in rows('historical/cohort_switch.csv') if r['mid']=='1100'}
# Figure 1. Keep calendar time proportional, including the unused part.
s=switch['CELEX']
vals=[float(s[k]) for k in ['original','early_with_slink','early_without_slink']]
counts=np.array([int(ledger[0][str(t)]) for t in (800,1100,2000)])
assert list(counts)==[12,9,1]

# All lines use log(rate per 1200 years) at 1000 occurrences per million
# as intercept. Convert both axes to labelled natural units for display.
def regression(block,omit=False,early=False,mid=1100):
    f=np.array([float(r['centre'])*1e6 for r in block])
    rates=[]
    for i,r in enumerate(block):
        n=np.array([int(r[t]) for t in ('800','1100','2000')])-int(i==0 and omit)
        keep=n>0
        if i==0 and early:keep[-1]=False
        rates.append(-np.polyfit(np.array([0.,(mid-800)/1200,1.])[keep],np.log(n[keep]),1)[0])
    return f,np.array(rates),np.polynomial.polynomial.polyfit(np.log(f/1000),np.log(rates),1)

def rate(ab,x):
    return np.exp(ab[0]+ab[1]*np.log(x/1000))/1.2

def axes_for_fit(ax,compact=False):
    ax.set(xscale='log',yscale='log',xlim=(1.6 if compact else 3.4,2300),ylim=(.055,5 if compact else 3.9))
    ax.set_xticks([10,100,1000],['10','100','1000'])
    ax.set_yticks([.1,.5,2],['0.1','0.5','2'])
    ax.minorticks_off()
    ax.tick_params(length=0,pad=4)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(True,color='#dce3e8',lw=.65)

fig=plt.figure(figsize=(width,4.95))
grid=fig.add_gridspec(3,2,left=.177,right=.971,bottom=.155,top=.89,
                      width_ratios=[1,1.18],hspace=.22,wspace=.39)
a=fig.add_subplot(grid[:,0])
clean(a);a.grid(False);a.set_ylim(-.5,2.94)
a.set_title('(a) Irregular verbs by year',fontsize=13,weight='normal',pad=12)
a.set_xlim(700,2100);a.set_xticks([800,1100,2000])
a.set_yticks([2.44,1.22,0],['All dates','Stop at 1100','Stop at 1100\nwithout $slink$'])
a.axvspan(1100,2000,ymin=.02,ymax=.64,color='#F8EAE5')
a.text(1550,.61,'900 years\nomitted',ha='center',va='center',color=red)
a.set_xlabel('Year',labelpad=8)
for i,x in enumerate(vals):
    y=2.44-i*1.22;c=red if i else blue
    a.plot([800,1100 if i else 2000],[y,y],color=c,lw=2)
    for year,n in zip([800,1100,2000],counts-int(i==2)):
        skip=year==2000 and i>0
        a.scatter(year,y,s=510,facecolor='white' if skip else c,edgecolor=c,zorder=3,clip_on=False)
        a.text(year,y,str(n),ha='center',va='center',color=c if skip else 'white',zorder=4)
    ax=fig.add_subplot(grid[i,1])
    axes_for_fit(ax)
    f,rates,ab=regression(ledger[:4],omit=i==2,early=i==1)
    np.testing.assert_allclose(ab[1],x,atol=1e-9)
    if not i:
        original=ab
        original_point=(f[0],rates[0]/1.2)
        ax.set_title('(b) Rate per 1000 years',fontsize=13,weight='normal',pad=12)
    else:
        ax.plot(f,rate(original,f),color=gray,ls='--',lw=1.3)
        ax.scatter(*original_point,s=66,facecolor='white',edgecolor=gray,
                   lw=1,linestyle=(0,(2.15,1.5)),zorder=3)
    ax.plot(f,rate(ab,f),color=c,lw=1.8)
    if i==0:fixed_rates=rates[1:].copy()
    np.testing.assert_array_equal(rates[1:],fixed_rates)
    ax.scatter(f,rates/1.2,s=[76,39,39,39],color=[c]+['#777777']*3,
               edgecolor='white',lw=.8,zorder=4)
    ax.text(.98,.91,r'$\mathcal{β}$ = '+number(x),transform=ax.transAxes,ha='right',va='top',color=c,backgroundcolor='white')
    if i<2:ax.tick_params(labelbottom=False)
    else:ax.set_xlabel('Frequency per million verbs',labelpad=11)
save(fig,'dates-fits')
# Figure 2. Fixed boundaries, grouped maximum likelihood for all sources.
method_colours=(blue,red,'#007E50')
omissions=rows('historical/cohort_omissions.csv')
def grouped(block,omit,mid=1100):
    f=np.array([float(r['centre'])*1000 for r in block])
    y=np.array([[int(r[t]) for t in ('800','1100','2000')] for r in block])
    y[0]-=omit
    def loss(ab):
        h=np.exp(ab[0]+ab[1]*np.log(f))[:,None]*[(mid-800)/1200,(2000-mid)/1200]
        return np.sum(h*y[:,1:]+np.diff(y,axis=1)*np.log(-np.expm1(-h)))
    fit=minimize(loss,[-1.,-.5],method='BFGS')
    assert np.max(abs(fit.jac))<1e-4
    return fit.x
est=[]
for src in sources:
    block=[r for r in ledger if r['series']==src][:4]
    assert block[0]['verbs_inferred']=='slink' and block[0]['2000']=='1'
    pair=[]
    for omit in [0,1]:
        r,=[r for r in omissions if r['source']==src and r['mid']=='1100' and r['edges']=='frozen' and r['bins']=='5' and r['unit']==('verb' if omit else 'full') and r['removed']==('slink' if omit else '')]
        pair.append([float(r['beta']),grouped(block,omit)[1],float(r['mean'])])
    est.append(np.array(pair).T)
    print(src,est[-1])
    np.testing.assert_allclose(est[-1][0],[float(switch[src][k]) for k in ['original','early_without_slink']])
np.save(base/'jole-estimates.npy',est)
fig,ax=plt.subplots(figsize=(width,4.6))
fig.subplots_adjust(left=.243,right=.96,top=.84,bottom=.17)
clean(ax);ax.axvline(0,color=gray,lw=1.25)
ax.set_xlim(-.085,.143);ax.set_xticks([-.06,-.03,0,.03,.06,.09,.12])
ax.set_ylim(-1.85,10.6)
ax.set_yticks([8,4,0],['CELEX','BNC\nAmbiguous tags\nomitted','BNC\nAmbiguous tags\nat half weight'])
for y in [2,6]:ax.axhline(y,color='#dce3e8',lw=.8)
for j,ar in enumerate(est):
    for i,(x,z) in enumerate(ar):
        y=9-4*j-i;delta=z-x
        col=method_colours[i]
        ax.plot([0,delta],[y,y],color=col,lw=1.8)
        ax.scatter(delta,y,marker=['o','s','D'][i],s=42,color=col,zorder=5)
        ax.text(delta+np.sign(delta)*.005,y,f'{delta:+.3f}'.replace('-','−'),
                va='center',ha='left' if delta>=0 else 'right',color=col,fontsize=12,
                bbox=dict(facecolor='white',edgecolor='none',pad=.6))
ax.text(-.004,10,'Steeper',ha='right',backgroundcolor='white')
ax.text(.004,10,'Shallower',backgroundcolor='white')
ax.set_xlabel('Change in $\\mathcal{β}$ after omitting $slink$',labelpad=9)
ax.legend(handles=[Line2D([],[],marker=m,color=c,ls='',label=l) for m,c,l in zip('osD',method_colours,['Regression','Grouped survival','Individual survival'])],loc='lower center',bbox_to_anchor=(.36,1.04),ncol=3,frameon=False,handletextpad=.25,columnspacing=1.2)
save(fig,'reversal')
# Figure 3. Each panel uses the same paired errors and denominator.
fig,axes=plt.subplots(1,2,figsize=(width,4.45),sharey=True,sharex=True)
fig.subplots_adjust(left=.185,right=.971,wspace=.23,bottom=.25,top=.85)
labels=['Baseline','$\\mathcal{β}$ = −0.35','$\\mathcal{β}$ = −0.65','Slower late rate','Faster late rate','Higher hazard','Lower hazard']
check=Path('jole-round6-checks/paired.txt').read_text().splitlines()
for j,ax in enumerate(axes):
    clean(ax);ax.axvline(0,color=gray,lw=1.1)
    ax.set_title(['Fit counts jointly','Retain the final zero'][j],weight='normal',fontsize=14,pad=11)
    ax.set_xlim(-.031,.015)
    ax.set_xticks([-.03,-.02,-.01,0,.01],['−0.03','−0.02','−0.01','0','0.01'])
    ax.set_yticks(range(7),labels[::-1])
    ax.set_ylim(-.6,7.35)
    for x,align,label in [(-.0011,'right','Lower error'),(.0011,'left','Higher error')]:
        ax.text(x,6.9,label,ha=align,va='center',fontsize=12,color=ink,bbox=dict(facecolor='white',edgecolor='none',pad=.6))
    for design,off,marker,col,lbl in [('center',.14,'o',blue,'Class centres'),('exact',-.14,'s',red,'Individual frequencies')]:
        diff=[];err=[]
        for i in range(7):
            z=np.load(base/f'zero_{design}_{i}.npz')
            e=np.stack([z[k] for k in ['published','discard_zero','grouped']])-z['truth'][0]
            e=e[:,np.isfinite(e).all(0)]
            a,b=e[j:j+2];n=len(a)
            x,y=np.sqrt(np.mean(e[j:j+2]**2,axis=1))
            diff.append(y-x);err.append(np.std(b*b/(2*y)-a*a/(2*x),ddof=1)/np.sqrt(n))
            row,=[r for r in check if r.startswith(f'{design} {i} ')]
            assert n==int(row.split()[3]) and abs(diff[-1]+float(row.split('[')[1].rstrip(']').split()[2+j]))<5.1e-7
        ax.errorbar(diff,6-np.arange(7)+off,xerr=1.96*np.array(err),fmt=marker,color=col,capsize=2,ms=5,label=lbl)
fig.text(.56,.125,'Change in RMSE of $\\mathcal{β}$',ha='center')
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.51,.002),frameon=False,ncol=2)
save(fig,'matched')

# Supplement S1. Log rate ratios and an expanded linear view around doubling.
data=[r.split() for r in Path('jole-round5-checks/selection.txt').read_text().splitlines() if r.startswith('1100 84 ')]
mult={r[2]:float(r[-1]) for r in map(str.split,Path('jole-round5-checks/conditional.txt').read_text().splitlines()) if r[:2]==['fixed','rate']}
fig,axes=plt.subplots(1,2,figsize=(width,3.52),sharey=True)
fig.subplots_adjust(wspace=.22,left=.185,right=.96,top=.84,bottom=.235)
for i,ax in enumerate(axes):
    clean(ax)
    if i==0:
        ax.set_xscale('log',base=2)
        ax.set_xlim(.42,17)
        ax.set_xticks([.5,1,2,4,8,16],['½','1','2','4','8','16'])
        ax.set_xlabel('Log scale',labelpad=6)
    else:
        ticks=[1.94,1.97,2.00,2.03,2.06]
        assert all(ticks[0]<x<ticks[-1] for x in mult.values())
        ax.set_xlim(ticks[0],ticks[-1])
        ax.set_xticks(ticks,[f'{x:.2f}' for x in ticks])
        ax.set_xlabel('Expanded linear scale',labelpad=6)
    ax.set_yticks(range(6),['Complete','16','4','2','1','½']);ax.set_ylim(-.5,5.5)
    ax.set_title(['Late rate / early rate','Half-life multiplier'][i],weight='normal',pad=10,fontsize=14)
    ax.axvline(1+i,ls='--',color=gray,lw=1.2)
for y,key in enumerate(['complete','16','4','2','1','0.5']):
    r,=[r for r in data if r[3]==key]
    lo,m,hi=map(float,r[4:7])
    axes[0].plot([lo,hi],[y,y],lw=2,color=red)
    axes[0].scatter(m,y,color=red,s=50,zorder=5)
    axes[1].scatter(mult['inf' if y==0 else str(float(key))],y,color=blue,s=42,marker='s',zorder=5)
axes[0].set_ylabel('Citation odds ratio',labelpad=10)
save(fig,'citation')
fig,ax=plt.subplots(figsize=(width,3.12));clean(ax);ax.set_ylim(-.5,2.5);teal=blue
pred=[r for r in rows('results/zero_holdout.csv') if r['bin']=='6' and r['holdout']=='both' and (r['model']=='exact' or r['period']=='False')]
assert [(r['model'],r['period']) for r in pred]==[('centres','False'),('exact','False'),('exact','True')]
for y,r in zip([2,1,0],pred):
    a,b=float(r['p_zero']),float(r['p_one'])
    left=0
    for p,c,t in zip([a,b,1-a-b],[ink,teal,'#f5c489'],['white','white',ink]):
        ax.barh(y,p,left=left,color=c,height=.63)
        ax.text((left+p/2 if t=='white' else 1.055),y,f'{p:.0%}',color=t,va='center',ha='center',fontsize=12,weight='normal')
        left+=p
ax.set_xlim(0,1.11)
ax.set_xticks([])
ax.set_yticks([2,1,0],['Class centres','Individual frequencies','Individual frequencies\nwith period change'])
ax.legend(['None','One','Two or more'],loc='upper center',bbox_to_anchor=(.5,0),frameon=False,ncol=3,title='Modern irregulars among the 12 starting verbs')
fig.subplots_adjust(left=.255,right=.975,top=.983,bottom=.3)
save(fig,'prediction')

# S3. Use the original quadrature with the corresponding outcome columns.
import study
from types import FunctionType
def individual(src,omit,mid=1100):
    f=study.F
    if src!='CELEX':
        lookup={r['verb']:float(r['rate']) for r in rows('results/bnc_counts.csv')
                if r['mixed_weight']==src[3:]}
        f=np.array([lookup[w] for w in study.D['verb']])
    keep=(study.D['verb']!='slink') if omit else np.ones(len(f),bool)
    fn=FunctionType(study.posterior.__code__,dict(vars(study),Y=study.Y[:,keep]),
                    argdefs=study.posterior.__defaults__)
    (b,a,_),prob=fn(f[keep],mid,res=2)
    return np.array([prob.sum((0,2))@a,prob.sum((1,2))@b])

fig,axs=plt.subplots(3,3,figsize=(width,5.95),sharex=True,sharey=True)
fig.subplots_adjust(left=.161,right=.985,top=.841,bottom=.126,wspace=.11,hspace=.15)
for j,src in enumerate(sources):
    block=[r for r in ledger if r['series']==src][:4]
    for omit in (0,1):
        f,_,reg=regression(block,omit)
        for i,ab in enumerate([reg,grouped(block,omit),individual(src,omit)]):
            ax=axs[j,i]
            if not omit:
                axes_for_fit(ax,True)
                if not j:ax.set_title(['Regression','Grouped survival','Individual survival'][i],weight='normal',fontsize=12,pad=10)
                if not i:ax.set_ylabel(src,rotation=90,labelpad=6)
            np.testing.assert_allclose(ab[1],est[j][i,omit],atol=1e-9)
            line=rate(ab,f)
            assert min(line)>.055 and max(line)<5
            ax.plot(f,line,color=[blue,red][omit],lw=[2.3,1.65][omit],ls=['-','--'][omit],
                    label=['With $slink$','Without $slink$'][omit])
            ax.text(.96,.95-.18*omit,number(ab[1]),color=[blue,red][omit],
                    transform=ax.transAxes,ha='right',va='top',bbox=dict(facecolor='white',edgecolor='none',pad=.4))
fig.text(.022,.483,'Rate per 1000 years',rotation=90,ha='center',va='center')
fig.text(.573,.018,'Frequency per million verbs',ha='center')
fig.legend(*axs[0,0].get_legend_handles_labels(),loc='upper center',ncol=2,frameon=False)
save(fig,'paired-fits')

# Figure S4. Each point is one matched pair. Order by deletion contrast.
methods=['Regression','Grouped survival','Individual survival']
spec=[]
for j,src in enumerate(sources):
    block=[r for r in ledger if r['series']==src][:4]
    for mid in (1100,1200):
        fits=[]
        for omit in (0,1):
            fit=[regression(block,omit,mid=mid)[2][1],grouped(block,omit,mid)[1],individual(src,omit,mid)[1]]
            ref,=[r for r in omissions if r['source']==src and r['mid']==str(mid) and r['edges']=='frozen' and r['bins']=='5' and r['unit']==('verb' if omit else 'full') and r['removed']==('slink' if omit else '')]
            np.testing.assert_allclose([fit[0],fit[2]],[float(ref['beta']),float(ref['mean'])],atol=1e-9)
            if mid==1100:np.testing.assert_allclose(fit,est[j][:,omit],atol=1e-9)
            fits.append(fit)
        for method,(b,z) in zip(methods,np.array(fits).T):
            spec.append(dict(series=src,date=mid,method=method,with_slink=b,without_slink=z,
                             change=z-b,multiplier=4**(-b)))
spec.sort(key=lambda r:r['change'])
with (base/'jole-multiverse.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=['column',*spec[0]])
    writer.writeheader()
    for k,r in enumerate(spec,1):writer.writerow(dict(column=k,**r))

fig,(a,b,m)=plt.subplots(3,1,figsize=(width,6.15),sharex=True,
    gridspec_kw={'height_ratios':[1.45,1.75,2.65]})
fig.subplots_adjust(left=.218,right=.905,top=.90,bottom=.068,hspace=.39)
idx=np.arange(1,19)
for ax in (a,b,m):
    ax.set_xlim(.45,18.55)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis='x',lw=.65,color='#dae1e6')
    ax.set_xticks(idx)
    ax.axvspan(13.5,18.55,color='#fcf2ef',zorder=-2)
a.set_ylim(-.555,-.395)
ticks=np.array([-.55,-.5,-.45,-.4])
a.set_yticks(ticks)
a.set_yticklabels(['−0.55','−0.50','−0.45','−0.40'])
a.axhline(-.5,color=gray,ls='--',lw=1)
a.set_title(r'With $slink$',fontsize=14,weight='normal',pad=14)
a.text(-.02,1.14,r'Exponent $\mathcal{β}$',transform=a.transAxes,ha='right')
a.text(1.124,1.14,'Half-life ratio',transform=a.transAxes,ha='right')
right=a.twinx()
right.spines[:].set_visible(False)
right.set_ylim(a.get_ylim())
right.set_yticks(ticks,[f'{4**(-t):.2f}' for t in ticks])
right.tick_params(length=0,pad=6)
b.set_title(r'Change in $\mathcal{β}$ after omitting $slink$',fontsize=14,weight='normal',pad=9)
b.set_ylim(-.066,.171)
b.set_yticks([-.05,0,.05,.10,.15],['−0.05','0','+0.05','+0.10','+0.15'])
b.axhline(0,color=gray,lw=1)
for y,title,c in [(.132,'Shallower',red),(-.049,'Steeper',blue)]:
    b.text(-.11,y,title,transform=b.get_yaxis_transform(),ha='right',va='center',color=c)
for x,r in zip(idx,spec):
    delta=r['change']
    c=blue if delta<0 else red
    a.scatter(x,r['with_slink'],s=38,color=ink,zorder=4)
    b.plot([x,x],[0,delta],color=c,lw=1.7)
    b.scatter(x,delta,color=c,s=42,zorder=4)
    m.scatter([x]*3,[sources.index(r['series']),3.55+int(r['date']==1200),6.1+methods.index(r['method'])],
              s=40,color=ink,zorder=4)
m.set_ylim(8.7,-.6)
m.set_yticks([0,1,2,3.55,4.55,6.1,7.1,8.1],sources+['1100','1200','Regression','Grouped','Individual'])
for y in (2.78,5.32):m.axhline(y,color='#bfcbd3',lw=.8)
save(fig,'multiverse')
