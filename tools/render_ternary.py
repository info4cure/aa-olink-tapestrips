import csv
from collections import defaultdict
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
import numpy as np

source, output, table_path = map(Path, sys.argv[1:])
h=math.sqrt(3)/2
D, P, S=np.array([0.,0.]),np.array([.5,h]),np.array([1.,0.])
grouped=defaultdict(list)
scenarios=set()
with source.open(encoding='utf-8',newline='') as stream:
    for row in csv.DictReader(stream,delimiter='\t'):
        grouped[row['olink_id']].append(row)
        scenarios.add((row['contrast_code'],row['model']))
assert len(grouped)==92 and len(scenarios)==28
fields=['detectability_weight','precision_weight','stability_weight','triangle_x','triangle_y']
summary=[]
for oid,rows in grouped.items():
    first=rows[0]
    assert len(rows)==len(scenarios)==len({(r['contrast_code'],r['model']) for r in rows})
    assert all(r[k]==first[k] for r in rows for k in fields)
    tested=[(float(r['fdr']),r['contrast_code'],r['model']) for r in rows if r['fdr']]
    best,contrast,model=min(tested)
    result={k:first[k] for k in ['assay','lower_detectability','reference_ci_width','baseline_effect_range',*fields]}
    result.update(olink_id=oid, n_scenarios_estimable=len(tested),lowest_FDR=best,
                  contrast_of_lowest_FDR=contrast,model_of_lowest_FDR=model,
                  n_scenarios_FDR_lt_005=sum(v<.05 for v,_,_ in tested),
                  n_scenarios_FDR_005_to_010=sum(.05<=v<.10 for v,_,_ in tested),
                  lowest_FDR_band='below_005' if best<.05 else 'between_005_and_010' if best<.10 else 'above_or_equal_010')
    summary.append(result)
summary.sort(key=lambda r:r['assay'].casefold())
with table_path.open('w',encoding='utf-8',newline='') as stream:
    writer=csv.DictWriter(stream,fieldnames=list(summary[0]),delimiter='\t')
    writer.writeheader()
    writer.writerows(summary)

locations=np.array([[float(r['triangle_x']),float(r['triangle_y'])*h] for r in summary])
assert np.all(locations[:,1] <= 2*h*np.minimum(locations[:,0],1-locations[:,0])+1e-8)
gx,gy=np.meshgrid(np.linspace(0,1,351),np.linspace(0,h,306))
inside=gy<=2*h*np.minimum(gx,1-gx)+1e-12
xx,yy=gx[inside],gy[inside]
# Equal-mass isotropic Gaussian kernels, renormalized inside the simplex.
bandwidth=.055
density=np.zeros(xx.size)
for x,y in locations:
    kernel=np.exp(-((xx-x)**2+(yy-y)**2)/(2*bandwidth**2))
    density+=kernel/kernel.sum()
field=np.full(gx.shape,np.nan)
field[inside]=density/density.max()

ink='#174153'
density_cmap=LinearSegmentedColormap.from_list('olk_density', ['#ffffff','#dfeef2','#bfdbe4','#94becf','#6b9cb5','#477d9a'])
levels=np.array([0,.05,.12,.20,.32,.46,.62,.80,1.001])
marks={
 'above_or_equal_010':('#4b6570','o',13,'≥ 0.10'),
 'between_005_and_010':('#eaab42','D',31,'0.05–<0.10'),
 'below_005':('#a8204a','*',61,'< 0.05'),
}
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none'})
fig=plt.figure(figsize=(7.1,6.1),facecolor='white')
ax=fig.add_axes([.05,.155,.81,.82])
ax.contourf(gx,gy,field,levels=levels,cmap=density_cmap,corner_mask=False,zorder=1)
ax.contour(gx,gy,field,levels=[.20,.46,.80],colors=['#9dbbc6','#799fae','#608799'],
           linewidths=.48,alpha=.72,corner_mask=False,zorder=2)
for t in [.25,.5,.75]:
    for v,a,b in [(D,P,S),(P,D,S),(S,D,P)]:
        A=t*v+(1-t)*a; B=t*v+(1-t)*b
        ax.plot([A[0],B[0]],[A[1],B[1]],color='#7b9ba8',lw=.45,alpha=.57,ls=(0,(3,3)),zorder=3)
ax.plot([0,.5,1,0],[0,h,0,0],color=ink,lw=1.05,zorder=4)
axes=[
    (P,D,np.array([-h,.5]),'Detectability weight',60),
    (S,P,np.array([h,.5]),'Precision weight',-60),
    (D,S,np.array([0.,-1.]),'Stability weight',0),
]
for a,b,norm,label,angle in axes:
    direction=b-a
    for t in np.linspace(0,1,5):
        edge=a+t*direction
        end=edge+.017*norm
        ax.plot([edge[0],end[0]],[edge[1],end[1]],color=ink,lw=.58,zorder=5)
        inner=(.024 if t==0 else -.024 if t==1 else 0)*direction
        place=edge+.052*norm+inner
        ax.text(*place,f'{t:.0%}',fontsize=7.6,ha='center',va='center',color=ink)
    start=a+.13*direction+.095*norm
    finish=a+.87*direction+.095*norm
    ax.annotate('',xy=finish,xytext=start,arrowprops=dict(arrowstyle='->',color=ink,lw=.72,shrinkA=0,shrinkB=0))
    location=(a+b)/2+.132*norm
    ax.text(*location,label,rotation=angle,ha='center',va='center',color=ink,
            fontsize=9,fontweight='semibold')
for band,(color,mark,size,label) in marks.items():
    xy=locations[[r['lowest_FDR_band']==band for r in summary]]
    ax.scatter(*xy.T,s=size,color=color,marker=mark,edgecolors='white',linewidths=.5,
               alpha=.81 if band=='above_or_equal_010' else 1,zorder=6)
offsets={'VEGFA':(13,15),'IL-1 alpha':(18,-12),'IL8':(12,1),
         'GDNF':(16,14),'uPA':(9,8),'CCL11':(2,11)}
for i,row in enumerate(summary):
    name=row['assay']
    if name not in offsets:
        continue
    label={'IL-1 alpha':'IL-1α','IL8':'CXCL8'}.get(name,name)
    dx,dy=offsets[name]
    ax.annotate(label,locations[i],xytext=(dx,dy),textcoords='offset points',
                ha='left' if dx>=0 else 'right',va='center',fontsize=8,color='#173747',
                fontweight='semibold',zorder=7,
                bbox=dict(boxstyle='round,pad=.12',fc='white',ec='none',alpha=.89),
                arrowprops=dict(arrowstyle='-',lw=.43,color='#466678',shrinkA=2,shrinkB=3))
ax.set(xlim=(-.16,1.16),ylim=(-.165,h+.105),aspect='equal');ax.axis('off')

cb_ax=fig.add_axes([.872,.425,.021,.28])
cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,1),cmap=density_cmap),cax=cb_ax,ticks=[0,.5,1])
cb.outline.set_visible(False)
if cb.solids is not None:
    cb.solids.set_rasterized(False)
cb.ax.tick_params(labelsize=8, length=3)
cb.set_label('Relative assay density',fontsize=9,color=ink,labelpad=9)
handles=[Line2D([],[],marker=m,linestyle='None',color=c,markersize=7,label=label)
         for k,(c,m,_,label) in reversed(list(marks.items()))]
fig.legend(handles=handles,ncol=3,loc='lower center',bbox_to_anchor=(.5,.045),
           frameon=False,fontsize=8.5,columnspacing=1.6,title="Minimum FDR",title_fontsize=8.5)
for ext in ('png','pdf','svg','tiff'):
    kw = {'pil_kwargs': {'compression': 'tiff_lzw'}} if ext == 'tiff' else {}
    if ext == 'svg':
        kw['metadata'] = {'Date': None}
    fig.savefig(output/f'Figure_6_Olink_triangle_density.{ext}',dpi=300,**kw)
print(f'Figure and assay summary saved to {output}')
