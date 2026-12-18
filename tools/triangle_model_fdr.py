from pathlib import Path
import sys
import math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
tables=root/'results/tables'
figures=root/'results/figures'
d=pd.read_csv(tables/'S1_olink_long.tsv',sep='\t')
base=d.query("contrast_code=='AA_HC'")
ref=base[base.model.eq('Limma_age_sex')].set_index('olink_id')
assert len(ref)==92 and base.groupby('olink_id').model.nunique().eq(7).all()
coords=ref[['assay','AA_above_MaxLOD','AA_total','HC_above_MaxLOD','HC_total']].copy()
coords['lower_detectability']=np.minimum(ref.AA_above_MaxLOD/ref.AA_total,ref.HC_above_MaxLOD/ref.HC_total)
coords['reference_ci_width']=ref.ci_high-ref.ci_low
coords['baseline_effect_range']=base.groupby('olink_id').delta_npx.agg(lambda x:x.max()-x.min())
scores=pd.DataFrame({'detectability_weight':coords.lower_detectability,
                     'precision_weight':-coords.reference_ci_width,
                     'stability_weight':-coords.baseline_effect_range}).rank(method='average')
scores=(scores-.5)/len(scores)
weights=scores.div(scores.sum(axis=1),axis=0)
coords=coords.join(weights)
coords['triangle_x']=coords.stability_weight+.5*coords.precision_weight
coords['triangle_y']=coords.precision_weight
assert np.allclose(weights.sum(axis=1),1) and np.all(coords.triangle_y<=2*np.minimum(coords.triangle_x,1-coords.triangle_x)+1e-12)

occ=pd.read_csv(tables/'S12_occipital_sensitivity.tsv',sep='\t')
resp=pd.read_csv(tables/'S14_followup_response.tsv',sep='\t')
cols=['olink_id','contrast_code','model','fdr']
extra=[]
for frame, contrast in [(occ,'OCC'),(resp,'RESPONSE')]:
    extra.append(frame.rename(columns={'fdr_bh':'fdr'}).assign(contrast_code=contrast)[cols])
results=pd.concat([d[cols],*extra],ignore_index=True).merge(coords,on='olink_id',validate='many_to_one')
levels=['FDR < 0.05','0.05 <= FDR < 0.10','FDR >= 0.10','Not estimable']
results['FDR_band']=np.select([results.fdr.lt(.05),results.fdr.lt(.10),results.fdr.notna()],levels[:3],default=levels[3])
assert results.groupby(['contrast_code','model']).size().eq(92).all()
assert len(results)==28*92
results.to_csv(tables/'S17_triangle_FDR_by_model.tsv',sep='\t',index=False,float_format='%.10g')

basal=[('AA_HC','Limma_unadjusted','Limma: unadjusted'),
       ('AA_HC','Limma_age_sex','Limma: age and sex'),
       ('AA_HC','Limma_age_sex_BCA','Limma: age, sex and BCA'),
       ('AA_HC','P_AS','Pooled follow-up: age and sex'),
       ('AA_HC','P_ASB','Pooled follow-up: age, sex and BCA'),
       ('AA_HC','D_AS','By regimen: age and sex'),
       ('AA_HC','D_ASB','By regimen: age, sex and BCA')]
visits=[('POST','P_AS','All follow-up: age and sex'),
        ('POST','P_ASB','All follow-up: age, sex and BCA'),
        ('BARI','D_AS','Baricitinib: age and sex'),
        ('BARI','D_ASB','Baricitinib: age, sex and BCA'),
        ('BARI','A_AS','AA and baricitinib only: age and sex'),
        ('BARI','A_ASB','AA and baricitinib only: age, sex and BCA'),
        ('BARI','A_EXACT','Explicit post-baricitinib label only'),
        ('OTHER','D_AS','Other regimens: age and sex'),
        ('OTHER','D_ASB','Other regimens: age, sex and BCA')]
clinical=[('SALT','S_AS','SALT: age and sex'),
          ('SALT','S_ASB','SALT: age, sex and BCA'),
          ('TYPE','T_AS','Five subtypes: original variance'),
          ('TYPE','T_HC3','Five subtypes: HC3'),
          ('TYPE','T_4_HC3','Four subtypes: HC3')]
occipital=[('OCC',name,title) for _,name,title in basal[:3]]
response=[('RESPONSE','Post_response','Responder status: unadjusted'),
          ('RESPONSE','Post_response_plus_BCA','Responder status: BCA-adjusted'),
          ('RESPONSE','Post_response_same_subset_weeks','Duration subset: unadjusted'),
          ('RESPONSE','Post_response_plus_weeks','Duration subset: duration-adjusted')]
atlas=[
 ('Baseline AA versus healthy controls',basal),
 ('Follow-up versus baseline AA',visits),
 ('Baseline severity and subtype within AA',clinical),
 ('Occipital baseline sensitivity',occipital),
 ('Responders versus nonresponders at follow-up',response),
]
assert {(c,m) for _,group in atlas for c,m,_ in group}==set(results.groupby(['contrast_code','model']).groups)
panels={(c,m):g for (c,m),g in results.groupby(['contrast_code','model'])}
ink='#153744'
palette={levels[0]:('#b4233b','*',49),levels[1]:('#cd760c','D',23),
         levels[2]:('#a4b8c2','o',10),levels[3]:('#50627b','x',19)}
h=math.sqrt(3)/2
D=np.array([0.,0.]); P=np.array([.5,h]); S=np.array([1.,0.])

def draw_axis(ax,start,end,normal,offset=0):
    direction=end-start
    for t in np.linspace(0,1,5):
        edge=start+t*direction+normal*offset
        tip=edge+.019*normal
        ax.plot([edge[0],tip[0]],[edge[1],tip[1]],color=ink,lw=.42)
        inset=(.026 if t==0 else -.026 if t==1 else 0)*direction
        label=edge+.056*normal+inset
        ax.text(*label,f'{t:.0%}',ha='center',va='center',fontsize=5.1,color=ink)
    a=start+.16*direction+normal*(offset+.092)
    b=start+.84*direction+normal*(offset+.092)
    ax.annotate('',xy=b,xytext=a,arrowprops=dict(arrowstyle='->',color=ink,lw=.5,shrinkA=0,shrinkB=0))

def triangle(ax,contrast,model,title):
    g=panels[contrast,model]
    ax.plot([0,.5,1,0],[0,h,0,0],color=ink,lw=.64)
    draw_axis(ax,P,D,np.array([-h,.5]))
    draw_axis(ax,S,P,np.array([h,.5]))
    draw_axis(ax,D,S,np.array([0,-1]),offset=.029)
    ax.text(-.005,-.017,'Detectability',fontsize=5.6,ha='left',va='top',color=ink,fontweight='bold')
    ax.text(.5,h+.092,'Precision',fontsize=5.6,ha='center',va='center',color=ink,fontweight='bold')
    ax.text(1.005,-.017,'Stability',fontsize=5.6,ha='right',va='top',color=ink,fontweight='bold')
    for band in reversed(levels):
        v=g[g.FDR_band.eq(band)]
        color,mark,size=palette[band]
        ax.scatter(v.triangle_x,v.triangle_y*h,color=color,marker=mark,s=size,
                   alpha=.92 if band!=levels[2] else .63,
                   linewidths=.65 if mark=='x' else 0,zorder=3)
    if contrast!='TYPE':
        for name in ['VEGFA','IL-1 alpha','uPA','GDNF','IL8']:
            r=g.loc[g.assay.eq(name)&g.FDR_band.isin(levels[:2])]
            for row in r.itertuples():
                display={'IL-1 alpha':'IL-1α','IL8':'CXCL8'}.get(name,name)
                offset={'VEGFA':(-2,9),'IL-1 alpha':(-4,-10),'uPA':(4,5),'GDNF':(7,5),'IL8':(6,-7)}[name]
                ax.annotate(display,(row.triangle_x,row.triangle_y*h),xytext=offset,
                            textcoords='offset points',ha='left' if offset[0]>0 else 'right',
                            va='center',fontsize=5.8,color=ink,fontweight='bold',zorder=4)
    counts=g.FDR_band.value_counts()
    title=title.replace(' only: ',' only:\n') if len(title)>40 else title
    ax.set_title(title, fontsize=8.5, loc='center',color=ink,pad=2)
    ax.text(.5,-.177,f"{counts.get(levels[0],0)} <0.05   |   {counts.get(levels[1],0)} at 0.05–<0.10   |   {counts.get(levels[3],0)} unavailable",
            ha='center',va='center',fontsize=5.6,color=ink)
    ax.set(xlim=(-.13,1.13),ylim=(-.20,h+.136),aspect='equal')
    ax.axis('off')

def page(title,group,cols=None):
    cols=cols or min(3,len(group))
    rows=math.ceil(len(group)/cols)
    fig,axes=plt.subplots(rows,cols,figsize=(3.85*cols+0.7,3.54*rows+1.65),squeeze=False)
    fig.subplots_adjust(left=.045,right=.955,bottom=.18 if rows==1 else .105,
                        top=.79 if rows==1 else .875,wspace=.10,hspace=.17)
    for ax,args in zip(axes.flat,group):
        triangle(ax,*args)
    for ax in list(axes.flat)[len(group):]:
        ax.set_visible(False)
    fig.text(.055,.972,title,fontsize=16,fontweight='bold',color=ink,va='top')
    fig.text(.055,.925 if rows==1 else .935,'92 assays per panel | identical assay coordinates | panel-wide FDR within each contrast',
             fontsize=9.4,color='#3e5a69',va='top')
    handles=[Line2D([],[],marker=m,linestyle='None',color=c,markersize=7,label=k.replace('<=','≤').replace('>=','≥'))
             for k,(c,m,_) in palette.items()]
    fig.legend(handles=handles,ncol=4,loc='lower center',bbox_to_anchor=(.5,.052 if rows==1 else .045),
               frameon=False,fontsize=8.4)
    fig.text(.055,.027,'Arrows point to higher relative weights. Coordinates use baseline detectability, reference precision and stability across seven baseline models.',
             fontsize=7.6,color='#425f6d')
    return fig

with PdfPages(figures/'Olink_triangle_FDR_all_models.pdf') as pdf:
    for title,group in atlas:
        f=page(title,group)
        pdf.savefig(f)
        plt.close(f)
representative=[basal[0],basal[1],basal[-1],clinical[1],clinical[2],clinical[3]]
f=page('FDR across selected Olink model specifications',representative,3)
for ext in ('png','pdf'):
    f.savefig(figures/f'Figure_S4_Olink_triangle_FDR.{ext}',dpi=300)
plt.close(f)

# Stable names and an English key for reproducing the graphical atlas in R.
rows=[]
for page_label,group in atlas:
    for c,m,title in group:
        rows.append(dict(contrast_code=c,model=m,panel_title=title,figure_page=page_label))
pd.DataFrame(rows).to_csv(tables/'S17_triangle_panel_key.tsv',sep='\t',index=False)
