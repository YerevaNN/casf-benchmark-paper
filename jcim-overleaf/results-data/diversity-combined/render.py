"""Render main Figure 1 and Supporting Figure S3 from current archived measurements."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
PAPER=HERE.parents[1]
OUT=PAPER/'figures'
PL=PAPER/'plinder22-data'
DATA=PAPER/'results-data/three-dataset-tables'
styles=json.loads((PAPER/'sampling-data/palette.json').read_text())
methods = {
    'qwen_1p7b_v2_coordtoken_step41054':'qwen_1p7b_v2_coordtoken_step41054',
    'loqi_druglike':'loqi_raw', 'torsional_diffusion_druglike':'torsional_diffusion_raw',
    'mcf_drugs_l_druglike':'mcf_drugs_l_raw', 'flowr_druglike':'flowr_raw',
    'nextmol_dmt_l_druglike':'nextmol_dmt_l_raw',
    'rdkit_random_raw_druglike':'rdkit_random_raw', 'torsion_independent_raw_druglike':'torsion_raw',
    'rdkit_random_minimized_22_druglike':'rdkit_random_minimized',
    'torsion_independent_minimized_druglike':'torsion_minimized',
}
curve_methods = [
    'rdkit_random_raw_druglike', 'mcf_drugs_l_druglike', 'flowr_druglike',
    'torsional_diffusion_druglike', 'nextmol_dmt_l_druglike', 'loqi_druglike',
    'qwen_1p7b_v2_coordtoken_step41054',
]
summary = pd.read_csv(PL / 'summary.csv').set_index('label')
points = pd.DataFrame([dict(method=m, name=styles[k][0], color=styles[k][1],
    marker=styles[k][2], clusters_0p5=summary.loc[m, 'mean_clusters_0p5'],
    mat_r=summary.loc[m, 'mat_r_mean']) for m,k in methods.items()])
points.to_csv(HERE / 'plinder-points.csv', index=False)
curves = pd.read_csv(PL / 'threshold-curves.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':11,
    'axes.labelsize':9.6,'xtick.labelsize':9,'ytick.labelsize':9,'axes.titleweight':'bold',
    'axes.edgecolor':'#8B929A','axes.labelcolor':'#142E43','text.color':'#142E43',
    'xtick.color':'#435E71','ytick.color':'#435E71','axes.linewidth':.65,
    'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,
    'svg.hashsalt':'diversity','svg.fonttype':'none','savefig.facecolor':'white','figure.facecolor':'white'})
plinder_points=points.copy()
diversity=pd.read_csv(DATA/'table1.csv')
recovery=pd.read_csv(DATA/'table2.csv')
points=diversity[['method','cohort','clusters_0p5','n_defined']].merge(
 recovery[['method','cohort','distance','n_total','n_distance']],on=['method','cohort'],validate='one_to_one')
points=points[points.cohort.isin(['core','ref'])].copy()
assert points.groupby('cohort').size().to_dict()=={'core':11,'ref':11}
assert points.n_defined.eq(points.n_distance).all()
assert np.isfinite(points[['clusters_0p5','distance']]).all().all()
points.to_csv(HERE/'casf-points.csv',index=False)
fig=plt.figure(figsize=(9.0,6.1))
grid=fig.add_gridspec(2,2,left=.10,right=.98,top=.94,bottom=.10,hspace=.58,wspace=.39)
axes=[fig.add_subplot(grid[0,:]),fig.add_subplot(grid[1,0]),fig.add_subplot(grid[1,1])]
for ax in axes:
 ax.grid(color='#E7EBEE',lw=.6);ax.set_axisbelow(True);ax.tick_params(length=3,width=.6)
a=axes[0]
a.set_title('A   PLINDER-MultiRef · 22 molecules · supplied ensembles',loc='left',pad=8)
offsets={'RDKit minimized':(-8,7),'Torsion minimized':(-10,11),'RDKit raw':(10,7),'Torsion raw':(10,1),'LoQI':(10,8),
         'Torsional Diffusion':(10,5),'MCF drugs-L':(10,19),
         'NExT-Mol DMT-L':(10,5),'FlowR':(-12,7),'Qwen 1.7B FSQ':(-12,-12)}
for r in plinder_points.itertuples():
    a.scatter(r.clusters_0p5,r.mat_r,s=65,marker=r.marker,color=r.color,
              edgecolor='white',linewidth=.65,zorder=5)
    dx,dy=offsets[r.name]
    a.annotate(r.name,
               (r.clusters_0p5,r.mat_r),xytext=(dx,dy),textcoords='offset points',
               ha='right' if dx<0 else 'left',va='bottom',fontsize=9.2,color=r.color,
               arrowprops={'arrowstyle':'-','color':r.color,'lw':.75,'alpha':.6})
a.set(xlim=(0,480),ylim=(.33,.70),xlabel='Mean geometric clusters at 0.5 Å',
      ylabel='MAT-R (Å; lower is better)')
a.set_xticks([100,200,300,400]);a.set_yticks([.35,.40,.45,.50,.55,.60,.65,.70])
# Label anchors are in data coordinates; points retain their measured positions.
label_positions = {
    'core': {
        'Torsion minimized': (25, .676, 'left'),
        'RDKit minimized': (24, .621, 'left'),
        'RDKit raw': (35, .604, 'left'),
        'Torsional Diffusion': (42.6, .580, 'left'),
        'FlowR': (53, .653, 'right'),
        'Torsion raw': (50, .704, 'right'),
        'MCF drugs-L': (32, .578, 'right'),
        'NExT-Mol DMT-L': (35, .548, 'left'),
        'LoQI': (27, .500, 'left'),
        'Qwen 1.7B FSQ': (48, .482, 'right'),
        'ChEMBL3D-PB': (24, .460, 'left'),
    },
    'ref': {
        'Torsion raw': (46, .725, 'left'),
        'MCF drugs-L': (29.2, .684, 'left'),
        'Torsion minimized': (16, .710, 'left'),
        'NExT-Mol DMT-L': (29.8, .657, 'left'),
        'FlowR': (47, .675, 'left'),
        'RDKit minimized': (24, .599, 'left'),
        'RDKit raw': (42, .589, 'left'),
        'Torsional Diffusion': (41, .618, 'left'),
        'LoQI': (24, .575, 'left'),
        'ChEMBL3D-PB': (25, .530, 'left'),
        'Qwen 1.7B FSQ': (43, .487, 'left'),
    },
}
casf_styles={name:(color,marker) for name,color,marker in styles.values()}
annotations=[]
for ax, cohort, title, subtitle in zip(axes[1:], ['core','ref'],
        ['B   CASF core · 94 entries','C   PDBbind ref · 1,044 entries'],
        ['ChEMBL-count target','ChEMBL-count target']):
    ax.set_title(title,loc='left',pad=24,fontsize=11)
    ax.text(0,1.035,subtitle,transform=ax.transAxes,ha='left',fontsize=9,color='#435E71')
    ax.grid(True,color='#E7EBEE',linewidth=.6,zorder=0);ax.set_axisbelow(True)
    ax.tick_params(length=3,width=.6)
    d=points.loc[points.cohort.eq(cohort)]
    for r in d.itertuples():
        color,marker=casf_styles[r.method]
        ax.scatter(r.clusters_0p5,r.distance,s=65,marker=marker,color=color,
                   edgecolor='white',linewidth=.65,zorder=5)
        tx,ty,align=label_positions[cohort][r.method]
        name=r.method
        annotation=ax.annotate(name,(r.clusters_0p5,r.distance),xytext=(tx,ty),
            textcoords='data',fontsize=8.8,ha=align,
            va='bottom',color=color, bbox=dict(facecolor='white',edgecolor='none',pad=.5),
            arrowprops={'arrowstyle':'-','color':color,'lw':.75,'alpha':.6})
        annotations.append((cohort,r.method,annotation))
    ax.set(xlim=(15,62),ylim=(.45,.74),ylabel='Best RMSD (Å; lower is better)')
    ax.set_xticks([20,30,40,50,60]);ax.set_yticks([.45,.50,.55,.60,.65,.70])
    baseline=d.loc[d.method.eq('ChEMBL3D-PB')].iloc[0]
    ax.axvline(baseline.clusters_0p5,color='#7B838D',lw=.85,ls=(0,(4,3)),zorder=1)
    ax.axhline(baseline.distance,color='#7B838D',lw=.85,ls=(0,(4,3)),zorder=1)
    ax.set_xlabel('Mean geometric clusters at 0.5 Å',labelpad=9)

def save(fig,name):
 for ext in ['png','pdf','svg']:
  fig.savefig(OUT/f'{name}.{ext}',dpi=300,metadata={'CreationDate':None} if ext=='pdf' else {'Date':None} if ext=='svg' else None)
 svg=OUT/f'{name}.svg';svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
 plt.close(fig)
save(fig,'figure-diversity-proximity')
fig,axes=plt.subplots(1,2,figsize=(9,3.6))
fig.subplots_adjust(left=.09,right=.975,top=.84,bottom=.32,wspace=.30)
for ax in axes:
 ax.grid(color='#E7EBEE',lw=.6);ax.set_axisbelow(True);ax.tick_params(length=3,width=.6)
for ax,col,title in zip(axes,['recall','precision'],
                        ['A   Reference coverage','B   Sample precision']):
    for method in curve_methods:
        name,color,marker=styles[methods[method]]
        d=curves.loc[curves.method.eq(method)]
        ax.plot(d.threshold,100*d[col],color=color,lw=2,
                ls=(0,(4,2)) if method == 'rdkit_random_raw_druglike' else '-',
                label=name)
        value=100*d.loc[d.threshold.eq(.75),col].iloc[0]
        ax.scatter([.75],[value],s=20,color=color,zorder=4,edgecolor='white',linewidth=.4)
    ax.axvline(.75,color='#626C78',ls=(0,(4,3)),lw=1,zorder=1)
    ax.text(.75,1.025,'0.75 Å',transform=ax.get_xaxis_transform(),ha='center',fontsize=9,color='#626C78')
    ax.set_title(title,loc='left',pad=27,fontsize=11)
    ax.set(xlim=(0,1.5),ylim=(0,100),xlabel='RMSD threshold (Å)')
    ax.set_xticks([0,.25,.5,.75,1,1.25,1.5],labels=['0','0.25','0.50','0.75','1.00','1.25','1.50'])
    ax.set_yticks([0,20,40,60,80,100])
axes[0].set_ylabel('Reference coverage, COV-R (%)')
axes[1].set_ylabel('Sample precision, COV-P (%)')
handles,labels=axes[0].get_legend_handles_labels()
fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.53,.01),ncol=4,
           frameon=False,fontsize=9.5,columnspacing=2.3,handlelength=2.7)
save(fig,'supporting/plinder-thresholds')
sources=[PL/'summary.csv',PL/'threshold-curves.csv',DATA/'table1.csv',DATA/'table2.csv',PAPER/'sampling-data/palette.json',Path(__file__)]
outputs=[OUT/f'{name}.{ext}' for name in ['figure-diversity-proximity','supporting/plinder-thresholds'] for ext in ['png','pdf','svg']]
(HERE/'provenance.json').write_text(json.dumps({
 'inputs':{str(f.relative_to(PAPER)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sources},
 'outputs':{str(f.relative_to(PAPER)):hashlib.sha256(f.read_bytes()).hexdigest() for f in outputs},
 'description':'Main Figure 1 combines PLINDER diversity/MAT-R and CASF diversity/Best RMSD. Supporting Figure S3 shows PLINDER COV-R/P versus threshold. All values unchanged.'
},indent=2)+'\n')
print('Rendered main Figure 1 and Supporting Figure S3 from unchanged source data.')
