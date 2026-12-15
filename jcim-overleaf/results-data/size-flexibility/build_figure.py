"""Rebuild Figure 4 from archived core and ref strata."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle

OUT = Path(__file__).resolve().parent
PAPER = OUT.parents[1]
styles = json.loads((PAPER/'sampling-data/palette.json').read_text())
name_to_key = {v[0]:k for k,v in styles.items()}
ink = '#20384A'
grey = '#516270'
TITLES = {'core': 'CASF core', 'ref': 'PDBbind ref'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.8,'pdf.fonttype':42,
                    'svg.fonttype':'none','svg.hashsalt':'size-flexibility-three-datasets',
                    'text.color':ink,'axes.labelcolor':ink,'savefig.facecolor':'white'})

# Extend the existing size/flexibility analysis from the same archived CASF exports.
order=pd.read_csv(PAPER/'results-data/three-dataset-tables/table1.csv').method.drop_duplicates().tolist()
keys=[name_to_key[m] for m in order]
size=pd.read_csv(OUT/'casf-size-source.csv');flex=pd.read_csv(OUT/'casf-flexibility-source.csv')
strata=[]
groups={'size':['<20','20-29','30-39','40+'],'rotors':['0-3','4-6','7-8','9+']}
for cohort,total in [('core',94),('ref',1044)]:
    for key in keys:
        method=key if key=='chembl3d_gt_pb' else key+'_fixed'
        for descriptor,source,col in [('size',size,'heavy_atoms'),('rotors',flex,'rotors')]:
            rows=source.loc[source['set'].eq(cohort)&source.method.eq(method)]
            assert len(rows)==4 and rows.n.sum()==total,(cohort,method,descriptor)
            for r in rows.to_dict('records'):
                hits=r.get('hits',r['hit_075']*r['n']);assert np.isclose(hits,round(hits))
                strata.append(dict(cohort=cohort,key=key,descriptor=descriptor,group=r[col],n=int(r['n']),hits=int(round(hits)),value=100*r['hit_075'],metric='Hit@0.75'))
casf=pd.DataFrame(strata)
old=pd.read_csv(PAPER/'results-data/strata.csv')
check=casf.query("cohort == 'core'").merge(old,on=['key','descriptor','group'])
assert len(check)==len(old)==88
np.testing.assert_allclose(check.value,check.hit)
np.testing.assert_array_equal(check.n_x,check.n_y)
np.testing.assert_array_equal(check.hits_x,check.hits_y)

all_strata=casf
all_strata.to_csv(OUT/'figure5-strata.csv',index=False)

def sizefigure(cohorts):
    # Follow Table 2 in the plot without changing the archived CSV row order.
    display_order = [
        'RDKit raw', 'RDKit minimized', 'Torsion raw', 'Torsion minimized',
        'Torsional Diffusion', 'MCF drugs-L', 'NExT-Mol DMT-L', 'FlowR',
        'Qwen 1.7B FSQ', 'LoQI', 'ChEMBL3D-PB',
    ]
    assert sorted(display_order) == sorted(order)
    highlighted = {'Qwen 1.7B FSQ', 'LoQI'}
    labels = {'size': ['<20', '20–29', '30–39', '≥40'],
              'rotors': ['0–3', '4–6', '7–8', '≥9']}
    titles = {'size': 'Heavy atoms', 'rotors': 'Rotatable bonds'}
    fig, axes = plt.subplots(len(cohorts), 2, figsize=(6.5, 4.98), squeeze=False)
    fig.subplots_adjust(left=.245, right=.988, bottom=.14, top=.878, wspace=.11, hspace=.69)
    cmap = plt.get_cmap('Blues')
    norm = Normalize(0, 100)
    count_fill = '#F0F3F5'

    for i, cohort in enumerate(cohorts):
        for j, (descriptor, bins) in enumerate(groups.items()):
            ax = axes[i, j]
            panel = all_strata.loc[all_strata.cohort.eq(cohort) & all_strata.descriptor.eq(descriptor)]
            values = panel.set_index(['key', 'group'], verify_integrity=True)
            assert panel.groupby('group').n.nunique().eq(1).all()
            counts = panel.groupby('group').n.first()
            ax.set_xlim(-.5, len(bins) - .5)
            ax.set_ylim(len(display_order) - .5, -.5)
            for row, method in enumerate(display_order):
                key = name_to_key[method]
                for col, group in enumerate(bins):
                    cell = values.loc[(key, group)]
                    small = cell.n < 5
                    fill = count_fill if small else cmap(norm(cell.value))
                    color = '#4F606D' if small else ('white' if cell.value >= 62 else '#192E40')
                    text = f'{cell.hits}/{cell.n}' if small else f'{cell.value:.0f}'
                    ax.add_patch(Rectangle((col - .5, row - .5), 1, 1, fc=fill, ec='white', lw=.75))
                    ax.text(col, row, text, ha='center', va='center', fontsize=7.4, color=color)
                if j == 0:
                    color = styles[key][1] if method in highlighted else ink
                    ax.text(-.64, row, method, va='center', ha='right', fontsize=7.45,
                            fontweight='bold' if method in highlighted else 'normal',
                            color='#475667' if method == 'ChEMBL3D-PB' else color)

            for col, group in enumerate(bins):
                ax.text(col, 1.11, labels[descriptor][col], va='bottom', ha='center',
                        fontsize=7.8, fontweight='medium', transform=ax.get_xaxis_transform())
                ax.text(col, 1.015, f'n = {counts[group]}', va='bottom', ha='center',
                        fontsize=6.9, color=grey, transform=ax.get_xaxis_transform())
            for first in ('Torsional Diffusion', 'Qwen 1.7B FSQ', 'ChEMBL3D-PB'):
                boundary = display_order.index(first) - .5
                ax.axhline(boundary, color='white', lw=1.65)
                if first == 'ChEMBL3D-PB':
                    ax.axhline(boundary, color=grey, lw=.6, ls=(0, (3, 2)))
            ax.set_axis_off()
            title = f'{chr(65 + 2*i + j)}   {TITLES[cohort]} · {titles[descriptor]}'
            ax.text(0, 1.277, title, fontsize=8.6, color=ink, fontweight='bold',
                    ha='left', va='bottom', transform=ax.transAxes)

    cax = fig.add_axes([.237, .081, .29, .016])
    bar = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), cax=cax, orientation='horizontal')
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=7.2, length=2, width=.5, pad=2, colors=ink)
    fig.text(.209, .089, 'Recovery (%)', ha='right', va='center', fontsize=8)
    fig.add_artist(Rectangle((.595, .074), .03, .03, fc=count_fill, ec='#C9D4DB',
                             lw=.6, transform=fig.transFigure))
    fig.text(.64, .089, 'Recovered / total for n < 5', ha='left', va='center',
             fontsize=7.7, color=grey)
    return fig


fig = sizefigure(['ref', 'core'])
for extension in ['pdf','svg','png']:
    metadata = {'CreationDate':None, 'ModDate':None} if extension=='pdf' else {'Date':None} if extension=='svg' else None
    target = PAPER/'figures'/f'figure-4-size-flexibility.{extension}'
    fig.savefig(target,dpi=300,metadata=metadata)
    if extension == 'svg':
        target.write_text('\n'.join(line.rstrip() for line in target.read_text().splitlines())+'\n')
plt.close(fig)
sources = [OUT/'casf-size-source.csv', OUT/'casf-flexibility-source.csv',
           PAPER/'results-data/strata.csv',
           PAPER/'sampling-data/palette.json', PAPER/'results-data/three-dataset-tables/table1.csv']
(OUT/'provenance.json').write_text(json.dumps({
    'sources':{str(p.relative_to(PAPER)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
    'datasets':['CASF core94','PDBbind ref1044'],
    'aggregation':'CASF: Hit@0.75 at PB-filtered fixed target; stored baseline unchanged.',
    'qwen':'Qwen 1.7B FSQ v2 CoordToken step41054.',
    'checks':['All 88 current CASF core cells reproduced','CASF group denominators sum to 94/1044']
},indent=2)+'\n')
print('Built Figure 4 for core/ref; all 88 current core cells reproduced.')
