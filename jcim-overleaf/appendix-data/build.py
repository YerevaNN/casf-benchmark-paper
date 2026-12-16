"""Render the selected supporting analyses from current manuscript archives.

Run from any directory with the benchmark Python environment. No generation,
optimization, filtering, alignment, or manuscript compilation is performed.
"""
from pathlib import Path
import hashlib
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
OUT = PAPER / 'figures/supporting'
OUT.mkdir(exist_ok=True)
SOURCES = [
    'figure-data/candidates/core-entries.csv',
    'results-data/ref-panel/per-entry.csv',
    'results-data/three-dataset-tables/table3.csv',
    'results-data/size-flexibility/figure5-strata.csv',
    'plinder22-data/per-molecule.csv',
    'results-data/druglike_means.csv',
    'results-data/qwen-size-representation/plinder-per-molecule.csv',
    'results-data/qwen-size-representation/08-main-size-and-representation-values.csv',
    'sampling-data/palette.json', 'plinder22-data/methods.json',
]
styles = json.loads((PAPER / 'sampling-data/palette.json').read_text())
keys = [k for k in styles if k != 'chembl3d_gt_pb']
REF = 'chembl3d_gt_pb'
QWEN = 'qwen_1p7b_v2_coordtoken_step41054'
INK = '#29323C'
plt.rcParams.update({
    'font.family':'DejaVu Sans', 'font.size':9, 'axes.titlesize':11,
    'axes.labelsize':9, 'xtick.labelsize':8, 'ytick.labelsize':8,
    'axes.edgecolor':'#8B929A', 'axes.labelcolor':INK, 'text.color':INK,
    'xtick.color':'#535D68', 'ytick.color':'#535D68', 'axes.linewidth':.65,
    'axes.spines.top':False, 'axes.spines.right':False,
    'pdf.fonttype':42, 'svg.fonttype':'none', 'svg.hashsalt':'curated-supporting-20261105',
    'savefig.facecolor':'white', 'figure.facecolor':'white',
})
outputs = []

def save(fig, stem):
    for extension in ['pdf','png','svg']:
        path = OUT / f'{stem}.{extension}'
        metadata = {'CreationDate':None,'ModDate':None} if extension=='pdf' else {'Date':None} if extension=='svg' else None
        fig.savefig(path, dpi=250, metadata=metadata)
        if extension=='svg':
            path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines())+'\n')
        outputs.append(path)
    plt.close(fig)

# Pair individual hits before summarizing, retaining the complete panel denominator.
table = pd.read_csv(PAPER / SOURCES[2])
strata = pd.read_csv(PAPER / SOURCES[3])
casf = {c:pd.read_csv(PAPER / source) for c,source in zip(['core','ref'],SOURCES[:2])}
changes, composition = [], []
for cohort, n in [('core',94),('ref',1044)]:
    d = casf[cohort]
    base = d[d.method.eq(REF)].set_index('mol_id')
    assert base.index.is_unique and len(base)==n
    base_hit = base.casf_hit_0p75.fillna(0)
    for key in keys:
        part = d[d.method.eq(key+'_fixed')].set_index('mol_id')
        assert part.index.is_unique and set(part.index)==set(base.index)
        hit = part.reindex(base.index).casf_hit_0p75.fillna(0)
        assert hit.isin([0,1]).all() and base_hit.isin([0,1]).all()
        gained=int(((hit==1)&(base_hit==0)).sum())
        lost=int(((hit==0)&(base_hit==1)).sum())
        shared=int(((hit==1)&(base_hit==1)).sum())
        expected=table[(table.cohort==cohort)&(table.method==styles[key][0])&(table.budget=='fixed')].iloc[0]
        np.testing.assert_allclose(hit.mean()*100, expected.recovery, atol=1e-12)
        assert gained-lost==int(hit.sum()-base_hit.sum())
        changes.append(dict(cohort=cohort,method=key,name=styles[key][0],n=n,gained=gained,lost=lost,shared_hits=shared,shared_misses=int(((hit==0)&(base_hit==0)).sum()),net=gained-lost))
    size = pd.cut(base.heavy_atoms,[0,20,30,40,np.inf],right=False,labels=['<20','20-29','30-39','40+'])
    rot = pd.cut(base.rotatable_bonds,[-1,3,6,8,np.inf],labels=['0-3','4-6','7-8','9+'])
    assert size.notna().all() and rot.notna().all()
    counts=pd.crosstab(rot,size,dropna=False)
    assert counts.to_numpy().sum()==n
    for descriptor,series in [('size',counts.sum(axis=0)),('rotors',counts.sum(axis=1))]:
        expected=strata[(strata.cohort==cohort)&(strata.key==REF)&(strata.descriptor==descriptor)].set_index('group')
        np.testing.assert_array_equal(series.to_numpy(),expected.loc[series.index,'n'])
    for rotor in counts.index:
        for heavy in counts.columns:
            composition.append(dict(cohort=cohort,size=str(heavy),rotors=str(rotor),count=int(counts.loc[rotor,heavy]),percent=100*counts.loc[rotor,heavy]/n))
changes=pd.DataFrame(changes); changes.to_csv(HERE/'recovery-gains-losses.csv',index=False)
composition=pd.DataFrame(composition);composition.to_csv(HERE/'cohort-composition.csv',index=False)

def recovery_gains_losses():
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 3.05), sharey=True)
    fig.subplots_adjust(left=.198, right=.99, bottom=.089, top=.845, wspace=.135)
    ink, muted = '#15334B', '#466073'
    panels = [('core', 'A   CASF core', 1), ('ref', 'B   PDBbind ref', 10)]
    for ax, (cohort, title, scale) in zip(axes, panels):
        panel = changes[changes.cohort == cohort].set_index('method').loc[keys]
        ax.set_title(f'{title} ({panel.n.iloc[0]:,} ligands)', loc='center',
                     pad=17, fontsize=9.5, color=ink, weight='bold')
        # Keep the zero lines and tick positions aligned. Ref counts use a tenfold scale.
        ticks = np.arange(-10, 16, 5) * scale
        ax.set_xticks(ticks, [str(abs(t)) for t in ticks])
        ax.set_xlim(-15.5 * scale, 19.5 * scale)
        ax.set_ylim(len(keys) - .5, -.5)
        ax.spines['left'].set_visible(False)
        ax.spines['bottom'].set_color('#AEBFCC')
        ax.tick_params(axis='y', length=0, pad=4, labelsize=8.4, colors=ink)
        ax.tick_params(axis='x', length=2.2, pad=3, labelsize=7.5, colors=muted)
        ax.grid(axis='x', color='#E0E9EF', lw=.56)
        ax.set_axisbelow(True)
        ax.axvline(0, color=ink, lw=.85, zorder=3)
        ax.axhline(keys.index('loqi_raw') - .5, color='#CEDCE4', lw=.55)
        for x, label, alignment in [(-6, '←  Stored only', 'right'), (6, 'Generated only  →', 'left')]:
            ax.annotate(label, (0, 1), xycoords=ax.get_xaxis_transform(),
                        xytext=(x, 2), textcoords='offset points', ha=alignment,
                        va='bottom', fontsize=8, color=muted)
        for y, (key, row) in enumerate(panel.iterrows()):
            color = styles[key][1]
            if row.lost:
                ax.barh(y, -row.lost, color='white', edgecolor=color, hatch='///', height=.6, lw=.75)
            ax.barh(y, row.gained, color=color, height=.6)
            for end, gap, align in [(-row.lost, -3, 'right'), (row.gained, 3, 'left')]:
                ax.annotate(str(abs(end)), (end, y), xytext=(gap, 0), textcoords='offset points',
                            ha=align, va='center', fontsize=8, color=ink,
                            bbox=dict(fc='white', ec='none', pad=.25))
    axes[0].set_yticks(range(len(keys)), [styles[key][0] for key in keys])
    save(fig, 'recovery-gains-losses')


recovery_gains_losses()

fig,axes=plt.subplots(1,2,figsize=(8,3.5))
fig.subplots_adjust(left=.14,right=.98,bottom=.34,top=.89,wspace=.55)
size_order=['<20','20-29','30-39','40+'];rot_order=['0-3','4-6','7-8','9+']
for ax,cohort,letter in zip(axes,['core','ref'],['A','B']):
    d=composition[composition.cohort==cohort]
    counts=d.pivot(index='rotors',columns='size',values='count').loc[rot_order,size_order]
    perc=d.pivot(index='rotors',columns='size',values='percent').loc[rot_order,size_order]
    im=ax.imshow(perc,cmap='Blues',vmin=0,vmax=45,aspect='auto')
    for y,x in np.ndindex(counts.shape):
        value=perc.iloc[y,x]; count=counts.iloc[y,x]
        ax.text(x,y,f'{value:.1f}%' if count else '—',ha='center',va='center',fontsize=9,color='white' if value>27 else INK)
        if 0<count<5:
            ax.add_patch(Rectangle((x-.5,y-.5),1,1,fill=False,edgecolor='#CE6428',ls='--',lw=1,clip_on=False))
    ax.set_title(f'{letter}   {dict(core="CASF", ref="PDBbind")[cohort]} {cohort} ({counts.to_numpy().sum():,})',loc='left',pad=11)
    ax.set_xticks(range(4),[f'{label}\n(n={n})' for label,n in zip(['<20','20–29','30–39','≥40'],counts.sum(axis=0))])
    ax.set_yticks(range(4),[f'{label} (n={n})' for label,n in zip(['0–3','4–6','7–8','≥9'],counts.sum(axis=1))])
    ax.set_xlabel('Heavy atoms');ax.set_ylabel('Rotatable bonds')
    ax.tick_params(length=0)
    for spine in ax.spines.values():spine.set_visible(False)
cax=fig.add_axes([.31,.11,.40,.025]);fig.colorbar(im,cax=cax,orientation='horizontal',label='Ligands in panel (%)')
save(fig,'cohort-composition')

# All ten PLINDER generators, including the independent torsion pools.
pl=pd.read_csv(PAPER/'plinder22-data/per-molecule.csv')
labels=json.loads((PAPER/'plinder22-data/methods.json').read_text())
means=pd.read_csv(PAPER/'results-data/druglike_means.csv').set_index('label')
methods=list(labels)
assert len(methods)==10 and len(pl)==220 and not pl.duplicated(['label','smiles']).any()
names=pl.drop_duplicates('smiles').set_index('smiles').name.sort_values()
assert len(names)==22 and names.is_unique
for method in methods:
    d=pl[pl.label==method].set_index('smiles').loc[names.index]
    assert d.num_true_confs.sum()==1067
    for field,target in [('cov_r_0p75','cov_r_075'),('cov_p_0p75','cov_p_075')]:
        np.testing.assert_allclose(d[field].mean(),means.loc[method,target],atol=1e-12)
    np.testing.assert_allclose(d.n_pb_pass.sum()/d.n_generated.sum(),means.loc[method,'pooled_pb_pass'],atol=1e-12)
pl[['label','smiles','name','num_true_confs','n_generated','n_pb_pass','cov_r_0p75','cov_p_0p75']].to_csv(HERE/'plinder-by-molecule.csv',index=False)

def paired_coverage():
    # Match ligands before comparing the unrounded fractions in the supplied pools.
    qwen, loqi = [pl[pl.label == key].set_index('smiles').loc[names.index]
                  for key in (QWEN, 'loqi_druglike')]
    np.testing.assert_array_equal(qwen.num_true_confs, loqi.num_true_confs)
    gaps = qwen.cov_r_0p75 - loqi.cov_r_0p75
    examples = gaps.abs().nlargest(2).index
    blue, orange, neutral = '#0072B2', '#CE6024', '#DCE6EE'
    ink, muted, rule = '#18344E', '#516980', '#D7E2E9'
    # Layout in points so the bar counts and fraction columns share baselines.
    fig = plt.figure(figsize=(7.2, 111/72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 518.4), ylim=(111, 0))
    ax.axis('off')

    def label(x, y, value, size, color=ink, bold=True, align='left'):
        ax.text(x, y, value, fontsize=size, color=color, va='center', ha=align,
                fontweight='bold' if bold else 'normal')

    label(1, 8, 'A   Paired comparisons across 22 ligands', 9)
    for x, color, title in [(1, blue, 'Qwen higher'), (92, neutral, 'Equal'), (151, orange, 'LoQI higher')]:
        ax.add_patch(Rectangle((x, 22), 7, 7, color=color, lw=0))
        label(x+10, 25.7, title, 7.9, muted)
    for y, title, diff in [(52.5, 'Coverage', gaps), (88, 'Precision', qwen.cov_p_0p75 - loqi.cov_p_0p75)]:
        label(1, y, title, 8.4)
        counts = [(diff > 0).sum(), (diff == 0).sum(), (diff < 0).sum()]
        assert sum(counts) == len(names)
        x = 68
        for count, color in zip(counts, [blue, neutral, orange]):
            if count:
                width = 162 * count / len(names)
                ax.add_patch(Rectangle((x, y-7.5), width-.25, 15, color=color, lw=0))
                label(x+width/2, y, count, 8.2 if count > 1 else 7.35,
                      ink if color == neutral else 'white', align='center')
                x += width

    label(248, 8, 'B   Largest differences in reference coverage', 9)
    label(248, 25.7, 'Ligand', 7.7, muted)
    label(315, 25.7, 'Source', 7.7, muted)
    label(390, 25.7, 'Refs. covered', 7.55, muted, align='center')
    label(477, 25.7, 'Matching samples', 7.55, muted, align='center')
    for y, ligand in zip([52.5, 88], examples):
        label(248, y, names[ligand], 8.3)
        for dy, source, data, color, shade in [(-8.2, 'Qwen', qwen, blue, '#E3F2FA'),
                                               (8.2, 'LoQI', loqi, orange, '#FFF0E5')]:
            row = data.loc[ligand]
            higher = row.cov_r_0p75 == max(qwen.at[ligand, 'cov_r_0p75'], loqi.at[ligand, 'cov_r_0p75'])
            if higher:
                ax.add_patch(Rectangle((311, y+dy-7.15), 206, 14.3, color=shade, lw=0))
            label(315, y+dy, source, 8.2, color)
            for x, fraction, total in [(390, row.cov_r_0p75, row.num_true_confs),
                                       (477, row.cov_p_0p75, row.n_generated)]:
                hits = round(fraction * total)
                np.testing.assert_allclose(hits / total, fraction, atol=1e-12, rtol=0)
                label(x, y+dy, f'{hits}/{total:,}', 8.3, color if higher else ink, higher, 'center')
    ax.vlines(239, 18, 106, color=rule, lw=.6)
    for left, right in [(1, 230), (247, 517)]:
        ax.hlines([34.5, 70.2, 105.8], left, right, color=rule, lw=.6)
    save(fig, 'plinder-coverage-precision')

paired_coverage()

# Keep the four configurations as a source check for the separate Qwen comparison.
v2=pd.read_csv(PAPER/'results-data/qwen-size-representation/plinder-per-molecule.csv')
# Column names are verified against the archived four-configuration export.
qorder=['binned06','binned17','fsq06','fsq17']
qkey='model'
assert set(v2[qkey])==set(qorder)
qmeans=pd.read_csv(PAPER/'results-data/qwen-size-representation/08-main-size-and-representation-values.csv')
for key in qorder:
    d=v2[v2[qkey]==key]
    assert len(d)==22 and set(d.smiles)==set(names.index)
    exp=qmeans[(qmeans.panel=='C')&(qmeans.representation==('FSQ' if key.startswith('fsq') else 'Binned'))&(qmeans['size']==(0.6 if key.endswith('06') else 1.7))].value.iloc[0]
    np.testing.assert_allclose(100*d.n_pb_pass.sum()/d.n_generated.sum(),exp,atol=1e-10)
v2[['model','label','smiles','name','n_generated','n_pb_pass','pb_pass_rate']].to_csv(HERE/'qwen-validity-source.csv',index=False)

def plinder_validity():
    # Follow Table 1 so the raw/minimized pairs and Qwen/LoQI are adjacent.
    columns = [
        ('RDKit raw', 'Raw', 29), ('RDKit minimized', 'Minimized', 43),
        ('Torsion raw', 'Raw', 29), ('Torsion minimized', 'Minimized', 43),
        ('Torsional Diffusion', 'Torsional\nDiffusion', 45),
        ('MCF drugs-L', 'MCF\ndrugs-L', 35), ('NExT-Mol DMT-L', 'NExT-Mol\nDMT-L', 44),
        ('FlowR', 'FlowR', 34), ('Qwen 1.7B FSQ', 'Qwen\n1.7B FSQ', 43),
        ('LoQI', 'LoQI', 33),
    ]
    np.testing.assert_allclose(pl.pb_pass_rate, pl.n_pb_pass / pl.n_generated, rtol=1e-12)
    rates = pl.pivot(index='smiles', columns='label', values='pb_pass_rate').rename(columns=labels)
    assert set(rates.columns) == {name for name, _, _ in columns}
    values = 100 * rates.loc[names.index, [name for name, _, _ in columns]].to_numpy()
    assert np.isfinite(values).all() and values.min() >= 0 and values.max() <= 100
    assert np.array_equal(values.round(1) == 100, values == 100)

    # All dimensions are points at the 6.5-inch manuscript text width.
    width, top, row_height = 468, 24, 10.35
    bottom = top + row_height * len(names)
    edges = np.r_[0, np.cumsum([w for _, _, w in columns])]
    edges += width - edges[-1] - 1
    centers = (edges[:-1] + edges[1:]) / 2
    fig = plt.figure(figsize=(width / 72, (bottom + 1) / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(bottom + 1, 0))
    ax.axis('off')
    ink, muted, rule = '#0E273A', '#516980', '#AABECB'
    colors = plt.get_cmap('Blues_r')

    def text(x, y, label, size=8, color=ink, bold=False, align='center'):
        ax.text(x, y, label, ha=align, va='center', color=color, fontsize=size,
                weight='bold' if bold else 'normal', linespacing=1.10)

    text(1, 6.4, 'PB pass rate (%)', 8.1, bold=True, align='left')
    text(1, 17.4, '0', 7.4, muted, align='left')
    text(edges[0] - 5, 17.4, '100', 7.4, muted, align='right')
    ax.imshow(np.linspace(0, 1, 256)[None, :], cmap=colors, aspect='auto',
              extent=(9, edges[0] - 22, 20, 14.8), interpolation='nearest')
    for j, title in [(0, 'RDKit'), (2, 'Torsion')]:
        text((edges[j] + edges[j + 2]) / 2, 5.9, title, 8, bold=True)
        ax.hlines(11.5, edges[j] + 2, edges[j + 2] - 2, color=rule, lw=.55)
    for j, (_, label, _) in enumerate(columns):
        if j < 4:
            text(centers[j], 17.7, label, 7.4)
        else:
            text(centers[j], 11.5, label, 7.5, bold=True)

    ax.pcolormesh(edges, top + np.arange(len(names) + 1) * row_height, values,
                  cmap=colors, vmin=0, vmax=100, edgecolors='white', linewidth=.52)
    # Subtle rules help the eye follow a ligand across all ten columns.
    ax.hlines(top + np.arange(5, len(names), 5) * row_height, 1, width - 1,
              color='#BFCFD9', lw=.4)
    for i, ligand in enumerate(names):
        y = top + (i + .5) * row_height
        text(1, y, ligand, 8.1, align='left')
        for j, value in enumerate(values[i]):
            label = f'{value:.1f}' if 0 < value < 100 else f'{value:.0f}'
            color = 'white' if value < 35 else '#657B8A' if value == 100 else ink
            text(centers[j], y, label, 8, color)
    ax.hlines([top, bottom], 1, width - 1, color=muted, lw=.65)
    save(fig, 'plinder-validity')

plinder_validity()

# Retained ensemble sizes are supporting evidence not shown in the main budget table.
lines=[r'% Rebuild with appendix-data/build.py.',r'\begin{table}[htbp]',r'\centering\small',r'\caption{Mean retained ensemble sizes at the two candidate targets.}',r'\label{tab:supporting-ensemble-counts}',r'\begin{tabular}{lrrrr}',r'\toprule',r' & \multicolumn{2}{c}{CASF core (94)} & \multicolumn{2}{c}{PDBbind ref (1,044)} \\',r'\cmidrule(lr){2-3}\cmidrule(l){4-5}',r'Method & ChEMBL count & 1,000 & ChEMBL count & 1,000 \\',r'\midrule']
for key in keys+[REF]:
    label=styles[key][0];cells=[]
    if key==REF:lines.append(r'\hdashline')
    for cohort in ['core','ref']:
        for budget in ['chembl_count','fixed']:
            if key==REF and budget=='fixed':cells.append('---');continue
            row=table[(table.method==label)&(table.cohort==cohort)&(table.budget==budget)].iloc[0]
            cells.append(f'{row.mean_retained:.1f}')
    lines.append(label+' & '+' & '.join(cells)+r' \\')
lines += [r'\bottomrule',r'\end{tabular}',r'\par\smallskip',r'\begin{minipage}{\linewidth}',r'\footnotesize Counts are measured after PoseBusters filtering and averaged over all entries, including empty outputs. ChEMBL3D-PB is the same stored ensemble at both targets and is shown once. Rejected conformers are not replaced.',r'\end{minipage}',r'\end{table}']
target=PAPER/'tables/supporting-ensemble-counts.tex';target.write_text('\n'.join(lines)+'\n');outputs.append(target)
for name in ['recovery-gains-losses.csv','cohort-composition.csv','plinder-by-molecule.csv','qwen-validity-source.csv']:
    outputs.append(HERE/name)
(HERE/'provenance.json').write_text(json.dumps({
    'scope':'Supporting Figures S2, S3 and S5, archived cohort composition and retained-count Table S7. Current core94/ref1044/PLINDER22; primary Qwen v2 step41054; independent torsion baselines.',
    'inputs':{name:hashlib.sha256((PAPER/name).read_bytes()).hexdigest() for name in SOURCES},
    'outputs':{str(path.relative_to(PAPER)):hashlib.sha256(path.read_bytes()).hexdigest() for path in outputs},
    'checks':['Core and ref hit rates match the archived table3.csv','Gained minus lost equals the net recovery difference','Joint descriptor margins reproduce Figure 4','All ten PLINDER generators match the archived coverage, precision and validity means','Four v2 pooled validity values reproduce Figure S6C'],
},indent=2)+'\n')
print('Built three supporting figures, the archived composition plot and the retained-count table.')
