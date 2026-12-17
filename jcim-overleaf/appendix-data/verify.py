"""Validate selected SI against current main-text data and LaTeX inclusion order."""
from pathlib import Path
import hashlib
import json
import re
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
PAPER=HERE.parent
manifest=json.loads((HERE/'provenance.json').read_text())
for section in ['inputs','outputs']:
    for name,digest in manifest[section].items():
        assert hashlib.sha256((PAPER/name).read_bytes()).hexdigest()==digest,name

changes=pd.read_csv(HERE/'recovery-gains-losses.csv')
assert len(changes)==20
np.testing.assert_array_equal(changes[['gained','lost','shared_hits','shared_misses']].sum(axis=1),changes.n)
assert changes.loc[(changes.cohort=='ref')&(changes.name=='Qwen 1.7B FSQ'),['gained','lost']].iloc[0].tolist()==[155,15]

counts=pd.read_csv(PAPER/'results-data/three-dataset-tables/table3.csv')
styles=json.loads((PAPER/'sampling-data/palette.json').read_text())
recovery_tex=(PAPER/'tables/recovery.tex').read_text().splitlines()

def table_rows(name):
    tex = (PAPER / 'tables' / f'{name}.tex').read_text()
    body = tex.split(r'\midrule', 1)[1].split(r'\bottomrule', 1)[0]
    return [line.removesuffix(r' \\').split(' & ') for line in body.splitlines() if ' & ' in line]

target_rows = table_rows('two-targets')
secondary_rows = table_rows('core-ref-secondary')
assert len(target_rows) == 21 and len(secondary_rows) == 11
assert [r[0] for r in target_rows if r[0]] == [r[0] for r in secondary_rows]
cluster_data = pd.read_csv(PAPER/'results-data/three-dataset-tables/table1.csv').set_index(['method', 'cohort'])
cutoff_data = pd.read_csv(PAPER/'results-data/three-dataset-tables/table2.csv').set_index(['method', 'cohort'])
for cohort,path in [('core','figure-data/candidates/core-entries.csv'),('ref','results-data/ref-panel/per-entry.csv')]:
    source=pd.read_csv(PAPER/path)
    for key,(name,*_) in styles.items():
        rates=[]
        for target in (['chembl_count'] if key=='chembl3d_gt_pb' else ['chembl_count','fixed']):
            method=key if key=='chembl3d_gt_pb' else key+'_'+target
            rows=source[source.method==method]
            assert len(rows)==(94 if cohort=='core' else 1044)
            expected=counts[(counts.cohort==cohort)&(counts.method==name)&(counts.budget==target)].iloc[0]
            rates.append(100 * rows.casf_best_rmsd.le(.75).mean())
            np.testing.assert_allclose([rates[-1], rows.casf_best_rmsd.mean()],
                                       [expected.recovery, expected.distance], rtol=1e-12)
            np.testing.assert_allclose(rows.post_pb_confs.fillna(0).mean(),expected.mean_retained,atol=1e-10)
            col = 2 if cohort == 'core' else 5
            index = next(i for i, r in enumerate(target_rows) if r[0] == name)
            row = target_rows[index + (target == 'fixed')]
            assert row[1] == ('Stored' if key == 'chembl3d_gt_pb' else 'ChEMBL' if target == 'chembl_count' else '1,000')
            assert row[col:col+3] == [f'{expected.mean_retained:,.1f}', f'{expected.distance:.3f}', f'{expected.clusters:.1f}']
            if target == 'chembl_count':
                div = cluster_data.loc[name, cohort]
                hit = cutoff_data.loc[name, cohort]
                np.testing.assert_allclose([div.clusters_0p5, div.clusters_1p0, hit.distance, hit.recovery_0p75,
                                            hit.recovery_0p5], [expected.clusters, rows.greedy_clusters_1p0.mean(),
                                            expected.distance, expected.recovery, 100*rows.casf_best_rmsd.le(.5).mean()])
                other = next(r for r in secondary_rows if r[0] == name)
                assert other[col-1:col+2] == [f'{div.clusters_1p0:.1f}', f'{div.largest_percent:.1f}', f'{hit.recovery_0p5:.1f}']
        line=next(line for line in recovery_tex if line.startswith(name+' &'))
        start=1 if cohort=='core' else 4
        cells=line.removesuffix(r' \\').split(' & ')[start:start+3]
        assert cells[0]==f'{rates[0]:.1f}'
        if key=='chembl3d_gt_pb':
            assert cells[1:]==['---','---']
        else:
            assert cells[1]==f'{rates[1]:.1f}'
            assert f'{rates[1]-rates[0]:+.1f}' in cells[2]

energy = pd.read_csv(PAPER/'results-data/energy-summary.csv')
assert len(energy) == 32 and not energy.duplicated(['panel', 'method_id']).any()
for panel, size, source in [('PLINDER', 22, 'results-data/plinder-energy/summary.csv'),
                            ('CASF core', 94, 'energy-data/summary.csv'),
                            ('PDBbind ref', 1044, 'results-data/core-ref-protocol/ref/summary.csv')]:
    archive = pd.read_csv(PAPER/source).set_index('method')
    summary = energy[energy.panel == panel].set_index('method_id').loc[archive.index]
    assert (summary.method == archive.label).all() and summary.entries.eq(size).all()
    np.testing.assert_array_equal(summary.passing_conformers, archive.n_conformers + archive.n_failed)
    for field, key in [('defined_energy_sd','n_molecules'), ('finite_energies','n_conformers'),
                       ('undefined_energies','n_failed'), ('median_energy_sd_kcal_mol','median_energy_std'),
                       ('mean_energy_sd_kcal_mol','mean_energy_std'), ('median_mean_energy_kcal_mol','median_mean_energy'),
                       ('median_paired_difference_vs_chembl3d_pb_kcal_mol','median_mean_energy_delta_chembl')]:
        if key in archive:
            np.testing.assert_allclose(summary[field], archive[key], rtol=1e-12)
        else:
            assert panel == 'PLINDER' and summary[field].isna().all()
assert energy.loc[energy.undefined_energies.gt(0), ['panel','method','undefined_energies']].values.tolist() == [['PDBbind ref','FlowR',1]]
print('Verified both merged core/ref tables and all 32 companion energy summaries.')

pl=pd.read_csv(HERE/'plinder-by-molecule.csv')
assert len(pl)==220 and pl.label.nunique()==10 and pl.smiles.nunique()==22
assert not pl.label.isin(['torsion_raw_druglike','torsion_minimized_22_druglike']).any()
# The paired PLINDER figure compares unrounded fractions within ligands, before validity filtering.
qwen = pl[pl.label == 'qwen_1p7b_v2_coordtoken_step41054'].set_index('name')
loqi = pl[pl.label == 'loqi_druglike'].set_index('name').loc[qwen.index]
assert len(qwen) == 22 and qwen.smiles.equals(loqi.smiles)
coverage = qwen.cov_r_0p75 - loqi.cov_r_0p75
precision = qwen.cov_p_0p75 - loqi.cov_p_0p75
for diff, expected in [(coverage, (8, 11, 3)), (precision, (5, 1, 16))]:
    assert ((diff > 0).sum(), (diff == 0).sum(), (diff < 0).sum()) == expected
assert coverage.abs().nlargest(2).index.tolist() == ['Amprenavir', 'Imatinib']
for ligand, data, refs, samples in [
    ('Amprenavir', qwen, (0, 29), (0, 997)),
    ('Amprenavir', loqi, (27, 29), (4, 1000)),
    ('Imatinib', qwen, (44, 50), (14, 999)),
    ('Imatinib', loqi, (2, 50), (8, 1000)),
]:
    row = data.loc[ligand]
    assert (row.num_true_confs, row.n_generated) == (refs[1], samples[1])
    np.testing.assert_allclose([row.cov_r_0p75, row.cov_p_0p75],
                               [refs[0]/refs[1], samples[0]/samples[1]], rtol=0, atol=1e-12)
q=pd.read_csv(HERE/'qwen-validity-source.csv')
assert len(q)==88 and q.model.nunique()==4
matched=pl[pl.label=='qwen_1p7b_v2_coordtoken_step41054'].merge(q[q.model=='fsq17'],on='smiles',validate='one_to_one',suffixes=('_main','_comparison'))
for column in ['n_generated','n_pb_pass']:
    np.testing.assert_array_equal(matched[column+'_main'],matched[column+'_comparison'])

# Expand includes in place to check the automatic numbering in the separate SI.
def expand(path):
    text=re.sub(r'(?<!\\)%[^\n]*','',path.read_text())
    def include(match):
        name=match[1].replace(r'\manuscriptroot','').strip()
        return expand(PAPER/(name if name.endswith('.tex') else name+'.tex'))
    return re.sub(r'\\input\{([^}]+)\}',include,text)
si=expand(PAPER/'supporting-information.tex')
expected_tables = [
    'selection-counts', 'plinder23-screen', 'plinder23-molecules', 'generators',
    'pharmacophore-types', 'production-accounting', 'two-targets',
    'core-ref-secondary', 'plinder-secondary', 'cdpkit-query-scope',
    'cdpkit-endpoint-coverage', 'cdpkit-validity', 'cdpkit-shared-contrasts',
    'saturation-source-controls', 'production-validity',
    'production-diversity-controls', 'release-summary',
]
tables=re.findall(r'\\label\{tab:([^}]+)\}',si)
assert tables==expected_tables,tables
assert re.findall(r'\\section\{[^}]+\}\s*\\label\{sec:([^}]+)\}',si)[:5] == [
    'si-panels', 'si-generators', 'si-evaluation', 'si-sampling', 'production-details',
]
figures=re.findall(r'\\label\{fig:([^}]+)\}',si)
assert figures==['core-ref-energy','supporting-gains-losses','plinder-thresholds','supporting-plinder-validity','qwen-size-representation','cdpkit-generator-separation','production-cluster-retention','production-clusters'],figures
assert 'figures/candidates/' not in si
for forbidden in ['Mean median','tab:supporting-druglike','tab:size','tab:supporting-rmsd','fig:datasets','fig:generation-runtime','tab:pharmacophore-mixture']:
    assert forbidden not in si
main=expand(PAPER/'acs-template.tex')
# Figure definitions precede Results. Count figures where the commands are used.
body = main.split(r'\section*{Appendix', 1)[0]
definition = re.compile(r'\\newcommand\{(\\\w+)\}\{\s*(\\begin\{figure\*?\}.*?\\end\{figure\*?\})\}', re.S)
macros = definition.findall(body)
body = definition.sub('', body)
for command, figure in macros:
    assert body.count(command) == 1, command
    body = body.replace(command, figure)
assert re.findall(r'\\label\{fig:([^}]+)\}', body) == [
    'diversity-recovery', 'energy-dispersion', 'sampling-budget', 'size',
    'conformer-landscapes', 'pharmacophore-mixture', 'ref-sampling-budgets',
    'torsional-diversity-discussion',
]
for plot in ['plinder-combined', 'pharmacophore-budget', 'figure-7-sampling']:
    path = f'figures/{plot}.pdf'
    assert body.count(path) == 1 and path not in si
library_plot = 'figures/supporting/production-clusters.pdf'
assert library_plot not in body and si.count(library_plot) == 1
assert r'Supporting Figure~\ref{fig:production-clusters}' in body
assert r'\ref{fig:production-clusters}C' not in main
assert 'figures/figure-torsional-diversity.pdf' not in si
assert body.split(r'\section{Discussion}')[1].count('figures/figure-torsional-diversity.pdf') == 1
assert re.findall(r'\\label\{tab:([^}]+)\}', body) == [
    'plinder-ensembles', 'recovery', 'library-accounting',
]
bib = (PAPER/'acs-template.bib').read_text()
keys = set(re.findall(r'@\w+\{\s*([^,\s]+),', bib))
for source in (main, si):
    labels = re.findall(r'\\label\{([^}]+)\}', source)
    refs = set(re.findall(r'\\(?:ref|pageref|eqref)\{([^}]+)\}', source))
    citations = {key.strip() for group in re.findall(r'\\cite\{([^}]+)\}', source)
                 for key in group.split(',')}
    assert len(labels) == len(set(labels))
    assert refs <= set(labels), refs - set(labels)
    assert citations <= keys, citations - keys
    # Ignore the preamble and graphics paths when checking manuscript prose.
    prose = source.split(r'\begin{document}', 1)[1]
    prose = re.sub(r'\\includegraphics(?:\[[^]]*\])?\{[^}]+\}', '', prose)
    assert not re.search(r'\bfiles?\b|\.(?:csv|json|parquet|md|mol2|sdf|pdf|tex)\b|\\path\{', prose, re.I)
assert 'figures/candidates/' not in main and 'Additional figure candidates for review' not in main
assert expand(PAPER/'supporting-content.tex') in main
assert expand(PAPER/'supporting-content.tex') in si
for label in ['tab:'+x for x in tables]+['fig:'+x for x in figures]:
    assert main.count(r'\label{'+label+'}')==1,label
for source in [main,si]:
    for kind,number in re.findall(r'(?:Supporting )?(Table|Figure)s?\s*~?\s*S(\d+)',source):
        maximum=len(tables) if kind=='Table' else len(figures)
        assert 1<=int(number)<=maximum,(kind,number)
    for name in re.findall(r'\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}',source):
        assert (PAPER/name.replace(r'\manuscriptroot','').strip()).is_file(),name
print('Verified current source/artwork hashes, 20 paired recovery comparisons, retained counts, 220 PLINDER and 88 v2 validity records.')
print('Verified eight main figures, three main tables, citations and cross-references.')
print(f'Current SI uses {len(tables)} tables and {len(figures)} figures.')
print('SI table order:',tables)
print('SI figure order:',figures)

# Figure 8 and the acetazolamide Discussion use the original, unrounded distances.
azm = PAPER/'results-data/torsional-diversity'
artwork = json.loads((azm/'rendered-files.json').read_text())
for section, root in [('files', PAPER), ('inputs', azm)]:
    for name, digest in artwork[section].items():
        assert hashlib.sha256((root/name).read_bytes()).hexdigest() == digest, name
panel = PAPER/'plinder22-data'
entries = json.loads((panel/'entries.json').read_text())
config = json.loads((azm/'molecule.json').read_text())
refs = pd.read_csv(panel/'reference-records.csv').query("ccd == 'AZM'").sort_values('conf_index')
with np.load(azm/'figure_arrays.npz') as a, np.load(panel/'nearest-distances.npz') as distances:
    def families(ring, amide):
        return 2 * (np.abs(ring) >= 90) + (np.abs(amide) >= 90)
    ref_family = families(a['reference_angles'][:, 1], a['reference_angles'][:, 2])
    np.testing.assert_array_equal(ref_family, a['reference_families'])
    np.testing.assert_array_equal(np.bincount(ref_family), [0, 8, 2, 71])
    for key, _, method, _ in config['methods']:
        entry, = [e for e in entries if e['method'] == method and e['smiles'] == config['smiles']]
        minima = distances[entry['key']+'_reference']
        np.testing.assert_allclose(minima, a[key+'_reference_minima'], rtol=0, atol=1e-12)
        fam = families(a[key+'_ring'], a[key+'_amide'])
        np.testing.assert_array_equal(fam, a[key+'_fam'])
        assert len(fam) == 1000
        missed = minima > .75
        if key == 'nextmol':
            assert refs.loc[missed, 'pdb_id'].tolist() == ['8dpo'] * 4
            assert (ref_family[missed] == 1).all() and (fam == 1).sum() == 2
            assert np.abs(a[key+'_cs'][fam == 1]).max() < 3
            angles = a['reference_angles'][missed, 0]
            assert (round(angles.min()), round(angles.max())) == (128, 150)
        else:
            assert not missed.any()
print('Verified Figure 8 families, RMSD matches, C–S angles and PDB identities.')

# Selection counts come from executed logs, not reconstructed exclusions.
audit=PAPER/'method-data/selection-audit'
for metadata in json.loads((audit/'sources.json').read_text()).values():
    path=audit/metadata['archive']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==metadata['sha256']
expected=[('casf_ligands_processed',285,4838),('casf_regen_failures',0,11),
          ('excluded_no_smiles_match',189,3566),('excluded_missing_topology_sdf',1,12),
          ('excluded_no_rotatable_bonds',1,13),('exact_matched_ligands',94,1236)]
tex=(PAPER/'selection-appendix.tex').read_text()
for key,core,ref in expected:
    for cohort,value in [('core',core),('ref',ref)]:
        log=(audit/f'{cohort}-matching-log.txt').read_text()
        assert re.search(r'^'+key+'='+str(value)+r'$',log,re.M),(cohort,key)
assert 285-0-189-1-1==94
assert 4838-11-3566-12-13==1236
selection=json.loads((PAPER/'results-data/ref-panel/selection.json').read_text())
assert selection['excluded_entries']==192 and selection['selected_entries']==1044
assert re.findall(r'^(CASF core|PDBbind ref) & ([\d,]+) & ([\d,]+)',tex,re.M) == [
    ('CASF core', '285', '94'),
    ('PDBbind ref', '4,838', f"{selection['selected_entries']:,}"),
]
print('Verified selection table against archived execution logs and frozen ref selection.')

# Check training statements against completed-run records and upstream filter receipts.
audit=PAPER/'method-data/training-audit'
for metadata in json.loads((audit/'sources.json').read_text())['archived'].values():
    assert hashlib.sha256((audit/metadata['archive']).read_bytes()).hexdigest()==metadata['sha256']
filtered=json.loads((audit/'filter-summary.json').read_text())
removed=sum(filtered[k] for k in ['casf_similar','plinder_only_dropped','casf_ref_exact'])
assert filtered['rows']-removed==filtered['kept']==187398101
assert removed==2393927
per_source=pd.read_csv(audit/'filter-per-source.csv')
for key in ['rows','kept','casf_similar','plinder_only_dropped','casf_ref_exact']:
    assert int(per_source[key].sum())==filtered[key],key
for epoch in [1,2]:
    manifest=json.loads((audit/f'coordtoken-epoch{epoch}-manifest.json').read_text())
    assert manifest['data_manifest_sha256']==hashlib.sha256((audit/'coordtoken-input-manifest.json').read_bytes()).hexdigest()
    result=json.loads((audit/f'coordtoken-epoch{epoch}-result.json').read_text())
    assert result['status']=='complete' and result['steps']==366012
    assert result['examples_seen']==filtered['kept']
encoded=json.loads((audit/'fsq-encoding-manifest.json').read_text())
inputs=json.loads((audit/'coordtoken-input-manifest.json').read_text())
assert encoded['source']==inputs['sources']['train']['path']
release=json.loads((audit/'coordtoken-release.json').read_text())
assert encoded['checkpoint_sha256']==release['checkpoint_sha256']
tex=' '.join((PAPER/'training-appendix.tex').read_text().split())
configs=json.loads((PAPER/'results-data/qwen-size-representation/training-configurations.json').read_text())
generations=json.loads((PAPER/'results-data/qwen-size-representation/generation-metadata.json').read_text())
for key in ['binned06','binned17','fsq06','fsq17']:
    final=json.loads((audit/f'{key}-final-update.json').read_text())
    exposure=final['exposure']
    assert exposure['completed_epochs']==1
    assert final['update']==configs[key]['config']['training']['optimizer_updates']
    representation='binned' if key.startswith('binned') else 'fsq'
    assert exposure['completed_updates'] == final['update']
    assert exposure['real_input_tokens'] >= exposure['supervised_targets'] > 0
    millions = exposure['documents'] // 1_000_000
    if representation == 'binned':
        assert f'just over {millions} million conformer records for the binned representation' in tex
    else:
        assert f'about {millions} million for FSQ' in tex
    dataset=json.loads((audit/f'{representation}-dataset.json').read_text())
    assert exposure['documents']==dataset['counts']['train']['accepted']
    for cohort,metadata in generations[key].items():
        shards=metadata.get('shards',[metadata])
        for shard in shards:
            assert shard['temperature']==shard['top_p']==1
            assert shard['samples_per_molecule']==1000
            assert shard['seed']==42+shard.get('shard_index',0)
            if representation=='fsq':
                assert shard['coordtoken_checkpoint_sha256']==encoded['checkpoint_sha256']
print('Verified training filter totals, source counts, tokenizer lineage, completed Qwen exposure and recorded generation settings.')

# Distinguish source-corpus deduplication from benchmark-specific molecular exclusions.
corpus=json.loads((audit/'corpus-release-status.json').read_text())
assert [record['rows'] for record in corpus['files']]==[189792028,1802906,5553421]
assert corpus['removed_rows']=={'train':1734217,'val':7102,'test':7557}
assert corpus['exact_cross_split_overlap']==0
assert corpus['separate_geom_revisited_test_overlap']==2037
validation=json.loads((audit/'validation-plain-filter-summary.json').read_text())
assert validation['rows']-validation['casf_similar']-validation['plinder_only_dropped']==validation['kept']==1779945
assert inputs['sources']['val']['rows']==1802906
for key,status in json.loads((audit/'qwen-validation-status.json').read_text()).items():
    assert status['validator_enabled'] is False
    source=json.loads((audit/'sources.json').read_text())['archived'][key+'-resolved-config.json']
    assert status['source_sha256']==source['source_sha256']
shuffle=json.loads((audit/'training-shuffle-summary.json').read_text())
assert shuffle['seed']==20261012 and shuffle['total_rows']==187398101
funnel=json.loads((audit/'filter-normalized-summary.json').read_text())['splits']['train']
core=funnel['funnel']['casf']
assert sum(core[k]['rows'] for k in ['1_exact','2_similarity','3_exact_of_similar'])+funnel['safety_net_only']['rows']==filtered['casf_similar']
assert core['2_similarity_new_via_exact_matches']['rows']==539530
observations=json.loads((audit/'panel-policy-observations.json').read_text())
assert hashlib.sha256((PAPER/observations['source']).read_bytes()).hexdigest()==observations['source_sha256']
for name,expected in observations['panels'].items():
    cohort,budget=name.split('_',1)
    group=counts[(counts.cohort==cohort)&(counts.budget==budget)&(counts.method!='ChEMBL3D-PB')]
    row=group[group.method=='Qwen 1.7B FSQ'].iloc[0]
    np.testing.assert_allclose([row.recovery,row.distance],[expected['qwen_hit_075_percent'],expected['qwen_best_rmsd']])
    assert expected['qwen_hit_rank']==1+int((group.recovery>row.recovery).sum())==1
print('Verified corpus deduplication, validation scope, exclusion stages and descriptive core/ref observations.')

# Only the four filtered v2 checkpoints may supply the size/representation comparison.
expected_runs = {
    'binned06': 'qwen_0p6b_v2_binned_pm12_step66057',
    'binned17': 'qwen_1p7b_v2_binned_pm12_step66057',
    'fsq06': 'qwen_0p6b_v2_fsq_step41054',
    'fsq17': 'qwen_1p7b_v2_coordtoken_step41054',
}
comparison = PAPER/'results-data/qwen-size-representation'
scored = pd.read_csv(comparison/'plinder-per-molecule.csv')
qwen_figure = json.loads((comparison/'provenance.json').read_text())
for name, digest in qwen_figure['approved_artwork'].items():
    assert hashlib.sha256((PAPER/name).read_bytes()).hexdigest() == digest, name
for name, digest in qwen_figure['archive_sha256'].items():
    assert hashlib.sha256((comparison/name).read_bytes()).hexdigest() == digest, name

# S5D and E pair each PLINDER ligand with itself, using the full supplied pools.
mat = scored.pivot(index='name', columns='model', values='mat_r')
rates = scored.pivot(index='name', columns='model', values='pb_pass_rate') * 100
assert mat.shape == rates.shape == (22, 4)
assert np.isfinite(mat).all().all() and np.isfinite(rates).all().all()
np.testing.assert_allclose(scored.pb_pass_rate, scored.n_pb_pass / scored.n_generated)
gain = rates.fsq17 - rates.fsq06
top = ['Chloramphenicol', 'Staurosporine']
assert gain.nlargest(2).index.tolist() == top
assert round(100 * gain.loc[top].sum() / gain.sum()) == 86
assert (rates.loc[top, 'fsq06'] < 5).all() and (rates.loc[top, 'fsq17'] > 95).all()
assert (mat.loc[top, 'fsq06'] < mat.loc[top, 'fsq17']).all()
assert gain.Actinonin > 0 and mat.fsq06.Actinonin > mat.fsq17.Actinonin
assert (mat.binned17 - mat.fsq17).idxmax() == 'Actinonin'
assert round((mat.binned17 - mat.fsq17).max(), 2) == .60

assert scored.groupby('model').label.unique().map(list).to_dict() == {k:[v] for k,v in expected_runs.items()}
assert set(pd.read_csv(comparison/'casf-per-entry.csv').model) == set(expected_runs)
for key, run in expected_runs.items():
    step = 66057 if key.startswith('binned') else 41054
    assert configs[key]['config']['export']['steps'] == [step]
    for metadata in generations[key].values():
        for shard in metadata.get('shards',[metadata]):
            assert shard['run_id'].removesuffix('_core').removesuffix('_ref').removesuffix('_plinder') == run
            assert shard['model_path'].endswith(f'/step-{step}')
for prefix in ['binned','fsq']:
    assert configs[prefix+'06']['config']['data']['manifest'] == configs[prefix+'17']['config']['data']['manifest']
assert 'dedup_casf285_plinder23_20261007/protomer/' in json.loads((audit/'binned-dataset.json').read_text())['converter']['source']
assert 'merged_deduplicated_20261006' in filtered['input']

# The archived molecule-tracking figure uses the same eight methods and scores.
tracking = PAPER/'plinder22-data/molecule-tracking'
plot = pd.read_csv(tracking/'molecule_matching_values.csv')
methods = json.loads((tracking/'methods.json').read_text())
assert len(plot)==176 and len(methods)==8 and set(plot.label)==set(methods)
source = pd.read_csv(PAPER/'plinder22-data/per-molecule.csv')
matched = plot.merge(source,on=['label','smiles'],validate='one_to_one',suffixes=('_plot','_source'))
assert len(matched)==176
for column in ['mat_r','mat_p','num_true_confs','num_gen_confs']:
    np.testing.assert_allclose(matched[column+'_plot'],matched[column+'_source'],atol=1e-12,rtol=0)
for name,digest in json.loads((tracking/'paper-artifacts.json').read_text()).items():
    assert hashlib.sha256((PAPER/name).read_bytes()).hexdigest()==digest,name
for text in [main,si]:
    assert 'CASF-dedup' not in text and '64000' not in text and '64,000' not in text
print('Verified four v2 checkpoint identities and shared filtered exports, 176 tracking records, and exclusion of the step-64000 comparison.')

# Ref source attribution: frozen subset of official PDBbind v2020 ligands.
import importlib.util
source_audit = PAPER/'method-data/selection-audit/ref-source/verify_source.py'
spec = importlib.util.spec_from_file_location('verify_ref_source', source_audit)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
module.main()

inventory = pd.read_csv(PAPER/'method-data/plinder22-molecules.csv')
assert len(inventory) == 22 and inventory.num_true_confs.sum() == 1067
assert inventory.num_true_confs.quantile([0, .5, 1]).tolist() == [8, 40, 117]
assert '8 to 117 experimental references per ligand' in ' '.join(main.split())
assert table_rows('plinder23-molecules') == [
    [f'{row.name} ({row.ccd})', str(row.n_pdbs), str(row.n_systems), str(row.num_true_confs)]
    for row in inventory.itertuples()
]
summary = pd.read_csv(PAPER/'method-data/plinder22-summary.csv', index_col='descriptor')
assert summary.shape == (8, 3)
np.testing.assert_allclose(summary, inventory[summary.index].agg(['min', 'median', 'max']).T)
assert 'tab:energy-summary' not in main

# Compare the displayed thresholds with each exact bond count before pooling.
rules = pd.read_csv(PAPER/'results-data/casf-saturation-policy/coverage-rules.csv')
bonds = 'rotatable_bonds_strict'
populations = rules.drop_duplicates(bonds).set_index(bonds).ligands
assert populations.sum() == 1044
assert rules.groupby(bonds).ligands.nunique().eq(1).all()
control_rows = table_rows('supporting-saturation-policy')
assert len(control_rows) == 9
for i, cells in enumerate(control_rows):
    group = rules[rules[bonds].clip(upper=8).eq(i)]
    assert cells[0] == (str(i) if i < 8 else r'$\geq 8$')
    assert int(cells[1]) == group.drop_duplicates(bonds).ligands.sum()
    comparisons = [('qwen_only', .75), ('loqi_only', .75)] + [
        ('qwen90_loqi10', target) for target in [.5, .75, .8, .9, .95]]
    for cell, (policy, target) in zip(cells[2:], comparisons, strict=True):
        block = group[group.policy.eq(policy) & group.coverage_target.eq(target)]
        assert len(block) == group[bonds].nunique()
        assert block.smallest_tested_sustained_budget.nunique(dropna=False) == 1
        stop = block.smallest_tested_sustained_budget.iloc[0]
        if pd.isna(stop):
            maximum = int(block.maximum_tested_budget.iloc[0])
            assert cell == '$>' + f'{maximum:,}'.replace(',', '{,}') + '$'
        else:
            assert re.sub(r'\\textbf\{(\d+)\}', r'\1', cell) == str(int(stop))

# The benchmark and production counts come from different populations.
budgets = table_rows('production-accounting')
campaign = PAPER/'results-data/generation-production'
qwen_campaign = json.loads((campaign/'qwen_campaign_complete.json').read_text())
loqi_campaign = json.loads((campaign/'loqi_observed_statistics.json').read_text())
q_totals = qwen_campaign['by_generation_budget']
l_totals = loqi_campaign['combined_population']['by_budget']
selected = rules[rules.policy.eq('qwen90_loqi10') & rules.coverage_target.eq(.75)]
total = 0
for group, row in zip([2,3,4,5], budgets, strict=True):
    subset = selected[selected[bonds].clip(lower=2, upper=5).eq(group)]
    assert subset.smallest_tested_sustained_budget.nunique(dropna=False) == 1
    k = subset.smallest_tested_sustained_budget.iloc[0]
    cap = pd.isna(k)
    k = 1000 if cap else int(k)
    assert row[0] == {2:'0--2',3:'3',4:'4',5:r'$\geq 5$'}[group]
    assert row[1] == f'{k:,}'
    total += k * subset.ligands.sum()
    q, l = (cell.replace(',', '') for cell in row[2:4])
    assert row[4] == f'{int(q) + int(l):,}'
    left, right = q_totals[q], l_totals[l]
    assert left['molecules'] == right['molecules']
    assert left['attempts'] == left['molecules'] * int(q)
    assert right['attempts'] == right['molecules'] * int(l)
assert total == 496230 and f'{100*(1-total/1044000):.2f}' == '52.47'
assert {r[2].replace(',', '') for r in budgets} == set(q_totals)
assert {r[3].replace(',', '') for r in budgets} == set(l_totals)
assert sum(r['molecules'] for r in q_totals.values()) == 1763929
for name, q_key, l_key in [('Generation attempts', 'attempts', 'attempts'),
                           ('Saved geometries', 'accepted_geometries', 'successes')]:
    q_sum = sum(r[q_key] for r in q_totals.values())
    l_sum = sum(r[l_key] for r in l_totals.values())
    assert [name, f'{q_sum:,}', f'{l_sum:,}', f'{q_sum+l_sum:,}'] in table_rows('table-3')
print('Verified PLINDER inventory, all exact stopping rules, paired schedules and production totals.')

# Completed production structural validation is distinct from the benchmark PB gate.
validation_dir = PAPER/'results-data/production-validation'
spec = importlib.util.spec_from_file_location('production_validation', validation_dir/'build.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
production = module.summaries()
assert production['qwen']['structurally_valid_conformers'] == 1125474049
assert production['loqi']['structurally_valid_conformers'] == 120367086
assert production['qwen']['structurally_valid_conformers'] + production['loqi']['structurally_valid_conformers'] == 1245841135
production_table = (PAPER/'tables/production-validity.tex').read_text()
main_counts = (PAPER/'tables/table-3.tex').read_text()
for name in ['qwen', 'loqi', 'qwen-lt128', 'loqi-lt128', 'qwen-ge128', 'loqi-ge128']:
    row = production[name]
    target = main_counts if name in ['qwen','loqi'] else production_table
    for key in ['unique_ligands','successful_generations','structurally_valid_conformers','molecules_with_any_valid']:
        assert f"{row[key]:,}" in target
    for key in ['conditional_structural_validity','molecule_coverage']:
        assert f"{100*row[key]:.2f}" in target
# Verify the generator order within each size group, including the rates in Results.
by_size = [production[k] for k in ['qwen-lt128', 'loqi-lt128', 'qwen-ge128', 'loqi-ge128']]
validity_rows = table_rows('production-validity')
results = ' '.join((PAPER/'results.tex').read_text().split())
for row, key in zip(validity_rows, ['successful_generations', 'structurally_valid_conformers',
                                   'conditional_structural_validity', 'molecules_with_any_valid',
                                   'molecule_coverage'], strict=True):
    expected = [f"{100*src[key]:.2f}" if '(\\%)' in row[0] else f"{src[key]:,}" for src in by_size]
    assert row[1:] == expected
for name in ['qwen', 'loqi', 'qwen-ge128', 'loqi-ge128']:
    rate = production[name]['conditional_structural_validity']
    assert f'{100*rate:.1f}' + r'\%' in results
assert f"{100*production['qwen']['end_to_end_valid_yield']:.2f}" in production_table
assert f"{production['qwen']['validator_error_rows']} validator errors" in production_table
assert 'assess validity and' not in (PAPER/'production-appendix.tex').read_text()
print('Verified full production validity counts, pooled rates and supporting table.')

# Compare the last supporting table with the archived release aggregates.
release = json.loads((validation_dir/'release-summary.json').read_text())
table = (PAPER/'tables/release-status.tex').read_text()
assert tables[-1] == 'release-summary'
columns = [release[k] for k in ['qwen', 'loqi', 'combined']]
paired = release['paired']
assert sum(x['structures'] for x in columns[:2]) - paired['both_sources'] == release['combined']['structures']
for key in ['conformers', 'scored']:
    assert sum(x[key] for x in columns[:2]) == release['combined'][key]
for key in ['structures','conformers','scored']:
    assert ' & '.join(f'{x[key]:,}' for x in columns) in table
assert ' & '.join(f'{v:,.0f}' for v in release['structure_quartiles']['conformers']) in table
assert all(f'{value:,}' in table for value in [paired['both_sources'],release['supplement']])
passing = sum(production[name]['structurally_valid_conformers'] for name in ['qwen', 'loqi'])
saved = sum(production[name]['successful_generations'] for name in ['qwen', 'loqi'])
represented = release['combined']['structures']
for count in [passing, release['combined']['conformers'], represented]:
    assert f'{count:,}' in (PAPER/'acs-template.tex').read_text()
    assert f'{count:,}' in si
assert f'{represented:,}' in results
assert f'{saved/1e9:.2f} billion' in results and f'{passing/1e9:.2f} billion' in results
assert f"{release['combined']['conformers']/1e6:.0f} million" in results
for mean in [saved/production['qwen']['unique_ligands'], passing/represented]:
    assert f'{mean:.0f} conformers per molecule' in results
# The manuscript gives the combined allocation. The SI separates the two sources.
qwen_hours = qwen_campaign['allocated_b200_gpu_hours']
loqi_hours = loqi_campaign['allocation_accounting']['combined']['allocated_gpu_hours']
for hours in [qwen_hours, loqi_hours]:
    assert f'{hours:.2f}' in si
assert f'{qwen_hours+loqi_hours:.1f} B200 GPU-hours' in results
assert len(release['structure_quartiles']) == 11
for values in release['structure_quartiles'].values():
    assert len(values) == 3 and sorted(values) == values
for entry in columns:
    assert 0 < entry['scored'] <= entry['conformers']
    assert all(np.isfinite(entry[k]) for k in ['mmff94s_kcal_mol','radius_gyration_A','npr1','npr2'])
assert 0 < paired['loqi_lower'] <= paired['both_scored'] <= paired['both_sources']
print('Verified the ChEMBL34 release table against the v3 summary.')
