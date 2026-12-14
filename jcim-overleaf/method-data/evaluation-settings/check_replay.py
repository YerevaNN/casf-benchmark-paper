"""Compare the coordinate replay to the exact primary and additional Qwen inputs."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PAPER = Path(__file__).resolve().parents[2]
QWEN = PAPER / 'results-data/qwen-size-representation'
KEY = ['panel', 'mol_id', 'method']


def expected_results():
    core = pd.read_csv(PAPER / 'figure-data/candidates/core-entries.csv').assign(panel='core')
    ref = pd.read_csv(PAPER / 'results-data/ref-panel/per-entry.csv').assign(panel='ref')
    main = pd.concat([core, ref], ignore_index=True)
    runs = json.loads((QWEN / 'sources.json').read_text())['runs']
    extra = pd.read_csv(QWEN / 'casf-per-entry.csv').rename(
        columns={'cohort': 'panel', 'pb_pass_confs': 'post_pb_confs'})
    extra = extra.loc[extra.model != 'fsq17'].copy()
    extra['method'] = extra.model.map(lambda x: runs[x][0] + '_fixed')
    expected = pd.concat([main.assign(scope='primary'), extra.assign(scope='qwen')])
    return expected[KEY + ['scope', 'post_pb_confs', 'casf_best_rmsd', 'rotatable_bonds']]


if __name__ == '__main__':
    data = pd.read_csv(sys.argv[1]).merge(expected_results(), how='outer', on=KEY,
                                          validate='one_to_one', indicator=True)
    assert data._merge.eq('both').all() and len(data) == 27030
    assert data.pairs.eq(data.post_pb_confs).all()
    baseline = data[data.method == 'chembl3d_gt_pb']
    assert len(baseline) == 1138 and baseline.rotors.eq(baseline.rotatable_bonds).all()
    assert data.best.isna().equals(data.casf_best_rmsd.isna())
    data['abs_error'] = (data.best - data.casf_best_rmsd).abs()
    for cutoff in (0.5, 0.75):
        data[str(cutoff)] = data.best.le(cutoff) != data.casf_best_rmsd.le(cutoff)
    summary = data.groupby(['scope', 'panel', 'method']).agg(
        pools=('mol_id', 'size'), pairs=('pairs', 'sum'), fallback=('fallback', 'sum'),
        failed=('failed', 'sum'), empty=('pairs', lambda values: (values == 0).sum()),
        max_abs_error=('abs_error', 'max'), changed_hit_05=('0.5', 'sum'), changed_hit_075=('0.75', 'sum'))
    summary.to_csv(sys.stdout)
