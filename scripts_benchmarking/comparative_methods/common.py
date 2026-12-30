"""Inputs shared by the two explicitly adapted comparative methods."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
RESULTS = ROOT / 'results/main_init'
DATASETS = {
    'gerosa': {'folder': 'Ecoli_Gerosa2015', 'control': 'Glucose',
               'conditions': ['Glucose', 'Acetate', 'Fructose', 'Galactose', 'Gluconate',
                              'Glycerol', 'Pyruvate', 'Succinate']},
    'ishii': {'folder': 'Ecoli_ishii', 'control': 'RF',
              'conditions': ['RF', 'pgi', 'zwf', 'rpe', 'pgm', 'WT_0_7']},
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(table, path, index=False):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, index=index, na_rep='NA', float_format='%.17g', lineterminator='\n')


def manifest(paths):
    return {str(Path(p).resolve()): sha(p) for p in paths}


def assert_unchanged(before):
    assert all(sha(p) == digest for p, digest in before.items()), 'An input changed during computation'


def save_json(value, path):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def pathway_inputs():
    path = ROOT / 'inputs/b2/memberships.csv'
    reference = pd.read_csv(ROOT / 'reference.csv').set_index('path')
    assert sha(path) == reference.at['inputs/b2/memberships.csv', 'sha256']
    members = pd.read_csv(path)
    assert not members.duplicated(['pathway_id', 'reaction_id']).any()
    names = members.drop_duplicates('pathway_id').set_index('pathway_id').pathway.to_dict()
    sets = {pid: set(t.reaction_id) for pid, t in members.groupby('pathway_id', sort=True)}
    assert len(sets) == 75
    return sets, names, [path]


def expression_inputs(dataset):
    spec = DATASETS[dataset]
    base = ROOT / 'data' / spec['folder'] / 'Transcriptomics/expression'
    columns, observations, paths = {}, [], []
    for condition in spec['conditions']:
        if dataset == 'gerosa':
            path = base / (condition + '_normalized_linear.csv')
            t = pd.read_csv(path).set_index('SystematicName').drop(columns='GeneName')
        else:
            path = base / (condition + '.tsv')
            t = pd.read_csv(path, sep='\t', index_col='gene')
        assert t.index.is_unique and t.columns.is_unique
        for i, column in enumerate(t.columns, 1):
            sample = condition + '_rep' + str(i)
            columns[sample] = t[column]
            observations.append(dict(sample=sample, condition=condition, source_column=column))
        paths.append(path)
    expression = pd.DataFrame(columns).T
    observations = pd.DataFrame(observations).set_index('sample')
    assert expression.index.equals(observations.index)
    assert np.isfinite(expression.values).all() and (expression.values >= 0).all()
    return expression, observations, paths


def model_paths(dataset):
    spec = DATASETS[dataset]
    base = ROOT / 'data' / spec['folder'] / 'CS_GSMs_tINIT'
    return {c: base / ('tinit_' + c + '.json') for c in spec['conditions']}


def bh(values):
    """BH with unavailable tests left unavailable."""
    p = np.asarray(values, float)
    q = np.full(p.shape, np.nan)
    valid = np.flatnonzero(np.isfinite(p))
    order = valid[np.argsort(p[valid], kind='stable')]
    n = len(order)
    if n:
        q[order] = np.minimum(1, np.minimum.accumulate((p[order] * n / np.arange(1, n+1))[::-1])[::-1])
    return q
