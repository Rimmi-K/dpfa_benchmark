"""Import the audited pair sets and retain the evidence locators."""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
GEROSA = ROOT / 'Gerosa_literature/gerosa_final'
ISHII = ROOT / 'Ishii_literature/ishii_final_reference'
KEY = ['dataset', 'contrast', 'KEGG_ID']
GEROSA_REFERENCE = 'Rule-based inclusive reference'
GEROSA_SOURCES = [GEROSA / name for name in ('reference_sets.csv', 'author_evidence.csv', 'unique_pairs.csv')]
ISHII_EVIDENCE = ISHII / 'evidence_registry.csv'
ISHII_PAIRS = ISHII / 'inclusive_reference.csv'
SOURCES = [*GEROSA_SOURCES, ISHII_EVIDENCE, ISHII_PAIRS]


def joined(values):
    return ' | '.join(dict.fromkeys(str(value) for value in values if str(value).strip()))


def provenance(evidence, source, pair_source, confidence, rationale, publication, attention):
    assert not evidence.empty
    allowed_attention = {'Explicit discussion', 'Focused visual evidence'}
    allowed_attention.add('Rule-based visual highlighting')
    assert set(evidence[attention]) <= allowed_attention
    assert set(evidence[confidence]) <= {'High', 'Moderate'}
    assert evidence.loc[evidence[confidence].eq('Moderate'), rationale].str.strip().ne('').all()
    return dict(
        publications=joined(evidence[publication]), doi=joined(evidence.DOI),
        author_attention=joined(evidence[attention]), mapping_confidence=joined(evidence[confidence]),
        mapping_rationale=joined(evidence[rationale]), pair_registry=str(pair_source.relative_to(ROOT)),
        evidence_registry=str(source.relative_to(ROOT)), evidence_records=joined(evidence.evidence_record),
    )


def gerosa_pairs():
    pairs, source, unique = GEROSA_SOURCES
    registry = pd.read_csv(pairs, keep_default_na=False)
    members = registry[registry['Набор'].eq(GEROSA_REFERENCE)]
    crosscheck = pd.read_csv(unique).set_index(['Контраст', 'KEGG ID'])
    assert crosscheck.index.is_unique
    assert set(crosscheck.index[crosscheck[GEROSA_REFERENCE].eq(1)]) == set(
        zip(members['Контраст'], members['KEGG ID']))
    evidence = pd.read_csv(source, keep_default_na=False).set_index('ID', verify_integrity=True)
    evidence['evidence_record'] = evidence.index
    for row in members.to_dict('records'):
        records = evidence.loc[row['ID свидетельств'].split(', ')]
        assert records['Контраст'].eq(row['Контраст']).all() and records['KEGG ID'].eq(row['KEGG ID']).all()
        assert set(row['Статьи'].split(', ')) == set(records['Публикация'])
        yield {'dataset': 'Gerosa', 'contrast': row['Контраст'], 'KEGG_ID': row['KEGG ID'],
               'literature_pathway': row['Название'],
               **provenance(records, source, pairs, 'KEGG mapping confidence', 'Обоснование KEGG',
                            'Публикация', 'Категория')}


def ishii_pairs():
    pairs = ISHII_PAIRS
    key = ['Dataset', 'Contrast', 'KEGG_ID']
    registry = pd.read_csv(pairs, keep_default_na=False).set_index(key, verify_integrity=True)
    evidence = pd.read_csv(ISHII_EVIDENCE, keep_default_na=False)
    evidence['evidence_record'] = [
        f'data row {number} ({locator})' for number, locator in enumerate(evidence['Локатор'], 1)
    ]
    flag = evidence['Inclusive_evidence']
    assert flag.isin([0, 1]).all()
    grouped = evidence[flag.eq(1)].groupby(key)
    assert set(registry.index) == set(grouped.groups)
    for pair, row in registry.iterrows():
        records = grouped.get_group(pair)
        assert records.Pathway_name.eq(row.Pathway_name).all()
        yield dict(zip(KEY, pair), literature_pathway=row.Pathway_name,
                   **provenance(records, ISHII_EVIDENCE, pairs, 'KEGG mapping confidence', 'Обоснование confidence',
                                'Источник', 'Авторское внимание'))


def load_reference(panel):
    reference = pd.DataFrame([*gerosa_pairs(), *ishii_pairs()]).sort_values(KEY, ignore_index=True)
    assert not reference.duplicated(KEY).any()
    assert set(reference[KEY].itertuples(index=False, name=None)) <= panel
    return reference
