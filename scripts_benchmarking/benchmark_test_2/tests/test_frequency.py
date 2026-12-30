import pandas as pd
import pytest

from scripts_benchmarking.benchmark_test_2.core import frequency_comparison


def test_frequency_counts_other_contrasts_and_keeps_matched_denominators():
    # A has six other references across studies, B only five. Duplicate evidence
    # for B must not promote it to the cutoff. The seventh list becomes empty.
    refs = []
    ranks = []
    for i in range(7):
        key = ('Gerosa' if i < 4 else 'Ishii', str(i))
        refs.append((*key, 'A'))
        if i < 6:
            refs.append((*key, 'B'))
        ranks.extend([(*key, 'M', 'A', 1), (*key, 'M', 'C', 2), (*key, 'M', 'B', 2)])
    refs.append(('Gerosa', '0', 'B'))
    columns = ['dataset', 'contrast']
    reference = pd.DataFrame(refs, columns=columns + ['KEGG_ID'])
    ranking = pd.DataFrame(ranks, columns=columns + ['method', 'KEGG_ID', 'rank'])
    detail, summary = frequency_comparison(ranking, reference)
    assert detail.removed_ids.eq('A').all()
    # With A removed, B and C tie for first. Expected AP is (1 + 1/2) / 2.
    assert detail.loc[detail.contrast.ne('6'), 'AP_filtered'].eq(.75).all()
    assert detail.loc[detail.contrast.eq('6'), 'AP_filtered'].isna().all()
    assert summary.set_index('dataset').n_contrasts.to_dict() == {'Gerosa': 4, 'Ishii': 2}
    assert summary.MAP_full.tolist() == pytest.approx([11 / 12, 11 / 12])


def test_frequent_pathway_outside_current_reference_stays_in_ranking():
    reference = pd.DataFrame({'dataset': 'Gerosa', 'contrast': range(8), 'KEGG_ID': ['A']*7 + ['B']})
    ranking = pd.DataFrame({'dataset': 'Gerosa', 'contrast': 7, 'method': 'M',
                            'KEGG_ID': ['A', 'B'], 'rank': [1, 2]})
    detail, _ = frequency_comparison(ranking, reference)
    assert detail.AP_full.item() == detail.AP_filtered.item() == .5
