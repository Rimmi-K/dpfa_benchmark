"""Export the verified Adaptive ASR results as nine compact Excel sheets."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from inputs import TEST_DIR

import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.table import Table, TableStyleInfo

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / 'results_asr'
CONTROL = ROOT / 'results_benchmarking/b2/controls/map_comparison.csv'
KEY = ['dataset', 'contrast']
VARIANTS = {
    'uncentred_matched_top_n_include_ties': 'Uncentred, matched Top-N',
    'adaptive_drf_ora_bh': 'Adaptive DRF + ORA',
    'baseline': 'Scheme C',
    'uncentred_scc_fixed_graded_pairs': 'Uncentred SCC',
    'without_fglob': 'Without f_glob',
    'candidate_only': 'Candidate-only',
}
LABELS = {
    'dataset': 'Dataset', 'contrast': 'Contrast', 'variant': 'Variant',
    'epsilon': 'ε', 'threshold': 'T_Y', 'background_baseline': 'Adaptive background',
    'background': 'Growth background', 'n_class_changes': 'DRF class changes',
    'n_informative': 'Informative reactions', 'informative_jaccard': 'Reaction Jaccard',
    'n_pathways': 'Selected pathways', 'pathways_added': 'Pathways gained',
    'pathways_lost': 'Pathways lost', 'pathways_jaccard': 'Pathway Jaccard',
    'rank_spearman': 'Spearman ρ', 'score_max_change': 'Max |ΔY_dev|',
    'n_pairs': 'pFBA pairs', 'n_control_vectors': 'Control vectors',
    'n_experimental_vectors': 'Condition vectors', 'n_candidate': 'Candidate',
    'n_linking': 'Linking', 'n_reported': 'Reported',
    'candidate_jaccard': 'Candidate Jaccard', 'linking_jaccard': 'Linking Jaccard',
    'reported_jaccard': 'Reported Jaccard', 'scc_threshold': '|SCC_adj| cutoff',
    'fglob_threshold': 'f_glob cutoff',
}
REACTION = ['n_class_changes', 'n_informative', 'informative_jaccard']
PATHWAY = ['n_pathways', 'pathways_added', 'pathways_lost', 'pathways_jaccard']
PAIRS = ['n_control_vectors', 'n_experimental_vectors', 'n_pairs']
METABOLITE = ['n_candidate', 'candidate_jaccard', 'n_linking', 'linking_jaccard']


def load_sources(runs):
    provenance = json.loads((runs / 'verification.json').read_text())
    hashes = {'/'.join(Path(p).parts[-3:]): digest
              for p, digest in provenance['output_sha256'].items()}

    def read(test, filename='summary.csv'):
        path = runs / TEST_DIR[test] / filename
        if sha256(path.read_bytes()).hexdigest() != hashes[f'{TEST_DIR[test]}/{filename}']:
            raise ValueError(f'ASR output differs from verification.json: {path}')
        return pd.read_csv(path, float_precision='round_trip')

    return read, provenance


def optima_summary(frame, metrics, changed):
    selected = frame.assign(pairs_changed=changed.astype(int))
    return selected.groupby(KEY, as_index=False).agg(
        **{col: (col, 'first') for col in PAIRS},
        **metrics, **{'Pairs with changes': ('pairs_changed', 'sum')},
    )


def add_table(sheet, title, caption, frame):
    frame = frame.rename(columns=LABELS)
    if 'Variant' in frame:
        frame['Variant'] = frame['Variant'].replace(VARIANTS)
    first_row = 1 if sheet['A1'].value is None else sheet.max_row + 3
    last_col = len(frame.columns)
    for row, value, bold in [(first_row, title, True), (first_row + 1, caption, False)]:
        sheet.merge_cells(start_row=row, start_column=1, end_row=row, end_column=last_col)
        cell = sheet.cell(row, 1, value)
        cell.font = Font(name='Calibri', size=12 if bold else 11, bold=bold)
        cell.alignment = Alignment(wrap_text=True, vertical='center')
        sheet.row_dimensions[row].height = 25 if bold else 32

    header_row = first_row + 3
    for i, name in enumerate(frame.columns, 1):
        col = get_column_letter(i)
        values = frame[name]
        text_width = values.dropna().astype(str).str.len().max() if values.dtype == object else 0
        width = max(13, len(name) + 4, (text_width if pd.notna(text_width) else 0) + 3)
        existing = sheet.column_dimensions[col].width
        sheet.column_dimensions[col].width = max(existing, min(48, width))
        cell = sheet.cell(header_row, i, name)
        cell.font = Font(name='Calibri', bold=True)
        cell.alignment = Alignment(wrap_text=True, vertical='center')
    sheet.row_dimensions[header_row].height = 30

    for j, values in enumerate(frame.itertuples(index=False, name=None), header_row + 1):
        for i, (name, value) in enumerate(zip(frame.columns, values), 1):
            if pd.isna(value):
                continue
            cell = sheet.cell(j, i, value)
            if isinstance(value, float):
                cell.number_format = ('0.0E+00' if name == 'ε' else '0.00%'
                                      if name.startswith('MAP') or name.endswith(' (%)')
                                      else '0.0000')
                if name.endswith('(pp)'):
                    cell.number_format = '+0.00;-0.00;0.00'
    if len(frame):
        ref = f'A{header_row}:{get_column_letter(last_col)}{header_row + len(frame)}'
        style = TableStyleInfo(name='TableStyleLight1', showRowStripes=False, showColumnStripes=False)
        sheet.add_table(Table(displayName=f'{sheet.title}_{header_row}', ref=ref, tableStyleInfo=style))
    if first_row == 1:
        sheet.freeze_panes = f'C{header_row + 1}'


def workbook(runs, control, output):
    read, provenance = load_sources(runs)
    data = {test: read(test) for test in ('RA', 'RS', 'RR', 'PA', 'PS', 'MA', 'MS')}
    optima = {test: read(test, 'optima_summary.csv') for test in ('RR', 'PR', 'MR')}
    pair_count = provenance['n_joint_pairs']
    contrast_count = provenance['n_contrasts']
    assert all(len(table[KEY].drop_duplicates()) == contrast_count for table in (*data.values(), *optima.values()))
    assert all(len(table) == pair_count for table in optima.values())
    book = Workbook()
    book.remove(book.active)
    sheets = {name: book.create_sheet(name) for name in ('RA', 'RS', 'RR', 'PA', 'PS', 'PR', 'MA', 'MS', 'MR')}
    for sheet in sheets.values():
        sheet.sheet_view.showGridLines = False

    add_table(sheets['RA'], 'RA · Нулевой реакционный фон',
              'Фон равен нулю. Изменения классов и Jaccard рассчитаны относительно Adaptive.',
              data['RA'][KEY + REACTION + PATHWAY])
    add_table(sheets['RS'], 'RS · Численный допуск',
              'ε = 10⁻⁶ — рабочая точка на сохранённых потоках. Каждый вариант сравнивается с этой точкой.',
              data['RS'].sort_values(KEY + ['epsilon'])[KEY + ['epsilon'] + REACTION + ['n_pathways', 'pathways_jaccard']])
    add_table(sheets['RR'], 'RR · Поправка по росту',
              'Экспериментальная скорость роста задаёт фиксированный фон. Сравнение с медианой Adaptive.',
              data['RR'][KEY + ['background_baseline', 'background'] + REACTION + ['n_pathways', 'pathways_jaccard']])

    rr = optima['RR']
    add_table(sheets['RR'], 'RR · Альтернативные pFBA',
              f'Всего пар pFBA — {pair_count}. Доля сменивших класс рассчитана от числа сравнимых реакций в каждой паре.',
              optima_summary(rr.assign(rate=rr.n_class_changes / rr.n_reactions_compared), {
                  'Median changed (%)': ('rate', 'median'), 'Max changed (%)': ('rate', 'max'),
                  'Max class changes': ('n_class_changes', 'max'),
              }, rr.n_class_changes.gt(0)))
    add_table(sheets['PA'], 'PA · Агрегация реакционных вкладов',
              'Uncentred отбирает исходное число путей с включением ничьих на границе. ORA использует те же Adaptive DRF и BH q < 0,05.',
              data['PA'][KEY + ['variant'] + PATHWAY + ['rank_spearman']])

    maps = pd.read_csv(control).query("method == 'r-DPFA without Minor' and reference == 'Inclusive'")
    if len(maps) != 2 or maps.duplicated(['reference', 'dataset']).any():
        raise ValueError('Expected two MAP comparisons for the Minor ablation')
    minor_map = maps[['reference', 'dataset', 'MAP_full_baseline', 'MAP_full', 'delta_MAP_full',
                      'MAP_selected_baseline', 'MAP_selected', 'delta_MAP_selected']].copy()
    for col in ('delta_MAP_full', 'delta_MAP_selected'):
        minor_map[col] *= 100
    add_table(sheets['PA'], 'PA · r-DPFA без вклада Minor',
              'Benchmark Test 2. Full — полное ранжирование, Selected — отбор при Y_dev ≥ 1. Δ указана в процентных пунктах.',
              minor_map.rename(columns={'reference': 'Reference', 'MAP_full_baseline': 'MAP Full baseline',
                                        'MAP_full': 'MAP Full no Minor', 'delta_MAP_full': 'Δ Full (pp)',
                                        'MAP_selected_baseline': 'MAP Selected baseline', 'MAP_selected': 'MAP Selected no Minor',
                                        'delta_MAP_selected': 'Δ Selected (pp)'}))

    ps = data['PS'].assign(threshold=lambda d: d.variant.str.removeprefix('ydev_').astype(float))
    add_table(sheets['PS'], 'PS · Порог отбора путей',
              'Те же баллы Y_dev при шести порогах. Прирост, потери и Jaccard рассчитаны относительно T_Y = 1.',
              ps.sort_values(KEY + ['threshold'])[KEY + ['threshold'] + PATHWAY])

    pr = optima['PR']
    add_table(sheets['PR'], 'PR · Устойчивость отбора и рангов на альтернативных pFBA',
              'Минимумы и максимумы по совместным парам каждого контраста. Spearman ρ использует средние ранги при ничьих.',
              optima_summary(pr, {
                  'Selected min': ('n_pathways', 'min'), 'Selected max': ('n_pathways', 'max'),
                  'Min pathway Jaccard': ('pathways_jaccard', 'min'),
                  'Min Spearman ρ': ('rank_spearman', 'min'), 'Max |ΔY_dev|': ('score_max_change', 'max'),
              }, pr.pathways_jaccard.ne(1)))
    details = read('PR', 'optima_details.csv.gz')
    baseline_selected = details.reference_score.ge(1)
    different = details.n_pairs_selected.ne(details.n_pairs.where(baseline_selected, 0))
    add_table(sheets['PR'], 'Пути, у которых менялся отбор',
              'Selected pairs — число пар с Y_dev ≥ 1. Baseline Y_dev — оценка в исходном Adaptive.',
              details.loc[different, KEY + ['pathway', 'reference_score', 'n_pairs_selected', 'n_pairs']].rename(
                  columns={'pathway': 'Pathway', 'reference_score': 'Baseline Y_dev',
                           'n_pairs_selected': 'Selected pairs'}))

    add_table(sheets['MA'], 'MA · Абляции схемы C',
              'Каждый вариант меняет один элемент. Reported — итоговый набор, его Jaccard рассчитан относительно исходного Linking.',
              data['MA'][KEY + ['variant'] + METABOLITE + ['n_reported', 'reported_jaccard']])
    add_table(sheets['MS'], 'MS · Пороги |SCC_adj| и f_glob',
              '30 комбинаций на контраст. Jaccard рассчитан относительно рабочей точки |SCC_adj| = 0,2 и f_glob = 0,077.',
              data['MS'][KEY + ['scc_threshold', 'fglob_threshold'] + METABOLITE])
    mr = optima['MR']
    add_table(sheets['MR'], 'MR · Устойчивость Candidate и Linking на альтернативных pFBA',
              'Диапазоны по совместным парам каждого контраста. Сравнение ведётся по ID метаболитов с учётом компартмента.',
              optima_summary(mr, {
                  'Candidate min': ('n_candidate', 'min'), 'Candidate max': ('n_candidate', 'max'),
                  'Min Candidate Jaccard': ('candidate_jaccard', 'min'),
                  'Linking min': ('n_linking', 'min'), 'Linking max': ('n_linking', 'max'),
                  'Min Linking Jaccard': ('linking_jaccard', 'min'),
              }, mr.candidate_jaccard.ne(1) | mr.linking_jaccard.ne(1)))

    output.parent.mkdir(parents=True, exist_ok=True)
    book.save(output)
    reopened = load_workbook(output)
    assert reopened.sheetnames == book.sheetnames
    for original, exported in zip(book, reopened):
        assert original.tables.items() == exported.tables.items()
        for source_row, saved_row in zip(original.values, exported.values, strict=True):
            for source, value in zip(source_row, saved_row, strict=True):
                if isinstance(source, float):
                    assert isinstance(value, (int, float)) and abs(source - value) <= 1e-12
                else:
                    assert source == value
    reopened.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runs', type=Path, default=RUNS)
    parser.add_argument('--control', type=Path, default=CONTROL)
    parser.add_argument('--output', type=Path, default=RUNS / 'summary.xlsx')
    args = parser.parse_args()
    workbook(args.runs, args.control, args.output)
