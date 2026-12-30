"""Split data/Ecoli_ishii/raw/transcriptomic_fluxomic.xls into separate Ishii et al. 2007 E. coli files.

The workbook is a multi-study compilation (yeast Celton/Rintala, E. coli Holm, E. coli Ishii)
with one sheet per transcriptome and one shared "Fluxomic data + mapping tables" sheet.
Only the Ishii part is extracted here:

  data/Ecoli_ishii/Transcriptomics/ishii_transcriptome.csv
      gene x 8 conditions, values as in the source sheet (duplicate probes kept as separate rows).
  data/Ecoli_ishii/Transcriptomics/expression/<condition>.tsv
      gene<TAB>value per condition for riptide.read_transcription_file; duplicate probes
      (b2029/gnd and b0691 have two probes each) averaged, otherwise RIPTiDe keeps only the last one.
  data/Ecoli_ishii/Fluxomics/ishii_fluxome.csv
      the 31 measured reactions of Ishii 2007 with their iJR904 / iAF1260-iJO1366 mappings as given
      in the source, a parsed iJO1366 reaction list, and the 8 condition columns.

Conditions: RF (wild type, glucose-limited chemostat D=0.2/h), single-gene knockouts pgm, pgi,
gapC, zwf, rpe (all at D=0.2/h), and wild type at D=0.5/h and 0.7/h (WT_0_5, WT_0_7).
Flux values are copied unchanged. The sheet labels them mmol/gDW/h, but their magnitudes
(glucose uptake 293 at D=0.2/h) match Ishii's published relative scale (x0.01 mmol/gDW/h).
Empty cells in the flux table are "not measured", not zero.
"""

import os
import re

import pandas as pd

XLS_PATH = 'data/Ecoli_ishii/raw/transcriptomic_fluxomic.xls'
OUT_DIR = 'data/Ecoli_ishii'
CONDITIONS = ['RF', 'pgm', 'pgi', 'gapC', 'zwf', 'rpe', 'WT_0_5', 'WT_0_7']

TRANSCRIPT_SHEET = 'Transcriptomic data - Ishii'
FLUX_SHEET = 'Fluxomic data + mapping tables'
# Ishii block of the flux sheet: header on row 2, 31 reactions on rows 3..33 (0-based, header=None).
FLUX_HEADER_ROW = 2
FLUX_FIRST_ROW, FLUX_LAST_ROW = 3, 33


def extract_transcriptome(xls: pd.ExcelFile) -> pd.DataFrame:
    df = xls.parse(TRANSCRIPT_SHEET, header=0, index_col=0)
    df = df[CONDITIONS].astype(float)
    df.index.name = 'gene'
    assert df.index.str.match(r'^b\d{4}$').all(), 'unexpected gene id format'
    assert not df.isna().any().any(), 'missing expression values'
    return df


def parse_mapping(expr: str) -> str:
    """'(((GAPD)_AND_(-PGK)))' -> 'GAPD;-PGK' (sign = reaction direction relative to the measured one)."""
    if not isinstance(expr, str):
        return ''
    ids = [t for t in re.split(r'[()\s]+|_AND_|_OR_', expr) if t]
    return ';'.join(ids)


def extract_fluxome(xls: pd.ExcelFile) -> pd.DataFrame:
    raw = xls.parse(FLUX_SHEET, header=None)
    header = raw.iloc[FLUX_HEADER_ROW].tolist()
    assert header[1].startswith('Measured reactions (Ishii'), header[1]
    block = raw.iloc[FLUX_FIRST_ROW:FLUX_LAST_ROW + 1]
    assert len(block) == 31 and block[0].tolist() == list(range(1, 32))

    flux = pd.DataFrame({
        'flux_id': block[0].astype(int).values,
        'measured_reaction': block[1].str.strip().values,
        'iJR904_mapping': block[2].values,
        'iJO1366_mapping': block[3].values,
    })
    flux['iJO1366_reactions'] = flux['iJO1366_mapping'].map(parse_mapping)
    flux['iJO1366_logic'] = flux['iJO1366_mapping'].map(
        lambda s: 'OR' if '_OR_' in s else ('AND' if '_AND_' in s else 'single'))
    # Condition columns 5..12: RF(WT 0.2/h), pgm, pgi, gapC, zwf, rpe, WT 0.5/h, WT 0.7/h
    for cond, col in zip(CONDITIONS, range(5, 13)):
        flux[cond] = pd.to_numeric(block[col], errors='coerce').values
    return flux


def main():
    xls = pd.ExcelFile(XLS_PATH)

    tx_dir = os.path.join(OUT_DIR, 'Transcriptomics')
    riptide_dir = os.path.join(tx_dir, 'expression')
    flux_dir = os.path.join(OUT_DIR, 'Fluxomics')
    for d in (riptide_dir, flux_dir):
        os.makedirs(d, exist_ok=True)

    tx = extract_transcriptome(xls)
    tx.to_csv(os.path.join(tx_dir, 'ishii_transcriptome.csv'))
    dup = sorted(set(tx.index[tx.index.duplicated()]))
    tx_mean = tx.groupby(level=0).mean()
    for cond in CONDITIONS:
        tx_mean[[cond]].to_csv(os.path.join(riptide_dir, f'{cond}.tsv'), sep='\t', header=True)
    print(f'Transcriptome: {len(tx)} probes, {len(tx_mean)} genes (averaged duplicate probes: {dup})')

    flux = extract_fluxome(xls)
    flux.to_csv(os.path.join(flux_dir, 'ishii_fluxome.csv'), index=False)
    print(f'Fluxome: {len(flux)} measured reactions, non-missing per condition: '
          f'{flux[CONDITIONS].notna().sum().to_dict()}')


if __name__ == '__main__':
    main()
