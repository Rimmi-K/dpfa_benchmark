"""Apply the original DRF classifier to saved fluxes without solving models."""

from pathlib import Path
from runpy import run_path

import pandas as pd


THRESHOLDS = (0.20, 0.25, 0.50, 0.75)
HIT_CATEGORIES = ('Increased', 'Decreased', 'On', 'Off', 'Reversed')
SOURCE = Path(__file__).resolve().parents[1] / 'methods/dpfa_v1/utils/flux_utils.py'
create_DRF = run_path(str(SOURCE))['create_DRF']


def classify(control: pd.Series, experiment: pd.Series, threshold: float) -> pd.Series:
    fluxes = pd.concat({'flux_slow': control, 'flux_fast': experiment}, axis=1).fillna(0.0)
    # Apply the original v1 export floor to a working copy of the saved fluxes.
    fluxes = fluxes.where(fluxes.abs().ge(1e-6), 0.0)
    return create_DRF(fluxes, threshold=threshold)['DRF_category']
