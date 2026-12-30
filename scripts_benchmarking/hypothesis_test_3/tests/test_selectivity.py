"""Regression checks for the two H3 comparison panels."""
import numpy as np
import pandas as pd

from scripts_benchmarking.hypothesis_test_3.analyze import compare


def test_linking_comparison_handles_empty_groups_and_preserves_planned_families():
    counts = pd.DataFrame({"Dataset": ["Gerosa"] * 7 + ["Ishii"] * 5,
                           "Contrast": [str(i) for i in range(11)] + ["rpe_vs_RF"]})
    panel = counts.assign(Linking=True, M=2., FC_magnitude=4.)
    other = panel.iloc[[0]].assign(Linking=False, M=.5, FC_magnitude=2**.5)
    tests, fisher = compare(pd.concat([panel, other]), counts, "Linking")
    assert tests.iloc[0].N_Linking == tests.iloc[0].N_other == 1
    assert tests.iloc[0].Theta == 1 and tests.iloc[0].BH_q == 1
    assert tests.iloc[1:].P_one_sided.isna().all()
    assert np.isnan(tests.iloc[1].Theta)
    assert fisher[fisher.Contrast.ne("0")].Fisher_p.isna().all()
    assert not fisher.Contrast.eq("rpe_vs_RF").any()
