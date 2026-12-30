"""Reconstruct the default DPFA flags and verify both measured H3 panels."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from dpfa.mcdpfa.specificity import informative_reaction_ids
from scripts_benchmarking.hypothesis_test_3.analyze import OUT, measured_panel


def check_classes(folder):
    def read(name):
        return pd.read_csv(folder / f"{name}.csv", float_precision="round_trip")

    paths = read("pathways")
    selected = set(paths.loc[paths.selected, "Pathways"])
    informative = informative_reaction_ids(read("drf"))
    pairs = read("turnover")
    passed = pairs[pairs["Pathway Group"].isin(selected) & pairs.pair_class.eq("graded")
                   & pairs.SCC_adj.abs().ge(.2) & pairs.f_glob.ge(.077)]
    keys = set(zip(passed.metabolite_id, passed["Pathway Group"]))
    support = {}
    membership = read("membership")
    for (mid, path), rows in membership.groupby(["metabolite_id", "Pathway Group"]):
        if (mid, path) in keys:
            ids = frozenset(";".join(rows.Reactions).split(";")) & informative
            if ids:
                support.setdefault(mid, set()).add(ids)
    classes = read("metabolites")
    assert set(classes.metabolite_id) == set(membership.metabolite_id)
    for flag, ids in [("candidate", set(passed.metabolite_id)),
                      ("linking", {mid for mid, sets in support.items() if len(sets) >= 2})]:
        assert set(classes.loc[classes[flag], "metabolite_id"]) == ids, (folder, flag)
        assert set(read(flag).metabolite_id) == ids, (folder, flag)


def main():
    panel, counts = measured_panel()
    pd.testing.assert_frame_equal(counts, pd.read_csv(OUT / "counts.csv"))
    for row in counts.itertuples():
        check_classes(ROOT / "results/main_init" / row.Dataset.lower() / "dpfa" / row.Contrast / "supplementary")
    for flag in ("Candidate", "Linking"):
        path = OUT / flag.lower()
        data = pd.read_csv(path / "measured.csv", float_precision="round_trip")
        expected = panel if flag == "Candidate" else panel[panel.Candidate]
        pd.testing.assert_frame_equal(data, expected.reset_index(drop=True), check_dtype=False)
        fisher = pd.read_csv(path / "fisher.csv")
        tests = pd.read_csv(path / "continuous.csv")
        assert len(tests) == len(counts)
        for row in tests.itertuples():
            group = data[data.Contrast.eq(row.Contrast)]
            x, y = group[group[flag]], group[~group[flag]]
            assert (len(x), len(y)) == (getattr(row, "N_" + flag), row.N_other)
            table = fisher[fisher.Contrast.eq(row.Contrast)]
            assert len(table) == (3 if row.Test3B_available else 0)
            if not row.Test3B_available or not len(x) or not len(y):
                assert np.isnan(row.P_one_sided) and table.Fisher_p.isna().all()
                continue
            assert np.isclose(row.U, mannwhitneyu(x.M, y.M).statistic)
            for test in table.itertuples():
                a, c = x.FC_magnitude.ge(test.Threshold).sum(), y.FC_magnitude.ge(test.Threshold).sum()
                cells = [[a, len(x)-a], [c, len(y)-c]]
                assert cells == [[test.a, test.b], [test.c, test.d]]
                assert np.isclose(fisher_exact(cells, alternative="greater").pvalue, test.Fisher_p)
    print(f"H3 · {len(counts)} contrasts verified")


if __name__ == "__main__":
    main()
