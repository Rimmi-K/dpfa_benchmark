"""Compare measured compounds from the current DPFA Candidate and Linking sets."""
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from scripts_benchmarking.hypothesis_test_3.production import planned_bh, rank_test, theta_interval
from scripts_benchmarking.hypothesis_test_3.concordance.plot_candidates import export

OUT = ROOT / "results_benchmarking/h3"
KEY = ["Dataset", "Contrast"]
FAMILIES = {"Gerosa": 7, "Ishii": 5}


def measured_panel():
    audit = pd.read_csv(ROOT / "inputs/h3/feasibility/metabolomics_metabolite_mapping.csv",
                        float_precision="round_trip")
    # Use the audited chemical mapping, never its historical class labels.
    columns = KEY + ["Chemical_ID", "Experimental_metabolite", "Model_metabolite_IDs",
                     "Experimental_measurement", "Control_measurement",
                     "Experimental_sample", "Control_sample", "Source", "Source_location"]
    measured = (audit.Both_states_quantified.eq(True)
                & audit.Mapping_status.eq("unique_chemical_mapping_in_model_catalogue")
                & audit[["Control_measurement", "Experimental_measurement"]].gt(0).all(axis=1))
    data = audit.loc[measured, columns].copy()
    data.insert(5, "Matched_IDs", "")
    assert not data.duplicated(KEY + ["Chemical_ID"]).any()
    values = data[["Experimental_measurement", "Control_measurement"]].to_numpy()
    assert np.isfinite(values).all() and (values > 0).all()
    data["M"] = np.abs(np.log2(values[:, 0] / values[:, 1]))
    data["FC_magnitude"] = np.maximum(values[:, 0] / values[:, 1], values[:, 1] / values[:, 0])
    data["Test3B_available"] = ~data.Contrast.eq("rpe_vs_RF")
    data["Candidate"] = data["Linking"] = False
    counts = []
    for case in json.loads((HERE / "inputs.json").read_text())["contrasts"]:
        study, contrast = case["Dataset"], case["Contrast"]
        folder = ROOT / "results/main_init" / study.lower() / "dpfa" / contrast / "supplementary"
        nodes = pd.read_csv(folder / "metabolites.csv").set_index("metabolite_id", verify_integrity=True)
        assert not (nodes.linking & ~nodes.candidate).any()
        counts.append(dict(Dataset=study, Contrast=contrast, N_metabolites=len(nodes),
                           N_Candidate=nodes.candidate.sum(), N_Linking=nodes.linking.sum()))
        group = data.loc[data.Dataset.eq(study) & data.Contrast.eq(contrast)]
        for row in group.itertuples():
            ids = [mid for mid in row.Model_metabolite_IDs.split(";")
                   if mid in nodes.index and not mid.endswith("_e")]
            if not ids:
                continue
            data.at[row.Index, "Matched_IDs"] = ";".join(ids)
            mapped = nodes.loc[ids]
            data.loc[row.Index, ["Candidate", "Linking"]] = mapped[["candidate", "linking"]].any().values
    return data[data.Matched_IDs.ne("")], pd.DataFrame(counts)


def compare(panel, counts, flag):
    tests, thresholds = [], []
    for i, row in enumerate(counts.itertuples()):
        group = panel.loc[panel.Dataset.eq(row.Dataset) & panel.Contrast.eq(row.Contrast)]
        x, y = group[group[flag]], group[~group[flag]]
        available = row.Contrast != "rpe_vs_RF"
        info = dict(Dataset=row.Dataset, Contrast=row.Contrast, N_other=len(y), Test3B_available=available)
        info["N_" + flag] = len(x)
        if not available:
            tests.append(dict(**info, P_method="not_tested_unresolved_analytical_series"))
            continue
        u, p, method = rank_test(x.M, y.M)
        seed = 20261201 + i
        lo, hi, ci = theta_interval(x.M, y.M, seed)
        both = bool(len(x) and len(y))
        mx = x.M.median() if len(x) else np.nan
        my = y.M.median() if len(y) else np.nan
        tests.append(dict(**info, **{"Median_" + flag: mx}, Median_other=my, Delta_median=mx-my,
                          U=u, Theta=u/(len(x)*len(y)) if both else np.nan, P_one_sided=p, P_method=method,
                          Theta_CI_low=lo, Theta_CI_high=hi, CI_method=ci, CI_seed=seed, CI_resamples=20000))
        for cutoff in (1.5, 2., 2.5):
            a, c = (int(s.FC_magnitude.ge(cutoff).sum()) for s in (x, y))
            b, d = len(x)-a, len(y)-c
            fp = fisher_exact([[a, b], [c, d]], alternative="greater").pvalue if both else np.nan
            px, py = a/len(x) if len(x) else np.nan, c/len(y) if len(y) else np.nan
            thresholds.append(dict(**info, Threshold=cutoff, a=a, b=b, c=c, d=d,
                                   **{"P_" + flag: px}, P_other=py, Delta_P=px-py, Fisher_p=fp))
    tests, fisher = pd.DataFrame(tests), pd.DataFrame(thresholds)
    for study, size in FAMILIES.items():
        mask = tests.Dataset.eq(study)
        assert mask.sum() == size
        tests.loc[mask, "BH_q"] = planned_bh(tests.loc[mask, "P_one_sided"], size)
    for (study, cutoff), subset in fisher.groupby(["Dataset", "Threshold"]):
        fisher.loc[subset.index, "BH_q"] = planned_bh(subset.Fisher_p, FAMILIES[study])
    return tests, fisher


def main():
    panel, counts = measured_panel()
    OUT.mkdir(exist_ok=True, parents=True)
    counts.to_csv(OUT / "counts.csv", index=False)
    for flag in ("Candidate", "Linking"):
        group = panel if flag == "Candidate" else panel[panel.Candidate]
        tests, fisher = compare(group, counts, flag)
        folder = OUT / flag.lower()
        folder.mkdir(exist_ok=True)
        for name, frame in [("continuous", tests), ("fisher", fisher), ("measured", group)]:
            frame.to_csv(folder / f"{name}.csv", index=False, na_rep="NA", float_format="%.17g")
        export(folder, tests, fisher, group, flag)
        print(f"H3 · {flag} · {tests.P_one_sided.notna().sum()} tests")


if __name__ == "__main__":
    main()
