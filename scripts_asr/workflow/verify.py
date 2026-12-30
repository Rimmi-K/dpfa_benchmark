"""Verify ASR outputs and record exact input and output provenance."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from inputs import TEST_DIR
import sys

import numpy as np
import pandas as pd
import scipy

from common import EPSILON_DEFAULT, EPSILONS, FGLOB_THRESHOLDS, SCC_THRESHOLDS, TAU_F, T_Y, Y_THRESHOLDS, read
from optima import VALIDATION_TOLERANCE
from inputs import cases, state_paths


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def verify(out, inputs):
    expected = {(case["Dataset"], case["Contrast"]) for case in cases()}
    variants = {"RA": 1, "RS": len(EPSILONS), "RR": 1, "PA": 2, "PS": len(Y_THRESHOLDS),
                "MA": 4, "MS": len(SCC_THRESHOLDS) * len(FGLOB_THRESHOLDS)}
    for test, n in variants.items():
        table = read(out / TEST_DIR[test] / "summary.csv")
        assert set(zip(table.dataset, table.contrast)) == expected, test
        assert table.groupby(["dataset", "contrast"]).variant.nunique().eq(n).all(), test
        assert len(table) == n * len(expected), test
        details = read(out / TEST_DIR[test] / "details.csv.gz")
        assert set(zip(details.dataset, details.contrast, details.variant)) <= set(
            zip(table.dataset, table.contrast, table.variant)
        ), test
    rs = read(out / "reaction/sensitivity/summary.csv")
    assert set(zip(rs.dataset, rs.contrast, rs.epsilon)) == {
        (dataset, contrast, epsilon) for dataset, contrast in expected for epsilon in EPSILONS
    }
    assert rs.epsilon.ge(rs.source_flux_floor).all()
    rs_baseline = rs.query("epsilon == @EPSILON_DEFAULT")
    assert rs_baseline.n_class_changes.eq(0).all() and rs_baseline.pathways_jaccard.eq(1).all()
    ps = read(out / "pathway/sensitivity/summary.csv")
    assert ps.loc[ps.variant.eq(f"ydev_{T_Y:g}"), "pathways_jaccard"].eq(1).all()
    ms = read(out / "metabolite/sensitivity/summary.csv").query("scc_threshold == 0.2 and fglob_threshold == @TAU_F")
    assert ms.candidate_jaccard.eq(1).all() and ms.linking_jaccard.eq(1).all()
    ma = read(out / "metabolite/ablation/summary.csv")
    assert ma.query("variant == 'baseline'").reported_jaccard.eq(1).all()
    candidate_only = ma.query("variant == 'candidate_only'")
    assert candidate_only.n_reported.eq(candidate_only.n_candidate).all() and candidate_only.reported_lost.eq(0).all()

    vectors = read(out / "optima/vectors.csv.gz")
    audit = read(out / "optima/validation.csv")
    accepted = audit.query("status == 'accepted'")
    assert set(accepted.model) == set(state_paths())
    assert set(zip(accepted.model, accepted.vector)) == set(zip(vectors.model, vectors.vector))
    assert accepted[["max_mass_balance", "max_bound_violation", "primary_error", "l1_error"]].le(
        VALIDATION_TOLERANCE).all().all()
    assert np.isfinite(vectors.flux).all() and not vectors.duplicated(["model", "vector", "reaction_id"]).any()

    keys = ["dataset", "contrast", "control_vector", "experimental_vector"]
    pairs = {}
    counts = accepted.groupby("model").size()
    expected_counts = {(case["Dataset"], case["Contrast"]):
                       int(counts[case["control_model"]] * counts[case["experimental_model"]]) for case in cases()}
    for test in ("RR", "PR", "MR"):
        table = read(out / TEST_DIR[test] / "optima_summary.csv")
        observed_counts = table.groupby(["dataset", "contrast"]).size().to_dict()
        assert observed_counts == expected_counts and not table.duplicated(keys).any(), test
        pairs[test] = set(table[keys].itertuples(index=False, name=None))
        details = read(out / TEST_DIR[test] / "optima_details.csv.gz")
        assert set(zip(details.dataset, details.contrast)) == expected, test
        for column in details.filter(regex="^n_pairs_"):
            assert details[column].le(details.n_pairs).all(), (test, column)
    assert pairs["RR"] == pairs["PR"] == pairs["MR"]
    assert table.n_linking.le(table.n_candidate).all()

    return dict(
        tests=sorted(set(variants) | {"PR", "MR"}),
        n_contrasts=len(expected), n_joint_pairs=len(pairs["RR"]),
        n_states=len(counts), n_states_with_alternatives=int(counts.gt(1).sum()),
        n_contrasts_with_alternatives_on_both_sides=sum(
            bool(min(counts[case["control_model"]], counts[case["experimental_model"]]) > 1) for case in cases()),
        versions=dict(python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__),
        input_sha256={str(path): digest(path) for path in sorted(set(inputs + [str(Path(__file__).relative_to(Path.cwd()))]))},
        output_sha256={str(path): digest(path) for path in sorted(out.rglob("*.csv*"))},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("verification", type=Path)
    parser.add_argument("--inputs", nargs="+", required=True)
    args = parser.parse_args()
    record = verify(args.out, args.inputs)
    args.verification.write_text(json.dumps(record, indent=2) + "\n")
