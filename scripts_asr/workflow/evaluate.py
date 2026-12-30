"""Run RA, RS, RR (growth), PA, PS, MA or MS from saved production inputs."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from dpfa.utils.flux_utils import adjusted_bounds, canberra_adjusted
from common import (
    DEFAULT_SCC_EFFECT, EPSILON_DEFAULT, EPSILONS, FGLOB_THRESHOLDS,
    SCC_THRESHOLDS, TAU_F, T_Y, Y_THRESHOLDS, adaptive_drf, background_checks,
    compare_scores, compare_sets, membership_matrix, metabolite_sets,
    ora, pathway_map, read, structural_membership, write,
)

from inputs import GROWTH, case_files, cases

REACTION_TESTS = {"RA", "RS", "RR"}
PATHWAY_TESTS = {"PA", "PS"}


def fixed_background(drf, background):
    """Keep the original numerical raw-change gate and use a fixed background."""
    lower, upper = adjusted_bounds(drf.C_r_minus, drf.C_r_plus, background, background)
    roundoff = 4 * np.finfo(float).eps
    changed = drf.C_r_minus.gt(roundoff) | drf.C_r_plus.lt(-roundoff)
    expected = lower.le(roundoff) & upper.ge(-roundoff)
    score = canberra_adjusted(drf.C_r, background)
    informative = changed & ~expected
    labels = drf.DRF_class.mask(changed, "Expected")
    if background == 0:
        labels = labels.mask(informative, "Differential")
    else:
        classes = np.where(np.sign(drf.C_r) != np.sign(background), "Counter",
                           np.where(np.sign(score) == np.sign(background), "Major", "Minor"))
        labels = labels.mask(informative, classes)
    contributions = score.abs().where(informative, 0).mask(labels.eq("Reversed"), 1.0)
    return drf.assign(DRF_class=labels, C_adj=score, u_r=contributions)


def reaction_variants(test, case, drf):
    if test == "RS":
        for epsilon in EPSILONS:
            result, background = adaptive_drf(
                drf[["reaction_id", "flux_control", "flux_experimental"]], epsilon=epsilon,
            )
            yield f"epsilon_{epsilon:g}", result, background, epsilon
    else:
        background = 0.0
        if test == "RR":
            table = read(GROWTH / f"{case['Dataset'].lower()}_median_vs_biomass.csv")
            condition, reference = case["Contrast"].split("_vs_", 1)
            background = float(table.set_index("Contrast").at[f"{reference} -> {condition}", "Biomass_Cr"])
        yield "zero_background" if test == "RA" else "growth_background", fixed_background(drf, background), background, EPSILON_DEFAULT


def reaction_test(test, case, drf, matrix, scores, baseline_called, paths):
    for name, result, background, epsilon in reaction_variants(test, case, drf):
        ydev = result.u_r.to_numpy() @ matrix
        called = set(paths[ydev >= T_Y])
        flags = result.u_r.gt(0)
        ref_flags = drf.u_r.gt(0)
        summary = dict(variant=name, epsilon=epsilon, background=background,
                       source_flux_floor=EPSILON_DEFAULT,
                       below_source_flux_floor=epsilon < EPSILON_DEFAULT,
                       background_baseline=float(drf.C_tilde.iloc[0]),
                       n_class_changes=int(result.DRF_class.ne(drf.DRF_class).sum()),
                       **compare_sets("informative", set(drf.reaction_id[flags]), set(drf.reaction_id[ref_flags])),
                       **compare_sets("pathways", called, baseline_called), **compare_scores(ydev, scores))
        detail = pd.DataFrame({
            "variant": name, "reaction_id": drf.reaction_id, "class_baseline": drf.DRF_class,
            "class": result.DRF_class, "C_r": result.C_r, "C_adj": result.C_adj,
            "u_baseline": drf.u_r, "u": result.u_r,
        })
        yield summary, detail


def pathway_test(test, drf, matrix, scores, baseline_called, paths):
    if test == "PS":
        variants = [(f"ydev_{threshold:g}", scores, scores >= threshold)
                    for threshold in Y_THRESHOLDS]
    else:
        roundoff = 4 * np.finfo(float).eps
        changed = drf.C_r_minus.gt(roundoff) | drf.C_r_plus.lt(-roundoff)
        raw_u = drf.C_r.abs().where(changed, 0).mask(drf.DRF_class.eq("Reversed"), 1)
        raw = raw_u.to_numpy() @ matrix
        n = len(baseline_called)
        cutoff = np.sort(raw)[-n] if n else np.inf
        active = drf[["flux_control", "flux_experimental"]].abs().max(axis=1).ge(EPSILON_DEFAULT)
        p, q, hits = ora(matrix, active, drf.u_r.gt(0))
        variants = [
            ("uncentred_matched_top_n_include_ties", raw, raw >= cutoff),
            ("adaptive_drf_ora_bh", -np.log10(np.maximum(p, np.finfo(float).tiny)), (q < 0.05) & (hits > 0)),
        ]
    for name, values, called in variants:
        summary = dict(variant=name, **compare_sets("pathways", set(paths[called]), baseline_called),
                       **compare_scores(values, scores))
        if name == "adaptive_drf_ora_bh":
            summary.update(score_mae=np.nan, score_max_change=np.nan)
        detail = pd.DataFrame({
            "variant": name, "pathway": paths, "score_baseline": scores,
            "score": values, "selected_baseline": scores >= T_Y, "selected": called,
        })
        if name == "adaptive_drf_ora_bh":
            detail = detail.assign(ora_p=p, ora_q=q, ora_hits=hits)
        yield summary, detail


def metabolite_test(test, pairs, structure, selected, saved_classes, min_flux, drf):
    baseline = metabolite_sets(pairs, structure, selected, "SCC_adj", DEFAULT_SCC_EFFECT, TAU_F, drf)
    for name, ids in baseline.items():
        if ids != set(saved_classes.loc[saved_classes[name], "metabolite_id"]):
            raise ValueError(f"{name} differs from the main DPFA results")

    # A sub-floor pair cannot pass the production gate: if its score reaches
    # the current cutoff it is classified as a sub-floor effect.
    above_floor = pairs[["T_experimental", "T_control"]].ge(min_flux).all(axis=1)
    pairs = pairs.assign(pair_class=pairs.pair_class.where(above_floor, "below_turnover_floor"))
    if test == "MA":
        exp, ctrl = pairs.T_experimental, pairs.T_control
        pairs = pairs.assign(SCC_raw=(exp - ctrl) / (exp + ctrl))
        variants = [
            ("baseline", "SCC_adj", DEFAULT_SCC_EFFECT, TAU_F),
            ("uncentred_scc_fixed_graded_pairs", "SCC_raw", DEFAULT_SCC_EFFECT, TAU_F),
            ("without_fglob", "SCC_adj", DEFAULT_SCC_EFFECT, None),
            ("candidate_only", "SCC_adj", DEFAULT_SCC_EFFECT, TAU_F),
        ]
    else:
        variants = [(f"scc_{scc:g}_fglob_{fglob:g}", "SCC_adj", scc, fglob)
                    for scc, fglob in product(SCC_THRESHOLDS, FGLOB_THRESHOLDS)]

    for name, score, scc, fglob in variants:
        found = metabolite_sets(pairs, structure, selected, score, scc, fglob, drf)
        reported = found["candidate" if name == "candidate_only" else "linking"]
        summary = dict(variant=name, scc_threshold=scc, fglob_threshold=fglob, **{
            key: value for group in found
            for key, value in compare_sets(group, found[group], baseline[group]).items()
        }, **compare_sets("reported", reported, baseline["linking"]))
        ids = sorted(set.union(*baseline.values(), *found.values()))
        detail = pd.DataFrame({"variant": name, "metabolite_id": ids, "reported": np.isin(ids, list(reported))})
        for group in found:
            detail[group] = np.isin(ids, list(found[group]))
            detail[f"{group}_baseline"] = np.isin(ids, list(baseline[group]))
        yield summary, detail


def run(test):
    annotation = pathway_map()
    for case in cases():
        files = case_files(case)
        summary = read(files["summary"])
        scores, paths = summary.Y_dev.to_numpy(), summary.Pathways.to_numpy()
        selected = set(paths[scores >= T_Y])
        if test in REACTION_TESTS | PATHWAY_TESTS:
            drf = read(files["drf"])
            matrix = membership_matrix(drf.reaction_id, paths, annotation)
            drf = background_checks(drf, matrix, scores)
            if test in REACTION_TESTS:
                result = reaction_test(test, case, drf, matrix, scores, selected, paths)
            else:
                result = pathway_test(test, drf, matrix, scores, selected, paths)
        else:
            structure = structural_membership(case, annotation, selected)
            cfg = yaml.safe_load(Path(case["config"]).read_text())
            min_flux = cfg["analysis"].get("mc_dpfa_min_flux", 1e-3)
            result = metabolite_test(test, read(files["mc"]), structure, selected, read(files["classes"]), min_flux, read(files["drf"]))
        key = dict(dataset=case["Dataset"], contrast=case["Contrast"])
        for row, details in result:
            yield {**key, **row}, details.assign(**key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("test", choices=sorted(REACTION_TESTS | PATHWAY_TESTS | {"MA", "MS"}))
    parser.add_argument("summary", type=Path)
    parser.add_argument("details", type=Path)
    args = parser.parse_args()
    summaries, details = zip(*run(args.test))
    write(summaries, args.summary)
    write(pd.concat(details, ignore_index=True), args.details)
