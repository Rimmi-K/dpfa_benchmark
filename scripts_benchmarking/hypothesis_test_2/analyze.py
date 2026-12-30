"""
Hypothesis Test 2: synthetic global rescaling of the Gerosa glucose model.
Under a pure rescaling r-DPFA should call nothing, while |L_P| changes almost everywhere.

Construction
  base      reaction set of the glucose context model data/Ecoli_Gerosa2015/CS_GSMs_tINIT/tinit_Glucose (since
            2026-10-29; before: the RIPTiDe model, whose sampling bounds pinned the solution and were replaced).
            Every bound is set to that of iJO1366; the tINIT model differs from iJO1366 only by the three measured
            constraints below (bounds.csv), so the base is the tINIT model with its measured constraints.
  measured  the constraints the pipeline took from measurements (constraints_applied.csv, row Glucose):
            EX_glc__D_e, EX_ac_e and the biomass reaction, each fixed to its value within +/- 1e-7 relative,
            as in the pipeline. Other carbon sources keep the iJO1366 bounds (uptake closed).
  control   pFBA of this model at k = 1 (compared with the saved control of the main runs). As in the pipeline
            (flux_utils.process_models), |flux| < 1e-5 is written as 0 in every solution.
  scenario  every measured constraint x k, pFBA again; k in 0.5, 0.75, 1.25, 1.5, 2.0
  variants  "exact":     the ATPM lower bound (3.15) x k too -- positive control
            "realistic": ATPM lower bound unchanged -- main scenario
            "realistic, acetate free" (added by me): as "realistic", acetate secretion not fixed but bounded
                         by [0, k x measured]. Only reported where "realistic" is infeasible.

Methods (own criteria, code of test1_final/methods.py on the KEGG graph iJO1366_main):
  r-DPFA Y_dev >= 1.0; |L_P| >= 75th percentile (and the number of pathways with |L_P| > 0.1, median, IQR);
  corrected ORA (informative DRF, BH FDR < 0.05). No flux-size baseline.

Outputs (results_benchmarking/h2/):
  bounds.csv            every bound of the base model: scaled or not, and why
  control_check.csv     the k = 1 control against the saved control of the main runs
  scenarios.csv         k x variant: feasibility, C~ and rho~ against the expected values, DRF class counts,
                        calls per method, |L_P| distribution, exactness of the rescaling
  called_pathways.csv   k x variant x method: called pathways with the main contributing reactions
  pathway_scores.csv    k x variant x pathway: Y_dev, Y_own, |L_P|, ORA p and FDR
  deviating_reactions.csv   realistic variants: reactions outside the Expected band, with C_adj, the classes,
                        the flux beyond k x control, and whether the excess is proportional to (1 - k)
  maintenance_mode.csv  "realistic": the reactions off k x control; their flux is k x control + (1 - k) x m with the
                        same m for every k (m = the part of the control flux that serves the fixed ATPM)
  fluxes.csv            pFBA fluxes of the control and of every feasible scenario

Run from the repository root:
    /opt/miniforge/bin/python scripts_benchmarking/hypothesis_test_2/analyze.py
"""
import os
import sys

os.environ.setdefault('DPFA_ADAPTIVE_GEROSA_CONFIG', 'inputs/main/tinit/gerosa.yaml')
os.environ.setdefault('DPFA_ADAPTIVE_ISHII_CONFIG', 'inputs/main/tinit/ishii.yaml')
import cobra
import numpy as np
import pandas as pd

sys.path.insert(0, os.getcwd())
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent / "support"))
import methods as final_methods  # noqa: E402  (test1_final/methods.py: contrast())
from tf_common import CLASSES, Runs, graphs  # noqa: E402
from dpfa.utils.flux_utils import create_DRF, solve_fluxes  # noqa: E402

OUT = os.environ.get('DPFA_ADAPTIVE_TEST2_OUT', "results_benchmarking/h2")
CONTEXT = "data/Ecoli_Gerosa2015/CS_GSMs_tINIT/tinit_Glucose.json"
GENOME = "data/iJO1366.json"
CONSTRAINTS = "data/Ecoli_Gerosa2015/constraints.csv"
BIOMASS = "BIOMASS_Ec_iJO1366_core_53p95M"
ATPM = "ATPM"
WINDOW = 1e-7
EPS = 1e-6
SAVE_FLOOR = 1e-6
KS = [0.5, 0.75, 1.25, 1.5, 2.0]
VARIANTS = ["exact", "realistic", "realistic, acetate free"]


def measured():
    row = pd.read_csv(CONSTRAINTS).set_index("condition").loc["Glucose"]
    m = {c.replace("_measured", ""): float(v) for c, v in row.items() if c.startswith("EX_") and pd.notna(v) and float(v) != 0}
    m[BIOMASS] = float(row["mu_measured"])
    return m


def build(genome, meas, k, variant):
    model = cobra.io.load_json_model(CONTEXT)
    for r in model.reactions:
        r.bounds = genome.reactions.get_by_id(r.id).bounds
    for rid, v in meas.items():
        model.reactions.get_by_id(rid).bounds = tuple(sorted((v * k * (1 - WINDOW), v * k * (1 + WINDOW))))
    if variant == "exact":
        model.reactions.get_by_id(ATPM).lower_bound = genome.reactions.get_by_id(ATPM).lower_bound * k
    if variant == "realistic, acetate free":
        model.reactions.get_by_id("EX_ac_e").bounds = (0.0, meas["EX_ac_e"] * k * (1 + WINDOW))
    return model


def solve(model):
    """pFBA as the pipeline saves it: |flux| < 1e-5 is written as 0 (flux_utils.process_models)."""
    try:
        f = solve_fluxes(model)
    except Exception:  # infeasible
        return None
    return f.where(f.abs() >= SAVE_FLOOR, 0.0)


class Scenario:
    """The loader interface test1_final/methods.contrast() reads: drf(c) and fluxes(c)."""

    def __init__(self, ctrl, exp):
        idx = ctrl.index.union(exp.index)
        a, b = ctrl.reindex(idx).fillna(0.0), exp.reindex(idx).fillna(0.0)
        t = create_DRF(pd.DataFrame({"reaction_id": idx, "flux_control": a.values,
                                     "flux_experimental": b.values})).set_index("reaction_id")
        self.table = t[(a.abs() >= EPS) | (b.abs() >= EPS)].rename_axis("reaction_id").reset_index()
        self.ctrl, self.exp = ctrl, exp

    def drf(self, c):
        return self.table

    def universe(self, c, members):
        """Pathways with >= 3 reactions in the base model (the set DPFA ranks; both conditions share the reactions)."""
        present = set(self.ctrl.index) | set(self.exp.index)
        return sorted(p for p in members if len(members[p] & present) >= 3)

    def fluxes(self, c):
        return self.ctrl, self.exp


def main():
    runs = Runs()
    members, key, _ = graphs(runs)["KEGG"]
    genome = cobra.io.load_json_model(GENOME)
    meas = measured()

    base = build(genome, meas, 1.0, "exact")
    ctrl = solve(base)
    context = cobra.io.load_json_model(CONTEXT)
    b = []
    for r in base.reactions:
        g, c = genome.reactions.get_by_id(r.id).bounds, context.reactions.get_by_id(r.id).bounds
        if r.id in meas:
            kind, why = "scaled x k", "measured: fixed by the pipeline from Gerosa 2015 (constraints_applied.csv)"
        elif r.id == ATPM:
            kind, why = "variant", "maintenance: lower bound x k in 'exact', unchanged in 'realistic'; upper bound 1000 (no limit)"
        elif r.boundary:
            kind, why = "not scaled", "unmeasured exchange / demand: default bounds of iJO1366 (0 or +/-1000 = no limit)"
        else:
            kind, why = "not scaled", "internal reaction: default bounds of iJO1366 (0 or +/-1000 = direction only, no limit)"
        b.append(dict(reaction=r.id, lower_base=r.lower_bound, upper_base=r.upper_bound, lower_iJO1366=g[0], upper_iJO1366=g[1],
                      lower_context=c[0], upper_context=c[1], treatment=kind, reason=why, flux_control=ctrl[r.id],
                      finite_bound=any(abs(x) not in (0.0, 1000.0) for x in r.bounds)))
    bounds = pd.DataFrame(b)
    bounds.to_csv(f"{OUT}/bounds.csv", index=False)

    saved = solve(context)  # pFBA of the context model as it is = control of the main runs
    main_ctrl, _ = runs.fluxes("Acetate")
    assert (saved - main_ctrl.reindex(saved.index).fillna(0.0)).abs().max() < 1e-5
    d = (ctrl - saved.reindex(ctrl.index).fillna(0.0)).abs()
    pd.DataFrame([dict(n_reactions=len(ctrl), n_active_control=int((ctrl.abs() >= EPS).sum()),
                       n_active_saved=int((saved.abs() >= EPS).sum()), max_abs_difference=d.max(),
                       n_reactions_differing_above_1e_6=int((d > 1e-6).sum()), largest="; ".join(
                           f"{r} {v:.2g}" for r, v in d.sort_values(ascending=False).head(5).items()),
                       ATPM_control=ctrl[ATPM], ATPM_saved=saved[ATPM],
                       n_context_bounds_replaced=int(((bounds["lower_base"] != bounds["lower_context"]) | (bounds["upper_base"] != bounds["upper_context"])).sum()))]
                 ).to_csv(f"{OUT}/control_check.csv", index=False)

    scen, called, scores, deviating = [], [], [], []
    fluxes = {"control (k = 1)": ctrl}
    active = ctrl.abs() >= EPS
    for k in KS:
        for variant in VARIANTS:
            exp = solve(build(genome, meas, k, variant))
            row = dict(k=k, variant=variant, feasible=exp is not None, C_tilde_expected=(k - 1) / (k + 1), rho_expected=k)
            if exp is None:
                scen.append(row)
                continue
            fluxes[f"k = {k}, {variant}"] = exp
            sc = Scenario(ctrl, exp)
            t = sc.table.set_index("reaction_id")
            c_tilde = t["C_tilde"].iloc[0]
            rel = ((exp - k * ctrl).abs() / (k * ctrl.abs()))[active & (exp.abs() >= EPS)]  # reactions floored to 0 are counted as Off
            P, meth, table, contrib = final_methods.contrast(sc, "scenario", members, key)
            lp = table.set_index("Pathways")["abs_L_P"]
            row.update(C_tilde=c_tilde, rho_tilde=(1 + c_tilde) / (1 - c_tilde), C_tilde_minus_expected=c_tilde - (k - 1) / (k + 1),
                       max_abs_C_adj=float(t["C_adj"].abs().max()), max_rel_deviation_from_k_x_control=float(rel.max()),
                       n_reactions_off_k_x_control=int((rel > 1e-6).sum()), ATPM_flux=exp[ATPM], n_active=len(t),
                       **{f"n_{c.lower()}": int((t["DRF_class"] == c).sum()) for c in CLASSES})
            for m in ["r-DPFA", "|L_P|", "ORA"]:
                sig = meth[m][2]
                row[f"called: {m}"] = int(sig.sum())
                for p in sig.index[sig.fillna(False)]:
                    kk = contrib[contrib["Pathways"] == p].sort_values(["u_r", "reaction"], ascending=[False, True])
                    called.append(dict(k=k, variant=variant, method=m, Pathways=p, Y_dev=table.set_index("Pathways").at[p, "Y_dev"],
                                       abs_L_P=lp[p], ora_FDR=table.set_index("Pathways").at[p, "ora_FDR"],
                                       n_informative=len(kk), main_reactions="; ".join(
                                           f"{x.reaction} ({x.DRF_class} {x.u_r:.2f})" for x in kk.head(6).itertuples())))
            row.update(n_pathways_with_L_P=int(lp.notna().sum()), n_pathways_abs_L_P_above_0_1=int((lp > 0.1).sum()),
                       abs_L_P_median=float(lp.median()), abs_L_P_q25=float(lp.quantile(0.25)), abs_L_P_q75=float(lp.quantile(0.75)),
                       abs_L_P_expected=abs(np.log2(k)), max_Y_dev=float(table["Y_dev"].max()))
            scen.append(row)
            scores.append(table.assign(k=k, variant=variant))
            if variant != "exact":
                dev = t[t["DRF_class"].isin(["Reversed", "Counter", "Major", "Minor", "On", "Off"])].copy()
                dev["excess_over_k_x_control"] = dev["flux_experimental"] - k * dev["flux_control"]
                dev["excess_per_unit_of_1_minus_k"] = dev["excess_over_k_x_control"] / (1 - k)
                dev["pathways"] = [("; ".join(sorted(p for p in members if r in members[p])) or "(not on the displayed graph)") for r in dev.index]
                deviating.append(dev.assign(k=k, variant=variant).reset_index())
    scen = pd.DataFrame(scen)
    scen.to_csv(f"{OUT}/scenarios.csv", index=False)
    pd.DataFrame(called).to_csv(f"{OUT}/called_pathways.csv", index=False)
    pd.concat(scores, ignore_index=True).to_csv(f"{OUT}/pathway_scores.csv", index=False)
    deviating = pd.concat(deviating, ignore_index=True)
    # one "maintenance mode"? the excess flux per unit of (1 - k) of a reaction is the same for every k
    spread = deviating.groupby(["variant", "reaction_id"])["excess_per_unit_of_1_minus_k"].agg(["mean", "min", "max", "count"])
    deviating = deviating.join(spread.add_prefix("excess_per_unit_"), on=["variant", "reaction_id"])
    deviating[["k", "variant", "reaction_id", "DRF_class", "C_adj", "u_r", "flux_control", "flux_experimental", "excess_over_k_x_control",
               "excess_per_unit_of_1_minus_k", "excess_per_unit_min", "excess_per_unit_max", "pathways"]].to_csv(
        f"{OUT}/deviating_reactions.csv", index=False)
    fl = pd.DataFrame(fluxes).rename_axis("reaction_id")
    fl.to_csv(f"{OUT}/fluxes.csv")
    # "realistic": is the flux beyond k x control the same vector for every k?  v(k) = k v(1) + (1 - k) m
    cols = {k: f"k = {k}, realistic" for k in KS if f"k = {k}, realistic" in fl}
    unit = pd.DataFrame({k: (fl[c] - k * ctrl) / (1 - k) for k, c in cols.items()})
    mode = unit[(unit.abs() > 1e-7).any(axis=1)].copy()
    out = pd.DataFrame(dict(flux_control=ctrl.reindex(mode.index), maintenance_part_m=mode.mean(axis=1),
                            spread_of_m_over_k=mode.max(axis=1) - mode.min(axis=1)))
    out["share_of_control_flux"] = out["maintenance_part_m"] / out["flux_control"]
    for k, c in cols.items():
        t = Scenario(ctrl, fl[c]).table.set_index("reaction_id")
        out[f"C_adj, k = {k}"], out[f"class, k = {k}"] = t["C_adj"].reindex(out.index), t["DRF_class"].reindex(out.index)
    out["pathways"] = [("; ".join(sorted(p for p in members if r in members[p])) or "(not on the displayed graph)") for r in out.index]
    out.sort_values("share_of_control_flux", key=abs, ascending=False).rename_axis("reaction_id").to_csv(f"{OUT}/maintenance_mode.csv")

    pd.set_option("display.width", 330, "display.max_columns", 80, "display.max_colwidth", 110, "display.max_rows", 400)
    print(pd.read_csv(f"{OUT}/control_check.csv").T.to_string())
    print(bounds.groupby("treatment").size().to_string())
    print(bounds[bounds["finite_bound"]][["reaction", "lower_base", "upper_base", "treatment"]].to_string(index=False))
    print(scen.round(5).T.to_string())
    print(pd.DataFrame(called).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
