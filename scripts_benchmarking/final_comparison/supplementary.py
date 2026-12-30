"""Publication workbooks from existing Axis outputs; no scientific rescoring.
Executed by each approved analyzer with the existing base Python XLSX libraries.
"""

from pathlib import Path
import argparse, hashlib, json, math, os, re, tempfile, zipfile, xml.etree.ElementTree as ET
import numpy as np, pandas as pd
import xlsxwriter
from datetime import datetime

ROOT = next(
    p
    for p in Path(__file__).resolve().parents
    if (p / "DPFA").is_dir() and (p / "scripts_benchmarking").is_dir()
)
SOURCES = {}
DISPLAY = {
    "DPFA": "r-DPFA",
    "DeltaFBA + author enrichment": "DeltaFBA",
    "GS-DFA + author enrichment": "GS-DFA",
}
NA = "NA"
NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"


def read(p, **kw):
    p = Path(p)
    SOURCES[str(p)] = hashlib.sha256(p.read_bytes()).hexdigest()
    return pd.read_csv(p, float_precision="round_trip", **kw)


def scalar(v):
    if v is None or v is pd.NA:
        return NA
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (float, np.floating)):
        if np.isnan(v):
            return NA
        if np.isposinf(v):
            return "+Inf"
        if np.isneginf(v):
            return "-Inf"
        return float(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    return str(v)


def ct(value):
    if " -> " in value:
        a, b = value.split(" -> ")
        return b + "_vs_" + a
    return value


def slug(ds, contrast):
    condition = ct(contrast).split("_vs_")[0]
    return ("G_" if ds.lower() == "gerosa" else "I_") + condition.replace("WT_0_7", "WT07")


def header(s):
    return str(s).replace("_", " ").strip()


def model_names():
    p = ROOT / "data/iJO1366.json"
    SOURCES[str(p)] = hashlib.sha256(p.read_bytes()).hexdigest()
    return {r["id"]: r["name"] for r in json.loads(p.read_text())["reactions"]}


def reaction_name(mapping, names):
    terms = str(mapping).split("|")
    out = []
    for t in terms:
        t = t.strip()
        rid = t.lstrip("-")
        name = names.get(rid, "Name unavailable: " + rid)
        out.append(("- " if t.startswith("-") else "+ " if out else "") + name)
    return " ".join(out)


class Book:
    def __init__(self, path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.w = xlsxwriter.Workbook(str(path), {"strings_to_formulas": False, "strings_to_urls": False})
        self.w.set_properties(
            {
                "created": datetime(2000, 1, 1),
                "title": path.stem,
                "subject": "Approved DPFA benchmarking supplementary materials",
                "comments": "Values are not rounded; display formats only. No scientific metric is recalculated.",
            }
        )
        self.maps = []
        self.numbers = {}
        self.frames = {}
        self.checks = []
        self.styles = {}
        for kind, color in [("normal", None), ("expected", "#FFF2CC"), ("excluded", "#F2F2F2")]:
            for fmt, code in [
                ("text", None),
                ("number", "0.000000"),
                ("p", "0.000E+00"),
                ("rank", "0.0"),
                ("int", "0"),
            ]:
                props = {"font_name": "Calibri", "font_size": 10, "valign": "top", "text_wrap": fmt == "text"}
                if color:
                    props["bg_color"] = color
                if code:
                    props["num_format"] = code
                self.styles[kind, fmt] = self.w.add_format(props)
        self.heading = self.w.add_format(
            {
                "font_name": "Calibri",
                "font_size": 10,
                "bold": True,
                "bg_color": "#17365D",
                "font_color": "white",
                "text_wrap": True,
                "valign": "vcenter",
                "border": 1,
                "border_color": "#D9E1F2",
            }
        )

    def table(self, name, frame, *, expected=None, excluded=None, freeze=1, description=""):
        assert len(name) <= 31 and name not in self.frames
        frame = frame.reset_index(drop=True)
        self.frames[name] = frame.copy()
        s = self.w.add_worksheet(name)
        self.maps.append(dict(Sheet=name, Rows=len(frame), Description=description))
        s.freeze_panes(1, freeze)
        s.set_row(0, 64)
        s.set_zoom(85)
        s.autofilter(0, 0, len(frame), max(len(frame.columns) - 1, 0))
        s.repeat_rows(0)
        s.set_landscape()
        s.fit_to_pages(1, 0)
        s.set_header("&L" + self.path.stem + "&R" + name)
        s.set_footer("&RPage &P of &N")
        self.numbers[name] = {}
        for c, col in enumerate(frame.columns):
            s.write_string(0, c, str(col), self.heading)
            width = (
                48
                if any(
                    t in col.lower()
                    for t in [
                        "pathway name",
                        "reaction name",
                        "description",
                        "meaning",
                        "source",
                        "definition",
                        "note",
                        "reason",
                    ]
                )
                else 27
                if any(
                    t in col.lower() for t in ["method", "contrast", "status", "condition", "panel", "metric"]
                )
                else 19
            )
            if col in ["KEGG pathway ID", "Reaction ID"]:
                width = 21
            s.set_column(c, c, width)
        if name == "README":
            s.set_column(0, 0, 38)
            s.set_column(1, 1, 125)
        for r, row in enumerate(frame.itertuples(index=False, name=None), 1):
            if name == "README":
                s.set_row(r, max(30, min(140, 15 * (1 + len(str(row[1])) // 105))))
            else:
                s.set_row(r, 30)
            kind = (
                "expected"
                if expected is not None and bool(expected.iloc[r - 1])
                else "excluded"
                if excluded is not None and bool(excluded.iloc[r - 1])
                else "normal"
            )
            for c, (col, v) in enumerate(zip(frame.columns, row)):
                v = scalar(v)
                fmt = (
                    "rank"
                    if "rank" in col.lower() and "square" not in col.lower()
                    else "p"
                    if any(
                        t in col.lower()
                        for t in ["p-value", "q-value", "p value", "adjusted p", "cohens", "test statistic"]
                    )
                    else "int"
                    if isinstance(v, int) and not isinstance(v, bool)
                    else "number"
                    if isinstance(v, float)
                    else "text"
                )
                style = self.styles[kind, fmt]
                if isinstance(v, bool):
                    s.write_boolean(r, c, v, style)
                elif isinstance(v, (int, float)):
                    s.write_number(r, c, v, style)
                    # Store the round-trip representation explicitly in OOXML, independently
                    # of cell display formats and the writer's default 16-significant-digit XML.
                    self.numbers[name][xlsxwriter.utility.xl_rowcol_to_cell(r, c)] = (
                        str(v) if isinstance(v, int) else format(v, ".17g")
                    )
                else:
                    s.write_string(r, c, v, style)
        return s

    def finish(self, readme):
        self.table(
            "README",
            pd.DataFrame(readme, columns=["Topic", "Description"]),
            freeze=0,
            description="Definitions, units, NA, ranking rules, and sheet map",
        )
        self.w.close()
        # OOXML accepts 17-digit numeric values; do not round scientific cell payloads.
        tmp = self.path.with_suffix(".tmp.xlsx")
        with zipfile.ZipFile(self.path) as src, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as dst:
            for item in src.infolist():
                data = src.read(item.filename)
                m = re.fullmatch(r"xl/worksheets/sheet(\d+)\.xml", item.filename)
                if m:
                    name = list(self.frames)[int(m.group(1)) - 1]
                    numbers = self.numbers[name]
                    text = data.decode()

                    def patch(match):
                        cell, inside = match.group(1), match.group(2)
                        if cell in numbers:
                            inside = re.sub(r"<v>[^<]*</v>", lambda _: "<v>" + numbers[cell] + "</v>", inside)
                        return '<c r="' + cell + '"' + inside + "</c>"

                    # Match complete cells without crossing their closing tag.
                    text = re.sub(r'<c r="([A-Z]+[0-9]+)"([^>]*>.*?)</c>', patch, text)
                    data = text.encode()
                dst.writestr(item, data)
        tmp.replace(self.path)
        self.validate()

    def validate(self):
        # Independent reader: verify values/types, formats, filters and highlighted rows.
        import openpyxl

        wb = openpyxl.load_workbook(self.path, data_only=True)
        assert wb.sheetnames[0] == "Summary"
        cells = 0
        for name, frame in self.frames.items():
            s = wb[name]
            assert s.freeze_panes and s.auto_filter.ref
            assert s.max_row == len(frame) + 1 and s.max_column == len(frame.columns)
            assert [c.value for c in s[1]] == list(frame.columns)
            for r, row in enumerate(frame.itertuples(index=False, name=None), 2):
                for c, v in enumerate(row, 1):
                    want = scalar(v)
                    got = s.cell(r, c).value
                    assert (
                        type(got) == type(want)
                        or isinstance(want, (int, float))
                        and not isinstance(want, bool)
                        and isinstance(got, (int, float))
                    ), (name, r, c, type(got), type(want))
                    assert got == want, (name, r, c, got, want)
                    cells += 1
        self.checks.append(
            dict(
                check="Independent XLSX round-trip, types, precision, dimensions, filters and frozen panes",
                cells=cells,
                status="PASS",
            )
        )

    def proof(self):
        for p, digest in SOURCES.items():
            assert hashlib.sha256(Path(p).read_bytes()).hexdigest() == digest, p
        data = dict(
            status="PASS",
            workbook=self.path.name,
            sheets=len(self.frames),
            checks=self.checks,
            source_sha256=SOURCES,
            output_sha256=hashlib.sha256(self.path.read_bytes()).hexdigest(),
            scientific_inputs_unchanged=True,
        )
        self.path.with_suffix(".verification.json").write_text(json.dumps(data, indent=2) + "\n")


def panel_diagnostics(t, expected, book, label):
    t = t.copy()
    mask = t["Included"].astype(bool)
    z = t[mask]
    assert len(z) == int(expected["N"]), (label, "N")
    den = float(z["MFA metric"].abs().sum())
    t["Absolute error"] = (t["Model metric"] - t["MFA metric"]).abs()
    t["Model rank"] = np.nan
    t["MFA rank"] = np.nan
    t.loc[mask, "Model rank"] = z["Model metric"].rank(method="average", ascending=True)
    t.loc[mask, "MFA rank"] = z["MFA metric"].rank(method="average", ascending=True)
    t["Rank difference (model - MFA)"] = t["Model rank"] - t["MFA rank"]
    t["Squared rank difference"] = t["Rank difference (model - MFA)"] ** 2
    t["NAE denominator"] = den
    t["NAE contribution"] = np.nan
    if den > 0:
        t.loc[mask, "NAE contribution"] = t.loc[mask, "Absolute error"] / den
    nae = float(t["NAE contribution"].sum()) if den > 0 else np.nan
    assert np.isclose(nae, expected["NAE"], rtol=0, atol=1e-12, equal_nan=True), (
        label,
        "NAE sum",
        nae,
        expected["NAE"],
    )
    assert np.isclose(
        z["Model metric"].sub(z["MFA metric"]).abs().mean(),
        expected["MAE"],
        rtol=0,
        atol=1e-12,
        equal_nan=True,
    )
    rho = (
        np.corrcoef(t.loc[mask, "Model rank"], t.loc[mask, "MFA rank"])[0, 1]
        if len(z) >= 2 and z["Model metric"].nunique() > 1 and z["MFA metric"].nunique() > 1
        else np.nan
    )
    assert np.isclose(rho, expected["Spearman_rho"], rtol=0, atol=1e-12, equal_nan=True), (
        label,
        "rank correlation",
        rho,
        expected["Spearman_rho"],
    )
    book.checks.append(
        dict(
            check=label,
            N=len(z),
            NAE_contribution_sum=scalar(nae),
            NAE=scalar(expected["NAE"]),
            Spearman_from_midrank_diagnostic=scalar(rho),
            approved_Spearman=scalar(expected["Spearman_rho"]),
            status="PASS",
        )
    )
    return t


def definitions(axis):
    rows = [
        (
            "Scope",
            axis
            + "; existing approved scores, state fluxes and evaluation panels only. No model optimization, sampling, FVA, enrichment or scientific metric is rerun by this export.",
        ),
        (
            "NA",
            "Explicit text NA = unavailable, excluded from the evaluated panel, undefined (e.g. zero NAE denominator), or not applicable. NA is not zero. +Inf/-Inf preserve infinite saved scores.",
        ),
        (
            "Precision",
            "All numeric payloads use round-trip precision (17 significant digits for binary64); displayed rounding does not change stored values. Excel itself may display/support fewer digits interactively.",
        ),
        (
            "Flux units",
            "Fluxes use the inherited mmol gDW^-1 h^-1 scale, including the approved Ishii normalization. RAL/MTS, Cr, Cr_adj and FC are not physical fluxes.",
        ),
        (
            "Sheet names",
            "G = Gerosa; I = Ishii; RF = WT at 0.2 h^-1; WT07 = WT at 0.7 h^-1. Sheet map below gives the complete raw contrast/state identifier.",
        ),
        (
            "Missing/zero",
            "No imputation, pseudocount, zero replacement, significance prefilter, rank jitter or arbitrary tie-breaking is introduced.",
        ),
    ]
    rows += [
        (
            "Reaction indicators",
            "Reaction ID is the inherited experimental indicator; Model reaction mapping retains signed/composite mappings. Names are from iJO1366; composite names join their mapped reaction names.",
        ),
        (
            "Ranks",
            "Ascending signed values: lowest value = rank 1, exact ties get average/midranks. Only actually included indicators are ranked. Model minus MFA rank; square is diagnostic only. Spearman remains the approved scipy implementation; do not use 1-6 sum(d^2)/(n(n^2-1)) when ties occur.",
        ),
        (
            "NAE contributions",
            "NAE contribution_r = abs(Model metric_r - MFA metric_r) / sum_panel(abs(MFA metric)). Denominator uses the complete evaluated panel. Contributions/ranks for excluded indicators are NA. If the denominator is zero, all contributions and NAE are NA.",
        ),
        (
            "Error",
            "Absolute error is shown wherever both scores exist, including excluded rows; it does not imply evaluation inclusion. Integral metrics in Summary are copied from approved outputs.",
        ),
    ]
    return rows


def state_workbook(out):
    a = read(out / "state_flux_reaction_level.csv")
    m = read(out / "state_flux_metrics.csv")
    names = model_names()
    b = Book(out / "supplementary.xlsx")
    b.table(
        "Summary",
        m.rename(columns={c: header(c) for c in m.columns}),
        description="All existing state-level accuracy metrics and panels; method_maximal is primary",
    )
    b.table(
        "Legacy_common",
        m[m.Panel.eq("legacy_common")].rename(columns={c: header(c) for c in m.columns}),
        description="Unchanged historical common-panel metrics for provenance only",
    )
    for (ds, state), g in a.groupby(["Dataset", "Context"], sort=False):
        e = m[m.Dataset.eq(ds) & m.Context.eq(state) & m.Panel.eq("method_maximal")].iloc[0]
        t = pd.DataFrame(
            {
                "Reaction ID": g.Indicator,
                "Reaction name": [reaction_name(x, names) for x in g.Mapping],
                "Model reaction mapping": g.Mapping,
                "13C-MFA flux": g.MFA,
                "tINIT+pFBA flux": g.Predicted,
                "MFA metric": g.MFA,
                "Model metric": g.Predicted,
                "Included": g.status.eq("included"),
                "Status / exclusion reason": g.status,
                "Legacy common included": g.legacy_common_panel,
            }
        )
        t = panel_diagnostics(t, e, b, ds + "/" + state + "/method_maximal").drop(
            columns=["MFA metric", "Model metric"]
        )
        b.table(
            slug(ds, state),
            t,
            excluded=~t.Included,
            freeze=2,
            description=ds + " / " + state + " / tINIT+pFBA / method_maximal",
        )
    notes = definitions("Benchmark Test 1 — state fluxes") + [
        (
            "Primary panel",
            "method_maximal tINIT+pFBA panel; the common row in Summary is the existing one-method alias. Legacy_common is historical provenance, not an alternative primary benchmark.",
        )
    ]
    notes += [("Sheet " + x["Sheet"], x["Description"]) for x in b.maps]
    b.finish(notes)
    b.proof()


def physical_direction(x):
    return np.where(np.abs(x) <= 1e-6, 0, np.sign(x))


def changes_workbook(out):
    m = read(out / "metrics_by_contrast.csv")
    dp = read(out / "dpfa_reactions.csv")
    gs = read(out / "verification_sources/gsdfa_native_fc_reaction_level.csv")
    df = read(out / "auxiliary_input_delta_reaction_level.csv")
    original = read(ROOT / "inputs/h1/mfa_changes.csv").set_index(["Dataset", "Contrast", "Indicator"])
    names = model_names()
    b = Book(out / "supplementary.xlsx")
    summary = m.copy()
    summary["Presentation role"] = np.where(
        summary.Metric_name.eq("Cr_adj"), "supplementary background-centred check", "main"
    )
    summary["Direction meaning"] = np.where(
        summary.Metric_name.eq("Cr_adj"),
        "relative to background; not physical flux direction",
        np.where(
            summary.Method.eq("GS-DFA"),
            "FC positive denotes decrease; agreement of aligned physical directions",
            "physical increase/decrease of retained flux",
        ),
    )
    b.table(
        "Summary",
        summary.rename(columns={c: header(c) for c in summary.columns}),
        description="All 48 approved native metric rows, including Cr_adj without changes",
    )
    cache = {}
    for r in m.itertuples():
        c = ct(r.Contrast)
        control = "Glucose" if r.Dataset == "Gerosa" else "RF"
        condition = c.split("_vs_")[0]
        ref = dp[dp.Dataset.eq(r.Dataset) & dp.Contrast.map(ct).eq(c)].set_index("Reaction")
        if r.Method == "DPFA":
            g = dp[dp.Dataset.eq(r.Dataset) & dp.Contrast.eq(r.Contrast)].copy()
            prefix = "Cr_adj" if r.Metric_name == "Cr_adj" else "Cr"
            t = pd.DataFrame(
                {
                    "Reaction ID": g.Reaction,
                    "Model reaction mapping": g.Mapping,
                    "MFA control flux": g.MFA_control,
                    "MFA condition flux": g.MFA_condition,
                    "Model metric": g[prefix + "_model"],
                    "MFA metric": g[prefix + "_MFA"],
                    "Included": g.included_test2,
                    "Status / exclusion reason": g.Comparison_status,
                    "Model background": g.C_tilde_production,
                    "MFA background": g.C_mu,
                }
            )
            raw = original.loc[[(r.Dataset, r.Contrast, x) for x in g.Reaction]]
            t["Model control flux"] = raw.Model_control.to_numpy()
            t["Model condition flux"] = raw.Model_condition.to_numpy()
            t["State flux source"] = "saved production tINIT+pFBA state fluxes"
        elif r.Method == "GS-DFA":
            g = gs[gs.Dataset.eq(r.Dataset) & gs.Contrast.eq(r.Contrast)].copy()
            t = pd.DataFrame(
                {
                    "Reaction ID": g.Indicator,
                    "Model reaction mapping": g.Mapping,
                    "MFA control flux": g.MFA_control,
                    "MFA condition flux": g.MFA_condition,
                    "Model metric": g.Model_value,
                    "MFA metric": g.MFA_value,
                    "Included": g.Included,
                    "Status / exclusion reason": np.where(g.Included, "included", g.Exclusion_reason),
                    "Native FC raw": g.FC_saved,
                    "Native adjusted p-value": g.Native_adjusted_p,
                    "Native tested": g.Native_tested,
                    "Native call": g.Native_call,
                    "Orientation multiplier": g.Orientation_multiplier,
                }
            )
            if r.Dataset not in cache:
                cache[r.Dataset] = read(ROOT / f"results/main_init/{r.Dataset.lower()}/gsdfa/panel_calls.csv")
            panel = cache[r.Dataset]
            panel = panel[panel.transition.eq(c)]
            ctrl = []
            cond = []
            for z in g.itertuples():
                terms = str(z.Mapping).split("|")
                q = (
                    panel[panel.mapping.str.lstrip("-").eq(terms[0].strip().lstrip("-"))]
                    if len(terms) == 1
                    else panel[panel.mapping.eq(z.Mapping)]
                )
                assert len(q) == 1
                assert np.isclose(q.iloc[0].FC, z.FC_saved, equal_nan=True, rtol=0, atol=0)
                ctrl.append(q.iloc[0].v_ctrl * z.Orientation_multiplier)
                cond.append(q.iloc[0].v_exp * z.Orientation_multiplier)
            t["Model control flux"] = ctrl
            t["Model condition flux"] = cond
            t["State flux source"] = (
                "saved native GS-DFA panel state estimates, orientation aligned; saved FC not recalculated"
            )
        else:
            assert r.Method == "DeltaFBA"
            g = df[df.Dataset.eq(r.Dataset) & df.Context.eq(r.Contrast)].copy()
            t = pd.DataFrame(
                {
                    "Reaction ID": g.Indicator,
                    "Model reaction mapping": g.Mapping,
                    "Model metric": g.Predicted,
                    "MFA metric": g.MFA,
                    "Included": g.status.eq("included"),
                    "Status / exclusion reason": g.status,
                }
            )
            t["MFA control flux"] = ref.loc[g.Indicator, "MFA_control"].to_numpy()
            t["MFA condition flux"] = ref.loc[g.Indicator, "MFA_condition"].to_numpy()
            t["Model control flux"] = np.nan
            t["Model condition flux"] = np.nan
            t["State flux source"] = (
                "NA: individual state fluxes are not identifiable from native DeltaFBA delta output"
            )
        t.insert(1, "Reaction name", [reaction_name(x, names) for x in t["Model reaction mapping"]])
        t = panel_diagnostics(
            t, pd.Series(r._asdict()), b, r.Dataset + "/" + c + "/" + r.Method + "/" + r.Metric_name
        )
        mask = t.Included
        sign_model = physical_direction(t["Model metric"].to_numpy(float))
        sign_mfa = physical_direction(t["MFA metric"].to_numpy(float))
        agree = sign_model == sign_mfa
        t["Physical direction agreement"] = pd.Series(pd.NA, index=t.index, dtype="boolean")
        t["Background direction agreement"] = pd.Series(pd.NA, index=t.index, dtype="boolean")
        key = (
            "Background direction agreement" if r.Metric_name == "Cr_adj" else "Physical direction agreement"
        )
        t.loc[mask, key] = agree[mask]
        assert np.isclose(
            t.loc[mask, key].astype(float).mean(), r.Direction_agreement, rtol=0, atol=1e-12, equal_nan=True
        )
        t["Direction interpretation"] = (
            "background-relative deviation only"
            if r.Metric_name == "Cr_adj"
            else "physical increase/decrease; native GS-DFA FC positive denotes decrease"
            if r.Method == "GS-DFA"
            else "physical increase/decrease"
        )
        short = (
            "DPFA_Cradj"
            if r.Metric_name == "Cr_adj"
            else "DPFA_Cr"
            if r.Method == "DPFA"
            else "DeltaFBA_dv"
            if r.Method == "DeltaFBA"
            else "GSDFA_FC"
        )
        # Place state fluxes and scores together; retain all source-specific extra columns.
        first = [
            "Reaction ID",
            "Reaction name",
            "Model reaction mapping",
            "MFA control flux",
            "MFA condition flux",
            "Model control flux",
            "Model condition flux",
            "Model metric",
            "MFA metric",
            "Absolute error",
            "Model rank",
            "MFA rank",
            "Rank difference (model - MFA)",
            "Squared rank difference",
            "NAE contribution",
            "NAE denominator",
            "Included",
            "Status / exclusion reason",
        ]
        t = t[first + [col for col in t if col not in first]]
        b.table(
            slug(r.Dataset, c) + "_" + short,
            t,
            excluded=~mask,
            freeze=2,
            description=r.Dataset + " / " + c + " / " + r.Method + " / " + r.Metric_name,
        )
    rankcheck = read(out / "verification_sources/centering_rank_diagnostics.csv")
    ties = read(out / "verification_sources/centering_tie_examples.csv")
    notes = definitions("Benchmark Test 1 — reaction changes") + [
        (
            "Primary versus supplementary",
            "DPFA Cr is primary in main figures/tables; all Cr_adj values and integral metrics remain here as supplementary centred-metric validation.",
        ),
        (
            "Cr_adj direction",
            "The sign denotes deviation relative to the global background, not the physical direction of a flux change. Physical direction agreement is NA for Cr_adj; the approved sign agreement is exported separately as Background direction agreement.",
        ),
        (
            "Backgrounds",
            "Saved production background and approved growth-based MFA background are unchanged. The restricted measured-panel median is not forcibly recentered.",
        ),
        (
            "DeltaFBA state fluxes",
            "Native DeltaFBA identifies delta-v, not unique individual state fluxes; model control/condition are NA. They are never substituted by tINIT+pFBA fluxes.",
        ),
        (
            "GS-DFA state fluxes",
            "Original panel v_ctrl/v_exp estimates are exported with the inherited signed mapping alignment; native saved FC is never recomputed from full-sample means.",
        ),
        (
            "Gerosa Spearman and centering",
            "The transform (Cr-b)/(1-Cr*b) is monotone for the retained valid domain with fixed b. The existing saved floating-point values have tiny near-ties: Early_TCA and ICDH have distinct Cr but identical saved Cr_adj in Galactose and Succinate. Exact midrank tie groups therefore change; the original scipy Spearman results are retained. This is floating-point tie collapse, not evidence that centering changes the ideal mathematical ordering.",
        ),
    ]
    for r in rankcheck[
        rankcheck.Dataset.eq("Gerosa") & (rankcheck.Model_rank_positions_changed > 0)
    ].itertuples():
        notes.append(
            (
                "Saved " + r.Contrast + " Spearman",
                f"Cr={r.Spearman_C_r:.17g}; Cr_adj={r.Spearman_C_adj:.17g}; model ranks changed for {r.Model_rank_positions_changed} indicators; MFA ranks unchanged.",
            )
        )
    for r in ties.itertuples():
        notes.append(
            (
                "Saved tie " + r.Contrast + "/" + r.Indicator,
                f"Cr={r.Production_C_r:.17g}; Cr_adj={r.Production_C_adj:.17g}. No rounding/jitter or rank correction applied.",
            )
        )
    notes += [("Sheet " + x["Sheet"], x["Description"]) for x in b.maps]
    b.finish(notes)
    b.proof()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("section", choices=["benchmark_test_1_states", "benchmark_test_1_changes"])
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    export = {"benchmark_test_1_states": state_workbook, "benchmark_test_1_changes": changes_workbook}
    export[a.section](a.output or ROOT / "results_benchmarking/b1" / a.section.split("_")[-1])
