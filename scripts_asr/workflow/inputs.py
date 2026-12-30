"""Paths shared by the ASR workflow and the analysis interpreter."""
import json
from pathlib import Path

CONTRACT = Path("scripts_benchmarking/hypothesis_test_3/inputs.json")
GRAPH = Path("data/subsystem_graphs/iJO1366_main")
METABOLITES = Path("results/main_init")
GROWTH = Path("inputs/asr")
TEST_DIR = {
    level + kind: f"{folder}/{name}"
    for level, folder in zip("RPM", ("reaction", "pathway", "metabolite"))
    for kind, name in zip("ASR", ("ablation", "sensitivity", "robustness"))
}


def cases():
    panel = json.loads(CONTRACT.read_text())["contrasts"]
    # ASR was validated on the current rpe model. The earlier H3 model differs by one gene.
    for case in panel:
        if case["Dataset"] == "Ishii" and case["Condition"] == "rpe":
            case["experimental_model"] = "data/Ecoli_ishii/CS_GSMs_tINIT/tinit_rpe.json"
    return panel


def case_files(case):
    summary = Path(case["summary"])
    mc = METABOLITES / case["Dataset"].lower() / "dpfa" / case["Contrast"] / "supplementary"
    return {
        "summary": summary,
        "drf": summary.with_name("drf.csv"),
        "mc": mc / "turnover.csv",
        "classes": mc / "metabolites.csv",
    }


def state_paths():
    return sorted({case[key] for case in cases() for key in ("control_model", "experimental_model")})


def archive_for(model_path):
    if "Ecoli_Gerosa2015" in model_path:
        state = Path(model_path).stem.removeprefix("tinit_")
        return GROWTH / "vectors/gerosa" / f"{state}.npz"
    return None
