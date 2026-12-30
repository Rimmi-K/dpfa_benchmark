"""
Converts limma topTable exports (data/Ecoli_Gerosa2015/Transcriptomics/RawData/<CS>-Glucose.xlsx)
into per-carbon-source DEG CSVs consumable by methods/DPFA (utils.io_utils.load_deg_table).

Each source xlsx holds columns GeneName, SystematicName, adj.P.Val, P.Value, t, B, logFC for the
contrast "<CarbonSource> - Glucose" (verified against the reciprocal Glucose-<CS>.xlsx: logFC values
are negatives of each other). Glucose is the DPFA slow_model/control, so this sign convention
already matches flux_ratio = fast/slow used by flux_utils.ratio_fluxes().

No openpyxl available in this environment, so the xlsx (a zip of plain OOXML) is parsed by hand:
shared strings + the single worksheet's inline cell values.
"""

import csv
import re
import zipfile
from pathlib import Path

RAW_DIR = Path("data/Ecoli_Gerosa2015/Transcriptomics/RawData")
OUT_DIR = Path("data/Ecoli_Gerosa2015/Transcriptomics/DEGs")

CARBON_SOURCES = [
    "Acetate", "Fructose", "Galactose", "Gluconate",
    "Glycerol", "Pyruvate", "Succinate",
]

CELL_RE = re.compile(r'<c r="([A-Z]+)\d+"(?: t="(\w+)")?><v>(.*?)</v></c>')
ROW_RE = re.compile(r'<row[^>]*>(.*?)</row>', re.DOTALL)
STRING_RE = re.compile(r'<t[^>]*>(.*?)</t>', re.DOTALL)

COL_GENE_NAME = "A"
COL_SYSTEMATIC_NAME = "B"
COL_ADJ_PVAL = "C"
COL_PVAL = "D"
COL_LOGFC = "G"


def read_xlsx_rows(xlsx_path: Path):
    with zipfile.ZipFile(xlsx_path) as z:
        shared = STRING_RE.findall(z.read("xl/sharedStrings.xml").decode("utf-8"))
        sheet_xml = z.read("xl/worksheets/sheet1.xml").decode("utf-8")

    for row_xml in ROW_RE.findall(sheet_xml):
        cells = {}
        for col, ctype, value in CELL_RE.findall(row_xml):
            cells[col] = shared[int(value)] if ctype == "s" else float(value)
        if cells:
            yield cells


def convert(carbon_source: str) -> Path:
    src = RAW_DIR / f"{carbon_source}-Glucose.xlsx"
    rows = list(read_xlsx_rows(src))
    header, data_rows = rows[0], rows[1:]
    assert header[COL_SYSTEMATIC_NAME] == "SystematicName"
    assert header[COL_LOGFC] == "logFC"
    assert header[COL_PVAL] == "P.Value"
    assert header[COL_ADJ_PVAL] == "adj.P.Val"

    out_path = OUT_DIR / f"degs_{carbon_source}_vs_Glucose.csv"
    with open(out_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["gene", "log2FoldChange", "pvalue", "padj"])
        for row in data_rows:
            writer.writerow([
                row[COL_SYSTEMATIC_NAME],
                row[COL_LOGFC],
                row[COL_PVAL],
                row[COL_ADJ_PVAL],
            ])
    return out_path


if __name__ == "__main__":
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for cs in CARBON_SOURCES:
        path = convert(cs)
        print(f"wrote {path}")
