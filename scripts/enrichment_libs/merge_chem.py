import pandas as pd

xref = pd.read_csv(
    "data/metanetx/chem_xref.tsv",
    sep="\t",
    comment="#",
    header=None,
    names=["xref", "mnx_id", "xref_description"],
    dtype=str,
)

prop = pd.read_csv(
    "data/metanetx/chem_prop.tsv",
    sep="\t",
    comment="#",
    header=None,
    usecols=[0, 1, 2],
    names=["mnx_id", "common_name", "reference"],
    dtype=str,
)

result = xref.merge(prop, on="mnx_id", how="left")

result.to_csv("data/metanetx/chem_xref_annotated.tsv", sep="\t", index=False)
print(f"Done: {len(result):,} rows -> data/metanetx/chem_xref_annotated.tsv")
