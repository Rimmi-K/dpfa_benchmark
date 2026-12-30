# Study inputs and distribution

The MIT licence covers the original project code. Third-party software, models, databases and published measurements have their own terms.

| Local path | Purpose |
| --- | --- |
| data/ | iJO1366, tINIT models, measured data and curated subsystem graphs |
| config/ | KEGG pathway mapping overrides |
| inputs/ | Benchmark tables, reaction mappings, flux vectors and OptGP draws |
| Gerosa_literature/ and Ishii_literature/ | Evidence registries and sources for the Inclusive reference |
| methods/ | External comparators and DPFA v1 |
| results/main_init/ | Per-contrast calculations consumed by the evaluation workflows |

The code distribution omits these local resources. Literature PDFs, manuscript drafts, archived runs, raw measurements and database exports are excluded. The summary tables and figures document saved calculations. Reproducing them requires the corresponding resources above.

For benchmark 2, the paired MAP estimates omit contrasts with empty filtered references. A reference pathway is removed from that contrast's reference and ranking if documented in at least six other contrasts.
