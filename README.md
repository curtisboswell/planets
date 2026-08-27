# qPCR analysis pipeline

Reads a raw qRT-PCR instrument Excel export (Ct/Cq values, well positions,
sample/target names) and gives you a menu of standard analyses, including a
dedicated **DNA/RNA reporter activity** calculation for transposon
enhancer-reporter assays (activity = RNA / DNA per construct replicate).

## Install

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt        # CLI/notebook use
pip install -r requirements-gui.txt    # + the interactive GUI (adds streamlit)
```

## GUI

```bash
streamlit run qpcr_pipeline/app.py
```

Opens in your browser. Upload the raw instrument Excel export in the
sidebar, attach your experimental design (sample sheet upload or
naming-convention inference), then work through tabs for Raw Ct QC, ΔCt,
ΔΔCt, DNA/RNA activity, and standard-curve efficiency — each with live
tables, plots, and Excel/PNG download buttons. No file on hand? Generate
`examples/demo_qpcr_run.xlsx` (see **Demo / self-test** below) and upload
that.

The sections below describe the same analyses via the CLI/Python API, which
the GUI is a thin layer over — useful for scripting or notebook use.

## 1. Load the raw file

The instrument export usually has a metadata block above the real table and
vendor-specific column names (`CT` vs `Cq`, `Sample Name` vs `Content`, ...).
`qpcr_pipeline.io.load_qpcr_excel` auto-detects the header row and the
results sheet, and standardizes columns to
`well, well_position, sample_name, target_name, task, ct, ct_undetermined`.
`Undetermined`/blank Ct values become `NaN` with `ct_undetermined=True`
rather than being silently dropped or coerced to a number.

```python
from qpcr_pipeline import io
raw = io.load_qpcr_excel("run.xlsx")   # or pass sheet_name="Results" explicitly
```

Tested against a synthetic Applied Biosystems/QuantStudio-style layout (see
`examples/make_demo_data.py`). If your instrument's export doesn't parse
(header not found, wrong sheet picked), send an example file and the column
synonym list in `qpcr_pipeline/io.py::COLUMN_SYNONYMS` / `_pick_sheet` is
easy to extend for other software (Bio-Rad CFX Maestro, Roche LightCycler).

## 2. Attach the experimental design

The instrument only records free-text Sample Name / Target Name — it doesn't
know which wells are DNA vs RNA, which construct/enhancer, or which
biological replicate. Two ways to attach that:

**A. Sample sheet (recommended)** — a CSV/XLSX you maintain, one row per
Sample Name, with columns `sample_name, construct, nucleic_acid, replicate`
(`nucleic_acid` is `"DNA"` or `"RNA"`; optional `condition` column for
multi-condition experiments). See `examples/demo_sample_sheet.csv`.

```python
from qpcr_pipeline import design
df = design.attach_sample_sheet(raw, "samples.csv")
```

**B. Auto-inferred from a naming convention** — if you always name samples
like `EnhancerA_DNA_1`, `EnhancerA_RNA_1`, `minP_DNA_2`, ... (construct,
nucleic-acid token, replicate number, `_`-separated):

```python
df = design.infer_design(raw)   # raises with a clear message if a name doesn't match
```

## 3. Pick an analysis

Run the CLI, which loads the file and either prompts interactively or takes
`--analysis` directly:

```bash
python -m qpcr_pipeline.pipeline run.xlsx --samples samples.csv
# or non-interactive:
python -m qpcr_pipeline.pipeline run.xlsx --samples samples.csv \
    --analysis activity --reference-construct minP --out results/
```

Options offered:

| # | Analysis | What it needs |
|---|----------|----------------|
| 1 | Raw Ct QC table | flags Undetermined wells and technical-replicate SD > 0.5 Ct |
| 2 | delta-Ct vs a reference gene | `--reference-target` |
| 3 | delta-delta-Ct fold change | `--reference-target` + `--reference-sample` (standard relative quantification, e.g. treated vs untreated for one gene) |
| 4 | **DNA/RNA activity** | `construct`/`nucleic_acid` columns (from step 2); this is the reporter-assay default |
| 5 | Standard-curve efficiency | wells with `Task == STANDARD` and a `quantity` column |

Every function is also directly importable for notebook use — see
`qpcr_pipeline/pipeline.py::_run_activity` for the exact call sequence.

## 4. DNA/RNA activity — the reporter-assay calculation

For each `(construct, replicate)`, activity is computed straight from Ct
using the standard relative-quantification identity (efficiency `E`,
default 2.0 = perfect doubling per cycle):

```
quantity = E^(-Ct)
activity = quantity_RNA / quantity_DNA = E^(Ct_DNA - Ct_RNA)
```

This is the qPCR analog of the RNA_CPM/DNA_CPM ratio used in the lab's
NGS-based HexSTARR-seq pipeline (`hexstarrseq-activity` skill) — same
`RNA/DNA` definition, just computed from a single Ct pair per replicate
instead of normalized read counts.

If your assay includes a normalizer/spike-in amplicon (controls for
extraction or RT efficiency differing between the DNA and RNA preps), pass
`--reference-target`: Ct is first expressed as delta-Ct against that target
within each DNA or RNA sample, and activity uses the double-normalized value
(equivalent to `(RNA/RNA_ref) / (DNA/DNA_ref)`).

```python
from qpcr_pipeline import analysis

tech = analysis.average_technical_replicates(
    df, group_cols=["construct", "nucleic_acid", "replicate"])
act = analysis.compute_activity(tech, group_cols=["construct", "replicate"])
l2 = analysis.log2_activity(act)
summary = analysis.summarize_activity(l2, group_col="construct")     # mean/SD/SEM/95% CI, log2 space
comparison = analysis.compare_to_reference(l2, group_col="construct",
                                            reference="minP")        # Welch t + BH-FDR vs minimal promoter
```

**Why log2.** Activity ratios are multiplicative/right-skewed, so averaging
and confidence intervals are computed in log2 space (mirrors the NGS
pipeline's convention) — `mean_activity` in the summary table is just
`2**mean_log2_activity` for convenience.

**Why compare-to-reference, not pairwise.** Reporter assays typically test
several enhancers against one minimal-promoter-only baseline, so
`compare_to_reference` runs a Welch t-test of each construct vs one named
reference with Benjamini-Hochberg FDR applied across all the comparisons
made in that call (not a global correction across unrelated analyses).

## 5. Output

The CLI writes `qpcr_results.xlsx` (one sheet per result table) plus, for
the `activity` analysis, `activity_by_construct.png` (bar +/- 95% CI) and
`activity_replicates.png` (individual replicates + mean) to `--out`
(default `qpcr_pipeline_output/`).

## Demo / self-test

```bash
python examples/make_demo_data.py     # synthetic instrument export + sample sheet
python -m qpcr_pipeline.pipeline examples/demo_qpcr_run.xlsx \
    --samples examples/demo_sample_sheet.csv --analysis activity --reference-construct minP
pytest tests/ -q
```

The demo data simulates 3 enhancers + a minimal-promoter reference with
known injected log2 activities (`EnhancerB=3.0 > EnhancerA=1.5 >
EnhancerC=0.2 ≈ minP=0.0`); running the activity analysis on it recovers
that ranking with `EnhancerC` correctly flagged non-significant vs `minP`.

## Layout

```
qpcr_pipeline/
  io.py        raw Excel -> tidy Ct table (header/sheet auto-detect, Undetermined handling)
  design.py    attach construct/nucleic_acid/replicate (sample sheet or naming-convention inference)
  analysis.py  Ct->quantity, delta-Ct, delta-delta-Ct, DNA/RNA activity, log2 stats, condition comparison
  plotting.py  activity bar / replicate strip plots
  pipeline.py  CLI: load -> menu of analyses -> Excel + plot export
  app.py       Streamlit GUI: same analyses, browser-based, upload -> tables/plots/downloads
examples/make_demo_data.py   synthetic instrument export + sample sheet generator
tests/                       pytest coverage for io/design/analysis/app (app tests use streamlit's AppTest)
```
