"""Command-line entry point: load a raw qPCR Excel export, then choose an
analysis.

    python -m qpcr_pipeline.pipeline run.xls --samples samples.csv
    python -m qpcr_pipeline.pipeline run.xls --samples samples.csv --analysis activity --reference-construct minP
    python -m qpcr_pipeline.pipeline run.xls --infer-design --analysis ddct --reference-target GAPDH --reference-sample control_RNA_1

With no --analysis flag and an interactive terminal, prints a menu of
analysis options and prompts for one. Every analysis is also importable and
runnable directly from analysis.py / design.py / io.py for notebook use.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from . import analysis, design, io, plotting

MENU = """
Loaded {n_wells} wells, {n_samples} sample names, {n_targets} target(s):
  targets: {targets}
  tasks:   {tasks}

Choose an analysis:
  [1] Raw Ct QC table (flags Undetermined wells, high technical-replicate SD)
  [2] delta-Ct relative to a reference target/gene
  [3] delta-delta-Ct fold change relative to a reference sample
  [4] DNA/RNA activity (activity = RNA / DNA per construct+replicate)  <- reporter assay default
  [5] Standard-curve absolute quantification (needs Task == STANDARD wells)
"""


def _qc_table(df: pd.DataFrame) -> pd.DataFrame:
    tech = analysis.average_technical_replicates(
        df, group_cols=[c for c in ["sample_name", "target_name"] if c in df.columns]
    )
    tech["flag_all_undetermined"] = tech["n_detected"] == 0
    tech["flag_high_sd"] = tech["ct_sd"] > 0.5
    return tech


def _run_activity(df: pd.DataFrame, args) -> dict:
    tech = analysis.average_technical_replicates(
        df, group_cols=["construct", "nucleic_acid", "replicate", "target_name"]
        if args.reference_target else ["construct", "nucleic_acid", "replicate"]
    )
    act = analysis.compute_activity(
        tech, dna_task="DNA", rna_task="RNA",
        group_cols=["construct", "replicate"],
        reference_target=args.reference_target,
        efficiency=args.efficiency,
    )
    l2 = analysis.log2_activity(act)
    summary = analysis.summarize_activity(l2, group_col="construct")
    result = {"replicate_activity": l2, "summary": summary}
    if args.reference_construct:
        result["comparison"] = analysis.compare_to_reference(
            l2, group_col="construct", reference=args.reference_construct
        )
    return result


def _run_ddct(df: pd.DataFrame, args) -> dict:
    tech = analysis.average_technical_replicates(df, group_cols=["sample_name", "target_name"])
    out = analysis.delta_delta_ct(
        tech, reference_target=args.reference_target, reference_sample=args.reference_sample,
        group_cols=["sample_name"], efficiency=args.efficiency,
    )
    return {"ddct": out}


def _run_dct(df: pd.DataFrame, args) -> dict:
    tech = analysis.average_technical_replicates(df, group_cols=["sample_name", "target_name"])
    out = analysis.delta_ct(tech, reference_target=args.reference_target, group_cols=["sample_name"])
    return {"dct": out}


def _run_standard_curve(df: pd.DataFrame, args) -> dict:
    rows = []
    for target in sorted(df["target_name"].dropna().unique()):
        try:
            eff, slope, intercept, r2 = analysis.estimate_efficiency(df, target)
        except ValueError:
            continue
        rows.append({"target_name": target, "efficiency": eff, "slope": slope,
                      "intercept": intercept, "r_squared": r2})
    return {"standard_curves": pd.DataFrame(rows)}


def save_results(results: dict, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    xlsx_path = out_dir / "qpcr_results.xlsx"
    with pd.ExcelWriter(xlsx_path) as writer:
        for name, tbl in results.items():
            if isinstance(tbl, pd.DataFrame):
                tbl.to_excel(writer, sheet_name=name[:31], index=False)
    print(f"Wrote {xlsx_path}")

    if "summary" in results:
        fig, _ = plotting.plot_activity_bar(results["summary"])
        fig_path = out_dir / "activity_by_construct.png"
        fig.savefig(fig_path, dpi=200, bbox_inches="tight")
        print(f"Wrote {fig_path}")
        if "replicate_activity" in results:
            fig2, _ = plotting.plot_activity_replicates(
                results["replicate_activity"], summary=results["summary"])
            fig2_path = out_dir / "activity_replicates.png"
            fig2.savefig(fig2_path, dpi=200, bbox_inches="tight")
            print(f"Wrote {fig2_path}")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("excel_path", help="Raw instrument Excel export (.xls/.xlsx)")
    p.add_argument("--sheet", default=None, help="Sheet name (default: auto-detect Results/Ct/Cq sheet)")
    p.add_argument("--samples", default=None,
                    help="Sample sheet CSV/XLSX mapping sample_name -> construct, nucleic_acid, replicate[, condition]")
    p.add_argument("--infer-design", action="store_true",
                    help="Infer construct/nucleic_acid/replicate from Sample Name text instead of a sample sheet")
    p.add_argument("--sep", default="_", help="Token separator for --infer-design (default '_')")
    p.add_argument("--analysis", choices=["qc", "dct", "ddct", "activity", "standard_curve"], default=None,
                    help="Skip the interactive menu and run this analysis")
    p.add_argument("--reference-target", default=None,
                    help="Reference/housekeeping target for delta-Ct, ddCt, or activity normalization")
    p.add_argument("--reference-sample", default=None, help="Reference sample_name for ddCt fold-change")
    p.add_argument("--reference-construct", default=None,
                    help="Reference construct (e.g. minimal promoter alone) to compare other constructs against for activity")
    p.add_argument("--efficiency", type=float, default=analysis.DEFAULT_EFFICIENCY,
                    help="Amplification efficiency for Ct->quantity conversion (default 2.0 = perfect doubling)")
    p.add_argument("--out", default="qpcr_pipeline_output", help="Output directory for results/plots")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    raw = io.load_qpcr_excel(args.excel_path, sheet_name=args.sheet)

    if args.samples:
        df = design.attach_sample_sheet(raw, args.samples)
    elif args.infer_design:
        df = design.infer_design(raw, sep=args.sep)
    else:
        df = raw

    n_samples = df["sample_name"].nunique() if "sample_name" in df.columns else 0
    targets = sorted(df["target_name"].dropna().unique()) if "target_name" in df.columns else []
    tasks = sorted(df["task"].dropna().unique()) if "task" in df.columns else []
    print(MENU.format(n_wells=len(df), n_samples=n_samples, n_targets=len(targets),
                       targets=targets, tasks=tasks))

    choice_map = {"1": "qc", "2": "dct", "3": "ddct", "4": "activity", "5": "standard_curve"}
    analysis_name = args.analysis
    if analysis_name is None:
        if not sys.stdin.isatty():
            raise SystemExit("Non-interactive session: pass --analysis {qc,dct,ddct,activity,standard_curve}")
        raw_choice = input("Enter choice [1-5]: ").strip()
        analysis_name = choice_map.get(raw_choice, raw_choice)

    if analysis_name == "qc":
        results = {"qc": _qc_table(df)}
    elif analysis_name == "dct":
        if not args.reference_target:
            raise SystemExit("--reference-target is required for dct")
        results = _run_dct(df, args)
    elif analysis_name == "ddct":
        if not (args.reference_target and args.reference_sample):
            raise SystemExit("--reference-target and --reference-sample are required for ddct")
        results = _run_ddct(df, args)
    elif analysis_name == "activity":
        if "construct" not in df.columns or "nucleic_acid" not in df.columns:
            raise SystemExit("activity analysis needs construct/nucleic_acid columns: pass --samples or --infer-design")
        results = _run_activity(df, args)
    elif analysis_name == "standard_curve":
        results = _run_standard_curve(df, args)
    else:
        raise SystemExit(f"Unknown analysis '{analysis_name}'")

    for name, tbl in results.items():
        print(f"\n=== {name} ===")
        print(tbl.to_string(index=False) if isinstance(tbl, pd.DataFrame) else tbl)

    save_results(results, Path(args.out))


if __name__ == "__main__":
    main()
