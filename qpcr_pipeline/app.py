"""Interactive GUI for the qPCR analysis pipeline.

    streamlit run qpcr_pipeline/app.py

Upload a raw instrument Excel export, attach your experimental design
(sample sheet or naming-convention inference), then explore the same
analyses as the CLI (QC, delta-Ct, delta-delta-Ct, DNA/RNA activity,
standard-curve efficiency) with live tables and plots.
"""
from __future__ import annotations

import io as _stdlib_io
import sys
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

# `streamlit run` puts this file's own directory on sys.path (not the repo
# root), so the package import below fails unless we add the parent
# ourselves - this makes `streamlit run qpcr_pipeline/app.py` work from any
# cwd without requiring PYTHONPATH to be set manually.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from qpcr_pipeline import analysis, design, io, plotting

st.set_page_config(page_title="qPCR analysis pipeline", layout="wide")


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

@st.cache_data(show_spinner="Reading Excel file...")
def _load_excel(file_bytes: bytes, filename: str, sheet_name: str | None) -> pd.DataFrame:
    suffix = Path(filename).suffix or ".xlsx"
    with tempfile.NamedTemporaryFile(suffix=suffix, delete=False) as tmp:
        tmp.write(file_bytes)
        tmp_path = tmp.name
    return io.load_qpcr_excel(tmp_path, sheet_name=sheet_name or None)


@st.cache_data(show_spinner="Reading sample sheet...")
def _load_sample_sheet(_df: pd.DataFrame, file_bytes: bytes, filename: str) -> pd.DataFrame:
    suffix = Path(filename).suffix or ".csv"
    with tempfile.NamedTemporaryFile(suffix=suffix, delete=False) as tmp:
        tmp.write(file_bytes)
        tmp_path = tmp.name
    return design.attach_sample_sheet(_df, tmp_path)


def _fig_download_button(fig, label: str, filename: str):
    buf = _stdlib_io.BytesIO()
    fig.savefig(buf, format="png", dpi=200, bbox_inches="tight")
    st.download_button(label, data=buf.getvalue(), file_name=filename, mime="image/png")


def _df_excel_download_button(tables: dict, label: str, filename: str):
    buf = _stdlib_io.BytesIO()
    with pd.ExcelWriter(buf, engine="openpyxl") as writer:
        for name, tbl in tables.items():
            tbl.to_excel(writer, sheet_name=name[:31], index=False)
    st.download_button(label, data=buf.getvalue(), file_name=filename,
                        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")


def _none_or(value: str):
    return None if value == "(none)" else value


# --------------------------------------------------------------------------
# Sidebar: load file + attach design
# --------------------------------------------------------------------------

st.title("qPCR analysis pipeline")
st.caption("Raw instrument Excel -> tidy Ct table -> QC / ΔCt / ΔΔCt / DNA-RNA activity / standard curve")

with st.sidebar:
    st.header("1. Raw instrument file")
    raw_file = st.file_uploader("Excel export (.xls/.xlsx)", type=["xls", "xlsx"])
    sheet_override = st.text_input("Sheet name (optional, auto-detected if blank)")

if raw_file is None:
    st.info("Upload a raw instrument Excel export in the sidebar to get started. "
            "Don't have one handy? Generate a synthetic demo file with "
            "`python examples/make_demo_data.py` and upload "
            "`examples/demo_qpcr_run.xlsx`.")
    st.stop()

try:
    raw_df = _load_excel(raw_file.getvalue(), raw_file.name, sheet_override)
except Exception as e:
    st.error(f"Could not parse this file: {e}")
    st.stop()

n_samples = raw_df["sample_name"].nunique()
targets = sorted(raw_df["target_name"].dropna().unique())
tasks = sorted(raw_df.get("task", pd.Series(dtype=str)).dropna().unique())

c1, c2, c3, c4 = st.columns(4)
c1.metric("Wells", len(raw_df))
c2.metric("Sample names", n_samples)
c3.metric("Targets", len(targets))
c4.metric("Undetermined wells", int(raw_df.get("ct_undetermined", pd.Series(dtype=bool)).sum()))
with st.expander("Preview raw Ct table", expanded=False):
    st.dataframe(raw_df, width="stretch")

with st.sidebar:
    st.header("2. Experimental design")
    st.caption("Needed for the DNA/RNA activity analysis; optional otherwise.")
    design_mode = st.radio(
        "Attach construct / DNA-RNA / replicate info via:",
        ["Skip", "Sample sheet", "Infer from sample name"],
        index=0,
    )
    df = raw_df
    if design_mode == "Sample sheet":
        sheet_file = st.file_uploader("Sample sheet (csv/xlsx): sample_name, construct, nucleic_acid, replicate[, condition]",
                                       type=["csv", "xlsx"], key="sheet_upload")
        if sheet_file is not None:
            try:
                df = _load_sample_sheet(raw_df, sheet_file.getvalue(), sheet_file.name)
            except Exception as e:
                st.error(str(e))
                df = raw_df
    elif design_mode == "Infer from sample name":
        sep = st.text_input("Token separator", value="_")
        try:
            df = design.infer_design(raw_df, sep=sep)
        except Exception as e:
            st.error(str(e))
            df = raw_df

has_design = {"construct", "nucleic_acid", "replicate"} <= set(df.columns)
if design_mode != "Skip" and has_design:
    with st.sidebar.expander("Design preview", expanded=False):
        st.dataframe(df[["sample_name", "construct", "nucleic_acid", "replicate"]].drop_duplicates(),
                     width="stretch", height=200)

with st.sidebar:
    st.header("3. Settings")
    efficiency = st.number_input("Amplification efficiency (2.0 = perfect doubling/cycle)",
                                  min_value=1.01, max_value=3.0, value=2.0, step=0.01)

# --------------------------------------------------------------------------
# Analysis tabs
# --------------------------------------------------------------------------

tab_qc, tab_dct, tab_ddct, tab_activity, tab_std = st.tabs(
    ["Raw Ct QC", "ΔCt", "ΔΔCt fold change", "DNA/RNA activity", "Standard curve"]
)

with tab_qc:
    st.subheader("Technical-replicate QC")
    st.caption("Averages technical replicate wells per (sample, target); flags all-Undetermined "
               "samples and technical-replicate Ct SD > 0.5.")
    qc = analysis.average_technical_replicates(df, group_cols=["sample_name", "target_name"])
    qc["flag_all_undetermined"] = qc["n_detected"] == 0
    qc["flag_high_sd"] = qc["ct_sd"] > 0.5
    st.dataframe(
        qc.style.apply(
            lambda r: ["background-color: #ffe4e1" if (r["flag_all_undetermined"] or r["flag_high_sd"]) else ""] * len(r),
            axis=1,
        ),
        width="stretch",
    )
    _df_excel_download_button({"qc": qc}, "Download QC table (xlsx)", "qpcr_qc.xlsx")

with tab_dct:
    st.subheader("ΔCt relative to a reference target")
    ref_target = st.selectbox("Reference target/gene", targets, key="dct_ref")
    if st.button("Run ΔCt", key="run_dct"):
        tech = analysis.average_technical_replicates(df, group_cols=["sample_name", "target_name"])
        out = analysis.delta_ct(tech, reference_target=ref_target, group_cols=["sample_name"])
        st.dataframe(out, width="stretch")
        _df_excel_download_button({"dct": out}, "Download ΔCt table (xlsx)", "qpcr_dct.xlsx")

with tab_ddct:
    st.subheader("ΔΔCt fold change relative to a reference sample")
    sample_names = sorted(df["sample_name"].dropna().unique())
    col1, col2 = st.columns(2)
    ref_target_dd = col1.selectbox("Reference target/gene", targets, key="ddct_ref_target")
    ref_sample_dd = col2.selectbox("Reference sample (fold change = 1 here)", sample_names, key="ddct_ref_sample")
    if st.button("Run ΔΔCt", key="run_ddct"):
        tech = analysis.average_technical_replicates(df, group_cols=["sample_name", "target_name"])
        out = analysis.delta_delta_ct(tech, reference_target=ref_target_dd, reference_sample=ref_sample_dd,
                                       group_cols=["sample_name"], efficiency=efficiency)
        st.dataframe(out, width="stretch")
        _df_excel_download_button({"ddct": out}, "Download ΔΔCt table (xlsx)", "qpcr_ddct.xlsx")

with tab_activity:
    st.subheader("DNA/RNA reporter activity")
    st.caption("activity = quantity(RNA) / quantity(DNA) per construct replicate, computed from Ct "
               "(efficiency^(Ct_DNA - Ct_RNA)).")
    if not has_design:
        st.warning("Attach construct / nucleic_acid / replicate info in the sidebar (step 2) to run this analysis.")
    else:
        constructs = sorted(df["construct"].dropna().unique())
        col1, col2 = st.columns(2)
        ref_target_act = col1.selectbox("Normalizer/spike-in target (optional)", ["(none)"] + targets, key="act_ref_target")
        ref_construct = col2.selectbox("Reference construct to compare against (optional, e.g. minimal promoter)",
                                        ["(none)"] + constructs, key="act_ref_construct")
        if st.button("Run activity analysis", key="run_activity"):
            ref_target_val = _none_or(ref_target_act)
            group_cols = ["construct", "nucleic_acid", "replicate"] + (["target_name"] if ref_target_val else [])
            tech = analysis.average_technical_replicates(df, group_cols=group_cols)
            try:
                act = analysis.compute_activity(tech, group_cols=["construct", "replicate"],
                                                 reference_target=ref_target_val, efficiency=efficiency)
            except Exception as e:
                st.error(str(e))
                st.stop()
            l2 = analysis.log2_activity(act)
            summary = analysis.summarize_activity(l2, group_col="construct")

            st.markdown("**Per-replicate activity**")
            st.dataframe(l2, width="stretch")
            st.markdown("**Construct summary (log2 mean +/- SD/SEM/95% CI)**")
            st.dataframe(summary, width="stretch")

            tables = {"replicate_activity": l2, "summary": summary}
            ref_construct_val = _none_or(ref_construct)
            if ref_construct_val:
                try:
                    comparison = analysis.compare_to_reference(l2, group_col="construct", reference=ref_construct_val)
                    st.markdown(f"**vs. reference construct `{ref_construct_val}`** (Welch t-test, BH-FDR)")
                    st.dataframe(comparison, width="stretch")
                    tables["comparison"] = comparison
                except Exception as e:
                    st.error(str(e))

            fig1, _ = plotting.plot_activity_bar(summary, reference=ref_construct_val)
            fig2, _ = plotting.plot_activity_replicates(l2, summary=summary)
            pcol1, pcol2 = st.columns(2)
            with pcol1:
                st.pyplot(fig1)
                _fig_download_button(fig1, "Download bar plot (png)", "activity_by_construct.png")
            with pcol2:
                st.pyplot(fig2)
                _fig_download_button(fig2, "Download replicate plot (png)", "activity_replicates.png")

            _df_excel_download_button(tables, "Download all activity results (xlsx)", "qpcr_activity.xlsx")

with tab_std:
    st.subheader("Standard-curve efficiency")
    st.caption("Needs wells with Task == 'STANDARD' and a numeric 'quantity' column (starting copy number/dilution).")
    if "quantity" not in df.columns or "STANDARD" not in tasks:
        st.info("No standard-curve wells detected (Task == 'STANDARD' with a 'quantity' column).")
    else:
        rows = []
        for target in targets:
            try:
                eff, slope, intercept, r2 = analysis.estimate_efficiency(df, target)
                rows.append({"target_name": target, "efficiency": eff, "slope": slope,
                              "intercept": intercept, "r_squared": r2})
            except ValueError:
                continue
        std_df = pd.DataFrame(rows)
        if std_df.empty:
            st.info("No target had enough standard-curve wells (need >=2) to fit a curve.")
        else:
            st.dataframe(std_df, width="stretch")
            _df_excel_download_button({"standard_curves": std_df}, "Download standard curves (xlsx)", "qpcr_standard_curves.xlsx")
