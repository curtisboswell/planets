"""qPCR analysis pipeline: raw instrument Excel -> Ct table -> analysis options.

See README.md for the end-to-end workflow. Typical use:

    from qpcr_pipeline import io, design, analysis

    raw = io.load_qpcr_excel("run.xls")
    df = design.attach_sample_sheet(raw, "samples.csv")
    act = analysis.compute_activity(df, dna_task="DNA", rna_task="RNA")
    l2 = analysis.log2_activity(act)
    summary = analysis.summarize_activity(l2, group_col="construct")
"""

__all__ = ["io", "design", "analysis", "plotting"]
