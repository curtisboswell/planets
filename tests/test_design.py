import pandas as pd
import pytest

from qpcr_pipeline import design, io


def test_infer_design_parses_construct_nucleic_acid_replicate(demo_files):
    excel_path, _ = demo_files
    df = io.load_qpcr_excel(excel_path)
    out = design.infer_design(df)
    row = out[out["sample_name"] == "EnhancerA_DNA_2"].iloc[0]
    assert row["construct"] == "EnhancerA"
    assert row["nucleic_acid"] == "DNA"
    assert row["replicate"] == "2"


def test_infer_design_rejects_unrecognized_naming():
    df = pd.DataFrame({"sample_name": ["weird_name_here"]})
    with pytest.raises(ValueError):
        design.infer_design(df)


def test_attach_sample_sheet_matches_infer_design(demo_files):
    excel_path, samples_path = demo_files
    df = io.load_qpcr_excel(excel_path)
    via_sheet = design.attach_sample_sheet(df, samples_path)
    via_infer = design.infer_design(df)
    via_infer["replicate"] = via_infer["replicate"].astype(int)
    for _, row in via_sheet.iterrows():
        match = via_infer[via_infer["sample_name"] == row["sample_name"]].iloc[0]
        assert match["construct"] == row["construct"]
        assert match["nucleic_acid"] == row["nucleic_acid"]
        assert match["replicate"] == row["replicate"]


def test_attach_sample_sheet_raises_on_unmatched_sample():
    df = pd.DataFrame({"sample_name": ["unlisted_sample"], "ct": [20.0]})
    sheet = pd.DataFrame({
        "sample_name": ["other_sample"], "construct": ["x"],
        "nucleic_acid": ["DNA"], "replicate": [1],
    })
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "sheet.csv"
        sheet.to_csv(p, index=False)
        with pytest.raises(ValueError):
            design.attach_sample_sheet(df, p)
