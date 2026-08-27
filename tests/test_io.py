import pandas as pd

from qpcr_pipeline import io


def test_loads_correct_sheet_and_columns(demo_files):
    excel_path, _ = demo_files
    df = io.load_qpcr_excel(excel_path)
    assert {"well", "sample_name", "target_name", "task", "ct", "ct_undetermined"} <= set(df.columns)
    # decoy "Amplification Data" sheet must not have been picked
    assert "sample_name" in df.columns
    assert df["sample_name"].str.startswith(("minP", "Enhancer")).all()


def test_undetermined_becomes_nan(demo_files):
    excel_path, _ = demo_files
    df = io.load_qpcr_excel(excel_path)
    undetermined_rows = df[df["ct_undetermined"]]
    assert len(undetermined_rows) > 0
    assert undetermined_rows["ct"].isna().all()
    determined_rows = df[~df["ct_undetermined"]]
    assert determined_rows["ct"].notna().all()


def test_well_count_matches_generator(demo_files):
    excel_path, _ = demo_files
    df = io.load_qpcr_excel(excel_path)
    assert len(df) == 72  # 4 constructs * 3 reps * 2 nucleic acids * 3 technical wells


def test_explicit_sheet_name(demo_files):
    excel_path, _ = demo_files
    df = io.load_qpcr_excel(excel_path, sheet_name="Results")
    assert len(df) == 72


def test_missing_results_sheet_raises(tmp_path):
    path = tmp_path / "bad.xlsx"
    pd.DataFrame({"a": [1, 2], "b": [3, 4]}).to_excel(path, index=False)
    import pytest
    with pytest.raises(ValueError):
        io.load_qpcr_excel(path)
