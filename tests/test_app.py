"""Smoke tests for the Streamlit GUI (qpcr_pipeline/app.py) using
streamlit.testing.v1.AppTest - simulates widget interactions without a
browser and checks each screen renders without raising."""
from pathlib import Path

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest

APP_PATH = str(Path(__file__).resolve().parent.parent / "qpcr_pipeline" / "app.py")


def _upload_raw(at, excel_path, filename="demo_qpcr_run.xlsx"):
    at.sidebar.file_uploader[0].set_value(
        (filename, Path(excel_path).read_bytes(),
         "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
    )
    at.run(timeout=60)


def test_landing_page_prompts_for_upload():
    at = AppTest.from_file(APP_PATH)
    at.run(timeout=60)
    assert not at.exception
    assert any("Upload a raw instrument" in i.value for i in at.info)


def test_upload_shows_summary_metrics(demo_files):
    excel_path, _ = demo_files
    at = AppTest.from_file(APP_PATH)
    at.run(timeout=60)
    _upload_raw(at, excel_path)
    assert not at.exception
    values = [m.value for m in at.get("metric")]
    assert values == ["72", "24", "1", "4"]


def test_infer_design_then_activity_with_reference(demo_files):
    excel_path, _ = demo_files
    at = AppTest.from_file(APP_PATH)
    at.run(timeout=60)
    _upload_raw(at, excel_path)

    at.sidebar.radio[0].set_value("Infer from sample name")
    at.run(timeout=60)
    assert not at.exception

    selectboxes = {sb.key: sb for sb in at.selectbox}
    selectboxes["act_ref_construct"].set_value("minP")
    at.run(timeout=60)

    buttons = {b.key: b for b in at.button}
    buttons["run_activity"].click()
    at.run(timeout=60)
    assert not at.exception

    markdowns = [m.value for m in at.markdown]
    assert any("Per-replicate activity" in m for m in markdowns)
    assert any("Construct summary" in m for m in markdowns)
    assert any("vs. reference construct `minP`" in m for m in markdowns)
    assert len(at.get("dataframe")) >= 3
    assert len(at.get("download_button")) >= 1


def test_sample_sheet_upload(demo_files):
    excel_path, samples_path = demo_files
    at = AppTest.from_file(APP_PATH)
    at.run(timeout=60)
    _upload_raw(at, excel_path)

    at.sidebar.radio[0].set_value("Sample sheet")
    at.run(timeout=60)
    sheet_uploader = next(f for f in at.sidebar.file_uploader if f.key == "sheet_upload")
    sheet_uploader.set_value(("demo_sample_sheet.csv", Path(samples_path).read_bytes(), "text/csv"))
    at.run(timeout=60)
    assert not at.exception


def test_dct_and_ddct_tabs_run(demo_files):
    excel_path, _ = demo_files
    at = AppTest.from_file(APP_PATH)
    at.run(timeout=60)
    _upload_raw(at, excel_path)

    buttons = {b.key: b for b in at.button}
    buttons["run_dct"].click()
    at.run(timeout=60)
    assert not at.exception

    buttons = {b.key: b for b in at.button}
    buttons["run_ddct"].click()
    at.run(timeout=60)
    assert not at.exception


def test_activity_tab_warns_without_design(demo_files):
    excel_path, _ = demo_files
    at = AppTest.from_file(APP_PATH)
    at.run(timeout=60)
    _upload_raw(at, excel_path)
    assert not at.exception
    assert any("Attach construct" in w.value for w in at.warning)
