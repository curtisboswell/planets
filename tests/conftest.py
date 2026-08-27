import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "examples"))
import make_demo_data  # noqa: E402


@pytest.fixture
def demo_files(tmp_path):
    df = make_demo_data.build_rows(seed=0)
    excel_path = tmp_path / "demo_qpcr_run.xlsx"
    samples_path = tmp_path / "demo_sample_sheet.csv"
    make_demo_data.write_excel(df, excel_path)
    make_demo_data.write_sample_sheet(samples_path)
    return excel_path, samples_path
