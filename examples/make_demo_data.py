"""Generate a synthetic instrument-style Excel export + sample sheet, so the
pipeline can be exercised end-to-end without a real run file.

Mimics an Applied Biosystems/QuantStudio-style export: a "Results" sheet with
a run-metadata block above the real Well/Sample Name/Target Name/Task/CT
table, plus a decoy sheet (a different layout, like an amplification-curve
export) to check that the loader picks the right sheet.

Scenario: a DNA transposon reporter with a minimal promoter (construct
"minP", the reference) and three candidate enhancers, each with 3 biological
replicates and DNA input + RNA output measured in technical triplicate.

    python examples/make_demo_data.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

OUT_DIR = Path(__file__).parent
TRUE_LOG2_ACTIVITY = {"minP": 0.0, "EnhancerA": 1.5, "EnhancerB": 3.0, "EnhancerC": 0.2}
N_REPLICATES = 3
N_TECH_WELLS = 3
CT_NOISE_SD = 0.15
DNA_CT_BASELINE = 22.0


def build_rows(seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    well_num = 1
    row_letters = "ABCDEFGH"
    for construct, true_l2 in TRUE_LOG2_ACTIVITY.items():
        for rep in range(1, N_REPLICATES + 1):
            dna_ct_true = DNA_CT_BASELINE + rng.normal(0, 0.4)
            rna_ct_true = dna_ct_true - true_l2 + rng.normal(0, 0.4)
            for nucleic_acid, ct_true in (("DNA", dna_ct_true), ("RNA", rna_ct_true)):
                sample_name = f"{construct}_{nucleic_acid}_{rep}"
                for _ in range(N_TECH_WELLS):
                    r, c = divmod(well_num - 1, 12)
                    well_pos = f"{row_letters[r]}{c + 1}"
                    ct = ct_true + rng.normal(0, CT_NOISE_SD)
                    undetermined = rng.random() < 0.02
                    rows.append({
                        "Well": well_num,
                        "Well Position": well_pos,
                        "Sample Name": sample_name,
                        "Target Name": "Reporter",
                        "Task": nucleic_acid,
                        "CT": "Undetermined" if undetermined else round(float(ct), 2),
                        "Ct Threshold": 0.2,
                        "Comments": "",
                    })
                    well_num += 1
    return pd.DataFrame(rows)


def write_excel(df: pd.DataFrame, path: Path):
    metadata_lines = [
        ["Block Type", "384-Well Block (0.02 mL)"],
        ["Instrument Type", "QuantStudio 6 Flex System"],
        ["Chemistry", "TAQMAN"],
        ["Experiment File Name", "reporter_assay_run1.eds"],
        ["Experiment Run End Time", "2026-08-20 14:03:11"],
        [],
        ["Results"],
    ]
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        # decoy sheet with an unrelated layout, to check sheet auto-selection
        pd.DataFrame({"Cycle": range(1, 6), "Well_1_Rn": np.random.rand(5)}).to_excel(
            writer, sheet_name="Amplification Data", index=False
        )
        df.to_excel(writer, sheet_name="Results", index=False, startrow=len(metadata_lines))

    # prepend metadata rows above the header pd.to_excel already wrote
    wb = openpyxl.load_workbook(path)
    ws = wb["Results"]
    for i, line in enumerate(metadata_lines, start=1):
        for j, val in enumerate(line, start=1):
            ws.cell(row=i, column=j, value=val)
    wb.save(path)


def write_sample_sheet(path: Path):
    rows = []
    for construct in TRUE_LOG2_ACTIVITY:
        for rep in range(1, N_REPLICATES + 1):
            for nucleic_acid in ("DNA", "RNA"):
                rows.append({
                    "sample_name": f"{construct}_{nucleic_acid}_{rep}",
                    "construct": construct,
                    "nucleic_acid": nucleic_acid,
                    "replicate": rep,
                    "condition": "standard_media",
                })
    pd.DataFrame(rows).to_csv(path, index=False)


def main():
    df = build_rows()
    excel_path = OUT_DIR / "demo_qpcr_run.xlsx"
    samples_path = OUT_DIR / "demo_sample_sheet.csv"
    write_excel(df, excel_path)
    write_sample_sheet(samples_path)
    print(f"Wrote {excel_path} ({len(df)} wells)")
    print(f"Wrote {samples_path}")
    print("\nTrue log2 activity used to simulate this data (for sanity-checking pipeline output):")
    for k, v in TRUE_LOG2_ACTIVITY.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
