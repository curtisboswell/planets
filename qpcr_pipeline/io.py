"""Read raw qPCR instrument Excel exports into a tidy Ct table.

Instrument software (Applied Biosystems/QuantStudio Design & Analysis,
Bio-Rad CFX Maestro, Roche LightCycler, ...) exports a workbook where the
real data table sits below a block of run metadata (instrument name, run
date, block type, ...), and column names vary by vendor/software version.
This module auto-detects the header row and maps vendor-specific column
names onto a standard schema:

    well, well_position, sample_name, target_name, task, ct, ct_undetermined

Extra columns present in the source file (Quantity, Ct Mean, Ct SD, Comments,
...) are kept as-is alongside the standardized ones.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

# Standard column -> accepted source header names (checked case-insensitively,
# exact match after stripping whitespace). Order = preference when more than
# one candidate is present in the same sheet.
COLUMN_SYNONYMS = {
    "well": ["well"],
    "well_position": ["well position", "well pos"],
    "sample_name": ["sample name", "sample", "content"],
    "target_name": ["target name", "target", "fluor", "gene"],
    "task": ["task", "sample type", "type"],
    "ct": ["ct", "cq", "c(t)", "ct mean", "cq mean", "ct value"],
}

# A row is accepted as the header row if it contains at least one synonym for
# EACH of these standard columns.
REQUIRED_FOR_HEADER = ["sample_name", "target_name", "ct"]

UNDETERMINED_TOKENS = {"undetermined", "no ct", "n/a", "na", "nan", ""}


def _normalize(s) -> str:
    return re.sub(r"\s+", " ", str(s).strip().lower())


def _match_standard_name(cell_value: str) -> str | None:
    norm = _normalize(cell_value)
    for standard, synonyms in COLUMN_SYNONYMS.items():
        if norm in synonyms:
            return standard
    return None


def _find_header_row(raw: pd.DataFrame, max_scan_rows: int = 200) -> int:
    """Scan the first `max_scan_rows` rows for one that looks like a header:
    contains synonyms for every column in REQUIRED_FOR_HEADER."""
    n = min(max_scan_rows, len(raw))
    for i in range(n):
        row = raw.iloc[i]
        found = {_match_standard_name(v) for v in row.tolist()}
        if all(req in found for req in REQUIRED_FOR_HEADER):
            return i
    raise ValueError(
        "Could not find a header row containing Sample Name / Target Name / "
        "Ct-like columns in the first "
        f"{n} rows. Pass sheet_name explicitly, or check that this is a "
        "results/Ct sheet rather than an amplification-curve or melt-curve "
        "sheet."
    )


def _pick_sheet(path, sheet_name):
    """Return the sheet to parse: sheet_name if given, else the first sheet
    whose name suggests it holds per-well Ct results, else the first sheet."""
    if sheet_name is not None:
        return sheet_name
    xf = pd.ExcelFile(path)
    preferred = [s for s in xf.sheet_names if re.search(r"result|ct|cq", s, re.I)]
    return preferred[0] if preferred else xf.sheet_names[0]


def load_qpcr_excel(path, sheet_name: str | None = None) -> pd.DataFrame:
    """Load a raw instrument Excel export and return a tidy Ct table.

    Parameters
    ----------
    path : str or Path
        Path to the .xls/.xlsx file exported by the instrument software.
    sheet_name : str, optional
        Sheet to read. If omitted, picks a sheet named like "Results"/"Ct"/
        "Cq" if one exists, otherwise the first sheet.

    Returns
    -------
    DataFrame with columns: well, well_position, sample_name, target_name,
    task, ct (float, NaN for undetermined/no-amplification wells),
    ct_undetermined (bool), plus any other source columns passed through
    under their original (normalized) names.
    """
    sheet = _pick_sheet(path, sheet_name)
    raw = pd.read_excel(path, sheet_name=sheet, header=None)
    header_row = _find_header_row(raw)

    header = raw.iloc[header_row]
    rename = {}
    seen_standard = set()
    for col_idx, cell in header.items():
        standard = _match_standard_name(cell)
        if standard and standard not in seen_standard:
            rename[col_idx] = standard
            seen_standard.add(standard)
        else:
            rename[col_idx] = _normalize(cell).replace(" ", "_") or f"col_{col_idx}"

    data = raw.iloc[header_row + 1 :].copy()
    data.columns = [rename[c] for c in data.columns]

    # Drop fully-blank trailing rows (common after the data block ends).
    data = data.dropna(how="all")
    if "sample_name" in data.columns:
        data = data[data["sample_name"].notna()]
    data = data.reset_index(drop=True)

    if "ct" in data.columns:
        ct_str = data["ct"].astype(str).map(_normalize)
        data["ct_undetermined"] = ct_str.isin(UNDETERMINED_TOKENS)
        data["ct"] = pd.to_numeric(data["ct"], errors="coerce")

    for col in ("sample_name", "target_name", "task"):
        if col in data.columns:
            data[col] = data[col].astype(str).str.strip()

    ordered = [c for c in ["well", "well_position", "sample_name", "target_name",
                            "task", "ct", "ct_undetermined"] if c in data.columns]
    remaining = [c for c in data.columns if c not in ordered]
    return data[ordered + remaining]
