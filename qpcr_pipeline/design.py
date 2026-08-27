"""Attach experimental design metadata (construct, nucleic acid, replicate,
condition) to a tidy Ct table.

The instrument only knows "Sample Name" and "Target Name" as free text, so
mapping wells onto biology (which construct? DNA input or RNA output? which
replicate?) needs one of:

1. An explicit sample sheet (recommended) - a CSV/XLSX you maintain with one
   row per Sample Name, joined onto the Ct table. This is robust to whatever
   naming convention you actually typed into the instrument software.
2. Auto-inference from Sample Name text, for consistent naming conventions
   like "EnhancerA_DNA_rep1" / "minP_RNA_2".

Both paths produce the same downstream columns: construct, nucleic_acid
("DNA"/"RNA"), replicate, condition (optional).
"""
from __future__ import annotations

import re

import pandas as pd

REQUIRED_SHEET_COLUMNS = ["sample_name", "construct", "nucleic_acid", "replicate"]

DEFAULT_DNA_TOKENS = ["dna", "gdna", "input", "plasmid"]
DEFAULT_RNA_TOKENS = ["rna", "cdna", "output", "mrna"]


def attach_sample_sheet(df: pd.DataFrame, sample_sheet_path, on: str = "sample_name") -> pd.DataFrame:
    """Left-merge a user-maintained sample sheet onto the Ct table.

    The sheet must have a `sample_name` column matching the instrument's
    Sample Name field exactly, plus construct, nucleic_acid ("DNA"/"RNA"),
    replicate, and optionally condition. Extra columns pass through.
    """
    if str(sample_sheet_path).lower().endswith((".xls", ".xlsx")):
        sheet = pd.read_excel(sample_sheet_path)
    else:
        sheet = pd.read_csv(sample_sheet_path)

    sheet.columns = [c.strip().lower().replace(" ", "_") for c in sheet.columns]
    missing = [c for c in REQUIRED_SHEET_COLUMNS if c not in sheet.columns]
    if missing:
        raise ValueError(
            f"Sample sheet is missing required column(s): {missing}. "
            f"Expected at least: {REQUIRED_SHEET_COLUMNS}"
        )
    sheet["nucleic_acid"] = sheet["nucleic_acid"].astype(str).str.strip().str.upper()
    bad = set(sheet["nucleic_acid"]) - {"DNA", "RNA"}
    if bad:
        raise ValueError(f"nucleic_acid must be 'DNA' or 'RNA', found: {sorted(bad)}")

    merged = df.merge(sheet, on=on, how="left", suffixes=("", "_sheet"))
    unmatched = merged.loc[merged["construct"].isna(), "sample_name"].unique()
    if len(unmatched):
        raise ValueError(
            "Sample sheet does not cover every Sample Name in the Ct table. "
            f"Unmatched: {sorted(unmatched)[:20]}"
            + (" ..." if len(unmatched) > 20 else "")
        )
    return merged


def infer_design(
    df: pd.DataFrame,
    sep: str = "_",
    dna_tokens=None,
    rna_tokens=None,
) -> pd.DataFrame:
    """Best-effort parse of Sample Name into construct/nucleic_acid/replicate
    without a sample sheet.

    Expects Sample Name built from `sep`-joined tokens where exactly one
    token identifies the nucleic acid (matched against dna_tokens/rna_tokens,
    case-insensitive) and, if present, a trailing purely-numeric token is the
    replicate. Everything else (joined back with `sep`) is the construct
    name. Raises if a sample name has no recognizable nucleic-acid token -
    fix the naming convention or use `attach_sample_sheet` instead.
    """
    dna_tokens = {t.lower() for t in (dna_tokens or DEFAULT_DNA_TOKENS)}
    rna_tokens = {t.lower() for t in (rna_tokens or DEFAULT_RNA_TOKENS)}

    def parse_one(name: str):
        tokens = name.split(sep)
        low = [t.lower() for t in tokens]
        na_idx = next((i for i, t in enumerate(low) if t in dna_tokens or t in rna_tokens), None)
        if na_idx is None:
            raise ValueError(
                f"Sample name '{name}' has no DNA/RNA token among {dna_tokens | rna_tokens} "
                f"(sep='{sep}'). Use a sample sheet via attach_sample_sheet() instead, or "
                "pass custom dna_tokens/rna_tokens."
            )
        nucleic_acid = "DNA" if low[na_idx] in dna_tokens else "RNA"
        rest = tokens[:na_idx] + tokens[na_idx + 1 :]
        replicate = None
        if rest and re.fullmatch(r"\d+", rest[-1]):
            replicate = rest[-1]
            rest = rest[:-1]
        construct = sep.join(rest) if rest else "unknown"
        return construct, nucleic_acid, replicate

    parsed = df["sample_name"].map(parse_one)
    out = df.copy()
    out["construct"] = [p[0] for p in parsed]
    out["nucleic_acid"] = [p[1] for p in parsed]
    out["replicate"] = [p[2] for p in parsed]
    return out
