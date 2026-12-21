from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import pandas as pd

from .cas import cas_checksum_ok, is_cas

REQUIRED_COLUMNS = {"ingredient", "weight_percentage"}


def normalize_ingredient(value: Any) -> str:
    """Conservative normalisation; preserve meaningful words and punctuation."""
    if pd.isna(value):
        return ""
    value = str(value).strip().upper()
    value = re.sub(r"\s+", " ", value)
    return value


def load_formulas(filepath: str | Path) -> pd.DataFrame:
    """Read all workbook sheets and return one row per ingredient/formula."""
    sheets = pd.read_excel(filepath, sheet_name=None)
    if not sheets:
        raise ValueError("Workbook contains no worksheets.")

    frames = []
    for sheet_name, raw in sheets.items():
        df = raw.copy()
        df.columns = [
            str(c).strip().lower().replace(" ", "_")
            for c in df.columns
        ]
        missing = REQUIRED_COLUMNS - set(df.columns)
        if missing:
            raise ValueError(
                f"Worksheet '{sheet_name}' is missing columns: {sorted(missing)}"
            )

        # Each row gives a name OR a CAS number: in the ingredient cell, or in
        # an optional "cas" column when the ingredient cell is empty.
        if "cas" in df.columns:
            empty = df["ingredient"].isna() | (df["ingredient"].astype(str).str.strip() == "")
            df.loc[empty, "ingredient"] = df.loc[empty, "cas"]
        out = df[["ingredient", "weight_percentage"]].copy()
        out = out.rename(columns={
            "ingredient": "ingredient_raw",
            "weight_percentage": "weight_pct",
        })
        out["source_row"] = range(2, len(out) + 2)
        out["source_sheet"] = sheet_name
        out["mixture_id"] = sheet_name
        out["ingredient_raw"] = out["ingredient_raw"].map(normalize_ingredient)
        out["ingredient_normalized"] = out["ingredient_raw"]
        out["input_type"] = out["ingredient_raw"].map(lambda v: "cas" if is_cas(v) else "name")
        out["cas_number"] = out["ingredient_raw"].where(out["input_type"] == "cas", "")
        out["weight_pct"] = pd.to_numeric(out["weight_pct"], errors="coerce")
        frames.append(out)

    result = pd.concat(frames, ignore_index=True)
    return result[
        ["mixture_id", "ingredient_raw", "ingredient_normalized",
         "weight_pct", "input_type", "cas_number", "source_sheet", "source_row"]
    ]


def validate_formulas(df: pd.DataFrame, tolerance: float = 0.01) -> dict:
    """Return a machine-readable validation report; does not silently fix data."""
    issues: list[dict] = []

    missing_names = df[df["ingredient_raw"].eq("")]
    for idx in missing_names.index:
        issues.append({"type": "missing_ingredient", "row_index": int(idx)})

    missing_pct = df[df["weight_pct"].isna()]
    for idx in missing_pct.index:
        issues.append({"type": "missing_or_non_numeric_weight", "row_index": int(idx)})

    negative = df[df["weight_pct"] < 0]
    for idx in negative.index:
        issues.append({"type": "negative_weight", "row_index": int(idx)})

    if "cas_number" in df.columns:
        for idx, row in df[df["cas_number"].fillna("") != ""].iterrows():
            if not cas_checksum_ok(row["cas_number"]):
                issues.append({"type": "invalid_cas_checksum", "row_index": int(idx),
                               "mixture_id": str(row["mixture_id"]), "cas_number": row["cas_number"],
                               "note": "invalid CAS checksum (likely typo); not looked up"})

    duplicates = (
        df[df.duplicated(["mixture_id", "ingredient_normalized"], keep=False)]
        [["mixture_id", "ingredient_raw"]]
        .to_dict("records")
    )

    totals = {}
    for mixture, group in df.groupby("mixture_id", dropna=False):
        total = float(group["weight_pct"].sum(min_count=1))
        totals[str(mixture)] = total
        if pd.isna(total) or abs(total - 100.0) > tolerance:
            issues.append({
                "type": "formula_total_out_of_tolerance",
                "mixture_id": str(mixture),
                "total_weight_pct": None if pd.isna(total) else total,
                "tolerance": tolerance,
            })

    return {
        "row_count": int(len(df)),
        "mixture_totals_weight_pct": totals,
        "duplicate_ingredients": duplicates,
        "issues": issues,
        "is_valid": len(issues) == 0,
    }


def save_validation_report(report: dict, filepath: str | Path) -> None:
    Path(filepath).parent.mkdir(parents=True, exist_ok=True)
    Path(filepath).write_text(json.dumps(report, indent=2), encoding="utf-8")
