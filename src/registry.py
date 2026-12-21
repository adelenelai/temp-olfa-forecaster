from __future__ import annotations

from pathlib import Path
import pandas as pd

from .cas import INVALID_CAS_NOTE, INVALID_CAS_STATUS, cas_checksum_ok

REGISTRY_COLUMNS = [
    "ingredient_id", "ingredient_raw", "ingredient_normalized",
    "cas_number", "pubchem_cid", "match_status", "ingredient_type",
    "review_notes", "reviewed_by",
]


def build_registry(formulas: pd.DataFrame) -> pd.DataFrame:
    cols = ["ingredient_raw", "ingredient_normalized"] + (["cas_number"] if "cas_number" in formulas else [])
    unique = (
        formulas[cols]
        .drop_duplicates()
        .sort_values("ingredient_normalized")
        .reset_index(drop=True)
    )
    unique.insert(0, "ingredient_id", [
        f"ING{i:03d}" for i in range(1, len(unique) + 1)
    ])
    if "cas_number" not in unique:
        unique["cas_number"] = ""
    unique["cas_number"] = unique["cas_number"].fillna("")
    bad = unique["cas_number"].map(lambda c: bool(c) and not cas_checksum_ok(c))
    unique["pubchem_cid"] = ""
    unique["match_status"] = "unresolved"
    unique.loc[bad, "match_status"] = INVALID_CAS_STATUS
    unique["ingredient_type"] = "unknown"
    unique["review_notes"] = ""
    unique.loc[bad, "review_notes"] = INVALID_CAS_NOTE
    unique["reviewed_by"] = ""
    return unique[REGISTRY_COLUMNS]


def create_override_template(registry: pd.DataFrame, filepath: str | Path) -> None:
    """Create review template; preserve any existing human-reviewed decisions."""
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        existing = pd.read_csv(path, dtype=str).fillna("")
        merged = registry[["ingredient_raw", "ingredient_normalized"]].merge(
            existing.drop(columns=["ingredient_normalized"], errors="ignore"),
            on="ingredient_raw", how="left"
        )
        fresh = registry.set_index("ingredient_raw")
        for col, default in [
            ("cas_number", ""), ("pubchem_cid", ""),
            ("match_status", "unresolved"), ("ingredient_type", "unknown"),
            ("review_notes", ""), ("reviewed_by", "")
        ]:
            if col not in merged:
                merged[col] = ""
            # blanks (new rows) take the registry's value, then the default
            from_registry = merged["ingredient_raw"].map(fresh[col]).fillna("") if col in fresh else ""
            merged[col] = merged[col].fillna("").mask(merged[col].fillna("") == "", from_registry).replace("", default)
    else:
        merged = registry.drop(columns=["ingredient_id"]).copy()
    merged.to_csv(path, index=False)
