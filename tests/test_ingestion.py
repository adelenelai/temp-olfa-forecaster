import pandas as pd
from src.ingestion import normalize_ingredient, validate_formulas
from src.registry import build_registry


def test_normalize_ingredient():
    assert normalize_ingredient("  Linalool   Synthetic ") == "LINALOOL SYNTHETIC"


def test_validate_formula_totals():
    df = pd.DataFrame({
        "mixture_id": ["A", "A"],
        "ingredient_raw": ["X", "Y"],
        "ingredient_normalized": ["X", "Y"],
        "weight_pct": [40.0, 60.0],
    })
    report = validate_formulas(df)
    assert report["is_valid"] is True
    assert report["mixture_totals_weight_pct"]["A"] == 100.0


def test_registry_unique_ingredients():
    df = pd.DataFrame({
        "ingredient_raw": ["X", "X", "Y"],
        "ingredient_normalized": ["X", "X", "Y"],
    })
    registry = build_registry(df)
    assert len(registry) == 2
