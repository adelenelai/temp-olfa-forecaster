import math

import pandas as pd
import pytest

from src.properties import (apply_overrides, odour_words, parse_temperature_c, parse_threshold,
                            parse_vapour_pressure, select_numeric, to_float)
from src.registry import build_registry, create_override_template


@pytest.mark.parametrize("text,pa,temp", [
    ("0.159 mm Hg at 23.5 °C", 0.159 * 133.322, 23.5),
    ("Vapor pressure, Pa at 25 °C: 21", 21.0, 25.0),
    ("Vapor pressure, kPa at 20 °C: 0.19", 190.0, 20.0),
    ("0.16 [mmHg]", 0.16 * 133.322, None),
    ("1.98 [mm Hg] @25 °C", 1.98 * 133.322, 25.0),
    ("5.12X10-4 mm Hg, temp not specified", 5.12e-4 * 133.322, None),
    ("1 mmHg at 57 °F", 133.322, (57 - 32) * 5 / 9),
    ("0.001 atm at 298 K", 101.325, 24.85),
])
def test_parse_vapour_pressure_units_and_temperatures(text, pa, temp):
    p = parse_vapour_pressure(text)[0]
    assert math.isclose(p["value_converted"], pa, rel_tol=1e-6)
    assert (p["temperature_C"] is None) if temp is None else math.isclose(p["temperature_C"], temp, abs_tol=0.01)


def test_parse_vapour_pressure_splits_multiple_values():
    vals = parse_vapour_pressure("1 mmHg at 57 °F ; 5 mmHg at 104.7 °F; 10 mmHg at 128.8 °F (NTP, 1992)")
    assert [round(v["value_converted"]) for v in vals] == [133, 667, 1333]


def test_to_float_scientific():
    assert to_float("3.29X10-2") == pytest.approx(0.0329)
    assert to_float("1.5e-3") == pytest.approx(0.0015)


def test_parse_threshold_units_medium_and_pungency():
    assert parse_threshold("Odor Threshold Low: 1.0 [ppm]", 154.25)[0]["value_converted"] == 1000
    mg = parse_threshold("0.005 mg/m3", 154.25)[0]["value_converted"]
    assert mg == pytest.approx(0.005 * 24.45 / 154.25 * 1000)
    assert parse_threshold("detection in water: 6 ppb", 154.25)[0]["medium"] == "water"
    vals = parse_threshold("Nasal pungency with a threshold of ~ 320 ppm ... olfactory at about 1 ppm", 154.25)
    assert [v["value_converted"] for v in vals] == [1000]


def test_parse_temperature_fahrenheit_kelvin():
    assert parse_temperature_c("at 77 °F") == pytest.approx(25.0)
    assert parse_temperature_c("at 298.15 K") == pytest.approx(25.0)


def test_odour_words():
    assert odour_words("Odor similar to that of bergamot oil and French lavender") == ["citrus", "lavender"]


def _ev(values, temps, est=None):
    est = est or ["measured"] * len(values)
    return pd.DataFrame({"property": "vapour_pressure", "parse_ok": True, "value_converted": values,
                         "temperature_C": temps, "measured_or_estimated": est, "source": "s", "medium": None})


def test_select_prefers_measured_in_band_and_uses_geometric_midpoint():
    sel = select_numeric(_ev([10.0, 40.0, 1000.0, 5.0], [25, 22, 80, 25], ["measured", "measured", "measured", "estimated"]))
    assert sel["low"] == 10 and sel["high"] == 40 and sel["central"] == pytest.approx(20.0)
    assert sel["n_values"] == 2


def test_select_falls_back_to_unstated_then_nearest_temperature():
    assert "temperature not stated" in select_numeric(_ev([3.0], [None]))["flags"]
    sel = select_numeric(_ev([100.0, 1000.0], [45, 80]))
    assert sel["central"] == 100 and "nearest temperature" in sel["flags"]


def test_overrides_applied_on_top(tmp_path):
    auto = pd.DataFrame([{"ingredient": "X", "property": "odour_threshold", "central": 1000.0, "low": 1000.0,
                          "high": 1000.0, "sources": "HSDB", "flags": ""}])
    f = tmp_path / "ov.csv"
    pd.DataFrame([{"ingredient": "X", "property": "odour_threshold", "central": "10", "low": "1", "high": "100",
                   "value": "", "note": "GC-O value"}]).to_csv(f, index=False)
    out = apply_overrides(auto, f).iloc[0]
    assert out["central"] == 10 and out["low"] == 1 and out["sources"] == "hand override (Adelene)"
    assert apply_overrides(auto, tmp_path / "missing.csv").equals(auto)


def test_registry_merge_keeps_identity_specificity(tmp_path):
    reg = build_registry(pd.DataFrame({"ingredient_raw": ["A"], "ingredient_normalized": ["A"]}))
    path = tmp_path / "ov.csv"
    pd.DataFrame([{"ingredient_raw": "A", "ingredient_normalized": "A", "cas_number": "", "pubchem_cid": "1",
                   "match_status": "verified", "ingredient_type": "compound", "review_notes": "",
                   "reviewed_by": "Adelene", "identity_specificity": "exact_isomer"}]).to_csv(path, index=False)
    create_override_template(reg, path)
    assert pd.read_csv(path, dtype=str).iloc[0]["identity_specificity"] == "exact_isomer"


def _ev_rows():
    """Evidence for one ingredient: own record + two stereo forms, thresholds in ppb and descriptors."""
    rows = []
    for cid, origin, ppb, words in [(1, "own", 40.0, "citrus"), (2, "pooled: stereo form", 200.0, "citrus"),
                                    (3, "pooled: stereo form", 9860.0, "pine; citrus")]:
        rows.append({"ingredient": "X", "cid": cid, "origin": origin, "property": "odour_threshold", "parse_ok": True,
                     "value_converted": ppb, "temperature_C": None, "medium": "air", "measured_or_estimated": "measured",
                     "source": f"s{cid}", "heading_present": True})
        rows.append({"ingredient": "X", "cid": cid, "origin": origin, "property": "descriptors", "parse_ok": True,
                     "value": words, "source": f"s{cid}", "heading_present": True})
    return pd.DataFrame(rows)


@pytest.mark.parametrize("spec,central,low,high", [
    ("unspecified", math.sqrt(40 * 9860), 40, 9860),   # pooled over own + both forms
    ("mixture", 40, 40, 40),                           # defined blend: own values only
    ("exact_isomer", 40, 40, 40),                      # unchanged: own values only
])
def test_threshold_pooling_by_specificity(spec, central, low, high):
    from src.properties import select_properties
    ids = pd.DataFrame([{"ingredient_raw": "X", "identity_specificity": spec}])
    out = select_properties(_ev_rows(), ids).set_index("property").loc["odour_threshold"]
    assert out["central"] == pytest.approx(central) and out["low"] == low and out["high"] == high


def test_descriptor_disagreement_flag():
    from src.properties import select_properties
    ids = pd.DataFrame([{"ingredient_raw": "X", "identity_specificity": "unspecified"}])
    d = select_properties(_ev_rows(), ids).set_index("property").loc["descriptors"]
    assert "forms disagree on main note - human check" in d["flags"]
    assert d["value"] == "citrus; pine"
    ids["identity_specificity"] = "exact_isomer"
    d = select_properties(_ev_rows(), ids).set_index("property").loc["descriptors"]
    assert d["value"] == "citrus" and "disagree" not in d["flags"]
