import numpy as np
import pandas as pd

from src.enrichment import enrich_verified
from src.migrate_curated_identities import AI_STATUS, prefill_identities
from src.registry import build_registry, create_override_template
from src.resolution import clean_name, load_aliases, search_routes


def test_clean_name_strips_grade_words_and_punctuation():
    assert clean_name("LINALOOL SYNTHETIC") == "linalool"
    assert clean_name("  Benzyl   Acetate  EXTRA ") == "benzyl acetate"
    assert clean_name("HEDIONE") == "hedione"


def test_alias_table_covers_all_bom_ingredients():
    aliases = load_aliases()
    reg = pd.read_csv("data/processed/ingredient_registry.csv", dtype=str)
    assert set(reg["ingredient_raw"]) <= set(aliases)
    assert aliases["PEACH PURE"]["kind"] == "blend"


def test_search_routes_order_exact_cleaned_alias_cas_first():
    aliases = {"LINALOOL SYNTHETIC": {"search_name": "linalool", "cas": "78-70-6", "kind": "compound"}}
    routes = search_routes("LINALOOL SYNTHETIC", aliases)
    assert [r for r, _ in routes] == ["exact", "cleaned", "alias_cas", "alias_name"]
    assert routes[2][1] == "78-70-6"
    assert [r for r, _ in search_routes("HEDIONE", {})] == ["exact"]  # cleaned adds nothing


class _NoCallClient:
    def get_properties(self, cid):
        raise AssertionError("enrich must not fetch unverified rows")


def test_enrich_skips_ai_suggested():
    overrides = pd.DataFrame([{"ingredient_raw": "X", "pubchem_cid": "6549", "match_status": AI_STATUS}])
    props, logs = enrich_verified(overrides, client=_NoCallClient())
    assert props.empty
    assert logs.loc[0, "status"] == "skipped_not_verified"


def _curated():
    return pd.DataFrame([
        {"ingredient_raw": "A", "pubchem_cid": "1", "cas_number": "1-1-1", "identity_name": "a", "smiles": "C",
         "role": "odorant", "identity_basis": "pure compound", "identity_confidence": "high"},
        {"ingredient_raw": "B", "pubchem_cid": "2", "cas_number": "2-2-2", "identity_name": "b", "smiles": "CC",
         "role": "odorant", "identity_basis": "pure compound", "identity_confidence": "high"},
        {"ingredient_raw": "C", "pubchem_cid": "3", "cas_number": "", "identity_name": "c", "smiles": "CCC",
         "role": "odorant", "identity_basis": "ASSUMPTION: blend", "identity_confidence": "low"},
    ])


def test_prefill_flags_and_keeps_human_verified():
    overrides = pd.DataFrame([
        {"ingredient_raw": n, "ingredient_normalized": n, "cas_number": "", "pubchem_cid": "",
         "match_status": "unresolved", "ingredient_type": "unknown", "review_notes": "", "reviewed_by": ""}
        for n in "ABC"
    ] + [{"ingredient_raw": "D", "ingredient_normalized": "D", "cas_number": "", "pubchem_cid": "9",
          "match_status": "verified", "ingredient_type": "compound", "review_notes": "", "reviewed_by": "Adelene"}])
    cands = pd.DataFrame({"ingredient_raw": ["A", "B"], "cid": ["1", "5"]})
    aliases = {"C": {"kind": "blend", "note": "no single identity"}}
    out = prefill_identities(overrides, _curated(), cands, aliases).set_index("ingredient_raw")
    assert out.loc["A", "match_status"] == AI_STATUS
    assert out.loc["A", "ai_check"] == "agrees with PubChem candidate"
    assert out.loc["B", "ai_check"].startswith("DISAGREES")
    assert out.loc["C", "ai_check"].startswith("doubtful")
    assert out.loc["D", "match_status"] == "verified" and out.loc["D", "reviewed_by"] == "Adelene"


def test_registry_merge_keeps_ai_suggestions(tmp_path):
    reg = build_registry(pd.DataFrame({"ingredient_raw": ["A"], "ingredient_normalized": ["A"]}))
    path = tmp_path / "overrides.csv"
    pd.DataFrame([{"ingredient_raw": "A", "ingredient_normalized": "A", "cas_number": "1-1-1", "pubchem_cid": "1",
                   "match_status": AI_STATUS, "ingredient_type": "compound", "review_notes": "",
                   "reviewed_by": "AI-assisted curation (Claude)", "ai_check": "agrees with PubChem candidate"}]
                 ).to_csv(path, index=False)
    create_override_template(reg, path)
    row = pd.read_csv(path, dtype=str).fillna("").iloc[0]
    assert row["match_status"] == AI_STATUS and row["pubchem_cid"] == "1"
    assert row["ai_check"] == "agrees with PubChem candidate"


# ---------------------------------------------------------------------------
# Pipeline -> model inputs
# ---------------------------------------------------------------------------
import pytest

from src.model.config import ModelConfig
from src.model.forecast import InputDataError, load_inputs, run_mixture


def test_forecast_runs_from_pipeline_files():
    from src import config
    from src.ingestion import load_formulas

    formulas = load_formulas(config.RAW_DIR / "Lead DS - Technical Case Study - Data.xlsx")
    names = sorted(formulas["ingredient_normalized"].unique())
    inputs = load_inputs(names)
    props = pd.read_csv(config.PROPERTIES_FILE).set_index("ingredient_raw")
    # MW comes from enrich (PubChem), not from the curated table
    assert (inputs.loc[names, "mw_g_mol"] == props.loc[names, "molecular_weight_g_mol"]).all()
    for mix, g in formulas.groupby("mixture_id"):
        res = run_mixture(mix, g["ingredient_normalized"].tolist(), g["weight_pct"].to_numpy(), inputs,
                          ModelConfig(n_monte_carlo=2, n_time_points=30))
        assert np.isfinite(res.notes).all()


def _write(tmp_path, status="verified", with_props=True, with_curated=True):
    ov = tmp_path / "ov.csv"
    pd.DataFrame([{"ingredient_raw": "X", "pubchem_cid": "6549", "match_status": status}]).to_csv(ov, index=False)
    pr = tmp_path / "props.csv"
    pd.DataFrame([{"ingredient_raw": "X", "pubchem_cid": "6549", "molecular_weight_g_mol": "154.25",
                   "isomeric_smiles": "C", "iupac_name": "x"}] if with_props else
                 [], columns=["ingredient_raw", "pubchem_cid", "molecular_weight_g_mol", "isomeric_smiles",
                              "iupac_name"]).to_csv(pr, index=False)
    cur = pd.read_csv("data/curated/properties_curated.csv", dtype=str)
    if not with_curated:
        cur = cur[cur["pubchem_cid"] != "6549"]
    cu = tmp_path / "cur.csv"
    cur.to_csv(cu, index=False)
    return dict(overrides_file=ov, properties_file=pr, curated_file=cu)


@pytest.mark.parametrize("names,kwargs,message", [
    (["Y"], {}, "not in the sign-off sheet"),
    (["X"], {"status": "ai_suggested"}, "not verified"),
    (["X"], {"with_props": False}, "run enrich"),
    (["X"], {"with_curated": False}, "no row in properties_curated.csv"),
])
def test_load_inputs_errors_are_clear(tmp_path, names, kwargs, message):
    with pytest.raises(InputDataError, match=message):
        load_inputs(names, **_write(tmp_path, **kwargs))


def test_load_inputs_ok_with_all_steps(tmp_path):
    out = load_inputs(["X"], **_write(tmp_path))
    assert out.loc["X", "mw_g_mol"] == 154.25 and out.loc["X", "role"] == "odorant"


def test_auto_vapour_pressure_used_when_present_else_curated(tmp_path):
    files = _write(tmp_path)
    auto = tmp_path / "auto.csv"
    pd.DataFrame([{"ingredient": "X", "property": "vapour_pressure", "central": 30.0, "low": 25.0, "high": 36.0,
                   "sources": "HSDB"}]).to_csv(auto, index=False)
    no_ov = tmp_path / "none.csv"
    out = load_inputs(["X"], **files, auto_file=auto, property_overrides_file=no_ov).loc["X"]
    assert (out["vp_pa_25c"], out["vp_pa_low"], out["vp_pa_high"]) == (30.0, 25.0, 36.0)
    assert out["vp_source_used"].startswith("auto: PubChem")
    cur = load_inputs(["X"], **files, auto_file=tmp_path / "missing.csv", property_overrides_file=no_ov).loc["X"]
    assert cur["vp_source_used"] == "curated" and cur["vp_pa_25c"] == 21.0  # linalool curated value
    ov = tmp_path / "prop_ov.csv"
    pd.DataFrame([{"ingredient": "X", "property": "vapour_pressure", "central": "5", "low": "4", "high": "6",
                   "value": "", "note": "lab value"}]).to_csv(ov, index=False)
    hand = load_inputs(["X"], **files, auto_file=auto, property_overrides_file=ov).loc["X"]
    assert hand["vp_pa_25c"] == 5 and hand["vp_source_used"] == "hand override (Adelene)"
