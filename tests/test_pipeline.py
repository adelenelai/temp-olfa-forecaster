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
