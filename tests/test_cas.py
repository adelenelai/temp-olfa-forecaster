import pandas as pd
import pytest

from src.cas import cas_checksum_ok, is_cas, structure_specificity
from src.ingestion import load_formulas, validate_formulas
from src.registry import build_registry
from src.resolution import resolve_ingredients, search_pubchem_material, suggest_specificity


@pytest.mark.parametrize("cas,ok", [
    ("7732-18-5", True),    # water: 105 mod 10 = 5
    ("138-86-3", True),     # limonene, stereo unspecified
    ("5989-27-5", True),    # (R)-limonene
    ("138-86-4", False),    # deliberately wrong check digit
    ("5989-72-5", False),   # transposed digits
])
def test_cas_checksum(cas, ok):
    assert cas_checksum_ok(cas) is ok


@pytest.mark.parametrize("text,expected", [
    ("138-86-3", True), (" 5989-27-5 ", True), ("LINALOOL", False), ("1-23-4", False), ("12345678-12-3", False),
])
def test_cas_detection(text, expected):
    assert is_cas(text) is expected


@pytest.mark.parametrize("smiles,grade", [
    ("CC1=CC[C@@H](CC1)C(=C)C", "exact_isomer"),           # (R)-limonene
    ("CC1=CCC(CC1)C(=C)C", "unspecified"),                 # limonene, centre undefined
    ("CC(CO)OC(C)CO.CC(COCC(C)O)O", "mixture"),            # DPG isomer-mixture record
    ("CC(=O)OCc1ccccc1", "exact_isomer"),                  # no stereo elements at all
    (None, ""),
])
def test_structure_specificity(smiles, grade):
    assert structure_specificity(smiles) == grade


class FakePubChem:
    """Network-free stand-in for PubChemClient."""
    SMILES = {22311: "CC1=CCC(CC1)C(=C)C", 440917: "CC1=CC[C@@H](CC1)C(=C)C",
              134692469: "CC(CO)OC(C)CO.CC(COCC(C)O)O"}

    def __init__(self, hits):
        self.hits, self.searched = hits, []

    def search_name(self, term):
        self.searched.append(term)
        return self.hits.get(term, [])

    def get_properties(self, cid):
        return {"SMILES": self.SMILES.get(cid), "MolecularWeight": "136.23"}

    def get_synonyms(self, cid):
        return []


def _ing(cas):
    return {"ingredient_id": "ING001", "ingredient_raw": cas, "ingredient_normalized": cas, "cas_number": cas}


def test_invalid_cas_is_not_looked_up():
    client = FakePubChem({"138-86-4": [22311]})
    cands, route, _ = search_pubchem_material(client, _ing("138-86-4"))
    assert cands == [] and route == "cas_invalid_not_searched" and client.searched == []


def test_all_cids_for_a_cas_are_kept_and_graded():
    client = FakePubChem({"138-86-3": [22311, 440917]})
    cands, route, term = search_pubchem_material(client, _ing("138-86-3"))
    assert route == "cas" and term == "138-86-3"
    assert [(c["cid"], c["structure_specificity"]) for c in cands] == [(22311, "unspecified"), (440917, "exact_isomer")]


def test_cas_not_found_and_mixture_routes():
    assert search_pubchem_material(FakePubChem({}), _ing("8008-57-9"))[1] == "cas_not_found"
    assert search_pubchem_material(FakePubChem({"25265-71-8": [134692469]}), _ing("25265-71-8"))[1] == "cas_no_single_identity"


def test_ingest_flags_bad_checksum_and_registry_status(tmp_path):
    path = tmp_path / "bom.xlsx"
    pd.DataFrame({"Ingredient": ["138-86-3", "138-86-4", "LINALOOL"], "Weight Percentage": [50, 25, 25]}).to_excel(
        path, sheet_name="M", index=False)
    f = load_formulas(path)
    assert f["input_type"].tolist() == ["cas", "cas", "name"]
    report = validate_formulas(f)
    assert [i["cas_number"] for i in report["issues"] if i["type"] == "invalid_cas_checksum"] == ["138-86-4"]
    reg = build_registry(f).set_index("ingredient_raw")
    assert reg.loc["138-86-4", "match_status"] == "invalid_cas_checksum"
    assert reg.loc["138-86-3", "match_status"] == "unresolved" and reg.loc["138-86-3", "cas_number"] == "138-86-3"


def test_resolve_and_specificity_suggestion(tmp_path):
    reg = build_registry(pd.DataFrame({"ingredient_raw": ["5989-27-5", "138-86-4"],
                                       "ingredient_normalized": ["5989-27-5", "138-86-4"],
                                       "cas_number": ["5989-27-5", "138-86-4"]}))
    cands, _, log = resolve_ingredients(reg, pubchem_client=FakePubChem({"5989-27-5": [440917]}))
    log = log.set_index("ingredient_raw")
    assert log.loc["138-86-4", "pubchem_status"] == "not_searched_invalid_cas"
    assert log.loc["5989-27-5", "scento_status"] == "not_applicable_cas_input"
    ov = tmp_path / "ov.csv"
    reg.drop(columns="ingredient_id").to_csv(ov, index=False)
    assert suggest_specificity(ov, cands) == 1
    out = pd.read_csv(ov, dtype=str).fillna("").set_index("ingredient_raw")
    assert out.loc["5989-27-5", "identity_specificity_suggested"] == "exact_isomer"
    assert out.loc["5989-27-5", "match_status"] == "unresolved"  # never auto-verified
