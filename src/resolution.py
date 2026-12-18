from __future__ import annotations

import pandas as pd
import requests

from .pubchem import PubChemClient


def resolve_ingredients(
    registry: pd.DataFrame,
    client: PubChemClient | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Search PubChem for candidates and return candidate rows plus per-name log."""
    client = client or PubChemClient()
    candidates: list[dict] = []
    logs: list[dict] = []

    for _, row in registry.iterrows():
        name = row["ingredient_raw"]
        try:
            cids = client.search_name(name)
            logs.append({
                "ingredient_raw": name,
                "candidate_count": len(cids),
                "status": "candidates_found" if cids else "no_match",
                "error": "",
            })
            for rank, cid in enumerate(cids, start=1):
                props = client.get_properties(cid) or {}
                synonyms = client.get_synonyms(cid)
                candidates.append({
                    "ingredient_raw": name,
                    "candidate_rank": rank,
                    "pubchem_cid": cid,
                    "iupac_name": props.get("IUPACName", ""),
                    "molecular_formula": props.get("MolecularFormula", ""),
                    "molecular_weight": props.get("MolecularWeight", ""),
                    "canonical_smiles": props.get("ConnectivitySMILES",
                                                  props.get("CanonicalSMILES", "")),
                    "isomeric_smiles": props.get("SMILES",
                                                 props.get("IsomericSMILES", "")),
                    "synonyms": " | ".join(synonyms),
                    "pubchem_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
                    "review_required": True,
                })
        except (requests.RequestException, ValueError, KeyError) as exc:
            logs.append({
                "ingredient_raw": name,
                "candidate_count": 0,
                "status": "api_error",
                "error": str(exc),
            })

    return pd.DataFrame(candidates), pd.DataFrame(logs)
