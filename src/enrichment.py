from __future__ import annotations

import pandas as pd
import requests

from .pubchem import PubChemClient

ALLOWED_STATUSES = {"verified"}


def enrich_verified(
    overrides: pd.DataFrame,
    client: PubChemClient | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Retrieve PubChem molecular properties only for human-verified CID mappings.
    Mixtures/unresolved/candidates are deliberately excluded.
    """
    client = client or PubChemClient()
    properties_rows: list[dict] = []
    log_rows: list[dict] = []

    for _, row in overrides.iterrows():
        name = row.get("ingredient_raw", "")
        status = str(row.get("match_status", "")).strip().lower()
        cid_value = row.get("pubchem_cid", "")

        if status not in ALLOWED_STATUSES or pd.isna(cid_value) or str(cid_value).strip() == "":
            log_rows.append({
                "ingredient_raw": name,
                "pubchem_cid": cid_value,
                "status": "skipped_not_verified",
                "error": "",
            })
            continue

        try:
            cid = int(float(cid_value))
            props = client.get_properties(cid)
            if not props:
                log_rows.append({
                    "ingredient_raw": name, "pubchem_cid": cid,
                    "status": "no_property_record", "error": ""
                })
                continue

            properties_rows.append({
                "ingredient_raw": name,
                "pubchem_cid": cid,
                "molecular_formula": props.get("MolecularFormula", ""),
                "molecular_weight_g_mol": props.get("MolecularWeight", ""),
                "iupac_name": props.get("IUPACName", ""),
                "canonical_smiles": props.get(
                    "ConnectivitySMILES", props.get("CanonicalSMILES", "")
                ),
                "isomeric_smiles": props.get(
                    "SMILES", props.get("IsomericSMILES", "")
                ),
                "source": "PubChem PUG REST",
                "source_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
                "identity_review_status": "verified_by_user",
                "review_notes": row.get("review_notes", ""),
            })
            log_rows.append({
                "ingredient_raw": name, "pubchem_cid": cid,
                "status": "enriched", "error": ""
            })
        except (ValueError, TypeError, requests.RequestException) as exc:
            log_rows.append({
                "ingredient_raw": name,
                "pubchem_cid": cid_value,
                "status": "api_error",
                "error": str(exc),
            })

    return pd.DataFrame(properties_rows), pd.DataFrame(log_rows)
