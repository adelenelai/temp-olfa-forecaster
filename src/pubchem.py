from __future__ import annotations

import time
from typing import Any
from urllib.parse import quote

import requests


class PubChemClient:
    """Small PUG REST client. Search results are candidates, never verification."""

    BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

    def __init__(self, timeout: int = 20, delay_seconds: float = 0.25):
        self.timeout = timeout
        self.delay_seconds = delay_seconds
        self.session = requests.Session()
        self.session.headers.update({
            "User-Agent": "TemporalOlfactoryForecaster/0.1 (research prototype)"
        })

    def _get_json(self, endpoint: str) -> dict[str, Any] | None:
        url = f"{self.BASE_URL}/{endpoint}"
        response = self.session.get(url, timeout=self.timeout)
        if response.status_code == 404:
            return None
        response.raise_for_status()
        time.sleep(self.delay_seconds)
        return response.json()

    def search_name(self, name: str) -> list[int]:
        encoded = quote(name, safe="")
        result = self._get_json(
            f"compound/name/{encoded}/cids/JSON"
        )
        if not result:
            return []
        return result.get("IdentifierList", {}).get("CID", [])

    def get_properties(self, cid: int) -> dict[str, Any] | None:
        props = (
            # PubChem renamed CanonicalSMILES/IsomericSMILES to
            # ConnectivitySMILES/SMILES; the old names now return nothing.
            "MolecularFormula,MolecularWeight,IUPACName,"
            "ConnectivitySMILES,SMILES"
        )
        result = self._get_json(
            f"compound/cid/{int(cid)}/property/{props}/JSON"
        )
        if not result:
            return None
        records = result.get("PropertyTable", {}).get("Properties", [])
        return records[0] if records else None

    def get_synonyms(self, cid: int) -> list[str]:
        result = self._get_json(
            f"compound/cid/{int(cid)}/synonyms/JSON"
        )
        if not result:
            return []
        info = result.get("InformationList", {}).get("Information", [])
        if not info:
            return []
        return info[0].get("Synonym", [])[:30]
