
from __future__ import annotations

import json
import logging
import time
from urllib.parse import quote, urlparse

import pandas as pd
import requests

from .config import (
    REGISTRY_FILE,
    CANDIDATES_FILE,
    CANDIDATES_DIR,
    SEARCH_LOG_FILE,
)
from .pubchem import PubChemClient


logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------

SCENTO_BASE_URL = "https://www.scento.com/api/perfume/v1"
SCENTO_TIMEOUT = 20
SCENTO_DELAY = 0.5

PUBCHEM_DELAY = 0.3

# Search aliases for trade names, grade words and abbreviations that an
# exact-name PubChem search cannot resolve. Used only when the exact name
# returns nothing; results stay "unreviewed" candidates.
PUBCHEM_SEARCH_ALIASES = {
    "LINALOOL SYNTHETIC": "linalool",
    "BENZYL ACETATE EXTRA": "benzyl acetate",
    "DPG": "1,1'-oxydi-2-propanol",  # main DPG isomer, CID 8087
    # Aubepine = trade name for p-anisaldehyde; "para cresol" read as the
    # p-cresol production route. Judgement call - see curated table.
    "AUBEPINE PARA CRESOL": "4-methoxybenzaldehyde",
    "FIXOLIDE": "tonalide",
}


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

def _json_or_none(value):
    """Serialize lists/dictionaries safely for CSV output."""
    if value is None:
        return None

    if isinstance(value, (list, dict)):
        return json.dumps(value, ensure_ascii=False)

    return value


def _get_ingredient_records(registry: pd.DataFrame) -> list[dict]:
    """
    Validate the registry and return one record per unique ingredient.

    The registry schema is defined in registry.py:
        ingredient_id
        ingredient_raw
        ingredient_normalized
        cas_number
        pubchem_cid
        match_status
        ingredient_type
        review_notes
        reviewed_by
    """

    required_columns = {
        "ingredient_id",
        "ingredient_raw",
        "ingredient_normalized",
    }

    missing = required_columns - set(registry.columns)

    if missing:
        raise ValueError(
            "Registry is missing required columns: "
            f"{sorted(missing)}. "
            f"Available columns: {registry.columns.tolist()}"
        )

    working = registry.copy()

    for column in (
        "ingredient_id",
        "ingredient_raw",
        "ingredient_normalized",
    ):
        working[column] = (
            working[column]
            .fillna("")
            .astype(str)
            .str.strip()
        )

    working = working[
        working["ingredient_normalized"] != ""
    ]

    # Preserve the first registry record for each normalized name.
    working = working.drop_duplicates(
        subset=["ingredient_normalized"],
        keep="first",
    )

    return working.to_dict(orient="records")


# ---------------------------------------------------------------------
# Scento API
# ---------------------------------------------------------------------

def search_scento_material(
    ingredient: dict,
    session: requests.Session,
) -> list[dict]:
    """
    Search Scento for a raw material.

    Scento provides fragrance-material descriptions and aliases.
    Its results are not verified chemical identities.
    """

    ingredient_name = ingredient["ingredient_normalized"]

    response = session.get(
        f"{SCENTO_BASE_URL}/search",
        params={
            "q": ingredient_name,
            "kind": "material",
            "lang": "en",
        },
        timeout=SCENTO_TIMEOUT,
    )

    response.raise_for_status()

    payload = response.json()

    matches = payload.get("detail", {}).get("matches", [])

    candidates = []

    for match in matches:

        material_name = match.get("name")

        if not material_name:
            continue

        page_url = match.get("page")

        candidate = {
            "ingredient_id": ingredient.get("ingredient_id"),
            "ingredient_raw": ingredient.get("ingredient_raw"),
            "ingredient_normalized": ingredient_name,
            "candidate_name": material_name,
            "source": "scento",
            "source_url": page_url,
            "match_type": "scento_material_search",
            "aliases": None,
            "origin": None,
            "natural_or_synthetic": None,
            "smells_like": None,
            "family": match.get("family"),
            "verification_status": "unreviewed",
            "detail_status": "not_requested",
        }

        # Retrieve the full material record.
        if page_url:

            slug = urlparse(page_url).path.rstrip("/").split("/")[-1]

            if slug:
                detail_url = (
                    f"{SCENTO_BASE_URL}/materials/"
                    f"{quote(slug, safe='')}"
                )

                try:
                    detail_response = session.get(
                        detail_url,
                        params={"lang": "en"},
                        timeout=SCENTO_TIMEOUT,
                    )

                    detail_response.raise_for_status()

                    detail_payload = detail_response.json()
                    detail = detail_payload.get("detail", {})

                    candidate.update({
                        "candidate_name": detail.get(
                            "name",
                            material_name,
                        ),
                        "aliases": _json_or_none(
                            detail.get("aliases")
                        ),
                        "origin": detail.get("origin"),
                        "natural_or_synthetic": detail.get(
                            "natural_or_synthetic"
                        ),
                        "smells_like": detail.get("smells_like"),
                        "family": (
                            detail.get("family")
                            or detail.get("scento_family")
                            or match.get("family")
                        ),
                        "source_url": (
                            detail_payload.get(
                                "scento_page", {}
                            ).get("url")
                            or page_url
                        ),
                        "detail_status": "retrieved",
                    })

                except (requests.RequestException, ValueError) as exc:
                    candidate["detail_status"] = "error"

                    logger.warning(
                        "Could not retrieve Scento details for %s: %s",
                        material_name,
                        exc,
                    )

                time.sleep(SCENTO_DELAY)

        candidates.append(candidate)

    return candidates


# ---------------------------------------------------------------------
# PubChem API
# ---------------------------------------------------------------------

def search_pubchem_material(
    client: PubChemClient,
    ingredient: dict,
) -> list[dict]:
    """
    Search PubChem and retrieve chemical properties.

    Uses the existing PubChemClient methods:
        search_name(name)
        get_properties(cid)
        get_synonyms(cid)

    A CID is retained even if its property lookup fails.
    """

    ingredient_name = ingredient["ingredient_normalized"]

    # A failure here is a search failure and is handled by the caller.
    cids = client.search_name(ingredient_name)
    search_term = ingredient_name

    if not cids and ingredient_name in PUBCHEM_SEARCH_ALIASES:
        search_term = PUBCHEM_SEARCH_ALIASES[ingredient_name]
        cids = client.search_name(search_term)

    candidates = []

    for cid in cids:

        candidate = {
            "ingredient_id": ingredient.get("ingredient_id"),
            "ingredient_raw": ingredient.get("ingredient_raw"),
            "ingredient_normalized": ingredient_name,
            "candidate_name": search_term,
            "cid": cid,
            "source": "pubchem",
            "cas_number": None,
            "molecular_formula": None,
            "molecular_weight": None,
            "iupac_name": None,
            "canonical_smiles": None,
            "isomeric_smiles": None,
            "synonyms": None,
            "verification_status": "unreviewed",
            "property_status": "not_retrieved",
            "property_error": None,
        }

        # Retrieve properties. A failure here does not erase the CID.
        try:
            properties = client.get_properties(cid)

            if properties:
                candidate.update({
                    "molecular_formula": properties.get(
                        "MolecularFormula"
                    ),
                    "molecular_weight": properties.get(
                        "MolecularWeight"
                    ),
                    "iupac_name": properties.get("IUPACName"),
                    "canonical_smiles": properties.get(
                        "ConnectivitySMILES",
                        properties.get("CanonicalSMILES"),
                    ),
                    "isomeric_smiles": properties.get(
                        "SMILES",
                        properties.get("IsomericSMILES"),
                    ),
                    "property_status": "retrieved",
                })
            else:
                candidate["property_status"] = "no_property_record"

        except Exception as exc:
            candidate["property_status"] = "error"
            candidate["property_error"] = str(exc)

            logger.warning(
                "Property lookup failed for PubChem CID %s: %s",
                cid,
                exc,
            )

        # Retrieve synonyms separately so property failures do not
        # prevent synonym retrieval.
        try:
            synonyms = client.get_synonyms(cid)

            candidate["synonyms"] = _json_or_none(synonyms)

        except Exception as exc:
            logger.warning(
                "Synonym lookup failed for PubChem CID %s: %s",
                cid,
                exc,
            )

        candidates.append(candidate)

    return candidates


# ---------------------------------------------------------------------
# Main resolution pipeline
# ---------------------------------------------------------------------

def resolve_ingredients(
    registry: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    Resolve formulation ingredients.

    Search order:
        1. PubChem
        2. Scento only if PubChem successfully returns zero CIDs.

    Returns:
        pubchem_df
        scento_df
        logs_df
    """

    if not isinstance(registry, pd.DataFrame):
        raise TypeError(
            "registry must be a pandas DataFrame, "
            f"not {type(registry).__name__}"
        )

    ingredients = _get_ingredient_records(registry)

    logger.info(
        "Starting resolution for %d unique ingredients.",
        len(ingredients),
    )

    pubchem_client = PubChemClient()

    scento_session = requests.Session()
    scento_session.headers.update({
        "User-Agent": (
            "TemporalOlfactoryForecaster/0.1 "
            "(research prototype)"
        )
    })

    pubchem_candidates = []
    scento_candidates = []
    resolution_logs = []

    for index, ingredient in enumerate(ingredients, start=1):

        ingredient_name = ingredient["ingredient_normalized"]
        ingredient_id = ingredient["ingredient_id"]

        logger.info(
            "[%d/%d] Resolving %s (%s)",
            index,
            len(ingredients),
            ingredient_name,
            ingredient_id,
        )

        current_pubchem_candidates = []
        current_scento_candidates = []

        pubchem_status = "not_searched"
        scento_status = "not_searched"

        pubchem_error = None
        scento_error = None

        # -------------------------------------------------------------
        # 1. PubChem primary search
        # -------------------------------------------------------------

        try:
            current_pubchem_candidates = search_pubchem_material(
                pubchem_client,
                ingredient,
            )

            pubchem_candidates.extend(
                current_pubchem_candidates
            )

            pubchem_status = (
                "candidates_found"
                if current_pubchem_candidates
                else "no_candidates"
            )

        except Exception as exc:
            pubchem_status = "api_error"
            pubchem_error = str(exc)

            logger.exception(
                "PubChem search failed for %s.",
                ingredient_name,
            )

        time.sleep(PUBCHEM_DELAY)

        # -------------------------------------------------------------
        # 2. Scento fallback
        # -------------------------------------------------------------

        if pubchem_status == "no_candidates":

            try:
                current_scento_candidates = search_scento_material(
                    ingredient,
                    scento_session,
                )

                scento_candidates.extend(
                    current_scento_candidates
                )

                scento_status = (
                    "candidates_found"
                    if current_scento_candidates
                    else "no_candidates"
                )

            except Exception as exc:
                scento_status = "api_error"
                scento_error = str(exc)

                logger.exception(
                    "Scento search failed for %s.",
                    ingredient_name,
                )

        elif pubchem_status == "api_error":
            scento_status = "not_attempted_pubchem_error"

        else:
            scento_status = "not_needed"

        # -------------------------------------------------------------
        # 3. Record outcome
        # -------------------------------------------------------------

        resolution_logs.append({
            "ingredient_id": ingredient_id,
            "ingredient_raw": ingredient["ingredient_raw"],
            "ingredient_normalized": ingredient_name,
            "pubchem_status": pubchem_status,
            "pubchem_candidate_count": len(
                current_pubchem_candidates
            ),
            "pubchem_error": pubchem_error,
            "scento_status": scento_status,
            "scento_candidate_count": len(
                current_scento_candidates
            ),
            "scento_error": scento_error,
        })

    # -----------------------------------------------------------------
    # 4. Convert results to DataFrames
    # -----------------------------------------------------------------

    pubchem_df = pd.DataFrame(pubchem_candidates)
    scento_df = pd.DataFrame(scento_candidates)
    logs_df = pd.DataFrame(resolution_logs)

    logger.info("Resolution completed.")
    logger.info("PubChem candidates: %d", len(pubchem_df))
    logger.info("Scento candidates: %d", len(scento_df))

    return pubchem_df, scento_df, logs_df


# ---------------------------------------------------------------------
# Save outputs
# ---------------------------------------------------------------------

def save_resolution_outputs(
    pubchem_df: pd.DataFrame,
    scento_df: pd.DataFrame,
    logs_df: pd.DataFrame,
) -> None:
    """Save resolution results to the configured output files."""

    CANDIDATES_DIR.mkdir(parents=True, exist_ok=True)

    pubchem_df.to_csv(
        CANDIDATES_FILE,
        index=False,
    )

    scento_file = CANDIDATES_DIR / "scento_candidates.csv"

    scento_df.to_csv(
        scento_file,
        index=False,
    )

    logs_df.to_csv(
        SEARCH_LOG_FILE,
        index=False,
    )

    logger.info("Saved PubChem candidates: %s", CANDIDATES_FILE)
    logger.info("Saved Scento candidates: %s", scento_file)
    logger.info("Saved resolution log: %s", SEARCH_LOG_FILE)


# ---------------------------------------------------------------------
# Standalone execution
# ---------------------------------------------------------------------

if __name__ == "__main__":

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
    )

    registry = pd.read_csv(
        REGISTRY_FILE,
        dtype=str,
    ).fillna("")

    pubchem_df, scento_df, logs_df = resolve_ingredients(registry)

    save_resolution_outputs(
        pubchem_df,
        scento_df,
        logs_df,
    )
