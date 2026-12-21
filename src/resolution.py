
from __future__ import annotations

import json
import logging
import re
import time
from pathlib import Path
from urllib.parse import quote, urlparse

import pandas as pd
import requests

from .config import (
    ALIASES_FILE,
    GRADE_WORDS,
    REGISTRY_FILE,
    CANDIDATES_FILE,
    CANDIDATES_DIR,
    SEARCH_LOG_FILE,
)
from .cas import NO_SINGLE_IDENTITY_NOTE, NOT_FOUND_NOTE, INVALID_CAS_NOTE, cas_checksum_ok, structure_specificity
from .pubchem import PubChemClient


logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------

SCENTO_BASE_URL = "https://www.scento.com/api/perfume/v1"
SCENTO_TIMEOUT = 20
SCENTO_DELAY = 0.5

PUBCHEM_DELAY = 0.3

# Rules-based identity resolution (no AI). PubChem is searched in this
# order, stopping at the first route that returns a CID:
#   1. "exact"     the BOM name as written
#   2. "cleaned"   grade words (config.GRADE_WORDS) removed, spacing and
#                  punctuation normalised
#   3. "alias_cas" / "alias_name"  hand-written trade-name table
#                  (data/reference/aliases.csv), CAS first
# An alias row of kind "blend" means there is no single identity: PubChem is
# not searched and the Scento fallback is used. All results stay
# "unreviewed" candidates for human sign-off.
#
# CAS input (BOM cell is a CAS number, see src/cas.py): one route, "cas".
# An invalid checksum is not searched. Every CID PubChem returns for the CAS
# is kept as a candidate, with its structure graded exact_isomer /
# unspecified / mixture. No Scento fallback for CAS input.


def clean_name(name: str, grade_words=GRADE_WORDS) -> str:
    """Lower-case search name with grade words and stray punctuation removed."""
    text = re.sub(r"[^A-Za-z0-9,'()+\- ]+", " ", str(name)).upper()
    words = [w for w in text.split() if w not in set(grade_words)]
    return " ".join(words).lower()


def load_aliases(path: str | Path = ALIASES_FILE) -> dict[str, dict]:
    """trade name (upper case) -> {search_name, cas, kind, note, source}."""
    path = Path(path)
    if not path.exists():
        return {}
    df = pd.read_csv(path, dtype=str).fillna("")
    return {
        row["trade_name"].strip().upper(): {k: row[k].strip() for k in df.columns if k != "trade_name"}
        for _, row in df.iterrows()
    }


def search_routes(name: str, aliases: dict[str, dict]) -> list[tuple[str, str]]:
    """Ordered (route, search_term) pairs to try for one BOM name."""
    routes = [("exact", name)]
    cleaned = clean_name(name)
    if cleaned and cleaned != name.strip().lower():
        routes.append(("cleaned", cleaned))
    alias = aliases.get(name.strip().upper())
    if alias:
        if alias.get("cas"):
            routes.append(("alias_cas", alias["cas"]))
        if alias.get("search_name"):
            routes.append(("alias_name", alias["search_name"]))
    return routes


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
    aliases: dict[str, dict] | None = None,
) -> tuple[list[dict], str, str]:
    """
    Search PubChem and retrieve chemical properties.

    Uses the existing PubChemClient methods:
        search_name(name)
        get_properties(cid)
        get_synonyms(cid)

    A CID is retained even if its property lookup fails.
    Returns (candidates, route, search_term); route is "none" if no route
    found a CID and "blend_no_single_identity" for alias rows of kind blend.
    """

    ingredient_name = ingredient["ingredient_normalized"]
    aliases = aliases if aliases is not None else {}
    cas = str(ingredient.get("cas_number") or "").strip()

    alias = aliases.get(ingredient_name.upper(), {})
    if not cas and alias.get("kind") == "blend":
        return [], "blend_no_single_identity", ""

    # A failure here is a search failure and is handled by the caller.
    cids, route, search_term = [], "none", ""
    if cas:
        if not cas_checksum_ok(cas):
            return [], "cas_invalid_not_searched", cas
        cids = client.search_name(cas)  # all CIDs are kept
        route, search_term = ("cas" if cids else "cas_not_found"), cas
    else:
        for route_name, term in search_routes(ingredient_name, aliases):
            cids = client.search_name(term)
            if cids:
                route, search_term = route_name, term
                break

    # --- PLACEHOLDER: AI-assisted resolution via the Anthropic API (not implemented) ---
    # Where: here, only when every rules-based route above found no CID.
    # Input: the raw BOM name plus any near-misses (Scento hits, PubChem
    #   synonyms of partial matches) so the model reasons from evidence.
    # Call: the Anthropic Messages API through the `anthropic` Python SDK,
    #   model id read from config (not hard-coded), API key from the
    #   ANTHROPIC_API_KEY environment variable. Ask for structured output
    #   (a tool / JSON schema) with: proposed chemical name, CAS number,
    #   single molecule vs blend (main components if a blend), alternatives,
    #   a short reason, and a confidence level.
    # Verify: look up every proposal in PubChem (CAS / name -> CID) and check
    #   that the name or a synonym matches; discard anything PubChem cannot
    #   confirm.
    # Output: write survivors here as candidates with route="ai", and to
    #   identity_overrides.csv as match_status="ai_suggested" for human
    #   sign-off. Never mark anything "verified" automatically.
    # Provenance: log prompt, response and model id per call, and cache the
    #   results (keyed on name + model id) so re-runs are reproducible.
    # --- end placeholder ---

    candidates = []

    for cid in cids:

        candidate = {
            "ingredient_id": ingredient.get("ingredient_id"),
            "ingredient_raw": ingredient.get("ingredient_raw"),
            "ingredient_normalized": ingredient_name,
            "candidate_name": search_term,
            "search_route": route,
            "cid": cid,
            "source": "pubchem",
            "cas_number": cas or None,
            "structure_specificity": "",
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
                candidate["structure_specificity"] = structure_specificity(candidate["isomeric_smiles"])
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

    if route == "cas" and not any(c["structure_specificity"] in ("exact_isomer", "unspecified") for c in candidates):
        route = "cas_no_single_identity"

    return candidates, route, search_term


ROUTE_NOTES = {
    "cas_invalid_not_searched": INVALID_CAS_NOTE,
    "cas_not_found": NOT_FOUND_NOTE,
    "cas_no_single_identity": NO_SINGLE_IDENTITY_NOTE,
    "blend_no_single_identity": NO_SINGLE_IDENTITY_NOTE,
}


def suggest_specificity(overrides_file: str | Path, candidates: pd.DataFrame) -> int:
    """Write identity_specificity_suggested into the sign-off sheet (a suggestion only).

    Uses the structure grade of each ingredient's PubChem candidates; if
    candidates disagree, the suggestion lists them. Never changes match_status.
    Returns the number of rows given a suggestion.
    """
    path = Path(overrides_file)
    if not path.exists() or candidates.empty or "structure_specificity" not in candidates:
        return 0
    ov = pd.read_csv(path, dtype=str).fillna("")
    grades = (candidates[candidates["structure_specificity"].fillna("") != ""]
              .groupby("ingredient_raw")["structure_specificity"]
              .agg(lambda s: " / ".join(sorted(set(s)))))
    if "identity_specificity_suggested" not in ov:
        ov["identity_specificity_suggested"] = ""
    hit = ov["ingredient_raw"].isin(grades.index)
    ov.loc[hit, "identity_specificity_suggested"] = ov.loc[hit, "ingredient_raw"].map(grades)
    ov.to_csv(path, index=False)
    return int(hit.sum())


# ---------------------------------------------------------------------
# Main resolution pipeline
# ---------------------------------------------------------------------

def resolve_ingredients(
    registry: pd.DataFrame,
    pubchem_client: PubChemClient | None = None,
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

    pubchem_client = pubchem_client or PubChemClient()
    aliases = load_aliases()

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
        pubchem_route = ""
        pubchem_term = ""

        # -------------------------------------------------------------
        # 1. PubChem primary search
        # -------------------------------------------------------------

        try:
            current_pubchem_candidates, pubchem_route, pubchem_term = search_pubchem_material(
                pubchem_client,
                ingredient,
                aliases,
            )

            pubchem_candidates.extend(
                current_pubchem_candidates
            )

            pubchem_status = (
                "candidates_found"
                if current_pubchem_candidates
                else "not_searched_invalid_cas"
                if pubchem_route == "cas_invalid_not_searched"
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

        if pubchem_route.startswith("cas"):
            scento_status = "not_applicable_cas_input"

        elif pubchem_status == "no_candidates":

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
            "pubchem_route": pubchem_route,
            "pubchem_search_term": pubchem_term,
            "pubchem_candidate_count": len(
                current_pubchem_candidates
            ),
            "pubchem_error": pubchem_error,
            "review_note": ROUTE_NOTES.get(pubchem_route, ""),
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
    out_dir: str | Path | None = None,
) -> None:
    """Save resolution results to the configured output files (or to out_dir)."""

    folder = Path(out_dir) if out_dir else CANDIDATES_DIR
    folder.mkdir(parents=True, exist_ok=True)
    candidates_file = folder / CANDIDATES_FILE.name
    scento_file = folder / "scento_candidates.csv"
    log_file = folder / SEARCH_LOG_FILE.name

    pubchem_df.to_csv(candidates_file, index=False)
    scento_df.to_csv(scento_file, index=False)
    logs_df.to_csv(log_file, index=False)

    logger.info("Saved PubChem candidates: %s", candidates_file)
    logger.info("Saved Scento candidates: %s", scento_file)
    logger.info("Saved resolution log: %s", log_file)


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
