
from __future__ import annotations

import argparse
import logging

import pandas as pd

from . import config

from .ingestion import (
    load_formulas,
    validate_formulas,
    save_validation_report,
)

from .registry import (
    build_registry,
    create_override_template,
)

from .resolution import (
    resolve_ingredients,
    save_resolution_outputs,
)

from .enrichment import enrich_verified


logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------
# Ingestion
# ---------------------------------------------------------------------

def cmd_ingest(args):

    formulas = load_formulas(args.input)

    report = validate_formulas(
        formulas,
        tolerance=args.tolerance,
    )

    formulas.to_csv(
        config.FORMULAS_FILE,
        index=False,
    )

    registry = build_registry(formulas)

    registry.to_csv(
        config.REGISTRY_FILE,
        index=False,
    )

    create_override_template(
        registry,
        config.OVERRIDES_FILE,
    )

    save_validation_report(
        report,
        config.VALIDATION_FILE,
    )

    print(f"Saved {len(formulas)} formula rows.")
    print(f"Saved {len(registry)} unique ingredients.")
    print(f"Validation valid: {report['is_valid']}")
    print(f"Mixture totals: {report['mixture_totals_weight_pct']}")

    if report["issues"]:
        print(f"Validation issues: {report['issues']}")


# ---------------------------------------------------------------------
# Identity resolution
# ---------------------------------------------------------------------

def cmd_resolve(args):

    if not config.REGISTRY_FILE.exists():
        raise FileNotFoundError(
            f"Ingredient registry not found: {config.REGISTRY_FILE}. "
            "Run ingest first."
        )

    registry = pd.read_csv(
        config.REGISTRY_FILE,
        dtype=str,
    ).fillna("")

    pubchem_df, scento_df, logs_df = resolve_ingredients(registry)

    save_resolution_outputs(
        pubchem_df,
        scento_df,
        logs_df,
    )

    print("\nIdentity resolution completed.")
    print(f"Ingredients processed: {len(logs_df)}")
    print(f"PubChem candidates: {len(pubchem_df)}")
    print(f"Scento candidates: {len(scento_df)}")

    print(f"\nPubChem candidates: {config.CANDIDATES_FILE}")
    print(
        "Scento candidates: "
        f"{config.CANDIDATES_DIR / 'scento_candidates.csv'}"
    )
    print(f"Resolution log: {config.SEARCH_LOG_FILE}")


# ---------------------------------------------------------------------
# Chemical property enrichment
# ---------------------------------------------------------------------

def cmd_enrich(args):

    if not config.OVERRIDES_FILE.exists():
        raise FileNotFoundError(
            f"Identity overrides file not found: {config.OVERRIDES_FILE}. "
            "Run ingest first."
        )

    overrides = pd.read_csv(
        config.OVERRIDES_FILE,
        dtype=str,
    ).fillna("")

    properties, logs = enrich_verified(overrides)

    properties.to_csv(
        config.PROPERTIES_FILE,
        index=False,
    )

    logs.to_csv(
        config.ENRICHMENT_LOG_FILE,
        index=False,
    )

    print("\nChemical enrichment completed.")
    print(f"Property records: {len(properties)}")
    print(f"Enrichment log: {config.ENRICHMENT_LOG_FILE}")


# ---------------------------------------------------------------------
# CLI setup
# ---------------------------------------------------------------------

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Fragrance ingredient ingestion, identity resolution "
            "and chemical property enrichment."
        )
    )

    subparsers = parser.add_subparsers(
        dest="command",
        required=True,
    )

    # Ingest command
    ingest_parser = subparsers.add_parser(
        "ingest",
        help="Read and validate the formulation workbook.",
    )

    ingest_parser.add_argument(
        "--input",
        required=True,
        help="Path to the formulation Excel workbook.",
    )

    ingest_parser.add_argument(
        "--tolerance",
        type=float,
        default=0.01,
        help="Allowed deviation from 100 percent formulation weight.",
    )

    ingest_parser.set_defaults(func=cmd_ingest)

    # Resolve command
    resolve_parser = subparsers.add_parser(
        "resolve",
        help="Search PubChem and Scento for ingredient candidates.",
    )

    resolve_parser.set_defaults(func=cmd_resolve)

    # Enrich command
    enrich_parser = subparsers.add_parser(
        "enrich",
        help="Retrieve properties for manually verified PubChem CIDs.",
    )

    enrich_parser.set_defaults(func=cmd_enrich)

    args = parser.parse_args()

    args.func(args)


# ---------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------

if __name__ == "__main__":

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
    )

    main()
