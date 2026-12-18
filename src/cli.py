from __future__ import annotations

import argparse
import pandas as pd

from . import config
from .ingestion import load_formulas, validate_formulas, save_validation_report
from .registry import build_registry, create_override_template
from .resolution import resolve_ingredients
from .enrichment import enrich_verified


def cmd_ingest(args):
    formulas = load_formulas(args.input)
    report = validate_formulas(formulas, tolerance=args.tolerance)

    formulas.to_csv(config.FORMULAS_FILE, index=False)
    registry = build_registry(formulas)
    registry.to_csv(config.REGISTRY_FILE, index=False)
    create_override_template(registry, config.OVERRIDES_FILE)
    save_validation_report(report, config.VALIDATION_FILE)

    print(f"Saved {len(formulas)} formula rows to {config.FORMULAS_FILE}")
    print(f"Saved {len(registry)} unique ingredients to {config.REGISTRY_FILE}")
    print(f"Validation valid: {report['is_valid']}")
    print(f"Mixture totals: {report['mixture_totals_weight_pct']}")
    if report["issues"]:
        print(f"Validation issues: {report['issues']}")


def cmd_resolve(args):
    registry = pd.read_csv(config.REGISTRY_FILE, dtype=str).fillna("")
    candidates, logs = resolve_ingredients(registry)
    candidates.to_csv(config.CANDIDATES_FILE, index=False)
    logs.to_csv(config.SEARCH_LOG_FILE, index=False)
    print(f"Saved {len(candidates)} candidate records to {config.CANDIDATES_FILE}")
    print(f"Search log: {config.SEARCH_LOG_FILE}")


def cmd_enrich(args):
    overrides = pd.read_csv(config.OVERRIDES_FILE, dtype=str).fillna("")
    properties, logs = enrich_verified(overrides)
    properties.to_csv(config.PROPERTIES_FILE, index=False)
    logs.to_csv(config.ENRICHMENT_LOG_FILE, index=False)
    print(f"Saved {len(properties)} property records to {config.PROPERTIES_FILE}")
    print(f"Enrichment log: {config.ENRICHMENT_LOG_FILE}")


def main():
    parser = argparse.ArgumentParser(
        description="Chemical identity resolution and PubChem enrichment MVP"
    )
    sub = parser.add_subparsers(required=True)

    ingest = sub.add_parser("ingest", help="Read and validate formula workbook")
    ingest.add_argument("--input", required=True)
    ingest.add_argument("--tolerance", type=float, default=0.01)
    ingest.set_defaults(func=cmd_ingest)

    resolve = sub.add_parser("resolve", help="Search PubChem candidate identities")
    resolve.set_defaults(func=cmd_resolve)

    enrich = sub.add_parser("enrich", help="Retrieve properties for verified CIDs")
    enrich.set_defaults(func=cmd_enrich)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
