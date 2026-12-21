
from __future__ import annotations

import argparse
import logging
from pathlib import Path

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

def _paths(args) -> dict:
    """Pipeline file locations; --workdir puts all of them in one separate folder (e.g. for a demo BOM)."""
    names = {"formulas": config.FORMULAS_FILE, "registry": config.REGISTRY_FILE,
             "overrides": config.OVERRIDES_FILE, "validation": config.VALIDATION_FILE,
             "candidates_dir": config.CANDIDATES_DIR}
    workdir = getattr(args, "workdir", None)
    if not workdir:
        return names
    w = Path(workdir)
    w.mkdir(parents=True, exist_ok=True)
    return {k: (w if k == "candidates_dir" else w / v.name) for k, v in names.items()}


def cmd_ingest(args):
    paths = _paths(args)
    formulas = load_formulas(args.input)
    report = validate_formulas(formulas, tolerance=args.tolerance)
    formulas.to_csv(paths["formulas"], index=False)
    registry = build_registry(formulas)
    registry.to_csv(paths["registry"], index=False)
    create_override_template(registry, paths["overrides"])
    save_validation_report(report, paths["validation"])

    print(f"Saved {len(formulas)} formula rows.")
    print(f"Saved {len(registry)} unique ingredients ({int((formulas['input_type'] == 'cas').sum())} rows given as CAS).")
    print(f"Validation valid: {report['is_valid']}")
    print(f"Mixture totals: {report['mixture_totals_weight_pct']}")
    if report["issues"]:
        print(f"Validation issues: {report['issues']}")


# ---------------------------------------------------------------------
# Identity resolution
# ---------------------------------------------------------------------

def cmd_resolve(args):
    from .resolution import suggest_specificity

    paths = _paths(args)
    if not paths["registry"].exists():
        raise FileNotFoundError(f"Ingredient registry not found: {paths['registry']}. Run ingest first.")
    registry = pd.read_csv(paths["registry"], dtype=str).fillna("")
    pubchem_df, scento_df, logs_df = resolve_ingredients(registry)
    save_resolution_outputs(pubchem_df, scento_df, logs_df, paths["candidates_dir"])
    n = suggest_specificity(paths["overrides"], pubchem_df)

    print("\nIdentity resolution completed.")
    print(f"Ingredients processed: {len(logs_df)}")
    print(f"PubChem candidates: {len(pubchem_df)}")
    print(f"Scento candidates: {len(scento_df)}")
    print(f"Specificity suggestions written to the sign-off sheet: {n}")
    print(f"Outputs in: {paths['candidates_dir']}")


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
# ONE-OFF migration (case study only): seed sign-off sheet from curated table
# Not part of the regular pipeline; new formulas use resolve + human review.
# ---------------------------------------------------------------------

def cmd_migrate_curated_identities(args):
    from .migrate_curated_identities import run_prefill
    from .resolution import load_aliases

    out = run_prefill(config.OVERRIDES_FILE, config.CURATED_FILE, config.CANDIDATES_FILE, load_aliases())
    pd.set_option("display.width", 200)
    pd.set_option("display.max_colwidth", 90)
    print(out[["ingredient_raw", "pubchem_cid", "match_status", "ai_check"]].to_string(index=False))
    print(f"\nWritten: {config.OVERRIDES_FILE}")
    print('Review each row; set match_status to "verified" (and reviewed_by to your name) to accept it.')


# ---------------------------------------------------------------------
# Automated property retrieval (the model uses its vapour pressures where present)
# ---------------------------------------------------------------------

def cmd_fetch_properties(args):
    from .properties import (apply_overrides, build_evidence, compare, rdkit_checks,
                             select_properties)
    from .property_report import write_report

    ov = pd.read_csv(config.OVERRIDES_FILE, dtype=str).fillna("")
    ov = ov[ov["match_status"].str.lower() == "verified"]
    props = pd.read_csv(config.PROPERTIES_FILE, dtype=str).fillna("")
    ids = ov[["ingredient_raw", "pubchem_cid", "identity_specificity"]].merge(
        props[["pubchem_cid", "molecular_weight_g_mol", "isomeric_smiles"]].drop_duplicates("pubchem_cid"),
        on="pubchem_cid", how="inner").rename(columns={"molecular_weight_g_mol": "mw_g_mol", "isomeric_smiles": "smiles"})
    if len(ids) < len(ov):
        print("Not enriched yet (run enrich):", sorted(set(ov["ingredient_raw"]) - set(ids["ingredient_raw"])))

    evidence = build_evidence(ids, config.PUGVIEW_CACHE_DIR, refresh=args.refresh)
    evidence.to_csv(config.EVIDENCE_FILE, index=False)
    auto = apply_overrides(select_properties(evidence, ids), config.PROPERTY_OVERRIDES_FILE)
    auto.to_csv(config.AUTO_PROPERTIES_FILE, index=False)
    checks = rdkit_checks(ids, auto)
    curated = pd.read_csv(config.CURATED_FILE, dtype=str).fillna("")
    comp = compare(ids, auto, curated, checks)
    comp.to_csv(config.COMPARISON_FILE, index=False)
    write_report(comp, evidence, config.COMPARISON_DOC)

    print(f"Evidence rows: {len(evidence)} ({int(evidence['parse_ok'].fillna(False).sum())} parsed)")
    print(f"Written: {config.EVIDENCE_FILE}, {config.AUTO_PROPERTIES_FILE}, {config.COMPARISON_FILE}, {config.COMPARISON_DOC}")


# ---------------------------------------------------------------------
# Forecast (evaporation -> headspace -> intensity -> notes)
# ---------------------------------------------------------------------

def cmd_forecast(args):
    from pathlib import Path

    from .model.config import ModelConfig
    from .model.forecast import (
        ingredient_summary,
        load_inputs,
        notes_summary,
        notes_table,
        run_mixture,
        timeseries_table,
    )
    from .model.plots import plot_dose_response, plot_headspace, plot_intensity, plot_notes

    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg = ModelConfig(psychophysics=args.psychophysics)
    formulas = load_formulas(args.input)
    curated = load_inputs(sorted(formulas["ingredient_normalized"].unique()), curated_file=args.curated)

    series, notes, summaries, note_sums = [], [], [], []
    for mixture_id, group in formulas.groupby("mixture_id", sort=True):
        res = run_mixture(
            mixture_id,
            group["ingredient_normalized"].tolist(),
            group["weight_pct"].to_numpy(),
            curated,
            cfg,
        )
        slug = str(mixture_id).lower().replace(" ", "_")
        plot_headspace(res, out_dir / f"{slug}_headspace.png")
        plot_intensity(res, out_dir / f"{slug}_intensity.png")
        plot_notes(res, out_dir / f"{slug}_notes.png")
        plot_dose_response(res, out_dir / f"{slug}_dose_response.png")
        series.append(timeseries_table(res))
        notes.append(notes_table(res))
        summaries.append(ingredient_summary(res))
        note_sums.append(notes_summary(res))

    pd.concat(series).to_csv(out_dir / "forecast_timeseries.csv", index=False)
    pd.concat(notes).to_csv(out_dir / "forecast_notes.csv", index=False)
    summary = pd.concat(summaries)
    summary.to_csv(out_dir / "forecast_ingredient_summary.csv", index=False)
    ns = pd.concat(note_sums)
    ns.to_csv(out_dir / "forecast_notes_summary.csv", index=False)

    pd.set_option("display.width", 200)
    print(summary[["mixture_id", "ingredient", "initial_mole_fraction", "t50_mass_h",
                   "initial_odour_value", "last_perceived_h"]].round(3).to_string(index=False))
    print()
    print(ns.round(2).to_string(index=False))
    print(f"\nOutputs written to {out_dir}")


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
        default=str(config.RAW_DIR / "Lead DS - Technical Case Study - Data.xlsx"),
        help="Path to the formulation Excel workbook (default: the case-study workbook in data/raw).",
    )

    ingest_parser.add_argument(
        "--tolerance",
        type=float,
        default=0.01,
        help="Allowed deviation from 100 percent formulation weight.",
    )

    ingest_parser.add_argument("--workdir", help="Write all ingest outputs to this folder instead of data/processed.")
    ingest_parser.set_defaults(func=cmd_ingest)

    # Resolve command
    resolve_parser = subparsers.add_parser(
        "resolve",
        help="Search PubChem and Scento for ingredient candidates.",
    )

    resolve_parser.add_argument("--workdir", help="Read the registry from, and write all outputs to, this folder.")
    resolve_parser.set_defaults(func=cmd_resolve)

    # Enrich command
    enrich_parser = subparsers.add_parser(
        "enrich",
        help="Retrieve properties for manually verified PubChem CIDs.",
    )

    enrich_parser.set_defaults(func=cmd_enrich)

    # Fetch properties command (evidence + comparison only)
    fetch_parser = subparsers.add_parser(
        "fetch-properties",
        help="Fetch vapour pressure, odour threshold and odour text from PubChem PUG-View for verified "
             "identities; write evidence, auto-selected values and a comparison with the curated table. "
             "The forecast uses the auto vapour pressures where present.",
    )
    fetch_parser.add_argument("--refresh", action="store_true", help="Ignore the local cache and re-download.")
    fetch_parser.set_defaults(func=cmd_fetch_properties)

    # ONE-OFF migration command (case study only; not part of the regular pipeline)
    migrate_parser = subparsers.add_parser(
        "migrate-curated-identities",
        help=('ONE-OFF (case study only): seed identity_overrides.csv from the hand-curated table as '
              '"ai_suggested". Not part of the regular pipeline; new formulas use resolve + review.'),
    )

    migrate_parser.set_defaults(func=cmd_migrate_curated_identities)

    # Forecast command
    forecast_parser = subparsers.add_parser(
        "forecast",
        help="Run the temporal odour forecast for every mixture.",
    )
    forecast_parser.add_argument(
        "--input",
        default=str(config.RAW_DIR / "Lead DS - Technical Case Study - Data.xlsx"),
        help="Path to the formulation Excel workbook.",
    )
    forecast_parser.add_argument(
        "--curated",
        default=str(config.CURATED_FILE),
        help="Hand-curated property table keyed by pubchem_cid (vapour pressure, threshold, descriptors).",
    )
    forecast_parser.add_argument("--output", default=str(config.PROJECT_ROOT / "outputs"))
    forecast_parser.add_argument("--psychophysics", choices=["hill", "stevens"], default="hill",
                                 help="Hill is the fixed default; Stevens kept for sensitivity checks only.")
    forecast_parser.set_defaults(func=cmd_forecast)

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
