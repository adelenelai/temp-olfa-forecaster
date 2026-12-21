"""End-to-end forecast: formula -> evaporation -> headspace -> intensity -> notes.

Uncertainty: three deterministic runs that differ only in the odour
thresholds - central (the lines), every ingredient at its low threshold
(strongest perception, upper band) and every ingredient at its high threshold
(weakest perception, lower band). Vapour pressures stay at their central
values in all three runs, so evaporation and headspace have no band.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .config import DEFAULT_CONFIG, ModelConfig
from .perception import (
    classify_note,
    descriptor_weights,
    intensity,
    note_intensity,
    odour_value,
    time_to_fraction_remaining,
)
from .physics import evaporate, headspace, output_times, weight_pct_to_moles

_DATA = Path(__file__).resolve().parents[2] / "data"
OVERRIDES_FILE = _DATA / "processed" / "identity_overrides.csv"
PROPERTIES_FILE = _DATA / "processed" / "chemical_properties.csv"
CURATED_FILE = _DATA / "curated" / "properties_curated.csv"
AUTO_FILE = _DATA / "processed" / "properties_auto.csv"
PROPERTY_OVERRIDES_FILE = _DATA / "curated" / "property_overrides.csv"


class InputDataError(ValueError):
    """An ingredient cannot be forecast because a pipeline step is missing."""


def load_inputs(
    ingredients: list[str] | None = None,
    overrides_file: str | Path = OVERRIDES_FILE,
    properties_file: str | Path = PROPERTIES_FILE,
    curated_file: str | Path = CURATED_FILE,
    auto_file: str | Path | None = AUTO_FILE,
    property_overrides_file: str | Path | None = PROPERTY_OVERRIDES_FILE,
) -> pd.DataFrame:
    """Model inputs per BOM ingredient name, built from the pipeline outputs.

    Vapour pressure (central / low / high): hand override (property_overrides.csv)
    if present, else the automatic PubChem value (properties_auto.csv, from
    `fetch-properties`) if present, else the curated value. The choice is recorded
    in column vp_source_used. Thresholds and descriptors always come from the
    curated table.

    BOM name -> identity_overrides.csv (must be match_status "verified") -> pubchem_cid
             -> chemical_properties.csv (from `enrich`: MW, SMILES, IUPAC name)
             -> properties_curated.csv, keyed by pubchem_cid (hand-curated vapour
                pressure, odour threshold, descriptors, role, sources, confidence).
    Blends modelled by one compound (Peach Pure) use that compound's CID.

    With `ingredients`, every name is checked and a clear InputDataError lists
    each one that cannot be forecast. Returns a table indexed by BOM name.
    """
    ov = pd.read_csv(overrides_file, dtype=str).fillna("")
    props = pd.read_csv(properties_file, dtype=str).fillna("") if Path(properties_file).exists() else pd.DataFrame(
        columns=["pubchem_cid", "molecular_weight_g_mol", "isomeric_smiles", "iupac_name"])
    cur = pd.read_csv(curated_file, dtype=str).fillna("")

    verified = ov[ov["match_status"].str.strip().str.lower() == "verified"]
    df = (verified[["ingredient_raw", "pubchem_cid"]]
          .merge(props[["pubchem_cid", "molecular_weight_g_mol", "isomeric_smiles", "iupac_name"]]
                 .drop_duplicates("pubchem_cid"), on="pubchem_cid", how="left")
          .merge(cur, on="pubchem_cid", how="left", indicator=True))

    if ingredients is not None:
        problems = []
        status = ov.set_index("ingredient_raw")["match_status"]
        rows = df.set_index("ingredient_raw")
        for name in dict.fromkeys(ingredients):
            if name not in status.index:
                problems.append(f"{name}: not in the sign-off sheet (run ingest and resolve)")
            elif status[name].strip().lower() != "verified":
                problems.append(f"{name}: identity not verified (status '{status[name]}'): review it in "
                                f"identity_overrides.csv and set match_status to 'verified', then run enrich")
            elif not rows.loc[name, "molecular_weight_g_mol"] or pd.isna(rows.loc[name, "molecular_weight_g_mol"]):
                problems.append(f"{name}: no enriched properties for CID {rows.loc[name, 'pubchem_cid']} (run enrich)")
            elif rows.loc[name, "_merge"] != "both":
                problems.append(f"{name}: no row in properties_curated.csv for CID {rows.loc[name, 'pubchem_cid']} "
                                f"(add vapour pressure, threshold and descriptors by hand)")
        if problems:
            raise InputDataError("Cannot forecast these ingredients:\n  " + "\n  ".join(problems)
                                 + "\nPipeline: ingest -> resolve -> review (set verified) -> enrich -> curated properties.")

    df = df[df["_merge"] == "both"].drop(columns="_merge")
    df = df[df["molecular_weight_g_mol"].astype(str) != ""]
    df = df.rename(columns={"molecular_weight_g_mol": "mw_g_mol", "isomeric_smiles": "smiles"})
    num = ["mw_g_mol", "vp_pa_25c", "vp_pa_low", "vp_pa_high", "odt_ppb", "odt_ppb_low", "odt_ppb_high"]
    df[num] = df[num].apply(pd.to_numeric, errors="coerce")
    df = df.set_index("ingredient_raw")
    df["vp_source_used"] = "curated"
    vp = _auto_vapour_pressures(auto_file, property_overrides_file)
    for name, r in vp.iterrows():
        if name in df.index and pd.notna(r["central"]):
            df.loc[name, ["vp_pa_25c", "vp_pa_low", "vp_pa_high"]] = [r["central"], r["low"], r["high"]]
            src = str(r.get("sources", ""))
            df.loc[name, "vp_source_used"] = src if src.startswith("hand override") else f"auto: PubChem ({src})"
    return df


def _auto_vapour_pressures(auto_file, overrides_file) -> pd.DataFrame:
    """Vapour-pressure rows of properties_auto.csv with hand overrides applied on top, indexed by BOM name."""
    from ..properties import apply_overrides

    auto = pd.read_csv(auto_file) if auto_file and Path(auto_file).exists() else pd.DataFrame(
        columns=["ingredient", "property", "central", "low", "high", "sources"])
    auto = apply_overrides(auto, Path(overrides_file)) if overrides_file else auto
    vp = auto[auto["property"] == "vapour_pressure"].copy()
    for c in ("central", "low", "high"):
        vp[c] = pd.to_numeric(vp[c], errors="coerce")
    return vp.set_index("ingredient")


SCENARIOS = ("central", "low threshold", "high threshold")


def scenario_parameters(curated: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """(psat, odt) of shape (3, n_comp): rows = central, all low thresholds, all high thresholds.

    Vapour pressure is central in every row. A missing low/high threshold falls back to central.
    """
    psat = np.tile(curated["vp_pa_25c"].to_numpy(float), (3, 1))
    central = curated["odt_ppb"].to_numpy(float)
    low = curated["odt_ppb_low"].to_numpy(float)
    high = curated["odt_ppb_high"].to_numpy(float)
    odt = np.vstack([central, np.where(np.isfinite(low), low, central), np.where(np.isfinite(high), high, central)])
    return psat, odt


def psat_temperature_factor(cfg: ModelConfig) -> float:
    """Clausius-Clapeyron scaling from the data temperature to cfg.temperature_k."""
    from .config import R

    if cfg.temperature_k == cfg.psat_reference_k:
        return 1.0
    return float(np.exp(-cfg.dh_vap_kj_mol * 1000 / R * (1 / cfg.temperature_k - 1 / cfg.psat_reference_k)))


@dataclass
class ForecastResult:
    mixture_id: str
    ingredients: list[str]
    times_s: np.ndarray
    weight_pct: np.ndarray
    moles: np.ndarray  # (S, T, n)
    remaining_frac: np.ndarray  # (S, T, n)
    x: np.ndarray
    conc_ppb: np.ndarray
    conc_ng_per_l: np.ndarray
    ov: np.ndarray
    intensity: np.ndarray
    vocab: list[str]
    notes: np.ndarray  # (S, T, D)
    curated: pd.DataFrame
    cfg: ModelConfig


def run_mixture(
    mixture_id: str,
    ingredients: list[str],
    weight_pct,
    curated: pd.DataFrame,
    cfg: ModelConfig = DEFAULT_CONFIG,
) -> ForecastResult:
    missing = [i for i in ingredients if i not in curated.index]
    if missing:
        load_inputs(list(ingredients))  # raises InputDataError explaining which pipeline step is missing
        raise KeyError(f"No input data for: {missing}")
    cur = curated.loc[ingredients]
    mw = cur["mw_g_mol"].to_numpy(float)
    w = np.asarray(weight_pct, dtype=float)
    n0 = weight_pct_to_moles(w, mw, cfg.film_load_kg_m2)

    psat, odt = scenario_parameters(cur)
    psat = psat * psat_temperature_factor(cfg)
    times = output_times(cfg)
    moles = evaporate(n0, psat, times, cfg)
    hs = headspace(moles, psat, mw, cfg)
    ov = odour_value(hs["conc_ppb"], odt)
    I = intensity(ov, cfg)
    vocab, W = descriptor_weights([d.split(";") if d else [] for d in cur["descriptors"]], cfg)
    with np.errstate(invalid="ignore", divide="ignore"):
        remaining = np.where(n0 > 0, moles / np.where(n0 > 0, n0, 1.0), 0.0)
    return ForecastResult(
        mixture_id, list(ingredients), times, w, moles, remaining, hs["x"],
        hs["conc_ppb"], hs["conc_ng_per_l"], ov, I, vocab, note_intensity(ov, W, cfg), cur, cfg,
    )


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

def _bands(arr: np.ndarray):
    """arr (3, ...) -> central, low, high: min and max over the three threshold scenarios."""
    return arr[0], arr.min(axis=0), arr.max(axis=0)


def timeseries_table(res: ForecastResult) -> pd.DataFrame:
    c_i, lo_i, hi_i = _bands(res.intensity)
    rows = []
    for k, ing in enumerate(res.ingredients):
        rows.append(pd.DataFrame({
            "mixture_id": res.mixture_id,
            "time_s": res.times_s,
            "time_h": res.times_s / 3600,
            "ingredient": ing,
            "mass_remaining_frac": res.remaining_frac[0, :, k],
            "mole_fraction": res.x[0, :, k],
            "headspace_ppb": res.conc_ppb[0, :, k],
            "headspace_ng_per_l": res.conc_ng_per_l[0, :, k],
            "odour_value": res.ov[0, :, k],
            "intensity": c_i[:, k],
            "intensity_low": lo_i[:, k],
            "intensity_high": hi_i[:, k],
        }))
    return pd.concat(rows, ignore_index=True)


def notes_table(res: ForecastResult) -> pd.DataFrame:
    c, lo, hi = _bands(res.notes)
    total = c.sum(axis=1, keepdims=True)
    share = np.divide(c, total, out=np.zeros_like(c), where=total > 0)
    rows = []
    for d, name in enumerate(res.vocab):
        rows.append(pd.DataFrame({
            "mixture_id": res.mixture_id, "time_s": res.times_s, "time_h": res.times_s / 3600,
            "descriptor": name, "intensity": c[:, d], "intensity_low": lo[:, d],
            "intensity_high": hi[:, d], "share": share[:, d],
        }))
    return pd.concat(rows, ignore_index=True)


def ingredient_summary(res: ForecastResult) -> pd.DataFrame:
    cfg = res.cfg
    x0 = res.x[0, 0, :]
    rows = []
    for k, ing in enumerate(res.ingredients):
        t50 = time_to_fraction_remaining(res.times_s, res.remaining_frac[0, :, k])  # same in all scenarios
        perceived = np.nonzero(res.ov[0, :, k] >= cfg.perception_ov_cutoff)[0]
        last_perceived = res.times_s[perceived[-1]] if len(perceived) else np.nan
        cur = res.curated.loc[ing]
        rows.append({
            "mixture_id": res.mixture_id,
            "ingredient": ing,
            "identity": cur.identity_name,
            "role": cur.role,
            "weight_pct": res.weight_pct[k],
            "initial_mole_fraction": x0[k],
            "t50_mass_h": t50 / 3600,  # inf = beyond horizon
            "t50_beyond_horizon": bool(np.isinf(t50)),
            "note_class": classify_note(t50, cfg) if cur.role != "solvent" else "solvent",
            "initial_odour_value": res.ov[0, 0, k],
            "peak_intensity": res.intensity[0, :, k].max(),
            "last_perceived_h": (last_perceived / 3600) if np.isfinite(last_perceived) else np.nan,
            "perceived_at_end": bool(res.ov[0, -1, k] >= cfg.perception_ov_cutoff),
            "vp_confidence": cur.vp_confidence,
            "odt_confidence": cur.odt_confidence,
        })
    return pd.DataFrame(rows)


def notes_summary(res: ForecastResult, top_n: int = 3) -> pd.DataFrame:
    rows = []
    c, lo, hi = _bands(res.notes)
    for t in res.cfg.summary_times_s:
        j = int(np.argmin(np.abs(res.times_s - t)))
        order = np.argsort(-c[j])[:top_n]
        for rank, d in enumerate(order, start=1):
            rows.append({
                "mixture_id": res.mixture_id, "time_h": round(res.times_s[j] / 3600, 3), "rank": rank,
                "descriptor": res.vocab[d], "intensity": c[j, d],
                "intensity_low": lo[j, d], "intensity_high": hi[j, d],
            })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Main-view summaries: overall strength and dominant notes
# ---------------------------------------------------------------------------

def overall_intensity(res: ForecastResult) -> np.ndarray:
    """Overall perceived strength per run and time, shape (S, T).

    Defined as the intensity of the strongest single ingredient (max rule).
    Mixture perception is usually hypo-additive - a blend smells weaker than
    the sum of its parts and close to its strongest component - so the max is
    the simplest defensible choice; the sum would overstate it.
    """
    return res.intensity.max(axis=-1)


def dominant_note_segments(
    res: ForecastResult,
    rank: int = 0,
    min_intensity: float = 0.5,
) -> list[tuple[float, float, str]]:
    """Runs of constant rank-th strongest note in the central run.

    Returns (t_start_s, t_end_s, descriptor) for the output grid excluding t=0.
    Segment edges sit at geometric midpoints between grid times. Where that
    note's intensity is below `min_intensity`, the label is "none perceived".
    """
    t = res.times_s[1:]
    notes = res.notes[0, 1:, :]
    order = np.argsort(-notes, axis=1)[:, rank]
    strength = notes[np.arange(len(t)), order]
    labels = [res.vocab[d] if s >= min_intensity else "none perceived" for d, s in zip(order, strength)]
    edges = np.concatenate(([t[0]], np.sqrt(t[:-1] * t[1:]), [t[-1]]))
    segments: list[tuple[float, float, str]] = []
    for j, lab in enumerate(labels):
        if segments and segments[-1][2] == lab:
            segments[-1] = (segments[-1][0], float(edges[j + 1]), lab)
        else:
            segments.append((float(edges[j]), float(edges[j + 1]), lab))
    return segments


def dose_response_points(res: ForecastResult, t_s: float) -> pd.DataFrame:
    """Where each odorant sits on the dose-response curve at time t_s.

    Returns one row per ingredient with a threshold: odour value and intensity
    of the central run, plus the odour value at the high and low threshold
    (low and high end of the range). Solvents (no threshold) are left out.
    """
    j = int(np.argmin(np.abs(res.times_s - t_s)))
    _, lo, hi = _bands(res.ov[:, j, :])
    rows = []
    for k, ing in enumerate(res.ingredients):
        odt = res.curated.loc[ing, "odt_ppb"]
        if res.curated.loc[ing, "role"] == "solvent" or not np.isfinite(odt):
            continue
        rows.append({
            "ingredient": ing,
            "time_s": float(res.times_s[j]),
            "odour_value": float(res.ov[0, j, k]),
            "odour_value_low": float(lo[k]),
            "odour_value_high": float(hi[k]),
            "intensity": float(res.intensity[0, j, k]),
        })
    return pd.DataFrame(rows)
