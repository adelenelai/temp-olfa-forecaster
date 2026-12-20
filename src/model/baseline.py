"""Baseline model: the simplest defensible version, for comparison with the full model.

Same curated data (central values only), same dose, temperature and output
grid as the full model, so differences come from the model alone.

1. Evaporation: each ingredient decays on its own, first order,
       n_i(t) = n_i0 * exp(-k_i t),   k_i = k_mt * Psat_i / (R T N0)
   N0 = total moles initially in the film. This k_i makes the initial loss rate
   of every ingredient identical to the full model's (k_mt x_i Psat_i / RT at
   t = 0), so the two models start together. After that the baseline ignores
   that the mixture changes: no ingredient speeds up when others (e.g. the DPG
   solvent) leave, and nothing dries out completely in finite time.
2. Headspace: p_i = (n_i(t) / N0) * Psat_i, i.e. Raoult's law with the
   *initial* total moles as denominator (consistent with step 1).
3. Perception: I = log10(OV) for OV > 1, else 0 (Fechner's law, no parameters).
4. Notes: each ingredient counts only for its first (main) descriptor. The
   dominant note is the main descriptor of the strongest ingredient; the
   runner-up is the next distinct note in the ranking.
5. No uncertainty: one central run.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .config import DEFAULT_CONFIG, P_ATM, R, ModelConfig
from .forecast import psat_temperature_factor
from .physics import output_times, weight_pct_to_moles

NONE_LABEL = "none perceived"


@dataclass
class BaselineResult:
    mixture_id: str
    ingredients: list[str]
    main_note: list[str]  # first descriptor ("" for solvents)
    times_s: np.ndarray
    moles: np.ndarray  # (T, n)
    conc_ppb: np.ndarray  # (T, n)
    ov: np.ndarray  # (T, n)
    intensity: np.ndarray  # (T, n)
    cfg: ModelConfig


def fechner_intensity(ov) -> np.ndarray:
    """I = log10(OV) above threshold (OV > 1), 0 otherwise."""
    ov = np.asarray(ov, dtype=float)
    with np.errstate(divide="ignore"):
        return np.where(ov > 1.0, np.log10(np.where(ov > 1.0, ov, 1.0)), 0.0)


def run_baseline(
    mixture_id: str,
    ingredients: list[str],
    weight_pct,
    curated: pd.DataFrame,
    cfg: ModelConfig = DEFAULT_CONFIG,
) -> BaselineResult:
    cur = curated.loc[list(ingredients)]
    mw = cur["mw_g_mol"].to_numpy(float)
    psat = cur["vp_pa_25c"].to_numpy(float) * psat_temperature_factor(cfg)
    odt = cur["odt_ppb"].to_numpy(float)

    n0 = weight_pct_to_moles(np.asarray(weight_pct, float), mw, cfg.film_load_kg_m2)
    N0 = n0.sum()
    t = output_times(cfg)
    rt = R * cfg.temperature_k
    k = cfg.mass_transfer_coeff_m_s * psat / (rt * N0) if N0 > 0 else np.zeros_like(psat)
    moles = n0[None, :] * np.exp(-k[None, :] * t[:, None])

    p = (moles / N0 if N0 > 0 else moles * 0) * psat[None, :] * cfg.nose_dilution
    conc_ppb = p / P_ATM * 1e9
    valid = np.isfinite(odt) & (odt > 0)
    ov = np.where(valid[None, :], conc_ppb / np.where(valid, odt, 1.0)[None, :], 0.0)
    main = [d.split(";")[0] if isinstance(d, str) and d else "" for d in cur["descriptors"]]
    return BaselineResult(mixture_id, list(ingredients), main, t, moles, conc_ppb, ov, fechner_intensity(ov), cfg)


def dominant_labels(res: BaselineResult) -> tuple[list[str], list[str]]:
    """Strongest and runner-up note at each output time (including t = 0)."""
    first, second = [], []
    for row in res.intensity:
        ranked = [res.main_note[i] for i in np.argsort(-row) if row[i] > 0 and res.main_note[i]]
        distinct = list(dict.fromkeys(ranked))
        first.append(distinct[0] if distinct else NONE_LABEL)
        second.append(distinct[1] if len(distinct) > 1 else NONE_LABEL)
    return first, second


def segments_from_labels(times_s: np.ndarray, labels: list[str]) -> list[tuple[float, float, str]]:
    """Runs of constant label on a log-spaced grid (t > 0); edges at geometric midpoints."""
    t = np.asarray(times_s, float)
    edges = np.concatenate(([t[0]], np.sqrt(t[:-1] * t[1:]), [t[-1]]))
    segs: list[tuple[float, float, str]] = []
    for j, lab in enumerate(labels):
        if segs and segs[-1][2] == lab:
            segs[-1] = (segs[-1][0], float(edges[j + 1]), lab)
        else:
            segs.append((float(edges[j]), float(edges[j + 1]), lab))
    return segs


def baseline_segments(res: BaselineResult, rank: int = 0) -> list[tuple[float, float, str]]:
    labels = dominant_labels(res)[rank]
    return segments_from_labels(res.times_s[1:], labels[1:])
