"""Steps (c) and (d): perceived intensity per ingredient and note profile.

(c) Odour value OV_i = C_i / ODT_i (both in volume ppb). Intensity:
    hill    : I = Imax * OV^n / (OV^n + OV50^n)    bounded 0..Imax (default)
    stevens : I = k * OV^n  for OV >= cutoff, else 0  (unbounded power law)
    Ingredients with no threshold (solvents) get OV = 0 and I = 0.
    No mixture interactions (masking, synergy, adaptation) are modelled:
    each ingredient is perceived as if alone.

(d) Note intensity = sum_i I_i * w_id, where w_id distributes each
    ingredient's intensity over its descriptors by listed order.
"""
from __future__ import annotations

import numpy as np

from .config import ModelConfig


def odour_value(conc_ppb: np.ndarray, odt_ppb: np.ndarray) -> np.ndarray:
    odt = np.asarray(odt_ppb, dtype=float)
    valid = np.isfinite(odt) & (odt > 0)
    if odt.ndim == 2:  # per-sample thresholds -> broadcast over time axis
        odt = odt[:, None, :]
        valid = valid[:, None, :]
    safe = np.where(valid, odt, 1.0)
    return np.where(valid, np.asarray(conc_ppb, dtype=float) / safe, 0.0)


def intensity(ov: np.ndarray, cfg: ModelConfig) -> np.ndarray:
    ov = np.clip(np.asarray(ov, dtype=float), 0.0, None)
    if cfg.psychophysics == "hill":
        a = ov ** cfg.hill_n
        return cfg.intensity_max * a / (a + cfg.hill_ov50 ** cfg.hill_n)
    if cfg.psychophysics == "stevens":
        return np.where(ov >= cfg.perception_ov_cutoff, cfg.stevens_k * ov ** cfg.stevens_n, 0.0)
    raise ValueError(f"Unknown psychophysics model: {cfg.psychophysics}")


def descriptor_weights(descriptor_lists: list[list[str]], cfg: ModelConfig) -> tuple[list[str], np.ndarray]:
    """Return (descriptor vocabulary, weight matrix of shape (n_ingredients, n_descriptors)).

    Each ingredient's descriptors get cfg.descriptor_rank_weights by their listed
    order, normalised to sum to 1. With the default (1, 0, 0, 0) only the main
    (first) descriptor counts. Descriptors with zero weight everywhere are dropped.
    """
    ranks = cfg.descriptor_rank_weights
    pairs: list[tuple[int, str, float]] = []
    for i, descs in enumerate(descriptor_lists):
        if not descs:
            continue
        w = np.array([ranks[min(r, len(ranks) - 1)] for r in range(len(descs))], dtype=float)
        w /= w.sum()
        pairs += [(i, d, wi) for d, wi in zip(descs, w) if wi > 0]
    vocab: list[str] = []
    for _, d, _ in pairs:
        if d not in vocab:
            vocab.append(d)
    W = np.zeros((len(descriptor_lists), len(vocab)))
    for i, d, wi in pairs:
        W[i, vocab.index(d)] += wi
    return vocab, W


def note_intensity(ov_arr: np.ndarray, W: np.ndarray, cfg: ModelConfig) -> np.ndarray:
    """Note intensity: add the odour values within a note, then apply the dose-response once.

    OV_note = sum_i W[i, note] * OV_i   ((..., n_ingredients) @ (n_ingredients, n_notes))
    I_note  = intensity(OV_note)        (so a note is capped at intensity_max, like one ingredient)

    Simple additivity of odour values is an assumption (no masking or synergy).
    """
    return intensity(ov_arr @ W, cfg)


def time_to_fraction_remaining(times_s: np.ndarray, frac_remaining: np.ndarray, level: float = 0.5) -> float:
    """First time the remaining mass fraction falls to `level` (log-interpolated); inf if never."""
    below = np.nonzero(frac_remaining <= level)[0]
    if len(below) == 0:
        return float("inf")
    j = below[0]
    if j == 0:
        return 0.0
    t0, t1 = times_s[j - 1], times_s[j]
    f0, f1 = frac_remaining[j - 1], frac_remaining[j]
    if f0 == f1 or t0 <= 0:
        return float(t1)
    a = (f0 - level) / (f0 - f1)
    return float(np.exp(np.log(t0) + a * (np.log(t1) - np.log(t0))))


def classify_note(t50_s: float, cfg: ModelConfig) -> str:
    h = t50_s / 3600.0
    if h <= cfg.top_max_h:
        return "top"
    if h <= cfg.heart_max_h:
        return "heart"
    return "base"
