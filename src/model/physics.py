"""Steps (a) and (b): liquid-phase evaporation and headspace concentration.

Assumptions (stated, not hidden):
- Ideal mixing (Raoult's law, all activity coefficients = 1).
- Thin, well-mixed film: no diffusion limitation inside the liquid.
- Evaporation is gas-side limited with one mass-transfer coefficient k for
  every component:  molar flux_i = k * x_i * Psat_i / (R T)   [mol m-2 s-1]
  equivalently mass flux_i = k * x_i * Psat_i * MW_i / (R T).
- Constant temperature; no substrate absorption, no skin uptake.
- Solids (ethyl maltol, Evernyl) are treated as dissolved liquids.
"""
from __future__ import annotations

import numpy as np

from .config import P_ATM, R, ModelConfig


def weight_pct_to_moles(weight_pct, mw_g_mol, film_load_kg_m2: float) -> np.ndarray:
    """Convert wt% of the formula to moles per m2 of film."""
    w = np.asarray(weight_pct, dtype=float)
    mw = np.asarray(mw_g_mol, dtype=float)
    if np.any(w < 0):
        raise ValueError("Negative weight percentage.")
    total = w.sum()
    if total <= 0:
        return np.zeros_like(w)
    mass_kg = film_load_kg_m2 * w / total
    return mass_kg / (mw / 1000.0)


def mole_fractions(moles: np.ndarray) -> np.ndarray:
    """x_i = n_i / sum(n) along the last axis (zero where the film is empty)."""
    total = moles.sum(axis=-1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        x = np.where(total > 0, moles / total, 0.0)
    return x


def output_times(cfg: ModelConfig) -> np.ndarray:
    return np.concatenate(([0.0], np.geomspace(cfg.t_first_s, cfg.t_end_s, cfg.n_time_points - 1)))


def evaporate(n0: np.ndarray, psat_pa: np.ndarray, times_s: np.ndarray, cfg: ModelConfig) -> np.ndarray:
    """Integrate dn_i/dt = -k x_i Psat_i / (R T).

    n0: (n_comp,) initial moles per m2.
    psat_pa: (n_samples, n_comp) vapour pressures (one row per uncertainty sample).
    Returns moles with shape (n_samples, n_times, n_comp).

    Semi-implicit step: n_i <- n_i / (1 + dt k Psat_i / (R T N)), with N (total
    moles) frozen during the sub-step and dt chosen so N changes by at most
    cfg.max_rel_change_per_step. This keeps every n_i positive and monotonically
    decreasing.
    """
    psat = np.atleast_2d(np.asarray(psat_pa, dtype=float))
    n_samples, n_comp = psat.shape
    rt = R * cfg.temperature_k
    k = cfg.mass_transfer_coeff_m_s

    n = np.tile(np.asarray(n0, dtype=float), (n_samples, 1))
    # Total molar flux does not shrink with N, so a film dries in finite
    # time. Below this fraction of the initial moles the film is treated as
    # dry (all remaining material set to zero); substrate retention is not
    # modelled.
    dry_threshold = cfg.dry_fraction * float(np.sum(n0))
    out = np.empty((n_samples, len(times_s), n_comp))
    out[:, 0, :] = n
    t = float(times_s[0])
    steps = 0
    for j in range(1, len(times_s)):
        t_target = float(times_s[j])
        while t < t_target - 1e-12:
            N = n.sum(axis=1, keepdims=True)
            safe_N = np.where(N > 0, N, 1.0)
            # relative rate of total-mole loss per sample
            rel_rate = np.where(N > 0, (k / rt) * (n * psat).sum(axis=1, keepdims=True) / safe_N / safe_N, 0.0)
            max_rate = float(rel_rate.max())
            dt = t_target - t if max_rate <= 0 else min(t_target - t, cfg.max_rel_change_per_step / max_rate)
            n = n / (1.0 + dt * k * psat / (rt * safe_N))
            N_new = n.sum(axis=1, keepdims=True)
            n = np.where((N > 0) & (N_new > dry_threshold), n, 0.0)
            t += dt
            steps += 1
            if steps > 2_000_000:
                raise RuntimeError("Evaporation integrator did not converge.")
        out[:, j, :] = n
    return out


def headspace(moles: np.ndarray, psat_pa: np.ndarray, mw_g_mol: np.ndarray, cfg: ModelConfig) -> dict[str, np.ndarray]:
    """Equilibrium headspace just above the film (Raoult, gamma = 1).

    p_i = x_i * Psat_i                    (Pa)
    C_i = x_i * Psat_i * MW_i / (R T)     (g m-3, reported as ng/L = g/m3 * 1e6)
    ppb_i = p_i / P_atm * 1e9              (volume ppb)
    nose_dilution scales what reaches the nose.
    """
    x = mole_fractions(moles)
    psat = np.asarray(psat_pa, dtype=float)
    if psat.ndim == 2:
        psat = psat[:, None, :]
    p = x * psat * cfg.nose_dilution
    rt = R * cfg.temperature_k
    c_g_m3 = p * np.asarray(mw_g_mol, dtype=float) / rt
    return {
        "x": x,
        "partial_pressure_pa": p,
        "conc_ng_per_l": c_g_m3 * 1e6,
        "conc_ppb": p / P_ATM * 1e9,
    }
