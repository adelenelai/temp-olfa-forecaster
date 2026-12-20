"""Model parameters. Every number here is an assumption; change it here only."""
from __future__ import annotations

from dataclasses import dataclass, field

R = 8.314462618  # J / (mol K)
P_ATM = 101_325.0  # Pa


@dataclass(frozen=True)
class ModelConfig:
    # --- (a) liquid phase / evaporation ------------------------------------
    # Temperature of the film and of the vapour-pressure data (25 C).
    # Skin (~32 C) would speed evaporation; Psat(T) correction not modelled.
    temperature_k: float = 298.15
    # Perfume load on the surface: 1 mg/cm2 = 0.01 kg/m2 (typical blotter/skin dose).
    film_load_kg_m2: float = 0.01
    # Gas-side mass-transfer coefficient (m/s). Still air over a blotter or skin
    # is roughly 1e-3 .. 1e-2 m/s. All time scales scale as film_load / k.
    mass_transfer_coeff_m_s: float = 0.005
    # Simulated period and output grid.
    t_end_s: float = 48 * 3600.0
    n_time_points: int = 160
    t_first_s: float = 1.0
    # Integrator: limit relative change of total moles per sub-step.
    max_rel_change_per_step: float = 0.01
    # Vapour pressures in the data are at this temperature. If temperature_k
    # differs, Psat is scaled with Clausius-Clapeyron using one generic
    # enthalpy of vaporisation for every ingredient (rough approximation).
    psat_reference_k: float = 298.15
    dh_vap_kj_mol: float = 60.0
    # Film treated as dry below this fraction of initial total moles.
    dry_fraction: float = 1e-6

    # --- (b) headspace ------------------------------------------------------
    # Fraction of the equilibrium surface headspace that reaches the nose.
    # 1.0 = sniffing directly above the film (blotter test).
    nose_dilution: float = 1.0

    # --- (c) perceived intensity -------------------------------------------
    # "hill" (bounded, default) or "stevens" (unbounded power law).
    psychophysics: str = "hill"
    intensity_max: float = 10.0  # 0-10 panel-like scale
    hill_ov50: float = 100.0  # odour value giving half-maximal intensity
    hill_n: float = 0.5
    stevens_k: float = 1.0
    stevens_n: float = 0.5
    # Odour value below which an ingredient is treated as not perceived.
    perception_ov_cutoff: float = 1.0

    # --- (d) notes ------------------------------------------------------------
    # Weights for descriptors by their listed order (normalised per ingredient).
    # Default: main descriptor only - each ingredient counts 100 % for its first
    # descriptor. A weighted split such as (1.0, 0.6, 0.4, 0.25) is still supported.
    descriptor_rank_weights: tuple[float, ...] = (1.0, 0.0, 0.0, 0.0)
    # Top/heart/base by time to 50 % mass evaporated (hours).
    top_max_h: float = 0.5
    heart_max_h: float = 6.0
    # Time points reported in the summary table (seconds).
    summary_times_s: tuple[float, ...] = (60.0, 900.0, 3600.0, 6 * 3600.0, 24 * 3600.0)

    # --- uncertainty ----------------------------------------------------------
    # Fixed for the app (seeded, so results are reproducible).
    n_monte_carlo: int = 100
    random_seed: int = 42
    band_percentiles: tuple[float, float, float] = (5.0, 50.0, 95.0)
    extra: dict = field(default_factory=dict)


DEFAULT_CONFIG = ModelConfig()
