import numpy as np
import pandas as pd
import pytest

from src.model.config import R, ModelConfig
from src.model.forecast import InputDataError, load_inputs, run_mixture
from src.model.perception import descriptor_weights, intensity, note_intensity, odour_value
from src.model.physics import evaporate, headspace, output_times, weight_pct_to_moles

FAST = ModelConfig(t_end_s=24 * 3600.0, n_time_points=120)


def _toy(psat=(100.0, 1.0), wt=(50.0, 50.0), mw=(150.0, 150.0), cfg=FAST):
    n0 = weight_pct_to_moles(wt, mw, cfg.film_load_kg_m2)
    times = output_times(cfg)
    moles = evaporate(n0, np.array([psat]), times, cfg)
    return n0, times, moles


def test_weight_to_moles_conserves_mass():
    mw = np.array([136.0, 226.0, 134.0])
    n0 = weight_pct_to_moles([10, 50, 40], mw, 0.01)
    assert np.isclose((n0 * mw / 1000).sum(), 0.01)


def test_mass_never_increases_and_never_negative():
    _, _, moles = _toy()
    assert (moles >= 0).all()
    assert (np.diff(moles, axis=1) <= 1e-18).all()


def test_mass_balance_matches_integrated_flux():
    """Mass lost from the film equals the time-integral of the evaporation flux."""
    cfg = ModelConfig(t_end_s=3600.0, n_time_points=4000, t_first_s=0.01)
    mw = np.array([150.0, 200.0])
    psat = np.array([[20.0, 0.5]])
    n0 = weight_pct_to_moles([30, 70], mw, cfg.film_load_kg_m2)
    times = output_times(cfg)
    moles = evaporate(n0, psat, times, cfg)
    hs = headspace(moles, psat, mw, cfg)
    flux_mol = cfg.mass_transfer_coeff_m_s * hs["partial_pressure_pa"][0] / (R * cfg.temperature_k)
    evaporated = np.trapezoid(flux_mol, times, axis=0)
    lost = n0 - moles[0, -1]
    assert np.allclose(evaporated, lost, rtol=0.02)


def test_more_volatile_component_goes_first():
    n0, _, moles = _toy(psat=(100.0, 1.0))
    frac = moles[0] / n0
    assert (frac[1:, 0] <= frac[1:, 1] + 1e-12).all()
    # when the volatile one is ~gone, most of the heavy one is still there
    j = np.nonzero(frac[:, 0] < 0.01)[0][0]
    assert frac[j, 1] > 0.5


def test_zero_dose_gives_zero_intensity():
    cfg = FAST
    mw = np.array([150.0, 150.0])
    psat = np.array([[10.0, 10.0]])
    n0 = weight_pct_to_moles([0.0, 100.0], mw, cfg.film_load_kg_m2)
    moles = evaporate(n0, psat, output_times(cfg), cfg)
    hs = headspace(moles, psat, mw, cfg)
    I = intensity(odour_value(hs["conc_ppb"], np.array([1.0, 1.0])), cfg)
    assert np.all(I[..., 0] == 0)
    assert np.all(I[0, 0, 1] > 0)


def test_solvent_without_threshold_has_no_odour():
    ov = odour_value(np.array([1e6, 1e6]), np.array([np.nan, 10.0]))
    assert ov[0] == 0 and ov[1] == 1e5


@pytest.mark.parametrize("model", ["hill", "stevens"])
def test_intensity_monotonic_in_odour_value(model):
    cfg = ModelConfig(psychophysics=model)
    I = intensity(np.geomspace(1, 1e5, 50), cfg)
    assert (np.diff(I) >= 0).all()


def test_hill_is_bounded():
    cfg = ModelConfig()
    assert intensity(np.array([1e12]), cfg)[0] <= cfg.intensity_max


def test_descriptor_weights_default_is_main_descriptor_only():
    vocab, W = descriptor_weights([["citrus", "fresh"], ["floral", "citrus"], []], ModelConfig())
    assert vocab == ["citrus", "floral"]
    np.testing.assert_allclose(W, [[1, 0], [0, 1], [0, 0]])


def test_descriptor_weights_sum_to_one_per_ingredient():
    cfg = ModelConfig(descriptor_rank_weights=(1.0, 0.6, 0.4, 0.25))
    vocab, W = descriptor_weights([["citrus", "fresh"], ["floral"], []], cfg)
    assert vocab == ["citrus", "fresh", "floral"]
    assert np.allclose(W.sum(axis=1), [1, 1, 0])
    assert W[0, 0] > W[0, 1]


def test_solvent_dilutes_headspace():
    """Adding DPG lowers the odorant mole fraction and therefore its headspace."""
    cfg = FAST
    mw = np.array([136.0, 134.0])
    psat = np.array([[264.0, 1.5]])
    t = output_times(cfg)[:1]
    neat = headspace(evaporate(weight_pct_to_moles([100, 0], mw, 0.01), psat, t, cfg), psat, mw, cfg)
    diluted = headspace(evaporate(weight_pct_to_moles([10, 90], mw, 0.01), psat, t, cfg), psat, mw, cfg)
    assert diluted["conc_ppb"][0, 0, 0] < 0.2 * neat["conc_ppb"][0, 0, 0]


def test_curated_table_covers_all_ingredients_with_sane_ranges():
    cur = load_inputs()
    assert len(cur) == 17
    odorants = cur[cur.role == "odorant"]
    assert (cur.vp_pa_low <= cur.vp_pa_25c).all() and (cur.vp_pa_25c <= cur.vp_pa_high).all()
    assert (odorants.odt_ppb_low <= odorants.odt_ppb).all() and (odorants.odt_ppb <= odorants.odt_ppb_high).all()
    assert cur.loc["DPG", "role"] == "solvent"
    for col in ("vp_confidence", "odt_confidence", "identity_confidence"):
        assert set(cur[col]) <= {"high", "medium", "low", "guess"}


def test_run_mixture_end_to_end():
    cur = load_inputs()
    res = run_mixture("toy", ["LIMONENE", "HEDIONE", "DPG"], [10, 50, 40], cur, FAST)
    assert res.intensity.shape == (3, FAST.n_time_points, 3)
    assert np.all(res.intensity[..., 2] == 0)  # DPG odourless
    assert np.isfinite(res.notes).all()
    with pytest.raises(InputDataError, match="not in the sign-off sheet"):
        run_mixture("bad", ["NOT AN INGREDIENT"], [100], cur, FAST)


def test_overall_intensity_is_strongest_ingredient():
    from src.model.forecast import overall_intensity

    res = run_mixture("toy", ["LIMONENE", "HEDIONE", "DPG"], [10, 50, 40], load_inputs(), FAST)
    tot = overall_intensity(res)
    assert tot.shape == res.intensity.shape[:2]
    assert np.allclose(tot, res.intensity.max(axis=-1))
    assert (tot <= FAST.intensity_max).all()


def test_dominant_note_segments_cover_time_and_follow_central_run():
    from src.model.forecast import dominant_note_segments

    res = run_mixture("toy", ["LIMONENE", "HEDIONE"], [50, 50], load_inputs(), FAST)
    segs = dominant_note_segments(res)
    t = res.times_s[1:]
    assert np.isclose(segs[0][0], t[0]) and np.isclose(segs[-1][1], t[-1])
    for (a0, a1, _), (b0, _, _) in zip(segs, segs[1:]):
        assert np.isclose(a1, b0) and a0 < a1
    assert all(a[2] != b[2] for a, b in zip(segs, segs[1:]))  # merged runs
    # at the first time point the label is the strongest note of the central run
    assert segs[0][2] == res.vocab[int(np.argmax(res.notes[0, 1]))]
    segs2 = dominant_note_segments(res, rank=1)
    assert segs2[0][2] != segs[0][2]


def test_dose_response_points_lie_on_curve_and_skip_solvent():
    from src.model.forecast import dose_response_points

    res = run_mixture("toy", ["LIMONENE", "HEDIONE", "DPG"], [10, 50, 40], load_inputs(), FAST)
    pts = dose_response_points(res, 3600.0)
    assert list(pts["ingredient"]) == ["LIMONENE", "HEDIONE"]  # DPG (solvent) excluded
    assert np.allclose(pts["intensity"], intensity(pts["odour_value"].to_numpy(), FAST))
    assert (pts["odour_value_low"] <= pts["odour_value"]).all() and (pts["odour_value"] <= pts["odour_value_high"]).all()


def test_note_colours_never_grey():
    """Grey is reserved for 'nothing perceived' in the dominant-note ribbon."""
    from src.model.plots import _colors

    for r, g, b, _ in _colors(18):
        assert not (abs(r - g) < 0.05 and abs(g - b) < 0.05)


# ---------------------------------------------------------------------------
# Baseline model
# ---------------------------------------------------------------------------

def test_baseline_decay_monotonic_and_volatile_first():
    from src.model.baseline import run_baseline

    res = run_baseline("toy", ["LIMONENE", "HEDIONE", "DPG"], [10, 50, 40], load_inputs(), FAST)
    assert (np.diff(res.moles, axis=0) <= 0).all() and (res.moles >= 0).all()
    frac = res.moles / res.moles[0]
    assert (frac[1:, 0] <= frac[1:, 1]).all()  # limonene (264 Pa) before hedione (0.21 Pa)


def test_baseline_initial_loss_rate_matches_full_model():
    from src.model.baseline import run_baseline
    from src.model.physics import weight_pct_to_moles

    cur = load_inputs()
    ings, w = ["LIMONENE", "HEDIONE", "DPG"], [10, 50, 40]
    base = run_baseline("toy", ings, w, cur, FAST)
    c = cur.loc[ings]
    n0 = weight_pct_to_moles(w, c["mw_g_mol"].to_numpy(float), FAST.film_load_kg_m2)
    x0 = n0 / n0.sum()
    full_rate = FAST.mass_transfer_coeff_m_s * x0 * c["vp_pa_25c"].to_numpy(float) / (R * FAST.temperature_k)
    dt = 1e-3
    base_rate = n0 * (1 - np.exp(-(full_rate / n0) * dt)) / dt  # same k_i as in the module
    assert np.allclose(base_rate, full_rate, rtol=1e-3)
    assert np.allclose(base.moles[0], n0)


def test_fechner_zero_at_or_below_threshold():
    from src.model.baseline import fechner_intensity

    I = fechner_intensity(np.array([0.0, 0.5, 1.0, 10.0, 1000.0]))
    assert np.allclose(I, [0, 0, 0, 1, 3])


def test_baseline_dominant_note_is_main_descriptor_of_strongest():
    from src.model.baseline import dominant_labels, run_baseline

    cur = load_inputs()
    res = run_baseline("toy", ["LIMONENE", "HEDIONE", "AMBROXAN", "DPG"], [5, 40, 15, 40], cur, FAST)
    first, second = dominant_labels(res)
    for j in (1, 40, 100):
        row = res.intensity[j]
        if row.max() > 0:
            strongest = res.ingredients[int(np.argmax(row))]
            assert first[j] == cur.loc[strongest, "descriptors"].split(";")[0]
            assert second[j] != first[j]


def test_note_intensity_adds_odour_values_then_one_curve():
    """Two identical ingredients sharing a note give Hill(2 OV), not 2 Hill(OV); notes stay <= max."""
    cfg = ModelConfig()
    ov = np.array([[50.0, 50.0], [1e6, 1e6]])
    W = np.array([[1.0], [1.0]])
    notes = note_intensity(ov, W, cfg)
    np.testing.assert_allclose(notes[0, 0], intensity(np.array(100.0), cfg))
    assert notes[0, 0] < 2 * intensity(np.array(50.0), cfg)
    assert notes.max() <= cfg.intensity_max


def test_full_model_notes_never_exceed_max():
    res = run_mixture("toy", ["LIMONENE", "HEDIONE", "LINALOOL SYNTHETIC", "DPG"], [10, 20, 20, 50], load_inputs(), FAST)
    assert res.notes.max() <= res.cfg.intensity_max


def test_evaporation_step_is_converged():
    """Default integrator step gives the same drydown as a 3x smaller step."""
    import dataclasses
    from src.model.forecast import load_inputs
    inp = load_inputs(["BENZYL BENZOATE", "DIPENTENE", "FIXOLIDE"])
    ing, w = ["DIPENTENE", "BENZYL BENZOATE", "FIXOLIDE"], [40.0, 40.0, 20.0]
    cfg = ModelConfig()
    fine = dataclasses.replace(cfg, max_rel_change_per_step=cfg.max_rel_change_per_step / 3)
    a = run_mixture("m", ing, w, inp, cfg).remaining_frac[0]
    b = run_mixture("m", ing, w, inp, fine).remaining_frac[0]
    assert np.abs(a - b).max() < 0.01
