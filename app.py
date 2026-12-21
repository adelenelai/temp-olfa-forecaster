"""Temporal Olfactory Forecaster - perfumer demo.

Run:  streamlit run app.py
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from src.model.perception import intensity as intensity_curve

from src import config as paths
from src.ingestion import load_formulas
from src.model.baseline import baseline_segments, run_baseline
from src.model.baseline import dominant_labels as baseline_dominant_labels
from src.model.config import ModelConfig
from src.model.forecast import (
    _bands,
    dominant_note_segments,
    dose_response_points,
    ingredient_summary,
    overall_intensity,
    load_inputs,
    run_mixture,
)

WORKBOOK = paths.RAW_DIR / "Lead DS - Technical Case Study - Data.xlsx"
TICKS = [60, 600, 3600, 6 * 3600, 24 * 3600, 48 * 3600]
TICK_TEXT = ["1 min", "10 min", "1 h", "6 h", "24 h", "48 h"]
CONF_COLOUR = {"high": "#c8e6c9", "medium": "#fff59d", "low": "#ffcc80", "guess": "#ef9a9a"}
CLASS_COLOUR = {"top": "#4fc3f7", "heart": "#f06292", "base": "#8d6e63", "solvent": "#bdbdbd"}
# Distinct colours, none of them grey: grey is reserved for "nothing perceived".
PALETTE = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b",
    "#e377c2", "#bcbd22", "#17becf", "#393b79", "#637939", "#ad494a",
    "#e7ba52", "#7b4173", "#3182bd", "#31a354", "#fd8d3c", "#843c39",
]

st.set_page_config(page_title="Temporal Olfactory Forecaster", layout="wide")


@st.cache_data
def get_formulas() -> pd.DataFrame:
    return load_formulas(WORKBOOK)


@st.cache_data
def get_curated(ingredients: tuple[str, ...]) -> pd.DataFrame:
    """Model inputs from the pipeline: verified identity -> enriched MW -> curated properties."""
    return load_inputs(list(ingredients))


@st.cache_data(show_spinner="Running forecast...")
def forecast(mixture_id, ingredients, weights, curated, cfg_items):
    cfg = ModelConfig(**dict(cfg_items))
    res = run_mixture(mixture_id, list(ingredients), np.array(weights), curated, cfg)
    return res, ingredient_summary(res)


@st.cache_data(show_spinner=False)
def baseline(mixture_id, ingredients, weights, curated, cfg_items):
    return run_baseline(mixture_id, list(ingredients), np.array(weights), curated, ModelConfig(**dict(cfg_items)))


def segment_label_x(t0, t1):
    """Where to write a note name inside a ribbon segment, or None if the segment is too narrow on screen."""
    if LOG_TIME:
        return np.sqrt(t0 * t1) if np.log10(t1 / t0) > 0.35 else None
    return (t0 + t1) / 2 if (t1 - t0) > 0.07 * 48 * 3600 else None


def baseline_dominant(base):
    return baseline_dominant_labels(base)[0]


LIN_TICKS = [h * 3600 for h in range(0, 49, 6)]
LIN_TICK_TEXT = [f"{h} h" for h in range(0, 49, 6)]


def time_axis(fig, title=""):
    if LOG_TIME:
        fig.update_xaxes(type="log", tickvals=TICKS, ticktext=TICK_TEXT, title="time after application (log scale)")
    else:
        fig.update_xaxes(type="linear", range=[0, 48 * 3600], tickvals=LIN_TICKS, ticktext=LIN_TICK_TEXT,
                         title="time after application (linear scale)")
    fig.update_layout(title=title, height=480, margin=dict(l=10, r=10, t=50, b=10), legend=dict(font=dict(size=10)))
    return fig


def band_figure(t, central, lo, hi, names, colours, ylog=False, title=""):
    fig = go.Figure()
    for k, name in enumerate(names):
        c = colours[k % len(colours)]
        if lo is not None:
            fig.add_trace(go.Scatter(x=np.r_[t, t[::-1]], y=np.r_[hi[:, k], lo[::-1, k]], fill="toself",
                                     fillcolor=c, opacity=0.15, line=dict(width=0), hoverinfo="skip",
                                     showlegend=False, legendgroup=name))
        fig.add_trace(go.Scatter(x=t, y=central[:, k], name=name.title(), line=dict(color=c, width=2),
                                 legendgroup=name))
    if ylog:
        fig.update_yaxes(type="log")
    return time_axis(fig, title)


# ---------------------------------------------------------------------------
# Sidebar
# ---------------------------------------------------------------------------
formulas = get_formulas()
curated_base = get_curated(tuple(sorted(formulas["ingredient_normalized"].unique())))

st.sidebar.title("Forecast settings")
mixture_id = st.sidebar.selectbox("Mixture", sorted(formulas["mixture_id"].unique()))
mix = formulas[formulas["mixture_id"] == mixture_id]
ingredients = mix["ingredient_normalized"].tolist()

st.sidebar.subheader("Dosage (% of formula)")
renormalise = st.sidebar.checkbox(
    "Keep formula total at 100 %", value=True,
    help="On: raising one ingredient lowers the others proportionally (same amount of perfume applied). "
         "Off: extra material is added on top, so more perfume is applied in total.")
weights = []
for ing, w0 in zip(ingredients, mix["weight_pct"]):
    weights.append(st.sidebar.slider(ing.title(), 0.0, max(60.0, float(w0) * 2), float(w0), 0.05, key=f"w_{mixture_id}_{ing}"))
total = float(sum(weights))
st.sidebar.caption(f"Formula total: {total:.2f} %" + (" (rescaled to 100 %)" if renormalise else ""))

st.sidebar.subheader("Conditions")
temp_c = st.sidebar.slider("Skin / blotter temperature (°C)", 20.0, 37.0, 25.0, 0.5,
                           help="About 32 °C on skin, 20-25 °C on a blotter in the lab. Warmer = faster, stronger, shorter.")
load = st.sidebar.slider("Amount applied (mg/cm²)", 0.1, 5.0, 1.0, 0.1,
                         help="About 1 mg/cm² is a typical spray on skin or a dipped blotter.")

st.sidebar.subheader("Display")
LOG_TIME = st.sidebar.radio(
    "Time axis", ["Log", "Linear"], horizontal=True,
    help="Log spreads out the first minutes (top notes); linear shows clock time evenly, 0-48 h.") == "Log"

DEFAULTS = ModelConfig()
st.sidebar.subheader("Model assumptions")
st.sidebar.caption(
    f"Fixed values (change in src/model/config.py):  \n"
    f"• Evaporation rate constant k = {DEFAULTS.mass_transfer_coeff_m_s:g} m/s (still air)  \n"
    f"• Fraction of vapour reaching the nose = {DEFAULTS.nose_dilution:g} (sniffing right above the surface)  \n"
    f"• Dose-response: Hill curve, exponent n = {DEFAULTS.hill_n:g}, half of max at odour value {DEFAULTS.hill_ov50:g}  \n"
    "• Uncertainty bands: two extra runs with every odour threshold at its low or high value "
    "(vapour pressures stay central; their ranges are much narrower)")

st.title("Temporal Olfactory Forecaster")
st.caption("Raoult evaporation from a thin film → headspace → odour value → perceived intensity → notes. "
           "Lines = central values, bands = low/high odour-threshold scenarios. Indicative, uncalibrated.")

curated = curated_base

cfg_items = tuple(sorted(dict(
    temperature_k=273.15 + temp_c,
    film_load_kg_m2=load * 0.01 * ((total / 100.0) if not renormalise else 1.0),
).items()))

if total <= 0:
    st.warning("All dosages are zero.")
    st.stop()

res, summary = forecast(mixture_id, tuple(ingredients), tuple(weights), curated, cfg_items)
t = res.times_s[1:]
names = res.ingredients

# ---------------------------------------------------------------------------
# Tabs
# ---------------------------------------------------------------------------
tab_notes, tab_base, tab_hs, tab_int, tab_time, tab_data = st.tabs([
    "1 · Forecast",
    "2 · Baseline",
    "3 · Headspace",
    "4 · Intensity",
    "5 · Top/heart/base",
    "6 · Data quality",
])

with tab_int:
    c, lo, hi = _bands(res.intensity)
    odor = [i for i, n in enumerate(names) if res.curated.loc[n, "role"] != "solvent"]
    fig = band_figure(t, c[1:, odor], lo[1:, odor], hi[1:, odor], [names[i] for i in odor], PALETTE,
                      title="Perceived intensity per ingredient (0-10)")
    fig.update_yaxes(title="intensity", range=[0, res.cfg.intensity_max])
    st.plotly_chart(fig, width="stretch")
    st.caption("Step 2 (psychophysics): headspace ÷ odour threshold = odour value, passed through the "
               "non-linear dose-response curve. Each ingredient is rated as if smelled alone: no masking "
               "or synergy between ingredients.")

    # Dose-response curve with each ingredient placed on it
    st.subheader("The dose-response curve: odour value → perceived intensity")
    when = st.select_slider("Place ingredients at time", options=["1 min", "15 min", "1 h", "6 h", "24 h"],
                            value="1 h", key="dr_time")
    when_s = {"1 min": 60, "15 min": 900, "1 h": 3600, "6 h": 6 * 3600, "24 h": 24 * 3600}[when]
    pts = dose_response_points(res, when_s)
    ov_min, ov_max = 1e-2, 1e6
    grid = np.geomspace(ov_min, ov_max, 400)
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=grid, y=intensity_curve(grid, res.cfg), name="dose-response curve",
                             line=dict(color="#9e9e9e", width=3), hoverinfo="skip"))
    fig.add_vline(x=1, line_dash="dot", line_color="grey", annotation_text="threshold (OV = 1)",
                  annotation_position="top left")
    fig.add_vline(x=res.cfg.hill_ov50, line_dash="dash", line_color="grey",
                  annotation_text=f"half of max (OV = {res.cfg.hill_ov50:g})", annotation_position="bottom right")
    visible = pts[pts["odour_value"] >= ov_min]
    hidden = pts[pts["odour_value"] < ov_min]
    for k, r in enumerate(visible.itertuples()):
        fig.add_trace(go.Scatter(
            x=[r.odour_value], y=[r.intensity], mode="markers+text", name=r.ingredient.title(),
            text=[r.ingredient.title()], textposition="top right" if k % 2 == 0 else "bottom right",
            textfont=dict(color=PALETTE[k % len(PALETTE)]),
            marker=dict(size=11, color=PALETTE[k % len(PALETTE)]),
            error_x=dict(type="data", symmetric=False,
                         array=[max(r.odour_value_high - r.odour_value, 0)],
                         arrayminus=[max(r.odour_value - max(r.odour_value_low, ov_min), 0)],
                         thickness=1.5, width=4),
            hovertemplate=(f"{r.ingredient.title()}<br>odour value %{{x:.3g}} "
                           f"(threshold range: {r.odour_value_low:.3g}-{r.odour_value_high:.3g})"
                           "<br>intensity %{y:.2f}<extra></extra>")))
    fig.update_xaxes(type="log", range=[np.log10(ov_min), np.log10(ov_max)],
                     title="odour value OV = headspace concentration ÷ odour threshold (log scale)")
    fig.update_yaxes(title="perceived intensity (0-10)", range=[0, res.cfg.intensity_max + 0.5])
    fig.update_layout(height=520, margin=dict(l=10, r=10, t=30, b=10), showlegend=False)
    st.plotly_chart(fig, width="stretch")
    note = ""
    if len(hidden):
        note = " Not shown (odour value below 0.01, i.e. evaporated or far below threshold): " + \
               ", ".join(hidden["ingredient"].str.title()) + "."
    st.caption("Odour value = how many times the concentration in the air exceeds the smallest amount a person "
               "can detect (OV = 1 is the threshold). Intensity rises steeply just above threshold and then "
               "flattens: doubling an already strong smell adds little, because the nose saturates. Whiskers = "
               "odour value with the ingredient's high and low odour threshold. The solvent (DPG) "
               "has no odour and is left out." + note)

with tab_notes:
    c_notes = res.notes[0, 1:, :]
    order = np.argsort(-c_notes.max(axis=0))
    note_colour = {res.vocab[d]: PALETTE[j % len(PALETTE)] for j, d in enumerate(order)}
    note_colour["none perceived"] = "#e0e0e0"

    st.subheader("Which notes a person smells, and when")

    # (1)-(3) one linked figure: dominant-note ribbon (top) + note curves (bottom), shared time axis
    n_top = st.slider("Number of notes to show", 2, min(12, len(order)), min(5, len(order)), key="n_top_notes",
                      help="Strongest notes by peak intensity. Notes that appear in the dominant-note bars are always shown.")
    c_all, lo_all, hi_all = _bands(res.notes)
    # always include every note that appears in the dominant-note bars, plus the top-N by peak intensity
    in_ribbon = {lab for rank in (0, 1) for _, _, lab in dominant_note_segments(res, rank=rank)}
    sel = [d for i, d in enumerate(order) if i < n_top or res.vocab[d] in in_ribbon]
    oc, olo, ohi = _bands(overall_intensity(res)[..., None])

    def fmt_time(s):
        return f"{s:.0f} s" if s < 60 else (f"{s / 60:.1f} min" if s < 3600 else f"{s / 3600:.1f} h")

    fig = go.Figure()
    # ribbon: one filled rectangle per run of constant note, on the upper axis (y2)
    for row_y, rank in ((1, 0), (0, 1)):
        for t0, t1, lab in dominant_note_segments(res, rank=rank):
            fig.add_trace(go.Scatter(
                x=[t0, t1, t1, t0, t0], y=[row_y - 0.4, row_y - 0.4, row_y + 0.4, row_y + 0.4, row_y - 0.4],
                fill="toself", mode="lines", line=dict(width=0), fillcolor=note_colour.get(lab, "#999"),
                hoverinfo="skip", showlegend=False, yaxis="y2"))
            if (x_lab := segment_label_x(t0, t1)) is not None:
                fig.add_trace(go.Scatter(x=[x_lab], y=[row_y], mode="text", text=[lab],
                                         textfont=dict(color="black", size=12), hoverinfo="skip",
                                         showlegend=False, yaxis="y2"))
    # invisible hover carrier for the ribbon: readable time + strongest / runner-up note
    ranked = np.argsort(-c_notes, axis=1)
    def lab_at(j, r):
        d = ranked[j, r]
        return res.vocab[d] if c_notes[j, d] >= 0.5 else "none perceived"
    hover_txt = [f"<b>{fmt_time(tt)}</b> · strongest: <b>{lab_at(j, 0)}</b> · 2nd: {lab_at(j, 1)}"
                 for j, tt in enumerate(t)]
    fig.add_trace(go.Scatter(x=t, y=np.full(len(t), 0.5), mode="markers", marker=dict(size=1, opacity=0),
                             text=hover_txt, hovertemplate="%{text}<extra></extra>", showlegend=False,
                             yaxis="y2", name=""))
    # note curves with bands (lower axis)
    for d in sel:
        name, col = res.vocab[d], note_colour[res.vocab[d]]
        fig.add_trace(go.Scatter(x=np.r_[t, t[::-1]], y=np.r_[hi_all[1:, d], lo_all[1:, d][::-1]], fill="toself",
                                 fillcolor=col, opacity=0.15, line=dict(width=0), hoverinfo="skip",
                                 showlegend=False, legendgroup=name))
        fig.add_trace(go.Scatter(x=t, y=c_all[1:, d], name=name, line=dict(color=col, width=2), legendgroup=name,
                                 hovertemplate=f"{name}: %{{y:.1f}}<extra></extra>"))
    fig.add_trace(go.Scatter(x=np.r_[t, t[::-1]], y=np.r_[ohi[1:, 0], olo[1:, 0][::-1]], fill="toself",
                             fillcolor="black", opacity=0.08, line=dict(width=0), hoverinfo="skip", showlegend=False))
    fig.add_trace(go.Scatter(x=t, y=oc[1:, 0], name="Overall strength",
                             line=dict(color="black", dash="dash", width=2.5),
                             hovertemplate="Overall strength: %{y:.1f}<extra></extra>"))
    time_axis(fig, "Dominant notes (top) and note intensity (bottom) over time")
    fig.update_layout(
        height=640, hovermode="x unified", hoversubplots="axis",
        yaxis=dict(domain=[0, 0.72], title="note intensity (0-10)", rangemode="tozero"),
        yaxis2=dict(domain=[0.78, 1], range=[-0.6, 1.6], tickvals=[1, 0], ticktext=["Strongest", "2nd"],
                    showgrid=False, zeroline=False, fixedrange=True),
        legend=dict(orientation="h", yanchor="top", y=-0.12, x=0),
    )
    fig.update_xaxes(showspikes=True, spikemode="across", spikesnap="cursor", spikethickness=1,
                     spikedash="solid", spikecolor="grey", unifiedhovertitle=dict(text="time after application"))
    st.plotly_chart(fig, width="stretch")
    st.caption("Top: the note with the highest predicted intensity at each moment and the runner-up "
               "(grey = nothing above intensity 0.5). Bottom: each note's intensity: the odour values of the "
               "ingredients whose main descriptor is that note are added, then passed once through the "
               "dose-response curve (so a note, like a single ingredient, never exceeds 10), bands = low/high odour-threshold scenarios "
               "(vapour pressures central); dashed black = overall strength (the strongest single ingredient), so you can "
               "see the fragrance fade. Hover anywhere: the vertical line and the box show the same moment in "
               "both panels.")

    times = res.cfg.summary_times_s
    rows = []
    for tt in times:
        j = int(np.argmin(np.abs(res.times_s - tt)))
        top = np.argsort(-res.notes[0, j])[:3]
        rows.append({"time": TICK_TEXT[TICKS.index(tt)] if tt in TICKS else f"{tt / 60:.0f} min",
                     "overall strength": round(float(overall_intensity(res)[0, j]), 1),
                     **{f"#{r + 1}": f"{res.vocab[d]} ({res.notes[0, j, d]:.1f})" for r, d in enumerate(top)}})
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")

    # (4) share + heat map, secondary
    with st.expander("More views: note profile share and heat map"):
        tot = c_notes.sum(axis=1, keepdims=True)
        share = np.divide(c_notes, tot, out=np.zeros_like(c_notes), where=tot > 0)
        col1, col2 = st.columns(2)
        with col1:
            fig = go.Figure()
            for d in order:
                fig.add_trace(go.Scatter(x=t, y=share[:, d], name=res.vocab[d], stackgroup="one",
                                         line=dict(width=0.5, color=note_colour[res.vocab[d]])))
            fig.update_yaxes(title="share of note profile", range=[0, 1])
            st.plotly_chart(time_axis(fig, "Note profile (share)"), width="stretch")
        with col2:
            idx = np.unique(np.geomspace(1, len(t) - 1, 60).astype(int))
            fig = go.Figure(go.Heatmap(z=c_notes[idx][:, order].T, x=t[idx], y=[res.vocab[d] for d in order],
                                       colorscale="Magma", colorbar=dict(title="intensity")))
            st.plotly_chart(time_axis(fig, "Note intensity heat map"), width="stretch")
        st.caption("The share chart always adds up to 100 %, so it shows the make-up of the scent but hides "
                   "fading: a faint smell at 24 h looks as full as a strong one at 1 minute. The heat map "
                   "keeps absolute intensity.")

with tab_base:
    st.subheader("Baseline vs full model: which note leads, and when")
    base = baseline(mixture_id, tuple(ingredients), tuple(weights), curated, cfg_items)
    full_segs = dominant_note_segments(res, rank=0)
    base_segs = baseline_segments(base, rank=0)
    rows_spec = (("Full model", 1, full_segs), ("Baseline", 0, base_segs))

    fig = go.Figure()
    for _, row_y, segs in rows_spec:
        for t0, t1, lab in segs:
            fig.add_trace(go.Scatter(
                x=[t0, t1, t1, t0, t0], y=[row_y - 0.4, row_y - 0.4, row_y + 0.4, row_y + 0.4, row_y - 0.4],
                fill="toself", mode="lines", line=dict(width=0), fillcolor=note_colour.get(lab, "#e0e0e0"),
                hoverinfo="skip", showlegend=False))
            if (x_lab := segment_label_x(t0, t1)) is not None:
                fig.add_trace(go.Scatter(x=[x_lab], y=[row_y], mode="text", text=[lab],
                                         textfont=dict(color="black", size=12), hoverinfo="skip", showlegend=False))
    full_by_t = np.array([lab_at(j, 0) for j in range(len(t))])
    base_by_t = np.array(baseline_dominant(base)[1:])
    fig.add_trace(go.Scatter(
        x=t, y=np.full(len(t), 0.5), mode="markers", marker=dict(size=1, opacity=0), showlegend=False, name="",
        text=[f"<b>{fmt_time(tt)}</b><br>full: <b>{f}</b><br>baseline: <b>{b}</b>"
              for tt, f, b in zip(t, full_by_t, base_by_t)],
        hovertemplate="%{text}<extra></extra>"))
    time_axis(fig, "Strongest note over time")
    fig.update_layout(height=280, hovermode="x unified", showlegend=False)
    fig.update_yaxes(range=[-0.6, 1.6], tickvals=[1, 0], ticktext=["Full model", "Baseline"], showgrid=False,
                     zeroline=False, fixedrange=True)
    fig.update_xaxes(showspikes=True, spikemode="across", spikesnap="cursor", spikethickness=1,
                     spikecolor="grey", unifiedhovertitle=dict(text="time after application"))
    st.plotly_chart(fig, width="stretch")

    def handovers(segs):
        return " → ".join(f"{lab} (from {fmt_time(t0)})" if k else lab for k, (t0, _, lab) in enumerate(segs))

    agree = float(np.mean(full_by_t == base_by_t)) * 100
    st.dataframe(pd.DataFrame({
        "model": ["Full model", "Baseline"],
        "strongest note, in order (with handover times)": [handovers(full_segs), handovers(base_segs)],
    }), hide_index=True, width="stretch")
    st.markdown(f"**Agreement:** the two models name the same strongest note for **{agree:.0f} %** of the "
                f"time axis (1 s to 48 h, log-spaced).")
    st.caption("Baseline = the simplest version: each ingredient evaporates on its own at a rate set by its "
               "vapour pressure (no solvent or mixture effect), intensity = log10(odour value) above threshold, "
               "and the note is that of the single strongest ingredient (no summing over ingredients). "
               "Both models use each ingredient's main descriptor only. Its intensity is on a different scale, so "
               "compare which note leads and when, not absolute strength. Grey = nothing perceived. "
               "The full model assumes ideal mixing: each ingredient evaporates in proportion to its share of "
               "the liquid film (mole fraction, Raoult's law) times its vapour pressure, with no attraction or "
               "repulsion between molecules (activity coefficient = 1). The solvent (DPG) is just another "
               "ingredient with no smell: it dilutes the others, and as it evaporates they become more "
               "concentrated. Neither model includes perceptual mixture effects such as masking or blending.")

with tab_time:
    s = summary.copy()
    s["end_h"] = s["last_perceived_h"].fillna(0)
    s = s.sort_values("t50_mass_h")
    fig = go.Figure()
    for cls, colour in CLASS_COLOUR.items():
        sub = s[s["note_class"] == cls]
        if sub.empty:
            continue
        fig.add_trace(go.Bar(y=sub["ingredient"].str.title(), x=sub["end_h"] * 3600, base=1, orientation="h",
                             marker_color=colour, name=f"{cls}: perceived (OV ≥ 1)"))
    fin = s[np.isfinite(s["t50_mass_h"])]
    fig.add_trace(go.Scatter(y=fin["ingredient"].str.title(), x=fin["t50_mass_h"] * 3600, mode="markers",
                             marker=dict(symbol="line-ns-open", size=16, color="black", line=dict(width=3)),
                             name="50 % evaporated"))
    fig.update_layout(barmode="overlay")
    time_axis(fig, "When each ingredient is perceived (bar) and half-evaporated (tick)")
    fig.update_yaxes(autorange="reversed")
    st.plotly_chart(fig, width="stretch")
    st.caption(f"Class by time to 50 % evaporated: top ≤ {res.cfg.top_max_h} h, heart ≤ {res.cfg.heart_max_h} h, base beyond.")
    st.dataframe(summary[["ingredient", "note_class", "weight_pct", "initial_mole_fraction", "t50_mass_h",
                          "initial_odour_value", "last_perceived_h"]].round(3),
                 hide_index=True, width="stretch")

with tab_hs:
    c = res.conc_ppb[0]
    fig = band_figure(t, c[1:], None, None, names, PALETTE, ylog=True, title="Headspace above the film (ppb v/v)")
    fig.update_yaxes(title="ppb", range=[-4, 6])
    st.plotly_chart(fig, width="stretch")
    st.caption("Step 1 (physics): Raoult's law, activity coefficients = 1, central vapour pressures (no band). The solvent (DPG) dilutes everything and, as it "
               "evaporates, raises the other ingredients' headspace.")

with tab_data:
    cols = ["role", "identity_name", "identity_confidence", "vp_pa_25c", "vp_pa_low", "vp_pa_high", "vp_confidence", "vp_verified",
            "vp_source_used", "vp_source", "odt_ppb", "odt_ppb_low", "odt_ppb_high", "odt_confidence", "odt_verified", "odt_source", "descriptors", "notes"]
    dq = res.curated[[c for c in cols if c in res.curated.columns]]

    def colour(v):
        return f"background-color: {CONF_COLOUR[v]}" if v in CONF_COLOUR else ""

    st.dataframe(dq.style.map(colour, subset=[c for c in dq.columns if c.endswith("confidence")]),
                 width="stretch")
    st.caption("Confidence: green = high, yellow = medium, orange = low, red = guess. "
               "See data/curated/PROVENANCE.md for sources and conflicts.")

st.divider()
st.caption("**Ingredients → notes.** Each ingredient counts 100 % for its main (first) descriptor; a note's "
           "odour values are added over the ingredients that share it, then turned into intensity with one "
           "dose-response curve (simple additivity of odour values is an assumption: no masking or synergy). Future versions could split each ingredient's intensity across all its descriptors with weights (e.g. 1 / 0.6 / 0.4 / 0.25) instead of using the main descriptor only.")
