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
from src.model.config import ModelConfig
from src.model.forecast import (
    _bands,
    dominant_note_segments,
    dose_response_points,
    ingredient_summary,
    overall_intensity,
    load_curated,
    run_mixture,
)

WORKBOOK = paths.RAW_DIR / "Lead DS - Technical Case Study - Data.xlsx"
TICKS = [60, 600, 3600, 6 * 3600, 24 * 3600, 48 * 3600]
TICK_TEXT = ["1 min", "10 min", "1 h", "6 h", "24 h", "48 h"]
CONF_COLOUR = {"high": "#c8e6c9", "medium": "#fff59d", "low": "#ffcc80", "guess": "#ef9a9a"}
CLASS_COLOUR = {"top": "#4fc3f7", "heart": "#f06292", "base": "#8d6e63", "solvent": "#bdbdbd"}
PALETTE = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b",
    "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#393b79", "#637939",
]

st.set_page_config(page_title="Temporal Olfactory Forecaster", layout="wide")


@st.cache_data
def get_formulas() -> pd.DataFrame:
    return load_formulas(WORKBOOK)


@st.cache_data
def get_curated() -> pd.DataFrame:
    return load_curated()


@st.cache_data(show_spinner="Running forecast...")
def forecast(mixture_id, ingredients, weights, curated, cfg_items):
    cfg = ModelConfig(**dict(cfg_items))
    res = run_mixture(mixture_id, list(ingredients), np.array(weights), curated, cfg)
    return res, ingredient_summary(res)


def time_axis(fig, title=""):
    fig.update_xaxes(type="log", tickvals=TICKS, ticktext=TICK_TEXT, title="time after application")
    fig.update_layout(title=title, height=480, margin=dict(l=10, r=10, t=50, b=10), legend=dict(font=dict(size=10)))
    return fig


def band_figure(t, central, lo, hi, names, colours, ylog=False, title=""):
    fig = go.Figure()
    for k, name in enumerate(names):
        c = colours[k % len(colours)]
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
curated_base = get_curated()

st.sidebar.title("Forecast settings")
mixture_id = st.sidebar.selectbox("Mixture", sorted(formulas["mixture_id"].unique()))
mix = formulas[formulas["mixture_id"] == mixture_id]
ingredients = mix["ingredient_normalized"].tolist()

st.sidebar.subheader("Dosage (wt %)")
renormalise = st.sidebar.checkbox(
    "Renormalise to 100 %", value=True,
    help="On: the applied amount stays the same and the slider changes the composition. "
         "Off: extra material is added on top (applied amount scales with the formula total).")
weights = []
for ing, w0 in zip(ingredients, mix["weight_pct"]):
    weights.append(st.sidebar.slider(ing.title(), 0.0, max(60.0, float(w0) * 2), float(w0), 0.05, key=f"w_{mixture_id}_{ing}"))
total = float(sum(weights))
st.sidebar.caption(f"Formula total: {total:.2f} %" + (" (renormalised to 100 %)" if renormalise else ""))

st.sidebar.subheader("Conditions")
temp_c = st.sidebar.slider("Temperature (°C)", 20.0, 37.0, 25.0, 0.5,
                           help="32 °C ≈ skin. Vapour pressures are scaled from 25 °C with one generic ΔHvap.")
load = st.sidebar.slider("Applied dose (mg/cm²)", 0.1, 5.0, 1.0, 0.1)
k = st.sidebar.select_slider("Evaporation mass-transfer coefficient k (m/s)",
                             options=[0.001, 0.002, 0.005, 0.01, 0.02], value=0.005,
                             help="Still air ≈ 0.001-0.01. All time scales scale with dose / k.")
dilution = st.sidebar.select_slider("Fraction of surface headspace reaching the nose",
                                    options=[0.001, 0.01, 0.1, 1.0], value=1.0)

st.sidebar.subheader("Perception")
psycho = st.sidebar.radio("Dose-response", ["hill", "stevens"], horizontal=True)
ov50 = st.sidebar.select_slider("Hill: odour value at half-max", options=[10.0, 30.0, 100.0, 300.0, 1000.0], value=100.0)
n_exp = st.sidebar.slider("Exponent n", 0.2, 1.0, 0.5, 0.05)
n_mc = st.sidebar.select_slider("Monte Carlo draws (uncertainty bands)", options=[0, 25, 50, 100, 200], value=50)

# ---------------------------------------------------------------------------
# Data overrides
# ---------------------------------------------------------------------------
st.title("Temporal Olfactory Forecaster")
st.caption("Raoult evaporation from a thin film → headspace → odour value → perceived intensity → notes. "
           "Lines = central values, bands = 5-95 % over the data ranges. Indicative, uncalibrated.")

with st.expander("Override vapour pressure / odour threshold per ingredient"):
    st.write("Edit the central values. Low/high ranges are scaled by the same factor.")
    cur = curated_base.loc[ingredients]
    edit = st.data_editor(
        pd.DataFrame({"vp_pa_25c": cur["vp_pa_25c"], "odt_ppb": cur["odt_ppb"]}),
        key=f"ovr_{mixture_id}", width="stretch",
        column_config={"vp_pa_25c": st.column_config.NumberColumn("Psat 25 °C (Pa)", format="%.4g"),
                       "odt_ppb": st.column_config.NumberColumn("Odour threshold (ppb)", format="%.4g")},
    )
curated = curated_base.copy()
for ing in ingredients:
    for col, lo, hi in (("vp_pa_25c", "vp_pa_low", "vp_pa_high"), ("odt_ppb", "odt_ppb_low", "odt_ppb_high")):
        new, old = edit.loc[ing, col], curated_base.loc[ing, col]
        if pd.notna(new) and pd.notna(old) and old > 0 and new > 0 and new != old:
            f = new / old
            curated.loc[ing, [col, lo, hi]] = curated_base.loc[ing, [col, lo, hi]].to_numpy(float) * f

cfg_items = tuple(sorted(dict(
    temperature_k=273.15 + temp_c,
    film_load_kg_m2=load * 0.01 * ((total / 100.0) if not renormalise else 1.0),
    mass_transfer_coeff_m_s=k,
    nose_dilution=dilution,
    psychophysics=psycho,
    hill_ov50=ov50,
    hill_n=n_exp,
    stevens_n=n_exp,
    n_monte_carlo=n_mc,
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
tab_notes, tab_hs, tab_int, tab_time, tab_data = st.tabs([
    "Forecast: dominant notes over time",
    "How it gets there ① Headspace",
    "How it gets there ② Perceived intensity",
    "Top / heart / base",
    "How much to trust it: data quality",
])

with tab_int:
    c, lo, _, hi = _bands(res.intensity, res.cfg)
    odor = [i for i, n in enumerate(names) if res.curated.loc[n, "role"] != "solvent"]
    fig = band_figure(t, c[1:, odor], lo[1:, odor], hi[1:, odor], [names[i] for i in odor], PALETTE,
                      title="Perceived intensity per ingredient (0-10)")
    fig.update_yaxes(title="intensity", range=[0, res.cfg.intensity_max if psycho == "hill" else None])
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
    fig.add_trace(go.Scatter(x=grid, y=intensity_curve(grid, res.cfg), name=f"{psycho} curve",
                             line=dict(color="#9e9e9e", width=3), hoverinfo="skip"))
    fig.add_vline(x=1, line_dash="dot", line_color="grey", annotation_text="threshold (OV = 1)",
                  annotation_position="top left")
    if psycho == "hill":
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
                         array=[max(r.odour_value_p95 - r.odour_value, 0)],
                         arrayminus=[max(r.odour_value - max(r.odour_value_p05, ov_min), 0)],
                         thickness=1.5, width=4),
            hovertemplate=(f"{r.ingredient.title()}<br>odour value %{{x:.3g}} "
                           f"(5-95 %: {r.odour_value_p05:.3g}-{r.odour_value_p95:.3g})"
                           "<br>intensity %{y:.2f}<extra></extra>")))
    fig.update_xaxes(type="log", range=[np.log10(ov_min), np.log10(ov_max)],
                     title="odour value OV = headspace concentration ÷ odour threshold (log scale)")
    fig.update_yaxes(title="perceived intensity (0-10)", range=[0, res.cfg.intensity_max + 0.5]
                     if psycho == "hill" else None)
    fig.update_layout(height=520, margin=dict(l=10, r=10, t=30, b=10), showlegend=False)
    st.plotly_chart(fig, width="stretch")
    note = ""
    if len(hidden):
        note = " Not shown (odour value below 0.01, i.e. evaporated or far below threshold): " + \
               ", ".join(hidden["ingredient"].str.title()) + "."
    st.caption("Odour value = how many times the concentration in the air exceeds the smallest amount a person "
               "can detect (OV = 1 is the threshold). Intensity rises steeply just above threshold and then "
               "flattens: doubling an already strong smell adds little, because the nose saturates. Whiskers = "
               "5-95 % odour-value range from the uncertain vapour pressures and thresholds. The solvent (DPG) "
               "has no odour and is left out." + note)

with tab_notes:
    c_notes = res.notes[0, 1:, :]
    order = np.argsort(-c_notes.max(axis=0))
    note_colour = {res.vocab[d]: PALETTE[j % len(PALETTE)] for j, d in enumerate(order)}
    note_colour["none perceived"] = "#e0e0e0"

    st.subheader("Which notes a person smells, and when")

    # (1) dominant-note ribbon
    fig = go.Figure()
    shown = set()
    for row, rank in (("Strongest note", 0), ("2nd strongest", 1)):
        for t0, t1, lab in dominant_note_segments(res, rank=rank):
            wide = np.log10(t1 / t0) > 0.35
            fig.add_trace(go.Bar(
                y=[row], x=[t1 - t0], base=[t0], orientation="h", name=lab, legendgroup=lab,
                showlegend=lab not in shown, marker_color=note_colour.get(lab, "#999"),
                text=lab if wide else "", textposition="inside", insidetextanchor="middle",
                hovertemplate=f"{lab}<br>%{{base:.0f}} s → %{{x:.0f}} s<extra></extra>"))
            shown.add(lab)
    fig.update_layout(barmode="overlay", height=230, bargap=0.25)
    time_axis(fig, "Dominant notes over time")
    fig.update_layout(height=230, showlegend=False)
    fig.update_yaxes(autorange="reversed")
    st.plotly_chart(fig, width="stretch")
    st.caption("The note with the highest predicted intensity at each moment (top row) and the runner-up "
               "(bottom row). Grey = nothing above intensity 0.5.")

    # (2) + (3) note curves with bands and overall strength
    n_top = st.slider("Number of notes to show", 2, min(12, len(order)), min(5, len(order)), key="n_top_notes")
    c_all, lo_all, _, hi_all = _bands(res.notes, res.cfg)
    sel = order[:n_top]
    fig = band_figure(t, c_all[1:, sel], lo_all[1:, sel], hi_all[1:, sel], [res.vocab[d] for d in sel],
                      [note_colour[res.vocab[d]] for d in sel], title="Note intensity over time")
    oc, olo, _, ohi = _bands(overall_intensity(res)[..., None], res.cfg)
    fig.add_trace(go.Scatter(x=np.r_[t, t[::-1]], y=np.r_[ohi[1:, 0], olo[::-1][:-1, 0]], fill="toself",
                             fillcolor="black", opacity=0.08, line=dict(width=0), hoverinfo="skip", showlegend=False))
    fig.add_trace(go.Scatter(x=t, y=oc[1:, 0], name="Overall strength", line=dict(color="black", dash="dash", width=2.5)))
    fig.update_yaxes(title="intensity (notes = sum over ingredients)", rangemode="tozero")
    st.plotly_chart(fig, width="stretch")
    st.caption("Coloured lines: each note's intensity (sum of its ingredients' intensities, split by their "
               "descriptors); bands = 5-95 % over the uncertain vapour pressures and thresholds. "
               "Dashed black: overall strength = the strongest single ingredient (blends smell close to "
               "their strongest component, not the sum), so you can see the fragrance fade.")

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
                          "t50_mass_h_p05", "t50_mass_h_p95", "initial_odour_value", "last_perceived_h"]].round(3),
                 hide_index=True, width="stretch")

with tab_hs:
    c, lo, _, hi = _bands(res.conc_ppb, res.cfg)
    fig = band_figure(t, c[1:], lo[1:], hi[1:], names, PALETTE, ylog=True, title="Headspace above the film (ppb v/v)")
    fig.update_yaxes(title="ppb", range=[-4, 6])
    st.plotly_chart(fig, width="stretch")
    st.caption("Step 1 (physics): Raoult's law, activity coefficients = 1. The solvent (DPG) dilutes everything and, as it "
               "evaporates, raises the other ingredients' headspace.")

with tab_data:
    cols = ["role", "identity_name", "identity_confidence", "vp_pa_25c", "vp_pa_low", "vp_pa_high", "vp_confidence", "vp_verified",
            "vp_source", "odt_ppb", "odt_ppb_low", "odt_ppb_high", "odt_confidence", "odt_verified", "odt_source", "descriptors", "notes"]
    dq = res.curated[[c for c in cols if c in res.curated.columns]]

    def colour(v):
        return f"background-color: {CONF_COLOUR[v]}" if v in CONF_COLOUR else ""

    st.dataframe(dq.style.map(colour, subset=[c for c in dq.columns if c.endswith("confidence")]),
                 width="stretch")
    st.caption("Confidence: green = high, yellow = medium, orange = low, red = guess. "
               "See data/curated/PROVENANCE.md for sources and conflicts.")
