from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .forecast import ForecastResult, _bands, dominant_note_segments, overall_intensity  # noqa: E402


def _time_axis(ax):
    ax.set_xscale("log")
    ticks = [60, 600, 3600, 6 * 3600, 24 * 3600, 48 * 3600]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["1 min", "10 min", "1 h", "6 h", "24 h", "48 h"])
    ax.set_xlabel("time after application (log scale)")
    ax.grid(True, which="major", alpha=0.3)


def _colors(n):
    # tab20 without its two greys (indices 14, 15): grey is reserved for "nothing perceived"
    cmap = plt.get_cmap("tab20")
    idx = [i for i in range(20) if i not in (14, 15)]
    return [cmap(idx[i % len(idx)]) for i in range(n)]


def plot_headspace(res: ForecastResult, path: Path) -> None:
    t = res.times_s[1:]
    c, lo, _, hi = _bands(res.conc_ppb, res.cfg)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for k, (ing, col) in enumerate(zip(res.ingredients, _colors(len(res.ingredients)))):
        ax.plot(t, c[1:, k], color=col, label=ing.title())
        ax.fill_between(t, lo[1:, k], hi[1:, k], color=col, alpha=0.12, linewidth=0)
    ax.set_yscale("log")
    ax.set_ylim(bottom=1e-4)
    ax.set_ylabel("headspace above film (ppb v/v)")
    ax.set_title(f"{res.mixture_id}: headspace concentration (line = central, band = 5-95 %)")
    _time_axis(ax)
    ax.legend(fontsize=7, ncol=2, loc="lower left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_intensity(res: ForecastResult, path: Path) -> None:
    t = res.times_s[1:]
    c, lo, _, hi = _bands(res.intensity, res.cfg)
    odorant = [k for k, ing in enumerate(res.ingredients) if res.curated.loc[ing].role != "solvent"]
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for k, col in zip(odorant, _colors(len(odorant))):
        ax.plot(t, c[1:, k], color=col, label=res.ingredients[k].title())
        ax.fill_between(t, lo[1:, k], hi[1:, k], color=col, alpha=0.12, linewidth=0)
    ax.set_ylim(0, res.cfg.intensity_max)
    ax.set_ylabel(f"perceived intensity (0-{res.cfg.intensity_max:g}, {res.cfg.psychophysics})")
    ax.set_title(f"{res.mixture_id}: perceived intensity per ingredient (band = 5-95 %)")
    _time_axis(ax)
    ax.legend(fontsize=7, ncol=2, loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_notes(res: ForecastResult, path: Path, top_n: int = 6) -> None:
    """Main forecast figure: dominant-note ribbon, note curves with bands and
    overall strength, and (bottom, secondary) the note-profile share."""
    t = res.times_s[1:]
    c = res.notes[0, 1:, :]
    order_all = np.argsort(-c.max(axis=0))
    in_ribbon = {lab for rank in (0, 1) for _, _, lab in dominant_note_segments(res, rank=rank)}
    order = [d for i, d in enumerate(order_all) if i < top_n or res.vocab[d] in in_ribbon]
    colour = {res.vocab[d]: col for d, col in zip(order_all, _colors(len(order_all)))}
    colour["none perceived"] = (0.88, 0.88, 0.88, 1)

    fig, (ax0, ax1, ax2) = plt.subplots(3, 1, figsize=(9, 10), sharex=True,
                                        gridspec_kw={"height_ratios": [0.9, 2.2, 1.6]})
    for y, rank in ((1, 0), (0, 1)):
        for t0, t1, lab in dominant_note_segments(res, rank=rank):
            ax0.broken_barh([(t0, t1 - t0)], (y - 0.4, 0.8), color=colour.get(lab, "grey"))
            if np.log10(t1 / t0) > 0.35:
                ax0.text(np.sqrt(t0 * t1), y, lab, ha="center", va="center", fontsize=8)
    ax0.set_yticks([1, 0], ["strongest", "2nd"])
    ax0.set_ylim(-0.6, 1.6)
    ax0.set_title(f"{res.mixture_id}: forecast of dominant notes over time")

    _, lo, _, hi = _bands(res.notes, res.cfg)
    for d in order:
        col = colour[res.vocab[d]]
        ax1.plot(t, c[:, d], color=col, label=res.vocab[d])
        ax1.fill_between(t, lo[1:, d], hi[1:, d], color=col, alpha=0.12, linewidth=0)
    oc, olo, _, ohi = _bands(overall_intensity(res)[..., None], res.cfg)
    ax1.plot(t, oc[1:, 0], "k--", lw=2, label="overall strength (strongest ingredient)")
    ax1.fill_between(t, olo[1:, 0], ohi[1:, 0], color="k", alpha=0.07, linewidth=0)
    ax1.set_ylabel("note intensity (sum over ingredients)")
    ax1.set_ylim(bottom=0)
    ax1.legend(fontsize=7, ncol=2, loc="upper right")
    ax1.grid(True, alpha=0.3)

    total = c.sum(axis=1, keepdims=True)
    share = np.divide(c, total, out=np.zeros_like(c), where=total > 0)
    other = 1 - share[:, order].sum(axis=1)
    ax2.stackplot(t, *[share[:, d] for d in order], other, labels=[res.vocab[d] for d in order] + ["other"],
                  colors=[colour[res.vocab[d]] for d in order] + [(0.85, 0.85, 0.85, 1)])
    ax2.set_ylabel("share (hides fading)")
    ax2.set_ylim(0, 1)
    _time_axis(ax2)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_dose_response(res: ForecastResult, path: Path, t_s: float = 3600.0) -> None:
    """Dose-response curve (intensity vs odour value) with each odorant placed on it at t_s."""
    from .forecast import dose_response_points
    from .perception import intensity

    ov_min, ov_max = 1e-2, 1e6
    grid = np.geomspace(ov_min, ov_max, 400)
    pts = dose_response_points(res, t_s)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(grid, intensity(grid, res.cfg), color="0.5", lw=3, label=f"{res.cfg.psychophysics} curve")
    ax.axvline(1, color="0.6", ls=":", label="threshold (OV = 1)")
    if res.cfg.psychophysics == "hill":
        ax.axvline(res.cfg.hill_ov50, color="0.6", ls="--", label=f"half of max (OV = {res.cfg.hill_ov50:g})")
    hidden = []
    for k, (r, col) in enumerate(zip(pts.itertuples(), _colors(len(pts)))):
        if r.odour_value < ov_min:
            hidden.append(r.ingredient.title())
            continue
        lo = max(r.odour_value - max(r.odour_value_p05, ov_min), 0)
        hi = max(r.odour_value_p95 - r.odour_value, 0)
        ax.errorbar(r.odour_value, r.intensity, xerr=[[lo], [hi]], fmt="o", color=col, ms=7, capsize=3)
        ax.annotate(r.ingredient.title(), (r.odour_value, r.intensity), fontsize=7, color=col,
                    fontweight="bold", xytext=(7, 4 if k % 2 == 0 else -11), textcoords="offset points")
    ax.set_xscale("log")
    ax.set_xlim(ov_min, ov_max)
    ax.set_ylim(0, res.cfg.intensity_max + 0.5 if res.cfg.psychophysics == "hill" else None)
    ax.set_xlabel("odour value OV = headspace ÷ odour threshold")
    ax.set_ylabel("perceived intensity (0-10)")
    when = f"{t_s / 3600:g} h" if t_s >= 3600 else f"{t_s / 60:g} min"
    title = f"{res.mixture_id}: dose-response, ingredients placed at {when} (whiskers = 5-95 % OV)"
    if hidden:
        title += f"\nnot shown (OV < 0.01): {', '.join(hidden)}"
    ax.set_title(title, fontsize=10)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
