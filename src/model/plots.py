from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .forecast import ForecastResult, _bands  # noqa: E402


def _time_axis(ax):
    ax.set_xscale("log")
    ticks = [60, 600, 3600, 6 * 3600, 24 * 3600, 48 * 3600]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["1 min", "10 min", "1 h", "6 h", "24 h", "48 h"])
    ax.set_xlabel("time after application")
    ax.grid(True, which="major", alpha=0.3)


def _colors(n):
    cmap = plt.get_cmap("tab20")
    return [cmap(i % 20) for i in range(n)]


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


def plot_notes(res: ForecastResult, path: Path, top_n: int = 8) -> None:
    t = res.times_s[1:]
    c = res.notes[0, 1:, :]
    order = np.argsort(-c.max(axis=0))[:top_n]
    total = c.sum(axis=1, keepdims=True)
    share = np.divide(c, total, out=np.zeros_like(c), where=total > 0)
    other = 1 - share[:, order].sum(axis=1)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 8), sharex=True)
    cols = _colors(top_n)
    ax1.stackplot(t, *[share[:, d] for d in order], other, labels=[res.vocab[d] for d in order] + ["other"],
                  colors=cols + [(0.85, 0.85, 0.85, 1)])
    ax1.set_ylabel("share of note profile")
    ax1.set_ylim(0, 1)
    ax1.set_title(f"{res.mixture_id}: note profile over time (central run)")
    ax1.legend(fontsize=7, ncol=3, loc="lower left")
    _, lo, _, hi = _bands(res.notes, res.cfg)
    for d, col in zip(order, cols):
        ax2.plot(t, c[:, d], color=col, label=res.vocab[d])
        ax2.fill_between(t, lo[1:, d], hi[1:, d], color=col, alpha=0.12, linewidth=0)
    ax2.set_ylabel("note intensity")
    ax2.set_ylim(bottom=0)
    _time_axis(ax2)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
