"""Draw the figures of the Explained pages and write the data their widgets read.

    uv run python docs/_scripts/explained.py               # every page
    uv run python docs/_scripts/explained.py --page knee   # one page (see PAGES)

Runs on 10x's raw matrices of PBMC 1k (whole cells) and mouse spinal cord nuclei, which
tests/datasets.py downloads on first use. Writes docs/assets/explained/*.png and
docs/assets/explained/curves/*.json, and prints every number the pages quote, so the prose can be
checked against it.

The pages derive identities: on the cumulative curve, the farthest point from a chord is the last
barcode above a mean. Each is asserted here against the methods' own functions on both matrices.
A change to a method that would make a page wrong stops this script, instead of leaving the page
quietly out of date.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import sc_droplets as scd  # noqa: E402
from sc_droplets.counts import Droplets  # noqa: E402
from sc_droplets.methods import alevinfry, dropseq, umitools, zumis  # noqa: E402
from sc_droplets.pl.knee import PALETTE  # noqa: E402
from datasets import filtered_barcodes, raw_path  # noqa: E402

OUT = ROOT / "docs" / "assets" / "explained"
DATA = OUT / "curves"
DPI = 100

BLUE, VERMILLION, GREEN, PURPLE, ORANGE, SKY = PALETTE[:6]
GREY = "#8c8c8c"
LIGHT = "#d0d0d0"
TRUTH_COLOURS = {"cell": BLUE, "empty": ORANGE, "low": GREY}
TRUTH_LABELS = {"cell": "cells", "empty": "empty droplets (soup)", "low": "stray barcodes"}

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "figure.dpi": DPI,
})

#: Numbers the pages quote, printed at the end.
NUMBERS: Dict[str, object] = {}


def note(key: str, value) -> None:
    NUMBERS[key] = value


# ---------------------------------------------------------------------------
# Samples
# ---------------------------------------------------------------------------


@dataclass
class Sample:
    key: str
    label: str
    adata: object
    totals: np.ndarray  # per barcode, in matrix order (UMIs)
    c: np.ndarray  # totals above 0, decreasing, ties in matrix order (int64)
    tenx_ranks: np.ndarray  # 1-based ranks of 10x's cells in `c`
    rank_of: np.ndarray  # per barcode, in matrix order: its 1-based rank in `c` (0 without a count)
    tenx: np.ndarray  # per barcode, in matrix order: called by 10x
    calls: Dict[str, object] = field(default_factory=dict)

    @property
    def n(self) -> int:
        return int(self.c.size)

    @property
    def cum(self) -> np.ndarray:
        return np.cumsum(self.c)

    @property
    def ranks(self) -> np.ndarray:
        return np.arange(1, self.n + 1, dtype=np.float64)

    def call(self, spec: str):
        if spec not in self.calls:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                self.calls[spec] = scd.call(self.adata, spec, inplace=False)
        return self.calls[spec]


SAMPLES = {"pbmc": ("pbmc_1k_v3_3_0", "PBMC 1k"), "nuclei": ("spinal_cord_10_0", "spinal cord nuclei")}


def load(key: str) -> Sample:
    name, label = SAMPLES[key]
    adata = scd.read(raw_path(name))
    totals = Droplets.from_anndata(adata).values("umis")
    index, counts = umitools._observed(totals)  # the barcodes with a count, as the knee rules see them
    order = np.argsort(-counts, kind="stable")
    rank_of = np.full(totals.size, 0, dtype=np.int64)
    rank_of[index[order]] = np.arange(1, order.size + 1)
    tenx = adata.obs_names.isin(filtered_barcodes(name))
    sample = Sample(key, label, adata, totals, counts[order].astype(np.int64), np.sort(rank_of[tenx]), rank_of, tenx)
    note(f"{key}.barcodes_with_a_count", sample.n)
    note(f"{key}.barcodes", int(totals.size))
    note(f"{key}.tenx_cells", int(tenx.sum()))
    note(f"{key}.largest", int(sample.c[0]))
    return sample


def thin(n: int, most: int = 4000, log: bool = True) -> np.ndarray:
    """About `most` 0-based indices into a curve of n points, spaced evenly in log rank (or rank)."""
    if log:
        picks = np.round(np.logspace(0, math.log10(n), most)).astype(np.int64) - 1
    else:
        picks = np.linspace(0, n - 1, most).round().astype(np.int64)
    return np.unique(np.concatenate([picks, [0, n - 1]]))


def farthest(x: np.ndarray, y: np.ndarray, a: int = 0, b: Optional[int] = None) -> int:
    """The first index in [a, b] farthest from the chord through points a and b (b inclusive)."""
    b = x.size - 1 if b is None else b
    area = np.abs((x[b] - x[a]) * (y[a:b + 1] - y[a]) - (y[b] - y[a]) * (x[a:b + 1] - x[a]))
    return a + int(np.argmax(area))


def save(figure, name: str) -> None:
    figure.savefig(OUT / f"{name}.png", dpi=DPI, bbox_inches="tight")
    plt.close(figure)
    print(f"  {name}.png")


def rank_axes(ax, xlabel: str = "rank (log)", ylabel: str = "UMIs (log)") -> None:
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)


def draw_curve(ax, s: Sample, colour: str = GREY, lw: float = 1.4, label: Optional[str] = None, most: int = 4000):
    picks = thin(s.n, most)
    ax.plot(s.ranks[picks], s.c[picks], color=colour, lw=lw, label=label, zorder=1)


def draw_tenx(ax, s: Sample, label: bool = True):
    r = s.tenx_ranks
    ax.scatter(r, s.c[r - 1], s=3, color=BLUE, linewidths=0, zorder=2,
               label=f"10x's cells ({r.size:,})" if label else None)


# ---------------------------------------------------------------------------
# The identities the pages derive, checked against the methods' own code
# ---------------------------------------------------------------------------


def umitools_pass(c: np.ndarray, cum: np.ndarray, m: int) -> int:
    """UMI-tools' knee on the first m points of the cumulative curve, by the identity: the number
    of barcodes after the first whose count exceeds the mean of c_1 .. c_{m-1}."""
    mean = (cum[m - 1] - cum[0]) / (m - 1)
    return int(np.searchsorted(-c[1:m], -mean, side="left"))


def alevinfry_pass(c: np.ndarray, cum: np.ndarray, m: int) -> int:
    """alevin-fry's knee on the first m points: its line ends at x = 1, one step past the last
    point, so the mean divides by m; ties go to the last barcode (>=)."""
    mean = (cum[m - 1] - cum[0]) / m
    return int(np.searchsorted(-c[1:m], -mean, side="right"))


def iterate(step: Callable[[int], int], start: int, grow: Callable[[int], int]) -> List[Tuple[int, int]]:
    """Passes (window, knee) of a refit loop: knee = step(window), window = grow(knee)."""
    knee = step(start)
    passes = [(start, knee)]
    for _ in range(200):
        window = grow(knee)
        new = step(window)
        passes.append((window, new))
        if new == knee:
            break
        knee = new
    return passes


def check_identities(s: Sample) -> None:
    c, cum = s.c, s.cum
    # dropbead: the cells are the barcodes above the mean of the top 15,000.
    top = c[: dropseq.MAX_CELLS].astype(np.float64)
    mean = top.sum() / top.size
    by_rule = dropseq.estimate_cell_number(c.astype(np.float64))
    assert by_rule == int(np.sum(top > mean)), (s.key, "dropbead", by_rule)
    note(f"{s.key}.dropbead.mean", round(mean, 1))
    # the chord widget joins the window's first and last barcodes, as UMI-tools does
    note(f"{s.key}.chord_over_top_15000", umitools_pass(c, cum, dropseq.MAX_CELLS) + 1)
    note(f"{s.key}.dropbead.cells", by_rule)
    # UMI-tools: every pass is the mean rule; the loop is k -> f(min(3k, n)).
    knee, passes = umitools.distance_knee(c)
    for m, k in passes:
        assert umitools_pass(c, cum, m) == k, (s.key, "umitools", m, k)
    assert iterate(lambda m: umitools_pass(c, cum, m), s.n, lambda k: min(3 * k, s.n))[-1][1] == knee
    note(f"{s.key}.umitools.passes", [(int(m), int(k) + 1) for m, k in passes])
    note(f"{s.key}.umitools.first_mean", round((cum[-1] - cum[0]) / (s.n - 1), 2))
    # alevin-fry: the same with m in the denominator, >=, and windows of min(n - 1, 5k).
    knee, passes = alevinfry.get_knee(c)
    for m, k in passes:
        assert alevinfry_pass(c, cum, m) == k, (s.key, "alevin-fry", m, k)
    note(f"{s.key}.alevinfry.passes", [(int(m), int(k) + 1) for m, k in passes])
    # zUMIs: uik on the cumulative curve of the barcodes with at least 100 is the mean rule too.
    floor = int(np.sum(c >= zumis.N_READS_PER_CELL))
    window = c[:floor].astype(np.float64)
    mean = window[1:].mean()
    cut = s.call("zumis-cell-barcodes").thresholds["umis"]
    assert np.sum(c > mean) == np.sum(c >= cut), (s.key, "zumis")
    note(f"{s.key}.zumis.window", floor)
    note(f"{s.key}.zumis.mean", round(mean, 1))
    note(f"{s.key}.zumis.cells", int(np.sum(c >= cut)))


# ---------------------------------------------------------------------------
# The refit loop as a map: k -> f(c k)
# ---------------------------------------------------------------------------


def refit_map(s: Sample, multiplier: float, ks: np.ndarray, form: str = "umitools") -> np.ndarray:
    c, cum = s.c, s.cum
    if form == "umitools":
        return np.array([umitools_pass(c, cum, max(2, min(int(multiplier * k), s.n))) for k in ks])
    return np.array([alevinfry_pass(c, cum, max(2, min(int(multiplier * k), s.n - 1))) for k in ks])


def fixed_points(ks: np.ndarray, g: np.ndarray, smallest: int = 500) -> List[Tuple[int, str]]:
    """Where g crosses the diagonal (on the grid): stable where it crosses from above. A grid point
    that lands exactly on the diagonal is one crossing, not two."""
    side = np.sign(g - ks)
    found = []
    nonzero = np.flatnonzero(side != 0)
    for a, b in zip(nonzero[:-1], nonzero[1:]):
        if side[a] != side[b] and ks[a] >= smallest:
            exact = np.flatnonzero(side[a + 1:b] == 0)
            k = ks[a + 1 + exact[0]] if exact.size else (ks[b] if side[a] > 0 else ks[a])
            found.append((int(k), "stable" if side[a] > 0 else "unstable"))
    return found


def note_refits(s: Sample) -> None:
    """Where the refit loop settles for each whole multiplier, and how wide the map's range is."""
    c, cum = s.c, s.cum
    ends = {}
    for multiplier in range(2, 9):
        passes = iterate(lambda m: umitools_pass(c, cum, m), s.n, lambda k: max(2, min(multiplier * k, s.n)))
        ends[multiplier] = passes[-1][1] + 1
    note(f"{s.key}.refit.cells_by_multiplier", ends)
    windows = np.unique(np.round(np.logspace(math.log10(3000), math.log10(s.n), 300)).astype(np.int64))
    knees = [umitools_pass(c, cum, int(m)) + 1 for m in windows]
    note(f"{s.key}.refit.knee_range_windows_3000_to_all", [min(knees), max(knees)])
    knee, passes = umitools.distance_knee(c)
    note(f"{s.key}.umitools.pass_means", [round(float(cum[m - 1] - cum[0]) / (m - 1), 1) for m, _ in passes])
    last = passes[-1][0]
    note(f"{s.key}.umitools.last_window", int(last))
    note(f"{s.key}.umitools.last_mean", round((cum[last - 1] - cum[0]) / (last - 1), 1))
    note(f"{s.key}.umitools.cut", int(c[knee]))


def rho(a: np.ndarray) -> np.ndarray:
    """On a power-law curve c_i = i^-a, the share of a window that lies above its mean."""
    return (1 - a) ** (1 / a)


# ---------------------------------------------------------------------------
# The barcode-rank curve
# ---------------------------------------------------------------------------


def survival(c: np.ndarray, at) -> np.ndarray:
    """r(c): how many barcodes hold at least each count, read off totals sorted in decreasing
    order. It is also the rank of the last barcode with at least that count."""
    return np.searchsorted(-c, -np.asarray(at, dtype=np.float64), side="right")


def doublet_share(lam: float) -> float:
    """Poisson loading with lam cells per droplet: the share of droplets with a cell that hold
    two or more."""
    return 1 - lam * math.exp(-lam) / (1 - math.exp(-lam))


def lambda_for_doublets(share: float) -> float:
    lo, hi = 1e-9, 5.0
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if doublet_share(mid) < share else (lo, mid)
    return (lo + hi) / 2


SURVIVAL_AT = (1000, 300, 100, 30, 10, 3)
TOTAL_BINS = ((1, 1), (2, 2), (3, 9), (10, 29), (30, 99), (100, 299), (300, 999), (1000, None))
#: The barcodes that hold at least this many UMIs are the cells and the droplets of soup; below
#: it lie the stray barcodes (a lower floor for whole cells, whose soup is thinner).
DROPLET_FLOOR = {"pbmc": 3, "nuclei": 30}


def note_rank_counts(s: Sample) -> None:
    """How many barcodes hold how much, the rank curve on its side, and how many droplets the
    curve implies: the counts the rank-curve page quotes."""
    c, t = s.c, s.totals
    by_total = {}
    for lo, hi in TOTAL_BINS:
        inside = (c >= lo) & (c <= hi) if hi else (c >= lo)
        by_total[f"{lo}-{hi}" if hi else f"{lo}+"] = int(inside.sum())
    note(f"{s.key}.barcodes_by_total", by_total)
    r = survival(c, SURVIVAL_AT)
    for k, at in zip(r, SURVIVAL_AT):
        assert int(k) == int(np.sum(t >= at)), (s.key, "survival", at)
    note(f"{s.key}.survival", {at: int(k) for at, k in zip(SURVIVAL_AT, r)})
    cells = s.tenx_ranks.size
    droplets = int(survival(c, [DROPLET_FLOOR[s.key]])[0])  # cells and droplets of soup together
    note(f"{s.key}.cells_and_droplets", droplets)
    note(f"{s.key}.droplets_per_cell", round(droplets / cells, 1))
    lam = cells / droplets
    note(f"{s.key}.lambda", round(lam, 4))
    note(f"{s.key}.doublet_share_at_lambda", round(doublet_share(lam), 4))
    tenx = np.zeros(s.n, dtype=bool)
    tenx[s.tenx_ranks - 1] = True
    soup = c[~tenx & (c >= DROPLET_FLOOR[s.key])]
    note(f"{s.key}.soup_percentiles_50_90_99", [float(np.percentile(soup, q)) for q in (50, 90, 99)])
    note(f"{s.key}.smallest_tenx_cell", int(c[s.tenx_ranks - 1].min()))
    note(f"{s.key}.share_of_umis_in_tenx_cells", round(float(c[tenx].sum() / c.sum()), 3))
    note(f"{s.key}.share_of_umis_in_one_or_two", round(float(c[c <= 2].sum() / c.sum()), 4))
    note(f"{s.key}.barcodes_with_one_or_two", int(np.sum(c <= 2)))
    note(f"{s.key}.not_called_at_or_above_floor", int(np.sum(~tenx & (c >= DROPLET_FLOOR[s.key]))))
    top, bottom = survival(c, [1000, 30])
    note(f"{s.key}.decades_of_rank_from_1000_to_30_umis", round(math.log10(bottom / top), 2))


#: 10x's multiplet rates for 3' v3.1 at 1,000 and 10,000 cells recovered (user guide CG000204).
MULTIPLET_RATES = (0.008, 0.076)
#: The cells its guide loads for those recoveries (about 60 % are recovered).
LOADED = (1600, 16000)
#: Droplets per channel, about (Zheng et al. 2017), for the page's worked example.
DROPLETS = 100_000
#: The loads the page draws: 10x's two, and as many cells as droplets.
LOADS = (0.016, 0.16, 1.0)


def poisson_shares(lam: float) -> Tuple[float, float, float]:
    """Poisson loading with lam cells per droplet: the shares of droplets with no cell, one cell,
    and two or more."""
    empty, one = math.exp(-lam), lam * math.exp(-lam)
    return empty, one, 1 - empty - one


def note_poisson() -> None:
    lam = lambda_for_doublets(0.01)
    note("poisson.lambda_for_1pct_doublets", round(lam, 4))
    note("poisson.empty_at_1pct_doublets", round(math.exp(-lam), 3))
    for rate in MULTIPLET_RATES:
        lam = lambda_for_doublets(rate)
        note(f"poisson.at_{rate}_multiplets", {"lambda": round(lam, 3), "empty": round(math.exp(-lam), 3)})
    note("poisson.droplets_implied_by_10x", {n: round(n / lambda_for_doublets(rate)) for n, rate in
                                             zip(LOADED, MULTIPLET_RATES)})
    per = {}
    for lam in LOADS:
        empty, one, more = poisson_shares(lam)
        per[lam] = {"empty": round(DROPLETS * empty), "one": round(DROPLETS * one), "two_or_more": round(DROPLETS * more),
                    "doublet_share": round(doublet_share(lam), 4)}
    note(f"poisson.per_{DROPLETS}_droplets", per)
    note("toy.median_ratio", round(TOY["cell_umis"] / TOY["empty_umis"]))


def fig_rank_loading() -> None:
    """Droplets at three loads, as random draws, above the share of each kind against the load."""
    fig = plt.figure(figsize=(10.5, 6.8))
    grid = fig.add_gridspec(2, 3, height_ratios=[1.05, 1], hspace=0.42, wspace=0.12)
    empty_fill, one_fill, more_fill = "#ffffff", "#dceaf6", "#fbe3d6"
    for column, lam in enumerate(LOADS):
        ax = fig.add_subplot(grid[0, column])
        k = np.random.default_rng(column + 1).poisson(lam, 200)
        for index, cells in enumerate(k):
            x, y = index % 20, 9 - index // 20
            fill, edge = (empty_fill, LIGHT) if cells == 0 else (one_fill, BLUE) if cells == 1 else (more_fill, VERMILLION)
            ax.add_patch(plt.Circle((x, y), 0.42, facecolor=fill, edgecolor=edge, lw=0.8))
            for j in range(int(cells)):
                angle = 2 * math.pi * j / max(int(cells), 1)
                dx, dy = (0.0, 0.0) if cells == 1 else (0.2 * math.cos(angle), 0.2 * math.sin(angle))
                ax.add_patch(plt.Circle((x + dx, y + dy), 0.09, color=BLUE if cells == 1 else VERMILLION))
        ax.set_xlim(-0.6, 19.6)
        ax.set_ylim(-0.6, 9.6)
        ax.set_aspect("equal")
        ax.axis("off")
        loaded = round(lam * DROPLETS)
        ax.set_title(f"{loaded:,} cells into {DROPLETS:,} droplets\n" + r"load $\lambda$" + f" = {lam:g}", fontsize=9.5)
        ax.text(9.5, -1.2, f"of these 200: {np.sum(k == 0)} empty,\n{np.sum(k == 1)} with one cell, {np.sum(k >= 2)} with two or more",
                ha="center", va="top", fontsize=8.5)
        note(f"poisson.grid_{lam:g}", {"empty": int(np.sum(k == 0)), "one": int(np.sum(k == 1)), "more": int(np.sum(k >= 2))})
    ax = fig.add_subplot(grid[1, :])
    lam = np.logspace(math.log10(0.003), math.log10(3), 400)
    empty, one, more = (np.array(v) for v in zip(*(poisson_shares(x) for x in lam)))
    ax.plot(lam, empty, color=GREY, lw=1.8, label="no cell")
    ax.plot(lam, one, color=BLUE, lw=1.8, label="one cell")
    ax.plot(lam, more, color=VERMILLION, lw=1.8, label="two or more")
    ax.plot(lam, more / (one + more), color="k", lw=1.3, ls=(0, (4, 2)), label="doublets among droplets with a cell")
    for x in LOADS:
        ax.axvline(x, color="#999999", lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_xlabel(r"load $\lambda$: cells per droplet (log)")
    ax.set_ylabel("share")
    ax.set_ylim(0, 1.02)
    ax.legend(loc="center left", fontsize=9)
    ax.set_title("every load at once: fewer empty droplets cost more doublets", fontsize=10)
    fig.savefig(OUT / "rank-loading.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print("  rank-loading.png")


#: The simulation the rank-curve page draws, which is also the toy widget's default: the package's
#: simulator with a thin soup, so that the gap between empty droplets and cells is wide enough to see.
TOY = {"n_cells": 1500, "cell_umis": 3000.0, "n_empty": 8000, "empty_umis": 15.0, "n_low": 30000, "low_umis": 2.0}
KINDS = ("cell", "empty", "low")


def toy() -> Tuple[np.ndarray, np.ndarray]:
    """The simulated totals, and what each barcode is: cell, empty or low (a stray barcode)."""
    from sc_droplets.simulate import simulate_droplets

    adata = simulate_droplets(seed=0, **TOY)
    return np.asarray(adata.X.sum(axis=1)).ravel().astype(np.int64), adata.obs["truth"].to_numpy().astype(str)


def fig_rank_components() -> None:
    """On its side, the rank curve counts the barcodes at or above each total, so it is the sum of
    each kind's count, N_k S_k(c). Between the kinds the sum stands still: stood up, that is the
    cliff."""
    totals, truth = toy()
    c = np.arange(1, totals.max() + 1)
    parts = {kind: survival(np.sort(totals[truth == kind])[::-1], c) for kind in KINDS}
    r = survival(np.sort(totals)[::-1], c)
    assert np.array_equal(sum(parts.values()), r), "the kinds' counts do not add up to r(c)"
    cells = int(np.sum(truth == "cell"))
    top_empty, low_cell = int(totals[truth == "empty"].max()), int(totals[truth == "cell"].min())
    assert top_empty < low_cell, "the simulated soup reaches the cells: no gap to draw"
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    ax = axes[0]
    ax.axvspan(top_empty, low_cell, color="#eeeeee", zorder=0)
    for kind in KINDS:
        y = parts[kind].astype(np.float64)
        y[y == 0] = np.nan
        ax.plot(c, y, color=TRUTH_COLOURS[kind], lw=1.6, label=f"{TRUTH_LABELS[kind]}", zorder=2)
    ax.plot(c, r, color="k", lw=1.3, ls=(0, (4, 2)), label="all barcodes: their sum, r(c)", zorder=3)
    ax.axhline(cells, color=BLUE, lw=0.9, ls=":", zorder=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("UMIs, c (log)")
    ax.set_ylabel("barcodes with at least c UMIs (log)")
    ax.set_title("On its side: each kind's count, and their sum")
    ax.annotate(f"the gap: the sum stays\nat the {cells:,} cells", (math.sqrt(top_empty * low_cell), cells),
                (500, 25), arrowprops={"arrowstyle": "->", "color": "k"}, fontsize=9)
    ax.legend(loc="upper right", fontsize=9)
    ax = axes[1]
    order = np.argsort(-totals, kind="stable")
    ranks = np.arange(1, totals.size + 1)
    ax.axhspan(top_empty, low_cell, color="#eeeeee", zorder=0)
    for kind in ("low", "empty", "cell"):
        at = truth[order] == kind
        ax.scatter(ranks[at], totals[order][at], s=2, color=TRUTH_COLOURS[kind], linewidths=0,
                   label=TRUTH_LABELS[kind], rasterized=True, zorder=2)
    ax.axvline(cells, color=BLUE, lw=0.9, ls=":", zorder=1)
    rank_axes(ax)
    ax.set_title("Turned back: the flat stretch stands up as the cliff")
    ax.annotate("the cliff", (cells, math.sqrt(top_empty * low_cell)), (60, 60),
                arrowprops={"arrowstyle": "->", "color": "k"}, fontsize=9)
    ax.legend(markerscale=5, loc="lower left", fontsize=9)
    fig.tight_layout()
    save(fig, "rank-components")
    note("toy.n", {k: int(np.sum(truth == k)) for k in KINDS})
    note("toy.largest_empty_and_smallest_cell", [top_empty, low_cell])
    note("toy.gap_decades", round(math.log10(low_cell / top_empty), 2))


def fig_rank_anatomy(p: Sample) -> None:
    """The four parts of the curve, on the simulation, where each barcode's kind is known, beside
    PBMC 1k, where only 10x's calls are."""
    r, c, kinds = sorted_toy()
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    arrow = {"arrowstyle": "->", "color": "k"}
    ax = axes[0]
    scatter_kinds(ax, r, c, kinds, thin(c.size))
    rank_axes(ax)
    cells = int(np.sum(kinds == "cell"))
    ax.annotate("cells: a plateau", (40, c[39]), (3, 300), arrowprops=arrow, fontsize=9)
    ax.annotate("the cliff", (cells, 200), (25, 25), arrowprops=arrow, fontsize=9)
    ax.annotate("empty droplets:\na shoulder", (4000, c[3999]), (2500, 350), arrowprops=arrow, fontsize=9)
    ax.annotate("stray barcodes:\nthe tail", (3e4, c[29999]), (150, 2.5), arrowprops=arrow, fontsize=9)
    ax.set_title("simulated, coloured by kind")
    ax.legend(markerscale=5, loc="upper right", fontsize=8)
    ax = axes[1]
    draw_curve(ax, p)
    draw_tenx(ax, p)
    rank_axes(ax)
    last = int(p.tenx_ranks.max())
    ax.annotate("cells: a plateau", (40, p.c[39]), (3, 3e2), arrowprops=arrow, fontsize=9)
    knee = int(np.sum(p.c >= 1000))
    ax.annotate("the cliff", (knee, 1000), (5e3, 3e3), arrowprops=arrow, fontsize=9)
    ax.annotate("empty droplets:\na shoulder", (2e4, p.c[19999]), (3e4, 1.2e2), arrowprops=arrow, fontsize=9)
    ax.annotate("stray barcodes:\nthe tail", (1.5e5, 1.2), (3e2, 1.5), arrowprops=arrow, fontsize=9)
    ax.set_title(f"{p.label}: {p.n:,} barcodes with a count")
    ax.legend(loc="upper right", markerscale=4, fontsize=8)
    fig.tight_layout()
    save(fig, "rank-anatomy")
    note("pbmc.tenx_last_rank", last)
    note("pbmc.count_at_20000", int(p.c[19999]))


def fig_rank_survival(p: Sample) -> None:
    """PBMC 1k on its side, as the simulation: 10x's cells' count, everything else's, and their sum;
    under it the histogram of the same totals, which is the sum's fall across each bin."""
    fig, axes = plt.subplots(2, 1, figsize=(7.4, 6.2), sharex=True, gridspec_kw={"height_ratios": [1.25, 1]})
    logc = np.log10(p.c.astype(np.float64))
    grid = np.unique(np.round(np.logspace(0, math.log10(p.c[0]), 600), 1))
    tenx = np.zeros(p.n, dtype=bool)
    tenx[p.tenx_ranks - 1] = True
    cells = survival(p.c[tenx], grid)
    rest = survival(p.c[~tenx], grid)
    total = survival(p.c, grid)
    assert np.array_equal(cells + rest, total)
    ax = axes[0]
    for counts, colour, label in ((cells, BLUE, f"10x's {tenx.sum():,} cells"), (rest, ORANGE, "everything else")):
        y = counts.astype(np.float64)
        y[y == 0] = np.nan
        ax.plot(np.log10(grid), y, color=colour, lw=1.6, label=label)
    ax.plot(np.log10(grid), total, color="k", lw=1.3, ls=(0, (4, 2)), label="their sum, r(c)")
    lo, hi = survival(p.c, [1000, 30])
    ax.annotate(f"from 1,000 down to 30 UMIs,\nr(c) grows only from {lo:,} to {hi:,}", (2.2, hi), (2.55, 1.2e4),
                fontsize=9, arrowprops={"arrowstyle": "->", "color": "k"})
    ax.set_yscale("log")
    ax.set_ylabel("barcodes with at least\nc UMIs (log)")
    ax.set_title(f"{p.label} on its side: 10x's cells, everything else, and their sum")
    ax.legend(loc="lower left", fontsize=9)
    ax = axes[1]
    bins = np.linspace(0, logc.max() + 0.05, 90)
    ax.hist(logc, bins=bins, color=GREY)
    ax.hist(logc[p.tenx_ranks - 1], bins=bins, color=BLUE)
    ax.set_yscale("log")
    ax.set_xlabel("UMIs, c (log10)")
    ax.set_ylabel("barcodes per bin (log)")
    ax.set_title("the histogram of the same totals: each steep fall above is a hump here")
    fig.tight_layout()
    save(fig, "rank-survival")


def sorted_toy() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The simulation as the rank curve sees it: ranks, totals in decreasing order, and kinds."""
    totals, truth = toy()
    order = np.argsort(-totals, kind="stable")
    return np.arange(1, totals.size + 1, dtype=np.float64), totals[order].astype(np.float64), truth[order]


def scatter_kinds(ax, x: np.ndarray, y: np.ndarray, kinds: np.ndarray, picks: Optional[np.ndarray] = None) -> None:
    picks = np.arange(x.size) if picks is None else picks
    for kind in ("low", "empty", "cell"):
        at = picks[kinds[picks] == kind]
        ax.scatter(x[at], y[at], s=2, color=TRUTH_COLOURS[kind], linewidths=0, label=TRUTH_LABELS[kind], rasterized=True)


def dense_top(n: int, top: int = 3000, most: int = 3000) -> np.ndarray:
    """Indices for a curve on linear axes: every one of the first `top`, and `most` spread over the rest."""
    return np.unique(np.concatenate([np.arange(min(top, n)), np.linspace(0, n - 1, most).round().astype(np.int64)]))


def fig_rank_view_linear(p: Sample) -> None:
    r, c, kinds = sorted_toy()
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5))
    for ax, s in zip(axes, (None, p)):
        if s is None:
            scatter_kinds(ax, r, c, kinds, dense_top(c.size))
            ax.set_title("simulated, coloured by kind")
            ax.legend(markerscale=5, loc="lower right", bbox_to_anchor=(1.0, 0.07), fontsize=8)
            x, y, inset_kinds = r, c, kinds
        else:
            picks = dense_top(s.n)
            ax.plot(s.ranks[picks], s.c[picks], color=GREY, lw=1.4)
            ax.set_title(f"{s.label}")
            x, y, inset_kinds = s.ranks, s.c.astype(np.float64), None
        ax.set_xlabel("rank")
        ax.set_ylabel("UMIs")
        ax.ticklabel_format(style="plain")
        inset = ax.inset_axes([0.42, 0.42, 0.55, 0.52])
        top = 2000
        if inset_kinds is None:
            inset.plot(x[:top], y[:top], color=GREY, lw=1.2)
            tenx = s.tenx_ranks[s.tenx_ranks <= top] - 1
            inset.scatter(x[tenx], y[tenx], s=2, color=BLUE, linewidths=0, zorder=2)
            inset.annotate("a bend near 300", (321, s.c[320]), (700, s.c[0] * 0.75), fontsize=8,
                           arrowprops={"arrowstyle": "->", "color": "k"})
        else:
            scatter_kinds(inset, x[:top], y[:top], inset_kinds[:top])
        inset.set_xlim(0, top)
        inset.set_title(f"the top {top:,} ranks", fontsize=8)
        inset.tick_params(labelsize=7)
    fig.tight_layout()
    save(fig, "rank-view-linear")


def fit_slope(c: np.ndarray, lo: int, hi: int) -> float:
    """a in c = k r^-a, fitted by least squares on log axes over ranks lo .. hi (1-based)."""
    ranks = np.arange(lo, hi + 1, dtype=np.float64)
    return -float(np.polyfit(np.log10(ranks), np.log10(c[lo - 1: hi].astype(np.float64)), 1)[0])


def fig_rank_view_loglog(p: Sample) -> None:
    r, c, kinds = sorted_toy()
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    ax = axes[0]
    scatter_kinds(ax, r, c, kinds, thin(c.size))
    rank_axes(ax)
    ax.set_title("simulated, coloured by kind")
    ax.legend(markerscale=5, loc="lower left", fontsize=8)
    ax = axes[1]
    draw_curve(ax, p)
    draw_tenx(ax, p, label=False)
    rank_axes(ax)
    ax.set_title(f"{p.label}, with the slope of three stretches")
    plateau = fit_slope(p.c, 10, 1000)
    shoulder = fit_slope(p.c, 2000, 50000)
    hi, lo = survival(p.c, [300, 100])
    cliff = math.log10(300 / 100) / math.log10(lo / hi)
    for (r1, r2), a, offset, text, where in (((10, 1000), plateau, 0.35, f"a = {plateau:.2f}", (25, 900)),
                                             ((2000, 50000), shoulder, 0.4, f"a = {shoulder:.2f}", (3e3, 2.2))):
        y1 = p.c[r1 - 1] * offset
        ax.plot([r1, r2], [y1, y1 * (r2 / r1) ** -a], color="k", lw=1, ls="--")
        ax.text(*where, text, fontsize=8)
    ax.annotate(f"a = {cliff:.0f} between\n300 and 100 UMIs", (hi * 1.05, 170), (40, 20), fontsize=8,
                arrowprops={"arrowstyle": "->", "color": "k"})
    ones = int(np.sum(p.c == 1))
    ax.annotate(f"ties: {ones:,} barcodes\nshare 1 UMI", (1.6e5, 1), (2.5e3, 0.12), fontsize=8,
                arrowprops={"arrowstyle": "->", "color": "k"})
    ax.set_ylim(0.08, None)
    fig.tight_layout()
    save(fig, "rank-view-loglog")
    note("pbmc.loglog.plateau_slope_ranks_10_to_1000", round(plateau, 2))
    note("pbmc.loglog.shoulder_slope_ranks_2000_to_50000", round(shoulder, 2))
    note("pbmc.loglog.cliff_slope_300_to_100_umis", round(cliff, 1))
    note("pbmc.loglog.ranks_at_300_and_100_umis", [int(hi), int(lo)])


def fig_rank_view_cumulative(p: Sample) -> None:
    r, c, kinds = sorted_toy()
    share = np.cumsum(c) / c.sum()
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    ax = axes[0]
    scatter_kinds(ax, r, share, kinds, thin(c.size))
    toy_cells = float(c[kinds == "cell"].sum() / c.sum())
    ax.axhline(toy_cells, color=BLUE, lw=0.8, ls=":")
    ax.text(1.3, toy_cells - 0.04, f"the cells hold {toy_cells:.0%}", fontsize=8, va="top")
    ax.set_title("simulated, coloured by kind")
    ax.legend(markerscale=5, loc="lower right", fontsize=8)
    ax = axes[1]
    full = p.cum / p.cum[-1]
    picks = thin(p.n)
    ax.plot(p.ranks[picks], full[picks], color=GREY, lw=1.4)
    tenx = p.tenx_ranks - 1
    ax.scatter(p.ranks[tenx], full[tenx], s=3, color=BLUE, linewidths=0, zorder=2)
    held = float(p.c[tenx].sum() / p.cum[-1])
    ax.axhline(held, color=BLUE, lw=0.8, ls=":")
    ax.text(1.3, held - 0.04, f"10x's cells hold {held:.1%}", fontsize=8, va="top")
    ax.set_title(f"{p.label}")
    inset = ax.inset_axes([0.5, 0.12, 0.45, 0.45])
    picks = dense_top(p.n)
    inset.plot(p.ranks[picks], full[picks], color=GREY, lw=1.2)
    inset.set_xlim(0, p.n)
    inset.set_xticks([0, 100000, 200000], ["0", "100,000", "200,000"])
    inset.set_title("against rank itself", fontsize=8)
    inset.tick_params(labelsize=7)
    for axis in axes:
        axis.set_xscale("log")
        axis.set_xlabel("rank (log)")
        axis.set_ylabel("share of all UMIs")
        axis.set_ylim(0, 1.04)
    fig.tight_layout()
    save(fig, "rank-view-cumulative")
    note("toy.share_held_by_cells", round(toy_cells, 3))


def fig_rank_view_density(p: Sample) -> None:
    _, c, kinds = sorted_toy()
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    ax = axes[0]
    bins = np.linspace(0, math.log10(c.max()) + 0.05, 70)
    order = ("low", "empty", "cell")
    ax.hist([np.log10(c[kinds == k]) for k in order], bins=bins, stacked=True, color=[TRUTH_COLOURS[k] for k in order],
            label=[TRUTH_LABELS[k] for k in order])
    ax.set_title("simulated, coloured by kind")
    ax.legend(fontsize=8, loc="upper right")
    ax = axes[1]
    logc = np.log10(p.c.astype(np.float64))
    bins = np.linspace(0, logc.max() + 0.05, 90)
    heights, _, _ = ax.hist(logc, bins=bins, color=GREY)
    ax.hist(logc[p.tenx_ranks - 1], bins=bins, color=BLUE)
    ax.annotate("1, 2 and 3 UMIs:\nbars at 0, 0.30, 0.48", (0.5, 1.2e4), (1.0, 2e4), fontsize=8,
                arrowprops={"arrowstyle": "->", "color": "k"})
    ax.annotate("the valley", (2.3, 6), (2.0, 300), fontsize=8, arrowprops={"arrowstyle": "->", "color": "k"})
    ax.set_title(f"{p.label}, 10x's cells in blue")
    for axis in axes:
        axis.set_yscale("log")
        axis.set_xlabel("UMIs (log10)")
        axis.set_ylabel("barcodes per bin (log)")
    axes[0].set_ylim(0.7, None)
    axes[1].set_ylim(0.7, heights.max() * 8)
    fig.tight_layout()
    save(fig, "rank-view-density")


def fig_rank_nuclei(p: Sample, q: Sample) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9), sharey=True)
    for ax, s in zip(axes, (p, q)):
        draw_curve(ax, s)
        draw_tenx(ax, s)
        rank_axes(ax)
        ax.set_title(f"{s.label}: {s.tenx_ranks.size:,} cells called by 10x")
        ax.legend(loc="lower left", markerscale=4)
    axes[1].annotate("a gradual bend", (6e3, q.c[5999]), (2.5e2, 4e2), arrowprops={"arrowstyle": "->", "color": "k"})
    axes[1].annotate("a second cliff,\nwhere empty droplets end", (1.6e5, 60), (5e3, 8), arrowprops={"arrowstyle": "->", "color": "k"})
    fig.tight_layout()
    save(fig, "rank-nuclei")
    for s in (p, q):
        note(f"{s.key}.median_cell", int(np.median(s.c[s.tenx_ranks - 1])))
        note(f"{s.key}.ambient_median_rank_2x_to_10x", int(np.median(s.c[2 * s.tenx_ranks.size: 10 * s.tenx_ranks.size])))


#: Marker genes for a rough label of 10x's cells: enough to show where each type sits on the
#: curve, not an annotation of the samples.
MARKERS = {
    "pbmc": {
        "monocytes": ("LYZ", "S100A8", "S100A9", "CD14", "FCN1"),
        "dendritic cells": ("FCER1A", "CLEC10A"),
        "T cells": ("CD3D", "CD3E", "IL7R", "TRAC"),
        "B cells": ("MS4A1", "CD79A", "CD79B"),
        "NK cells": ("NKG7", "GNLY", "KLRD1"),
        "platelets": ("PPBP", "PF4"),
    },
    "nuclei": {
        "neurons": ("Snap25", "Rbfox3", "Syt1", "Meg3"),
        "oligodendrocytes": ("Mbp", "Plp1", "Mobp", "St18"),
        "OPCs": ("Pdgfra", "Cspg4"),
        "astrocytes": ("Gja1", "Aqp4", "Slc1a2"),
        "microglia": ("Cx3cr1", "P2ry12", "Csf1r"),
        "endothelial cells": ("Cldn5", "Flt1"),
    },
}
#: The cell-type figure's groups, from the most RNA per cell to the least. Their colours are never
#: the soup's orange or the stray barcodes' grey.
GROUPS = {
    "pbmc": {"myeloid": ("monocytes", "dendritic cells"), "lymphoid": ("T cells", "B cells", "NK cells"),
             "platelets": ("platelets",)},
    "nuclei": {"neurons": ("neurons",), "glia": ("oligodendrocytes", "OPCs", "astrocytes", "microglia"),
               "vascular": ("endothelial cells",)},
}
GROUP_COLOURS = {"myeloid": BLUE, "lymphoid": SKY, "platelets": PURPLE, "neurons": BLUE, "glia": PURPLE,
                 "vascular": GREEN}
#: The rules whose kept barcodes the cell-type figure marks.
TYPE_RULES = {"pbmc": (("Kneedle", "kneedle"),), "nuclei": (("UMI-tools", "umitools-distance"), ("dropbead", "dropseq-dropbead"))}


def cell_types(s: Sample) -> np.ndarray:
    """A rough type for each of 10x's cells, in matrix order ("" where 10x called no cell): the type
    whose marker genes take the largest share of the cell's UMIs, relative to their average share
    over 10x's cells; "unassigned" when the cell shows none of the markers."""
    names = np.asarray(s.adata.var_names).astype(str)
    counts = s.adata.X[s.tenx].tocsr()
    totals = s.totals[s.tenx].astype(np.float64)
    types = list(MARKERS[s.key])
    enrichment = []
    for kind in types:
        genes = MARKERS[s.key][kind]
        missing = sorted(set(genes) - set(names))
        assert not missing, (s.key, kind, "markers not in the matrix", missing)
        share = np.asarray(counts[:, np.flatnonzero(np.isin(names, genes))].sum(axis=1)).ravel() / totals
        enrichment.append(share / share.mean())
    enrichment = np.vstack(enrichment)
    label = np.array(types, dtype=object)[enrichment.argmax(axis=0)]
    label[enrichment.max(axis=0) == 0] = "unassigned"
    out = np.full(s.totals.size, "", dtype=object)
    out[s.tenx] = label
    return out


def type_groups(s: Sample, types: np.ndarray) -> np.ndarray:
    group_of = {kind: group for group, kinds in GROUPS[s.key].items() for kind in kinds}
    return np.array([group_of.get(kind, kind) for kind in types], dtype=object)


def make_up(groups: np.ndarray, chosen: np.ndarray) -> Dict[str, int]:
    """How many of the chosen barcodes fall in each group ("not called by 10x" for the rest)."""
    names, counts = np.unique(np.where(groups[chosen] == "", "not called by 10x", groups[chosen]), return_counts=True)
    return {str(name): int(n) for name, n in sorted(zip(names, counts), key=lambda item: -item[1])}


def composition_bins(last: int, smallest: int = 15) -> List[Tuple[int, int]]:
    """Ranks 1 .. last cut into bins of equal width in log rank, merged until each holds at least
    `smallest` ranks: [lo, hi) pairs."""
    edges = np.unique(np.round(np.logspace(0, math.log10(last + 1), 40)).astype(np.int64))
    bins, lo = [], int(edges[0])
    for hi in edges[1:]:
        if hi - lo >= smallest or hi == edges[-1]:
            bins.append((lo, int(hi)))
            lo = int(hi)
    return bins


NO_MARKER, NOT_CALLED = "no marker gene", "not called by 10x"
STRIP_COLOURS = {NO_MARKER: "#4d4d4d", NOT_CALLED: "#e3e3e3"}


def fig_rank_types(p: Sample, q: Sample) -> None:
    """Where each cell type sits on the curve, and what the knee rules keep: a count cut is a
    cell-type filter."""
    fig = plt.figure(figsize=(11.5, 9.4))
    grid = fig.add_gridspec(5, 2, height_ratios=[3, 1, 0.75, 3, 1], width_ratios=[1.2, 1], hspace=0.12, wspace=0.22)
    for row, s in zip((0, 3), (p, q)):
        types = cell_types(s)
        groups = type_groups(s, types)
        for kind in MARKERS[s.key]:
            at = types == kind
            note(f"{s.key}.type.{kind}", {"n": int(at.sum()), "median": int(np.median(s.totals[at])),
                                          "median_rank": int(np.median(s.rank_of[at])),
                                          "tenth_percentile": int(np.percentile(s.totals[at], 10))})
        bare = types == "unassigned"
        if bare.any():
            counts = s.adata.X[bare].tocsr()
            mito = np.array([str(g).upper().startswith("MT-") for g in s.adata.var_names])
            fraction = np.asarray(counts[:, mito].sum(axis=1)).ravel() / s.totals[bare]
            note(f"{s.key}.no_marker", {"n": int(bare.sum()), "ranks": [int(s.rank_of[bare].min()), int(s.rank_of[bare].max())],
                                        "median_mitochondrial_share": round(float(np.median(fraction)), 3)})
        medians = {}
        for group in GROUPS[s.key]:
            at = groups == group
            medians[group] = float(np.median(s.totals[at]))
            note(f"{s.key}.group.{group}", {"n": int(at.sum()), "median": int(medians[group]),
                                            "tenth_percentile": int(np.percentile(s.totals[at], 10))})
        top = 300 if s.key == "pbmc" else 3000
        top_make_up = make_up(groups, (s.rank_of >= 1) & (s.rank_of <= top))
        note(f"{s.key}.top_{top}_by_group", top_make_up)
        ax = fig.add_subplot(grid[row, 0])
        strip = fig.add_subplot(grid[row + 1, 0], sharex=ax)
        draw_curve(ax, s, colour=GREY, lw=1.6)
        rank_axes(ax, xlabel="")
        plt.setp(ax.get_xticklabels(), visible=False)
        last = int(s.tenx_ranks.max())
        for axis in (ax, strip):
            axis.axvline(last, color="k", lw=0.8, ls=":")
        ax.text(last * 1.12, 0.97, "10x's\nlast cell", transform=ax.get_xaxis_transform(), fontsize=8, va="top")
        for i, (name, spec) in enumerate(TYPE_RULES[s.key]):
            kept = np.asarray(s.call(spec).is_cell, dtype=bool)
            assert kept.size == s.totals.size
            n = int(kept.sum())
            for axis in (ax, strip):
                axis.axvline(n, color=VERMILLION, lw=1, ls="--")
            left = len(TYPE_RULES[s.key]) > 1 and i == 0  # two lines close together: label one on each side
            ax.text(n / 1.1 if left else n * 1.1, 0.13 - 0.09 * i, f"{name}: {n:,}", transform=ax.get_xaxis_transform(),
                    color=VERMILLION, fontsize=8, ha="right" if left else "left")
            kept_make_up = make_up(groups, kept)
            note(f"{s.key}.kept_by_group.{spec}", kept_make_up)
            if s.key == "pbmc":
                assert kept_make_up.get("myeloid", 0) >= 0.6 * n, (spec, kept_make_up)
            else:
                assert kept_make_up.get("neurons", 0) > 0.5 * n, (spec, kept_make_up)
        ax.set_title(f"{s.label}: where 10x's cells sit, by rough type")
        # the strip: what each stretch of ranks holds
        order = list(GROUPS[s.key]) + [NO_MARKER, NOT_CALLED]
        colours = {**GROUP_COLOURS, **STRIP_COLOURS}
        category = np.where(groups == "", NOT_CALLED, np.where(groups == "unassigned", NO_MARKER, groups))
        for lo, hi in composition_bins(last):
            inside = category[(s.rank_of >= lo) & (s.rank_of < hi)]
            bottom = 0.0
            for name in order:
                share = float(np.mean(inside == name))
                if share:
                    strip.bar(lo, share, width=hi - lo, bottom=bottom, align="edge", color=colours[name], linewidth=0)
                    bottom += share
        strip.set_ylim(0, 1)
        strip.set_yticks([0, 1], ["0", "all"])
        strip.set_ylabel("make-up", fontsize=9)
        strip.set_xlabel("rank (log)")
        handles = [plt.Rectangle((0, 0), 1, 1, color=colours[name]) for name in order]
        ax.legend(handles, [name if name in (NO_MARKER, NOT_CALLED) else f"{name} ({np.sum(groups == name):,})" for name in order],
                  loc="lower left", fontsize=8.5)
        hist = fig.add_subplot(grid[row: row + 2, 1])
        floor = DROPLET_FLOOR[s.key]
        soup = s.totals[~s.tenx & (s.totals >= floor)]
        bins = np.arange(math.log10(floor), math.log10(s.c[0]) + 0.06, 0.05)
        heights, _, _ = hist.hist(np.log10(soup), bins=bins, color=ORANGE, alpha=0.45,
                                  label=f"not called by 10x ({soup.size:,})")
        for group in GROUPS[s.key]:
            hist.hist(np.log10(s.totals[groups == group]), bins=bins, histtype="step", lw=1.6, color=GROUP_COLOURS[group],
                      label=group)
        top_soup = float(np.percentile(soup, 99))
        hist.axvline(math.log10(top_soup), color=ORANGE, lw=1, ls="--")
        hist.text(math.log10(top_soup) - 0.04, 0.97, f"99 % of these\nhold under {top_soup:,.0f}",
                  transform=hist.get_xaxis_transform(), fontsize=8, va="top", ha="right", color="#8a5a00")
        hist.set_yscale("log")
        hist.set_ylim(0.7, heights.max() * 60)
        hist.set_xlabel("UMIs (log10)")
        hist.set_ylabel("barcodes per bin (log)")
        hist.set_title(f"the same totals as histograms (at least {floor} UMIs)")
        hist.legend(loc="upper right", fontsize=8.5)
        note(f"{s.key}.soup_99th_percentile", round(top_soup, 1))
        # the statements the page makes about the types
        if s.key == "pbmc":
            assert top_make_up.get("myeloid", 0) >= 0.6 * top, top_make_up
            assert medians["platelets"] < medians["lymphoid"] / 3, medians
        else:
            assert top_make_up.get("neurons", 0) >= 0.85 * top, top_make_up
            assert medians["glia"] < medians["neurons"] / 3, medians
    save(fig, "rank-types")


# ---------------------------------------------------------------------------
# Knee geometry
# ---------------------------------------------------------------------------


def views(s: Sample):
    r = s.ranks
    c = s.c.astype(np.float64)
    cum = s.cum.astype(np.float64)
    return [
        ("UMIs against rank", r, c, False, False),
        ("both on log scales", np.log10(r), np.log10(c), True, True),
        ("cumulative UMIs against rank", r, cum, False, False),
        ("cumulative UMIs against log rank", np.log10(r), cum, True, False),
    ]


def fig_knee_views(p: Sample, q: Sample) -> None:
    """The farthest point from the chord in four drawings: on the simulation, whose cells are
    known, above PBMC 1k."""
    r, c, kinds = sorted_toy()
    cum = np.cumsum(c)
    toy_views = [("UMIs against rank", r, c, False, False), ("both on log scales", np.log10(r), np.log10(c), True, True),
                 ("cumulative UMIs against rank", r, cum, False, False),
                 ("cumulative UMIs against log rank", np.log10(r), cum, True, False)]
    cells = int(np.sum(kinds == "cell"))
    fig, axes = plt.subplots(4, 2, figsize=(10, 13.5))
    for row_of_drawing, (toy_view, pbmc_view, nuclei_view) in enumerate(zip(toy_views, views(p), views(q))):
        for row, (title, x, y, logx, logy) in enumerate((toy_view, pbmc_view)):
            ax = axes[row_of_drawing, row]
            at = farthest(x, y)
            n = x.size
            picks = thin(n) if logx else np.unique(np.concatenate([thin(n, 6000, log=False), np.arange(min(n, 5000))]))
            if row == 0:
                scatter_kinds(ax, x, y, kinds, picks)
                boundary = math.log10(cells + 0.5) if logx else cells + 0.5
                ax.axvline(boundary, color=BLUE, lw=0.9, ls=":")
                ax.set_title(f"simulated: {title}\nknee at rank {at + 1:,} ({cells:,} cells)")
            else:
                ax.plot(x[picks], y[picks], color=GREY, lw=1.4)
                ax.set_title(f"{p.label}: {title}\nknee at rank {at + 1:,} (10x called {p.tenx_ranks.size:,})")
            ax.plot([x[0], x[-1]], [y[0], y[-1]], color="k", ls="--", lw=1)
            ax.plot(x[at], y[at], "o", color=VERMILLION, ms=7, zorder=3)
            ax.set_xlabel("log10 rank" if logx else "rank")
            if logy:
                ax.set_ylabel("log10 UMIs")
            if not logx:  # everything happens at the left edge: zoom in on it
                inset = ax.inset_axes([0.4, 0.25, 0.55, 0.55])
                near = np.arange(min(n, 3000))
                if row == 0:
                    scatter_kinds(inset, x, y, kinds, near)
                    inset.axvline(cells + 0.5, color=BLUE, lw=0.9, ls=":")
                else:
                    inset.plot(x[near], y[near], color=GREY, lw=1.4)
                inset.plot(x[at], y[at], "o", color=VERMILLION, ms=5, zorder=3)
                slope = (y[-1] - y[0]) / (x[-1] - x[0])
                inset.plot(x[near], y[0] + slope * (x[near] - x[0]), color="k", ls="--", lw=1)
                inset.set_ylim(0, y.max() * 1.05)
                inset.set_title("ranks 1 – 3,000", fontsize=8)
                inset.tick_params(labelsize=7)
            note(f"{'toy' if row == 0 else 'pbmc'}.view.{title}", at + 1)
        _, xq, yq, _, _ = nuclei_view
        note(f"nuclei.view.{nuclei_view[0]}", farthest(xq, yq) + 1)
    axes[1, 0].legend(markerscale=5, loc="lower left", fontsize=8)
    fig.suptitle("the farthest point from the chord, in four drawings: simulated (left) and PBMC 1k (right)", y=1.0)
    fig.tight_layout()
    save(fig, "knee-views")


def fig_knee_parallel() -> None:
    x = np.linspace(0, 1, 400)
    y = 1 - np.exp(-4 * x)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    for ax, (sx, sy, title) in zip(axes, ((1.0, 1.0, "the farthest point is where the curve runs parallel to the chord"),
                                          (1.8, 0.55, "stretch either axis: the distances change, the point does not"))):
        X, Y = x * sx, y * sy
        at = farthest(X, Y)
        A, B, P = np.array([X[0], Y[0]]), np.array([X[-1], Y[-1]]), np.array([X[at], Y[at]])
        ax.fill([A[0], B[0], P[0]], [A[1], B[1], P[1]], color=SKY, alpha=0.25, lw=0)
        ax.plot(X, Y, color=GREY, lw=2)
        ax.plot([A[0], B[0]], [A[1], B[1]], color="k", ls="--", lw=1)
        u = (B - A) / np.linalg.norm(B - A)
        ax.plot([P[0] - 0.35 * u[0], P[0] + 0.35 * u[0]], [P[1] - 0.35 * u[1], P[1] + 0.35 * u[1]], color=VERMILLION, lw=1.5)
        foot = A + np.dot(P - A, u) * u
        ax.plot([P[0], foot[0]], [P[1], foot[1]], color=VERMILLION, lw=1, ls=":")
        ax.plot(*P, "o", color=VERMILLION, ms=7)
        ax.text(*(A + [0.02, 0.06]), "A")
        ax.text(*(B + [-0.06, -0.09]), "B")
        ax.text(*(P + [-0.07, 0.04]), "P")
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.tight_layout()
    save(fig, "knee-parallel")


def fig_knee_chord_window(p: Sample) -> None:
    """The chord decides where the curve runs parallel to it: on linear axes, a shallow chord over
    every barcode touches at the foot of the cliff, a steep one over the barcodes with at least
    1,000 UMIs at the top."""
    r_toy, c_toy, kinds = sorted_toy()
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.0))
    for ax, key, (r, c) in zip(axes, ("toy", "pbmc"), ((r_toy, c_toy), (p.ranks, p.c.astype(np.float64)))):
        shown = np.arange(2000)
        handles = []
        if key == "toy":
            scatter_kinds(ax, r, c, kinds, shown)
            ax.set_title("simulated: two chords on linear axes")
        else:
            ax.plot(r[shown], c[shown], color=GREY, lw=1.6)
            ax.set_title(f"{p.label}: two chords on linear axes")
        for window, colour, name in ((c.size, "#333333", "every barcode"),
                                     (int(np.sum(c >= 1000)), VERMILLION, "at least 1,000 UMIs")):
            b = window - 1
            at = farthest(r, c, 0, b)
            slope = (c[b] - c[0]) / (r[b] - r[0])
            end = min(r[b], r[shown[-1]])
            ax.plot([r[0], end], [c[0], c[0] + slope * (end - r[0])], color=colour, ls="--", lw=1.1)
            half = 260
            ax.plot([r[at] - half, r[at] + half], [c[at] - slope * half, c[at] + slope * half], color=colour, lw=2.2, alpha=0.6)
            handles += ax.plot(r[at], c[at], "o", color=colour, ms=7, zorder=4,
                               label=f"chord over {name} ({window:,}): falls {abs(slope):,.2f} per rank;\n"
                                     f"farthest point at rank {at + 1:,}")
            note(f"{key}.linear_chord.{name}", {"barcodes": int(window), "slope_per_rank": round(float(slope), 3),
                                               "farthest": int(at + 1)})
        ax.set_xlim(0, shown[-1] + 1)
        ax.set_ylim(0, c[0] * 1.05)
        ax.set_xlabel("rank")
        ax.set_ylabel("UMIs")
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=8.5, ncol=1)
    fig.tight_layout()
    save(fig, "knee-chord-window")


#: The knee page's worked example of the mean rule: ten barcodes' counts.
MEAN_EXAMPLE = (100, 90, 80, 10, 5, 4, 3, 2, 1, 1)


def note_mean_example() -> None:
    """The ten-barcode example worked on the page: the chord's slope is the mean of the counts after
    the first, the height above it rises while a count beats that mean, and UMI-tools' own function
    picks the last barcode above it."""
    c = np.array(MEAN_EXAMPLE, dtype=np.int64)
    cum = np.cumsum(c)
    g = (cum[-1] - cum[0]) / (c.size - 1)
    h = (cum - cum[0]) - g * np.arange(c.size)
    _, knee = umitools.knee_distance(cum)
    assert knee == int(np.argmax(h)) == int(np.sum(c[1:] > g)), (knee, h)
    note("knee.mean_example", {"slope": round(float(g), 2), "cumulative": cum.tolist(),
                               "height": [round(float(x), 1) for x in h], "knee_index": int(knee)})


def fig_knee_mean(p: Sample) -> None:
    """dropbead's window on PBMC: the chord, the distance, and the mean it amounts to."""
    N = dropseq.MAX_CELLS
    top = p.c[:N].astype(np.float64)
    share = np.cumsum(top) / top.sum()
    x = np.arange(1, N + 1)
    distance = share - x / N
    mean = top.sum() / N
    cells = int(np.sum(top > mean))
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.7))
    ax = axes[0]
    ax.plot(x, share, color=GREY, lw=1.6)
    ax.plot([0, N], [0, 1], color="k", ls="--", lw=1)
    ax.plot(cells, share[cells - 1], "o", color=VERMILLION, ms=7)
    ax.set_xlabel("rank")
    ax.set_ylabel("share of the top 15,000's UMIs")
    ax.set_title("dropbead's curve: the top 15,000 barcodes")
    shown = 3000
    ax = axes[1]
    ax.plot(x[:shown], distance[:shown], color=GREY, lw=1.6)
    ax.axvline(cells, color=VERMILLION, lw=1)
    ax.set_xlabel("rank")
    ax.set_ylabel("height above the diagonal")
    ax.set_title("it climbs while each step adds more than 1/N")
    ax = axes[2]
    ax.plot(x[:shown], top[:shown], color=GREY, lw=1.6)
    ax.axhline(mean, color="k", ls="--", lw=1)
    ax.fill_between(x[:cells], mean, top[:cells], color=BLUE, alpha=0.25, lw=0)
    ax.axvline(cells, color=VERMILLION, lw=1)
    ax.set_yscale("log")
    ax.set_xlabel("rank")
    ax.set_ylabel("UMIs (log)")
    ax.text(cells * 1.05, mean * 1.3, f"mean of the top 15,000 = {mean:,.0f}")
    ax.set_title(f"so it stops where counts fall below the mean: {cells:,}")
    fig.tight_layout()
    save(fig, "knee-mean")


def cobweb(ax, s: Sample, multiplier: float, form: str, title: str, low: float = 10,
           also_from: Optional[int] = None) -> Tuple[List[Tuple[int, int]], List[Tuple[int, str]]]:
    ks = np.unique(np.round(np.logspace(math.log10(low), math.log10(s.n), 1500)).astype(np.int64))
    g = refit_map(s, multiplier, ks, form)
    ax.plot(ks, np.maximum(g, 1), color=GREY, lw=1.6, label=f"k → knee of the first {multiplier:g}k")
    ax.plot(ks, ks, color="k", lw=0.8, ls="--", label="k = k")
    c, cum = s.c, s.cum
    if form == "umitools":
        step, grow = (lambda m: umitools_pass(c, cum, m)), (lambda k: min(int(multiplier * k), s.n))
    else:
        step, grow = (lambda m: alevinfry_pass(c, cum, m)), (lambda k: min(int(multiplier * k), s.n - 1))
    passes = iterate(step, s.n, grow)

    def web(knees, style, label):
        px, py = [knees[0]], [knees[0]]
        for k in knees[1:]:
            px += [px[-1], k]
            py += [k, k]
        ax.plot(px, py, color=VERMILLION, lw=1.2, ls=style, label=label)
        ax.plot(knees[0], knees[0], "o", color=VERMILLION, ms=5, mfc="white")

    web([k for _, k in passes], "-", "the passes, from every barcode")
    if also_from is not None:
        other = iterate(step, grow(also_from), grow)
        web([also_from] + [k for _, k in other], ":", f"had it started at {also_from:,}")
        note(f"{s.key}.cobweb.x{multiplier:g}.from_{also_from}", other[-1][1] + 1)
    points = fixed_points(ks, g)
    for k, kind in points:
        ax.plot(k, k, "o", color="k", ms=7, mfc="k" if kind == "stable" else "white", zorder=4)
    ax.axvline(s.tenx_ranks.size, color=BLUE, lw=1, ls=":", label=f"10x's cells ({s.tenx_ranks.size:,})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("knee k (log)")
    ax.set_ylabel("next knee (log)")
    ax.set_title(title)
    return passes, points


def cobweb_howto(ax) -> None:
    """A made-up map, k -> 6 k^0.75, with its first passes labelled: how to read a cobweb."""
    ks = np.logspace(2, 5, 200)
    ax.plot(ks, 6 * ks ** 0.75, color=GREY, lw=1.6, label="the map: k → knee of the next window")
    ax.plot(ks, ks, color="k", lw=0.8, ls="--", label="k = k")
    knees = [30000.0]
    for _ in range(8):
        knees.append(6 * knees[-1] ** 0.75)
    px, py = [knees[0]], [knees[0]]
    for k in knees[1:]:
        px += [px[-1], k]
        py += [k, k]
    ax.plot(px, py, color=VERMILLION, lw=1.2)
    ax.plot(knees[0], knees[0], "o", color=VERMILLION, ms=5, mfc="white")
    star = 6.0 ** 4
    ax.plot(star, star, "o", color="k", ms=7)
    arrow = {"arrowstyle": "->", "color": "k", "lw": 0.8}
    ax.annotate("1. start at the first knee,\non the diagonal", (knees[0], knees[0]), (1.5e3, 6e4), fontsize=8, arrowprops=arrow)
    ax.annotate("2. down to the map:\nthe knee of its window", (knees[0], knees[1]), (1.2e4, 1.6e3), fontsize=8, arrowprops=arrow)
    ax.annotate("3. across to the diagonal:\nthat knee sets the next window", (knees[1], knees[1]), (1.3e2, 1.6e4), fontsize=8,
                arrowprops=arrow)
    ax.annotate("4. the steps shrink into the\nfixed point, where map and\ndiagonal cross", (star, star), (1.6e3, 2.2e2),
                fontsize=8, arrowprops=arrow)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("knee k (log)")
    ax.set_ylabel("next knee (log)")
    ax.set_title("how to read a cobweb (a made-up map)")


def fig_knee_cobweb(p: Sample, q: Sample) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11, 9.2))
    cobweb_howto(axes[0, 0])
    pp, fp = cobweb(axes[0, 1], p, 3, "umitools", "", low=100)
    p3, f3 = cobweb(axes[1, 0], q, 3, "umitools", "", low=1000)
    p5, f5 = cobweb(axes[1, 1], q, 5, "alevinfry", "", low=1000, also_from=50000)
    axes[0, 1].set_title(f"{p.label}, ×3: a flat map; the passes end at {pp[-1][1] + 1:,}")
    axes[1, 0].set_title(f"{q.label}, ×3 (UMI-tools): the passes end at {p3[-1][1] + 1:,}")
    axes[1, 1].set_title(f"{q.label}, ×5 (alevin-fry): the passes end at {p5[-1][1] + 1:,}")
    for ax in (axes[0, 1], axes[1, 0], axes[1, 1]):
        ax.legend(loc="upper left", fontsize=8)
    fig.suptitle("the refit loop as a map (filled: stable fixed points; open: unstable)", y=1.0)
    fig.tight_layout()
    save(fig, "knee-cobweb")
    note("pbmc.cobweb.x3.knees", [k + 1 for _, k in pp])
    note("nuclei.cobweb.x3.fixed", f3)
    note("nuclei.cobweb.x5.fixed", f5)
    note("nuclei.cobweb.x3.passes", len(p3))
    note("nuclei.cobweb.x5.end", p5[-1][1] + 1)
    for m in (2, 4, 6, 8):
        ks = np.unique(np.round(np.logspace(1, math.log10(q.n), 800)).astype(np.int64))
        note(f"nuclei.cobweb.x{m}.fixed", fixed_points(ks, refit_map(q, m, ks)))


def fig_knee_loop(q: Sample) -> None:
    """The refit loop on the curve itself: each pass's window as a bar from rank 1, and its knee as a
    dot, on the simulation (whose cells are known) beside the nuclei."""
    r, c, kinds = sorted_toy()
    cum = np.cumsum(c)
    toy_passes = iterate(lambda m: umitools_pass(c, cum, m), c.size, lambda k: min(3 * k, c.size))
    _, nuclei_passes = umitools.distance_knee(q.c)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.4), sharex="col", gridspec_kw={"height_ratios": [1, 1.25]})
    for column, (label, ranks, counts, passes) in enumerate((("simulated", r, c, toy_passes),
                                                             (q.label, q.ranks, q.c.astype(np.float64), nuclei_passes))):
        ax = axes[0, column]
        if column == 0:
            scatter_kinds(ax, ranks, counts, kinds, thin(counts.size))
        else:
            picks = thin(counts.size)
            ax.plot(ranks[picks], counts[picks], color=GREY, lw=1.4)
        for t, (_, k) in enumerate(passes):
            ax.plot(k + 1, counts[k], "o", color=VERMILLION, ms=5 if t < len(passes) - 1 else 8, mfc="white" if t < len(passes) - 1 else VERMILLION, zorder=3)
        rank_axes(ax)
        ax.set_title(f"{label}: ×3 from every barcode, {len(passes)} passes to {passes[-1][1] + 1:,}")
        ax = axes[1, column]
        for t, (m, k) in enumerate(passes):
            ax.plot([1, m], [t, t], color=LIGHT, lw=5, solid_capstyle="butt")
            ax.plot(k + 1, t, "o", color=VERMILLION, ms=5)
        ax.set_xscale("log")
        ax.invert_yaxis()
        ax.set_xlabel("rank (log)")
        ax.set_ylabel("pass")
        ax.set_title("each pass: its window (bar) and its knee (dot)", fontsize=9)
        note(f"{'toy' if column == 0 else 'nuclei'}.loop.x3", [(int(m), int(k) + 1) for m, k in passes])
    fig.tight_layout()
    save(fig, "knee-loop")


def fig_knee_powerlaw() -> None:
    a = np.linspace(0.005, 0.995, 400)
    fig, ax = plt.subplots(figsize=(6.2, 3.6))
    ax.plot(a, rho(a), color=GREY, lw=2)
    ax.axhline(1 / math.e, color="k", lw=0.8, ls=":")
    ax.text(0.62, 1 / math.e + 0.01, "1/e: a flat curve", fontsize=9)
    for multiplier, colour in ((3, GREEN), (5, PURPLE)):
        star = critical_slope(multiplier)
        ax.axhline(1 / multiplier, color=colour, lw=1, ls="--")
        ax.plot(star, 1 / multiplier, "o", color=colour)
        ax.text(star + 0.02, 1 / multiplier + 0.01, f"×{multiplier}: a* = {star:.2f}", color=colour, fontsize=9)
        note(f"powerlaw.critical.x{multiplier}", round(star, 3))
    ax.set_xlabel("local slope a of the log-log curve (counts ∝ rank^-a)")
    ax.set_ylabel("share of the window above its mean")
    ax.set_ylim(0, 0.42)
    fig.tight_layout()
    save(fig, "knee-powerlaw")


POWERLAW_SLOPES = (0.05, 0.17, 0.3, 0.5, 0.65, 0.8)


def note_powerlaw_table() -> None:
    """On a power-law stretch, the share of a window above its mean, and what x3 and x5 do to it."""
    note("powerlaw.table", {a: {"rho": round(float(rho(np.array(a))), 3), "x3": round(3 * float(rho(np.array(a))), 2),
                                "x5": round(5 * float(rho(np.array(a))), 2)} for a in POWERLAW_SLOPES})


def critical_slope(multiplier: float) -> float:
    lo, hi = 1e-9, 1 - 1e-9
    for _ in range(200):
        mid = (lo + hi) / 2
        if rho(np.array([mid]))[0] > 1 / multiplier:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def fig_knee_linear_loglog(p: Sample) -> None:
    from sc_droplets.methods import dropletutils
    from sc_droplets.methods import kneedle as kneedle_method
    from sc_droplets.primitives import kneed

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    _, x, y = kneedle_method.rank_curve(p.totals, 1000.0, False, False)
    found = kneed.prepare(x, y, curve="convex", direction="decreasing", behaviour="0.9")
    knee_rank = int(p.call("kneedle").thresholds["knee_rank"])
    top = int(farthest(x.astype(float), y.astype(float))) + 1
    ax = axes[0]
    ax.plot(x, y, color=GREY, lw=1.6)
    ax.plot([x[0], x[-1]], [y[0], y[-1]], color="k", ls="--", lw=1)
    ax.plot(top, y[top - 1], "o", color=VERMILLION, ms=7, label=f"farthest from the chord: rank {top}")
    ax.plot(knee_rank, y[knee_rank - 1], "s", color=PURPLE, ms=7, label=f"Kneedle's knee: rank {knee_rank}")
    ax.set_xlabel("rank")
    ax.set_ylabel("UMIs")
    ax.set_title(f"linear: barcodes with at least 1,000 UMIs ({x.size:,})")
    ax.legend()
    note("pbmc.kneedle.points", int(x.size))
    note("pbmc.kneedle.farthest", top)
    note("pbmc.kneedle.knee", knee_rank)
    ax = axes[1]
    ranks = dropletutils.barcode_ranks(p.totals, {"knee": "chord", "exclude": True, "round_totals": True},
                                       lower=100.0, exclude_from=50)
    chord = ranks.diagnostics["chord"]
    ax.plot(10 ** ranks.x, 10 ** ranks.y, color=GREY, lw=1.6)
    ax.plot([10 ** chord[0], 10 ** chord[2]], [10 ** chord[1], 10 ** chord[3]], color="k", ls="--", lw=1)
    cells = int(p.call("dropletutils-barcoderanks@1.28").n_cells)
    ax.plot(cells, ranks.knee, "o", color=VERMILLION, ms=7, label=f"barcodeRanks 1.28: {cells:,} cells")
    rank_axes(ax)
    ax.set_title("log-log: barcodeRanks' chord between the plateau and the cliff")
    ax.legend(loc="lower left")
    fig.tight_layout()
    save(fig, "knee-linear-loglog")
    note("pbmc.barcoderanks128.cells", cells)


def fig_knee_curvature(p: Sample) -> None:
    from sc_droplets.methods import dropletutils
    from sc_droplets.primitives.smoothspline import smooth_spline

    ranks = dropletutils.barcode_ranks(p.totals, {"knee": "spline", "exclude": True, "fallback": True, "round_totals": True},
                                       lower=100.0, exclude_from=50, df=20.0)
    left, right = ranks.diagnostics["left"], ranks.diagnostics["right"]
    x, y = ranks.x[left:right + 1], ranks.y[left:right + 1]
    fit = smooth_spline(x, y, df=20.0)
    d1, d2 = fit.predict(deriv=1), fit.predict(deriv=2)
    kappa = d2 / (1 + d1 * d1) ** 1.5
    # the same from the points themselves: second differences on an uneven grid
    fd1 = np.gradient(y, x)
    fd2 = np.gradient(fd1, x)
    raw = fd2 / (1 + fd1 * fd1) ** 1.5
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    ax = axes[0]
    ax.plot(x, y, ".", color=GREY, ms=3, label="runs of equal totals")
    ax.plot(fit.x, fit.fitted, color=BLUE, lw=1.5, label="smooth.spline, df = 20")
    knee_x = x[int(np.nanargmin(kappa))]
    ax.axvline(knee_x, color=VERMILLION, lw=1)
    ax.set_xlabel("log10 rank")
    ax.set_ylabel("log10 UMIs")
    ax.set_title("barcodeRanks fits a spline between the plateau and the cliff")
    ax.legend(loc="lower left")
    ax = axes[1]
    ax.plot(x, raw, color=LIGHT, lw=1, label="from the points: second differences")
    ax.plot(x, kappa, color=BLUE, lw=1.5, label="from the spline")
    ax.axvline(knee_x, color=VERMILLION, lw=1)
    lim = 4 * np.nanmax(np.abs(kappa))
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("log10 rank")
    ax.set_ylabel("curvature κ")
    ax.set_title("raw differences drown the bend; the spline's least κ is the knee")
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    save(fig, "knee-curvature")
    note("pbmc.curvature.raw_range", [round(float(np.nanmin(raw)), 1), round(float(np.nanmax(raw)), 1)])
    note("pbmc.curvature.spline_range", [round(float(np.nanmin(kappa)), 2), round(float(np.nanmax(kappa)), 2)])
    note("pbmc.curvature.points", int(x.size))


#: The members of the family, in the pages' order: (label, spec).
MEMBERS = [
    ("dropbead", "dropseq-dropbead"),
    ("UMI-tools distance", "umitools-distance"),
    ("alevin-fry knee", "alevinfry-permit-list"),
    ("zUMIs", "zumis-cell-barcodes"),
    ("Kneedle (yascp's search)", "kneedle"),
    ("cellsweep 1.0.2 (kneed)", "cellsweep-empty"),
    ("cellsweep 0.1 (second derivative)", "cellsweep-empty@0.1.0"),
    ("barcodeRanks 1.26 (curvature)", "dropletutils-barcoderanks@1.26"),
    ("barcodeRanks 1.28 (chord)", "dropletutils-barcoderanks@1.28"),
    ("barcodeRanks 1.30 (tracing)", "dropletutils-barcoderanks@1.30"),
    ("barcodeRanks 1.30 inflection", "dropletutils-barcoderanks@1.30:use=inflection"),
    ("dropEst (expected)", "dropest-bounds"),
    ("alevin (tangent)", "alevin-initial-whitelist"),
]


def member_cells(s: Sample, spec: str) -> int:
    result = s.call(spec)
    if spec == "alevin-initial-whitelist":
        return int(result.thresholds["knee_rank"])  # the tangent alone, before the density correction
    return int(result.n_cells)


def fig_knee_landing(p: Sample, q: Sample) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    labels = [label for label, _ in MEMBERS]
    for ax, s in zip(axes, (p, q)):
        cells = [member_cells(s, spec) for _, spec in MEMBERS]
        ys = np.arange(len(MEMBERS))[::-1]
        ax.scatter(cells, ys, color=VERMILLION, s=28, zorder=3)
        for x, y in zip(cells, ys):
            ax.text(x * 1.15, y, f"{x:,}", va="center", fontsize=8)
        ax.axvline(s.tenx_ranks.size, color=BLUE, lw=1, ls=":")
        ax.text(s.tenx_ranks.size * 1.08, len(MEMBERS) - 0.4, "10x", color=BLUE, fontsize=8)
        ax.set_xscale("log")
        ax.set_xlim(1, s.n * 3)
        ax.set_xlabel("cells called (log)")
        ax.set_title(s.label)
        ax.grid(axis="y", color="#eeeeee")
        for (label, spec), n in zip(MEMBERS, cells):
            note(f"{s.key}.cells.{spec}", n)
    axes[0].set_yticks(np.arange(len(MEMBERS))[::-1], labels)
    fig.suptitle("Where each rule stops", y=1.0)
    fig.tight_layout()
    save(fig, "knee-landing")


# ---------------------------------------------------------------------------
# UMI-tools
# ---------------------------------------------------------------------------


def fig_umitools_passes(p: Sample, q: Sample) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    ax = axes[0]
    for s, colour in ((p, BLUE), (q, VERMILLION)):
        _, passes = umitools.distance_knee(s.c)
        knees = [k + 1 for _, k in passes]
        ax.plot(np.arange(1, len(knees) + 1), knees, "o-", color=colour, ms=4, label=s.label)
        ax.axhline(s.tenx_ranks.size, color=colour, lw=1, ls=":")
    ax.set_yscale("log")
    ax.set_xlabel("pass")
    ax.set_ylabel("cells (k + 1, log)")
    ax.set_title("the knee after each pass (dotted: 10x)")
    ax.legend()
    cobweb(axes[1], p, 3, "umitools", f"{p.label}: ×3 settles at {umitools.distance_knee(p.c)[0] + 1:,}")
    cobweb(axes[2], q, 3, "umitools", f"{q.label}: ×3 slides to {umitools.distance_knee(q.c)[0] + 1:,}")
    axes[1].legend(loc="upper left", fontsize=7)
    fig.tight_layout()
    save(fig, "umitools-passes")


def fig_umitools_window(p: Sample, q: Sample) -> None:
    """Each pass's threshold: the mean count of its window, against the curve."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, s in zip(axes, (p, q)):
        draw_curve(ax, s)
        _, passes = umitools.distance_knee(s.c)
        cum = s.cum
        shown = passes if len(passes) <= 8 else passes[:5] + passes[-2:]
        for i, (m, k) in enumerate(shown):
            mean = (cum[m - 1] - cum[0]) / (m - 1)
            ax.plot([1, m], [mean, mean], color=VERMILLION, lw=1, alpha=0.4 + 0.6 * i / max(1, len(shown) - 1))
            ax.plot(k + 1, s.c[k], "o", color=VERMILLION, ms=4)
        ax.axvline(s.tenx_ranks.size, color=BLUE, lw=1, ls=":")
        rank_axes(ax)
        ax.set_title(f"{s.label}: each pass's mean, drawn over its window")
    fig.tight_layout()
    save(fig, "umitools-window")


def fig_umitools_diagnostics(p: Sample) -> None:
    adata = p.adata
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        scd.call(adata, "umitools-distance", key_added="umitools")
    save(scd.pl.diagnostics(adata, "umitools"), "umitools-diagnostics")


# ---------------------------------------------------------------------------
# dropbead
# ---------------------------------------------------------------------------


def dropbead_cells(c: np.ndarray, window: int) -> int:
    """dropbead's number of cells by the identity: the top `window` counts above their mean."""
    top = c[:window].astype(np.float64)
    return int(np.sum(top > top.sum() / window))


def fig_dropbead_window(p: Sample, q: Sample) -> None:
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    for s, colour in ((p, BLUE), (q, VERMILLION)):
        for window in (2000, 10000, 15000, 50000):
            assert dropseq.estimate_cell_number(s.c.astype(np.float64), window) == dropbead_cells(s.c, window), (s.key, window)
        windows = np.unique(np.round(np.logspace(math.log10(300), math.log10(min(s.n, 10 ** 6)), 400)).astype(np.int64))
        cells = [dropbead_cells(s.c, int(w)) for w in windows]
        ax.plot(windows, cells, color=colour, lw=1.8, label=s.label)
        ax.axhline(s.tenx_ranks.size, color=colour, lw=1, ls=":")
        note(f"{s.key}.dropbead.by_window", {w: dropbead_cells(s.c, w) for w in (1000, 5000, 10000, 15000, 30000, 100000)})
    ax.axvline(15000, color="k", lw=1, ls="--")
    ax.text(15000 * 1.08, 0.04, "max.cells = 15,000", fontsize=9, transform=ax.get_xaxis_transform())
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("barcodes on the curve, N (log)")
    ax.set_ylabel("cells (log)")
    ax.set_title("dropbead's answer as its window grows (dotted: 10x's call)")
    ax.legend(loc="upper left")
    fig.tight_layout()
    save(fig, "dropbead-window")


# ---------------------------------------------------------------------------
# alevin-fry
# ---------------------------------------------------------------------------


def fig_alevinfry_bifurcation(p: Sample, q: Sample) -> None:
    multipliers = np.round(np.arange(2.0, 8.001, 0.05), 2)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4))
    for ax, s in zip(axes, (p, q)):
        ks = np.unique(np.round(np.logspace(2, math.log10(s.n), 500)).astype(np.int64))
        ends = []
        for multiplier in multipliers:
            g = refit_map(s, multiplier, ks)
            for k, kind in fixed_points(ks, g, smallest=100):
                ax.plot(multiplier, k, "o", ms=2.6, color="k" if kind == "stable" else "#bbbbbb", zorder=2)
            passes = iterate(lambda m: umitools_pass(s.c, s.cum, m), s.n, lambda k: max(2, min(int(multiplier * k), s.n)))
            ends.append(passes[-1][1] + 1)
        ax.plot(multipliers, ends, color=VERMILLION, lw=1.6, label="where the loop ends, from every barcode", zorder=3)
        ax.axhline(s.tenx_ranks.size, color=BLUE, lw=1, ls=":", label="10x's call")
        for multiplier in (3, 5):
            ax.axvline(multiplier, color="#cccccc", lw=0.8, zorder=0)
        ax.plot([], [], "o", ms=3, color="k", label="stable fixed points")
        ax.plot([], [], "o", ms=3, color="#bbbbbb", label="unstable fixed points")
        ax.set_yscale("log")
        ax.set_ylim(80, s.n * 1.5)
        ax.set_xlabel("multiplier c (window = c × knee)")
        ax.set_ylabel("knee (log)")
        ax.set_title(s.label)
        note(f"{s.key}.bifurcation.ends", {float(m): e for m, e in zip(multipliers, ends) if m in (2.5, 2.7, 2.8, 3.0, 4.0, 4.5, 4.6, 4.7, 4.8, 5.0, 6.0)})
        note(f"{s.key}.bifurcation.holds_from", float(multipliers[np.flatnonzero(np.array(ends) > 100)[0]]))
        jumps = np.flatnonzero(np.array(ends) > 50000)
        if jumps.size:
            note(f"{s.key}.bifurcation.second_cliff_from", float(multipliers[jumps[0]]))
    axes[0].legend(loc="upper left", fontsize=8)
    fig.suptitle("Fixed points of the refit loop against the multiplier (grey lines: UMI-tools' 3 and alevin-fry's 5)", y=1.02)
    fig.tight_layout()
    save(fig, "alevinfry-bifurcation")


def fig_alevinfry_diagnostics(q: Sample) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        scd.call(q.adata, "alevinfry-permit-list", key_added="alevinfry")
    save(scd.pl.diagnostics(q.adata, "alevinfry"), "alevinfry-diagnostics")


# ---------------------------------------------------------------------------
# zUMIs
# ---------------------------------------------------------------------------


def zumis_cells(c: np.ndarray, floor: float) -> int:
    window = c[: int(np.sum(c >= floor))].astype(np.float64)
    return int(np.sum(c > window[1:].mean()))


def fig_zumis_floor(p: Sample, q: Sample) -> None:
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    for s, colour in ((p, BLUE), (q, VERMILLION)):
        for floor in (30, 100, 1000):
            by_rule = int(s.call(f"zumis-cell-barcodes:n_reads_per_cell={floor}").n_cells)
            assert by_rule == zumis_cells(s.c, floor), (s.key, floor, by_rule)
        floors = np.unique(np.round(np.logspace(0, math.log10(3000), 300)).astype(np.int64))
        ax.plot(floors, [zumis_cells(s.c, f) for f in floors], color=colour, lw=1.8, label=s.label)
        ax.axhline(s.tenx_ranks.size, color=colour, lw=1, ls=":")
        note(f"{s.key}.zumis.by_floor", {f: zumis_cells(s.c, f) for f in (1, 10, 20, 50, 100, 200, 300, 500, 1000)})
    ax.axvline(100, color="k", lw=1, ls="--")
    ax.text(108, 0.9, "nReadsperCell = 100", fontsize=9, transform=ax.get_xaxis_transform())
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("floor: barcodes with fewer are left off the curve (log)")
    ax.set_ylabel("cells (log)")
    ax.set_title("zUMIs' answer as its floor moves (dotted: 10x's call)")
    ax.legend(loc="lower left")
    fig.tight_layout()
    save(fig, "zumis-floor")


# ---------------------------------------------------------------------------
# Kneedle
# ---------------------------------------------------------------------------


def kneedle_curve(s: Sample):
    from sc_droplets.methods import kneedle as kneedle_method
    from sc_droplets.primitives import kneed

    _, x, y = kneedle_method.rank_curve(s.totals, 1000.0, False, False)
    return x, y, kneed.prepare(x, y, curve="convex", direction="decreasing", behaviour="0.9")


def kneedle_descents(found) -> List[Tuple[int, float, int]]:
    """Each maximum of the difference curve, its fall to the next minimum, and where that is."""
    d, minima = found.y_difference, found.minima
    out = []
    for top in found.maxima:
        after = minima[minima > top]
        end = int(after[0]) if after.size else d.size - 1
        out.append((int(top), float(d[top] - d[end]), end))
    return out


def fig_kneedle(p: Sample, q: Sample) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.4))
    for row, s in zip(axes, (p, q)):
        x, y, found = kneedle_curve(s)
        knee = int(s.call("kneedle").thresholds["knee_rank"])
        sensitivity = float(s.call("kneedle").thresholds["sensitivity"])
        descents = kneedle_descents(found)
        longest = max(descents, key=lambda t: t[1])
        # yascp's search lowers S by 100 until a maximum falls by more than S / (n - 1): the first
        # such maximum is the knee. Here one fall dwarfs the others, so it is also the longest.
        first = next(t for t in descents if t[1] > sensitivity / (x.size - 1))
        assert first[0] + 1 == knee, (s.key, first, knee)
        assert first == longest, (s.key, first, longest)
        slope = float(y[0] - y[-1]) / (x.size - 1)
        gaps = -np.diff(y.astype(np.float64))
        assert np.all(gaps[longest[0]:longest[2]] <= slope), s.key  # no neighbour gap above the chord's slope
        ranks = np.arange(1, x.size + 1)
        ax = row[0]
        ax.plot(ranks, found.y_difference, color=GREY, lw=1.2)
        ax.plot(found.maxima + 1, found.y_difference[found.maxima], ".", color="k", ms=3, label="local maxima")
        ax.axvspan(longest[0] + 1, longest[2] + 1, color=SKY, alpha=0.2, lw=0, label="the longest fall")
        top = int(np.argmax(found.y_difference)) + 1
        ax.plot(top, found.y_difference[top - 1], "o", color=VERMILLION, ms=6, label=f"highest point: rank {top}")
        ax.plot(knee, found.y_difference[knee - 1], "s", color=PURPLE, ms=6, label=f"the search's knee: rank {knee:,}")
        ax.set_xscale("log")
        ax.set_xlabel("rank (log)")
        ax.set_ylabel("difference curve")
        ax.set_title(f"{s.label}: {x.size:,} barcodes with at least 1,000 UMIs; S = {sensitivity:,.0f}")
        ax.legend(loc="lower left", fontsize=8)
        ax = row[1]
        ax.plot(ranks[:-1], np.maximum(gaps, 0.5), ".", color=GREY, ms=2)
        ax.axhline(slope, color="k", ls="--", lw=1, label=f"the chord's slope: {slope:.1f} UMIs per rank")
        ax.axvspan(longest[0] + 1, longest[2] + 1, color=SKY, alpha=0.2, lw=0)
        ax.axvline(knee, color=PURPLE, lw=1)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("rank (log)")
        ax.set_ylabel("gap to the next barcode (UMIs, log)")
        ax.set_title("no gap in the shaded stretch exceeds the chord's slope")
        ax.legend(loc="upper left", fontsize=8)
        note(f"{s.key}.kneedle.points", int(x.size))
        note(f"{s.key}.kneedle.chord_slope", round(slope, 1))
        note(f"{s.key}.kneedle.highest", top)
        note(f"{s.key}.kneedle.longest_fall", [longest[0] + 1, longest[2] + 1, round(longest[1], 3)])
        note(f"{s.key}.kneedle.second_longest", round(sorted(t[1] for t in descents)[-2], 3))
        note(f"{s.key}.kneedle.maxima", len(descents))
        note(f"{s.key}.kneedle.sensitivity", sensitivity)
        note(f"{s.key}.kneedle.by_release", {r: int(s.call(f"kneedle@{r}").n_cells) for r in ("0.5.1", "0.7.0", "0.8.6", "0.9.0")})
    fig.tight_layout()
    save(fig, "kneedle-gaps")


# ---------------------------------------------------------------------------
# cellsweep
# ---------------------------------------------------------------------------


def fig_cellsweep(p: Sample, q: Sample) -> None:
    from sc_droplets.methods import cellsweep

    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    for ax, s in zip(axes[:2], (p, q)):
        cut, counts, smooth, d2 = cellsweep.threshold_cutoff(s.totals)
        ranks = np.arange(1, d2.size + 1)
        cliff = slice(s.tenx_ranks.size // 2, 3 * s.tenx_ranks.size)
        at = cliff.start + int(np.argmin(d2[cliff]))
        ax.plot(ranks, d2, color=GREY, lw=0.8)
        ax.plot(int(np.argmin(d2)) + 1, d2.min(), "o", color=VERMILLION, ms=6, label=f"most negative: rank {int(np.argmin(d2)) + 1}")
        if s.key == "pbmc":  # the nuclei have no cliff for it to dip at
            ax.plot(at + 1, d2[at], "s", color=BLUE, ms=6, label=f"the cliff's dip: rank {at + 1:,}")
        ax.set_xscale("log")
        ax.set_xlabel("rank (log)")
        ax.set_ylabel("second derivative of smoothed log10 UMIs")
        ax.set_title(f"{s.label}: cellsweep to 1.0.1")
        ax.legend(loc="lower right", fontsize=8)
        from scipy.ndimage import gaussian_filter1d  # the same rule against log rank, for the page's aside

        log_rank = np.log10(np.arange(1, counts.size + 1))
        d2_log = np.gradient(np.gradient(gaussian_filter1d(np.log10(counts), 2), log_rank), log_rank)
        note(f"{s.key}.cellsweep.d2_against_log_rank", {"at": int(np.argmin(d2_log)) + 1, "count": float(counts[np.argmin(d2_log)])})
        note(f"{s.key}.cellsweep.v0.1", {"cells": int(s.call("cellsweep-empty@0.1.0").n_cells),
                                         "cut": float(s.call("cellsweep-empty@0.1.0").thresholds["umis"])})
        note(f"{s.key}.cellsweep.d2", {"min": float(f"{d2.min():.3g}"), "at": int(np.argmin(d2)) + 1,
                                       "cliff_min": float(f"{d2[at]:.3g}"), "cliff_at": at + 1})
    ax = axes[2]
    for s, colour in ((p, BLUE), (q, VERMILLION)):
        t = s.totals[s.totals > cellsweep.MIN_COUNTS]
        umis, n_barcodes = np.unique(t, return_counts=True)
        ranks = np.cumsum(n_barcodes[::-1])
        ax.plot(ranks, umis[::-1], ".-", color=colour, ms=2, lw=0.8, label=s.label)
        result = s.call("cellsweep-empty")
        cut, found, index = cellsweep.kneed_cutoff(s.totals, "0.9.0")
        assert index == int(found.maxima[-1]), s.key  # online, S = 1: the walk ends at the last maximum
        note(f"{s.key}.cellsweep.kneed_highest_is_last", int(np.argmax(found.y_difference)) == index)
        ax.plot(int(result.n_cells), result.thresholds["umis"], "o", color="k", ms=6)
        ax.text(int(result.n_cells) * 1.3, result.thresholds["umis"] * 1.3, f"{int(result.n_cells):,} cells", fontsize=8)
        note(f"{s.key}.cellsweep.kneed", {"cells": int(result.n_cells), "cut": float(result.thresholds["umis"]),
                                          "distinct_totals": int(umis.size),
                                          "by_kneed": {v: int(s.call(f"cellsweep-empty:kneed_version={v}").n_cells) for v in ("0.8.5", "0.8.6", "0.9.0")}})
    rank_axes(ax)
    ax.set_title("1.0.2: Kneedle on one point per distinct total")
    ax.legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    save(fig, "cellsweep-rules")


# ---------------------------------------------------------------------------
# barcodeRanks
# ---------------------------------------------------------------------------

BR_KNEES = [
    ("1.0 – 1.8: curvature, mis-indexed", "dropletutils-barcoderanks@1.0", "v", PURPLE),
    ("1.10 – 1.26: spline curvature", "dropletutils-barcoderanks@1.26", "o", VERMILLION),
    ("1.28: chord", "dropletutils-barcoderanks@1.28", "s", GREEN),
    ("1.30: traced window", "dropletutils-barcoderanks@1.30", "D", ORANGE),
    ("inflection, to 1.28", "dropletutils-barcoderanks@1.26:use=inflection", "^", SKY),
    ("inflection, 1.30", "dropletutils-barcoderanks@1.30:use=inflection", "P", BLUE),
]


def fig_barcoderanks(p: Sample, q: Sample) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for ax, s in zip(axes, (p, q)):
        draw_curve(ax, s, colour=LIGHT)
        above = int(np.sum(s.c > 100))
        picks = thin(above)
        ax.plot(s.ranks[picks], s.c[picks], color=GREY, lw=1.6)
        found = {}
        for label, spec, marker, colour in BR_KNEES:
            result = s.call(spec)
            cells, cut = int(result.n_cells), float(result.thresholds["umis"])
            ax.plot(cells, cut, marker, color=colour, ms=7, label=f"{label}: {cells:,}", zorder=3)
            found[spec] = (cells, round(cut, 1))
        ax.axvline(s.tenx_ranks.size, color=BLUE, lw=1, ls=":")
        rank_axes(ax)
        ax.set_title(f"{s.label} (dotted: 10x's {s.tenx_ranks.size:,})")
        ax.legend(loc="lower left", fontsize=8)
        note(f"{s.key}.barcoderanks", found)
    fig.tight_layout()
    save(fig, "barcoderanks-knees")


def fig_barcoderanks_trace(p: Sample) -> None:
    from sc_droplets.methods import dropletutils

    settings = {"knee": "trace", "round_totals": True}
    ranks = dropletutils.barcode_ranks(p.totals, settings, lower=100.0, exclude_from=50, window=1.0, gradient_threshold=-1.0)
    x, y = ranks.x, ranks.y
    fig, ax = plt.subplots(figsize=(5.2, 5.6))
    ax.plot(x, y, color=GREY, lw=1.6)
    for label, key, colour in (("the knee's window", "knee_window", ORANGE), ("the inflection's window", "inflection_window", BLUE)):
        left, right = ranks.diagnostics[key]
        ends = np.interp([left, right], x, y)
        ax.plot([left, right], ends, color=colour, lw=2, label=label)
        inside = (x >= left) & (x <= right)
        ax.plot(x[inside], y[inside], color=colour, lw=3, alpha=0.35)
    ax.plot(math.log10(int(p.call("dropletutils-barcoderanks@1.30").n_cells)), math.log10(ranks.knee), "o", color=ORANGE, ms=7)
    ax.set_aspect("equal")
    ax.set_xlabel("log10 rank")
    ax.set_ylabel("log10 UMIs")
    ax.set_title("1.30: windows one unit long, traced along the curve")
    ax.legend(loc="lower left")
    fig.tight_layout()
    save(fig, "barcoderanks-trace")
    note("pbmc.barcoderanks.trace", {"windows": ranks.diagnostics["n_windows"], "knee": round(ranks.knee, 1), "inflection": round(ranks.inflection, 1)})


# ---------------------------------------------------------------------------
# dropEst
# ---------------------------------------------------------------------------


def dropest_slopes(c: np.ndarray, lag: float = 0.05):
    """dropestr's lagged slope of log count against log rank, placed at rank i + lag."""
    from sc_droplets.primitives.rounding import round_half_even

    n = c.size
    lag_n = int(round_half_even(n * lag))
    log_u = np.log(c.astype(np.float64))
    log_rank = np.log(np.arange(1, n + 1, dtype=np.float64))
    slope = (log_u[lag_n:] - log_u[:-lag_n]) / (log_rank[lag_n:] - log_rank[:-lag_n])
    return np.arange(lag_n + 1, n + 1), slope, lag_n


def fig_dropest(p: Sample, q: Sample) -> None:
    from sc_droplets.methods import dropest

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
    ax = axes[0]
    for floor, colour in ((1, VERMILLION), (20, BLUE)):
        sub = p.c[p.c >= floor]
        at, slope, lag = dropest_slopes(sub)
        bounds = dropest.estimate_cells_number(sub)
        note(f"pbmc.dropest.floor_{floor}", {"barcodes": int(sub.size), "lag": lag, "expected": bounds["expected"]})
        ax.plot(at, slope, color=colour, lw=1.2, label=f"{'every barcode' if floor == 1 else f'at least {floor} UMIs'}: lag {lag:,}, expected {bounds['expected']:,}")
        ax.axvline(bounds["expected"], color=colour, lw=1, ls="--")
    ax.axvline(p.tenx_ranks.size, color="k", lw=1, ls=":")
    ax.set_xscale("log")
    ax.set_xlabel("rank (log)")
    ax.set_ylabel("slope of log UMIs over the lag")
    ax.set_title(f"{p.label}: the lagged slope (dotted: 10x)")
    ax.legend(loc="lower left", fontsize=8)
    ax = axes[1]
    for s, colour in ((p, BLUE), (q, VERMILLION)):
        assert dropest.estimate_cells_number(s.c)["expected"] == int(s.call("dropest-bounds").n_cells)
        floors = np.unique(np.round(np.logspace(0, math.log10(1000), 120)).astype(np.int64))
        expected = []
        for floor in floors:
            try:
                expected.append(dropest.estimate_cells_number(s.c[s.c >= floor])["expected"])
            except Exception:  # noqa: BLE001 - too few barcodes for the lag: no estimate
                expected.append(np.nan)
        ax.plot(floors, expected, color=colour, lw=1.6, label=s.label)
        ax.axhline(s.tenx_ranks.size, color=colour, lw=1, ls=":")
        note(f"{s.key}.dropest.by_floor", {int(f): dropest.estimate_cells_number(s.c[s.c >= f])["expected"] for f in (1, 2, 5, 10, 20, 50, 100, 200, 500)})
        note(f"{s.key}.dropest.lag", dropest.estimate_cells_number(s.c)["lag"])
        note(f"{s.key}.dropest.barcodes_with_2_or_more", int(np.sum(s.c >= 2)))
        note(f"{s.key}.dropest.upper_bound_from_100", dropest.estimate_cells_number(s.c[s.c >= 100])["max"])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("barcodes given: those with at least this many UMIs (log)")
    ax.set_ylabel("expected cells (log)")
    ax.set_title("dropEst's estimate against what it is given (dotted: 10x)")
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    save(fig, "dropest-lag")


# ---------------------------------------------------------------------------
# alevin
# ---------------------------------------------------------------------------


def alevin_curve(s: Sample, top: int = 100000):
    """alevin's log cumulative curve of the top M, summed from the smallest up, and the tangent."""
    m = min(s.n, top)
    values = s.c[:m][::-1].astype(np.float64)
    total = np.cumsum(values)
    curve = np.log(total)
    i = np.arange(m, dtype=np.float64)
    ratio = np.full(m, np.inf)
    ratio[1:] = curve[1:] / i[1:]
    return m, total, curve, int(np.argmin(ratio))


def fig_alevin(p: Sample, q: Sample) -> None:
    from sc_droplets.methods import alevin

    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    m, total, curve, j = alevin_curve(p)
    ax = axes[0]
    i = np.arange(m)
    ax.plot(i, curve, color=GREY, lw=1.6)
    ax.plot([0, m], [0, curve[j] / j * m], color=VERMILLION, lw=1)
    ax.plot(j, curve[j], "o", color=VERMILLION, ms=6)
    ax.set_xlabel("barcodes summed, from the smallest of the top 100,000")
    ax.set_ylabel("ln(cumulative UMIs)")
    ax.set_title(f"{p.label}: the tangent from the origin touches at {m - j:,} from the top")
    inset = ax.inset_axes([0.42, 0.12, 0.5, 0.5])
    near = slice(j - 3000, m)
    inset.plot(i[near], curve[near], color=GREY, lw=1.4)
    inset.plot(i[near], curve[j] / j * i[near], color=VERMILLION, lw=1)
    inset.plot(j, curve[j], "o", color=VERMILLION, ms=4)
    inset.tick_params(labelsize=7)
    for ax, s in zip(axes[1:], (p, q)):
        m, total, curve, j = alevin_curve(s)
        knee = alevin.left_boundary(s.c, m)
        r = np.arange(1, m)  # rank r: the barcodes below it among the top m are ranks r + 1 .. m
        below = total[::-1][1:]  # sum of the counts below rank r
        threshold = below / (m - r) * np.log(below)
        picks = thin(m - 1)
        ax.plot(r[picks], s.c[: m - 1][picks], color=GREY, lw=1.6, label="UMIs")
        ax.plot(r[picks], threshold[picks], color=VERMILLION, lw=1.2, ls="--", label="ln(sum below) × mean below")
        ax.axvline(knee, color=VERMILLION, lw=1)
        ax.axvline(s.tenx_ranks.size, color=BLUE, lw=1, ls=":")
        rank_axes(ax)
        ax.set_title(f"{s.label}: the tangent's {knee:,} cells")
        ax.legend(loc="lower left", fontsize=8)
        mean_below = float(total[j] / (j + 1))
        note(f"{s.key}.alevin", {"cells": knee, "count_at_knee": int(s.c[knee - 1]), "mean_below": round(mean_below, 1),
                                 "ln_sum_below": round(float(curve[j]), 2), "product": round(float(mean_below * curve[j]), 1),
                                 "v0.11": int(s.call("alevin-initial-whitelist@0.11.0").thresholds["knee_rank"]),
                                 "valley": int(s.call("alevin-initial-whitelist").thresholds["gauss_rank"]),
                                 "after_correction": int(s.call("alevin-initial-whitelist").n_cells)})
    fig.tight_layout()
    save(fig, "alevin-tangent")


# ---------------------------------------------------------------------------
# Widget data
# ---------------------------------------------------------------------------


def write_data(s: Sample, specs: List[Tuple[str, str]]) -> None:
    values, starts = np.unique(-s.c, return_index=True)
    runs = np.diff(np.concatenate([np.sort(starts), [s.n]]))
    data = {
        "label": s.label,
        "barcodes": s.n,
        "tenx": int(s.tenx_ranks.size),
        "values": (-values).astype(int).tolist(),
        "runs": runs.astype(int).tolist(),
        "calls": {label: member_cells(s, spec) for label, spec in specs},
    }
    assert sum(data["runs"]) == s.n
    path = DATA / f"{s.key}.json"
    path.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    print(f"  curves/{path.name} ({path.stat().st_size / 1000:.0f} kB)")


# ---------------------------------------------------------------------------


PAGES = ("rank-curve", "knee", "dropbead", "umitools", "alevinfry", "zumis", "kneedle", "cellsweep", "barcoderanks",
         "dropest", "alevin", "data")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--page", choices=PAGES, action="append", help="draw only these pages (repeatable)")
    pages = set(parser.parse_args().page or PAGES)
    OUT.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    p, q = load("pbmc"), load("nuclei")
    for s in (p, q):
        check_identities(s)
        note_refits(s)
    print("identities hold on both matrices")
    if "rank-curve" in pages:
        for s in (p, q):
            note_rank_counts(s)
        note_poisson()
        fig_rank_loading()
        fig_rank_components()
        fig_rank_anatomy(p)
        fig_rank_survival(p)
        fig_rank_nuclei(p, q)
        fig_rank_types(p, q)
        fig_rank_view_linear(p)
        fig_rank_view_loglog(p)
        fig_rank_view_cumulative(p)
        fig_rank_view_density(p)
    if "knee" in pages:
        fig_knee_views(p, q)
        fig_knee_parallel()
        fig_knee_chord_window(p)
        note_mean_example()
        fig_knee_mean(p)
        fig_knee_loop(q)
        fig_knee_cobweb(p, q)
        note_powerlaw_table()
        fig_knee_powerlaw()
        fig_knee_linear_loglog(p)
        fig_knee_curvature(p)
        fig_knee_landing(p, q)
    if "dropbead" in pages:
        fig_dropbead_window(p, q)
    if "umitools" in pages:
        fig_umitools_passes(p, q)
        fig_umitools_window(p, q)
        fig_umitools_diagnostics(p)
    if "alevinfry" in pages:
        fig_alevinfry_bifurcation(p, q)
        fig_alevinfry_diagnostics(q)
    if "zumis" in pages:
        fig_zumis_floor(p, q)
    if "kneedle" in pages:
        fig_kneedle(p, q)
    if "cellsweep" in pages:
        fig_cellsweep(p, q)
    if "barcoderanks" in pages:
        fig_barcoderanks(p, q)
        fig_barcoderanks_trace(p)
    if "dropest" in pages:
        fig_dropest(p, q)
    if "alevin" in pages:
        fig_alevin(p, q)
    if "data" in pages:
        specs = [("dropbead", "dropseq-dropbead"), ("UMI-tools", "umitools-distance"), ("alevin-fry", "alevinfry-permit-list"),
                 ("zUMIs", "zumis-cell-barcodes"), ("Kneedle", "kneedle"), ("barcodeRanks 1.28", "dropletutils-barcoderanks@1.28")]
        for s in (p, q):
            write_data(s, specs)
    print()
    for key in sorted(NUMBERS):
        print(f"{key}: {NUMBERS[key]}")


if __name__ == "__main__":
    main()
