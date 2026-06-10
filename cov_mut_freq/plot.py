"""Plot mutation frequency timelines."""

from __future__ import annotations

from datetime import date
from pathlib import Path
from typing import Literal

import matplotlib.dates as mdates
import matplotlib.pyplot as plt

from cov_mut_freq.lapis_client import MutationsOverTimeResult
from cov_mut_freq.timeline import DateRange

PLOT_MIN_DATE = date(2020, 2, 1)
MINIMAL_PLOT_MAX_DATE = date(2022, 8, 31)
EXTENDED_PLOT_MAX_DATE = date(2025, 5, 31)
PLOT_Y_MAX = 50

PlotStyle = Literal["full", "minimal", "extended"]

_X_MAX_BY_STYLE: dict[PlotStyle, date | None] = {
    "full": None,
    "minimal": MINIMAL_PLOT_MAX_DATE,
    "extended": EXTENDED_PLOT_MAX_DATE,
}


def plot_timeline(
    result: MutationsOverTimeResult,
    mutation_label: str,
    input_date: date,
    output_path: Path,
    mutation_index: int = 0,
    style: PlotStyle = "full",
) -> None:
    x_max = _X_MAX_BY_STYLE[style]
    week_starts, frequencies, all_frequencies = _series_data(result, mutation_index, x_max=x_max)

    line_color = "#2563eb"
    fill_color = "#2563eb"
    curve_width = 1.8 if style in ("minimal", "extended") else 1.2

    fig, ax = plt.subplots(figsize=(4.8, 1.15))
    ax.fill_between(week_starts, frequencies, color=fill_color, alpha=0.25)
    ax.plot(
        week_starts,
        frequencies,
        color=line_color,
        marker="o",
        markersize=2,
        linewidth=curve_width,
    )
    if input_date >= PLOT_MIN_DATE and (x_max is None or input_date <= x_max):
        ax.axvline(
            input_date,
            color="crimson",
            linestyle="-",
            linewidth=4.5,
            zorder=5,
        )

    ax.set_xlim(
        mdates.date2num(PLOT_MIN_DATE),
        mdates.date2num(x_max) if x_max else None,
    )
    ax.set_ylim(0, PLOT_Y_MAX)

    if style == "full":
        input_idx = _index_for_date(input_date, result.date_ranges)
        if input_idx is not None and input_date >= PLOT_MIN_DATE:
            freq = all_frequencies[input_idx]
            ax.annotate(
                f"{freq:.1f}%",
                xy=(input_date, min(freq, PLOT_Y_MAX)),
                xytext=(3, 3),
                textcoords="offset points",
                fontsize=6,
                color="crimson",
            )
        ax.set_yticks([0, 25, 50])
        ax.tick_params(axis="both", labelsize=6)
        ax.set_title(mutation_label, fontsize=7, pad=2)
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
        ax.xaxis.set_major_locator(mdates.MonthLocator(interval=6))
        ax.grid(True, alpha=0.25, linewidth=0.5)
        ax.set_xlabel("")
        ax.set_ylabel("%", fontsize=6)
        fig.subplots_adjust(left=0.10, right=0.99, top=0.88, bottom=0.22)
        pad_inches = 0.02
    else:
        ax.axis("off")
        fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
        pad_inches = 0

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=150, bbox_inches="tight", pad_inches=pad_inches, transparent=False)
    plt.close(fig)


def _series_data(
    result: MutationsOverTimeResult,
    mutation_index: int,
    x_max: date | None = None,
) -> tuple[list[date], list[float], list[float]]:
    all_frequencies = [dp.frequency * 100 for dp in result.data[mutation_index]]
    all_week_starts = [dr.date_from for dr in result.date_ranges]

    week_starts: list[date] = []
    frequencies: list[float] = []
    for week_start, freq in zip(all_week_starts, all_frequencies):
        if week_start < PLOT_MIN_DATE:
            continue
        if x_max is not None and week_start > x_max:
            continue
        week_starts.append(week_start)
        frequencies.append(freq)

    if not week_starts:
        week_starts = all_week_starts
        frequencies = all_frequencies

    return week_starts, frequencies, all_frequencies


def _index_for_date(target: date, ranges: list[DateRange]) -> int | None:
    for i, dr in enumerate(ranges):
        if dr.date_from <= target <= dr.date_to:
            return i
    return None
