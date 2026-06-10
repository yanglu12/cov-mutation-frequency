"""Build date ranges for mutation frequency time series."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date, timedelta

import pandas as pd


@dataclass(frozen=True)
class DateRange:
    date_from: date
    date_to: date

    def to_api(self) -> dict[str, str]:
        return {
            "dateFrom": self.date_from.isoformat(),
            "dateTo": self.date_to.isoformat(),
        }


def build_fixed_timeline(
    start: date,
    end: date,
    resolution: str = "weekly",
) -> list[DateRange]:
    """Build consecutive week ranges from start through end (Monday-aligned)."""
    aligned_start = start - timedelta(days=start.weekday())
    step_days = 7 if resolution == "weekly" else 14
    ranges: list[DateRange] = []
    current = aligned_start

    while current <= end:
        period_end = current + timedelta(days=step_days - 1)
        if period_end > end:
            period_end = end
        ranges.append(DateRange(date_from=current, date_to=period_end))
        current = current + timedelta(days=step_days)

    return ranges


def build_timeline(
    center_date: date,
    window_months: int = 6,
    resolution: str = "weekly",
) -> list[DateRange]:
    """Build ±window_months date ranges centered on center_date (Monday-aligned weeks)."""
    start = _subtract_months(center_date, window_months)
    end = _add_months(center_date, window_months)
    start = start - timedelta(days=start.weekday())

    step_days = 7 if resolution == "weekly" else 14
    ranges: list[DateRange] = []
    current = start

    while current <= end:
        period_end = current + timedelta(days=step_days - 1)
        ranges.append(DateRange(date_from=current, date_to=period_end))
        current = current + timedelta(days=step_days)

    return ranges


def week_containing(target: date, ranges: list[DateRange]) -> int | None:
    """Return index of the range that contains target, or None."""
    for i, dr in enumerate(ranges):
        if dr.date_from <= target <= dr.date_to:
            return i
    return None


def _subtract_months(d: date, months: int) -> date:
    ts = pd.Timestamp(d) - pd.DateOffset(months=months)
    return ts.date()


def _add_months(d: date, months: int) -> date:
    ts = pd.Timestamp(d) + pd.DateOffset(months=months)
    return ts.date()
