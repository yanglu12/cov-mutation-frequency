"""Read mutation/date input tables."""

from __future__ import annotations

import re
from dataclasses import dataclass
from datetime import date
from pathlib import Path

import pandas as pd

_DATE_PREFIX_RE = re.compile(r"(\d{4}-\d{2}-\d{2})")

MUTATION_COLUMNS = ("mutation", "site", "mutation_site", "mut", "mutation site")
DATE_COLUMNS = (
    "date",
    "collection_date",
    "sample_date",
    "input_date",
    "earliest emergence date (lineage)",
    "emergence date",
)


@dataclass(frozen=True)
class InputRow:
    mutation: str
    input_date: date


def read_input_table(path: Path) -> list[InputRow]:
    df = _load_dataframe(path)
    mutation_col = _find_column(df, MUTATION_COLUMNS)
    date_col = _find_column(df, DATE_COLUMNS)

    rows: list[InputRow] = []
    skipped: list[str] = []
    for row_num, record in df.iterrows():
        mutation = str(record[mutation_col]).strip()
        if not mutation or mutation.lower() == "nan" or not re.search(r"[A-Za-z]", mutation):
            skipped.append(f"row {row_num + 2}: missing or invalid mutation ({mutation!r})")
            continue
        try:
            parsed_date = _parse_date_value(record[date_col])
        except ValueError as exc:
            skipped.append(f"row {row_num + 2}: {exc}")
            continue
        rows.append(InputRow(mutation=mutation, input_date=parsed_date))

    if skipped:
        for message in skipped:
            print(f"Skipping {message}")
    if not rows:
        raise ValueError("No valid rows found in input table")
    return rows


def _parse_date_value(value: object) -> date:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        raise ValueError("missing date")
    text = str(value).strip()
    if not text or text.lower() == "nan":
        raise ValueError("missing date")
    match = _DATE_PREFIX_RE.search(text)
    if match:
        return date.fromisoformat(match.group(1))
    return pd.to_datetime(text).date()


def _load_dataframe(path: Path) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix == ".csv":
        return pd.read_csv(path)
    if suffix in {".tsv", ".txt"}:
        return pd.read_csv(path, sep="\t")
    if suffix in {".xlsx", ".xls"}:
        return pd.read_excel(path)
    raise ValueError(f"Unsupported input format: {suffix}. Use CSV, TSV, or Excel.")


def _find_column(df: pd.DataFrame, candidates: tuple[str, ...]) -> str:
    lower_map = {c.lower(): c for c in df.columns}
    for candidate in candidates:
        if candidate in lower_map:
            return lower_map[candidate]
    raise ValueError(
        f"Could not find required column. Expected one of {candidates}, got: {list(df.columns)}"
    )
