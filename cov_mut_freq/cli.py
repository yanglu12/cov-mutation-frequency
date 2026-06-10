"""CLI for covSPECTRUM mutation frequency queries."""

from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from datetime import date
from pathlib import Path

import pandas as pd

from cov_mut_freq.io import InputRow, read_input_table
from cov_mut_freq.lapis_client import LapisClient, MutationsOverTimeResult
from cov_mut_freq.mutations import MutationKind, ParsedMutation, parse_mutation
from cov_mut_freq.plot import EXTENDED_PLOT_MAX_DATE, MINIMAL_PLOT_MAX_DATE, PLOT_MIN_DATE, plot_timeline
from cov_mut_freq.timeline import build_fixed_timeline, build_timeline, week_containing


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    cache_dir = Path(args.cache_dir) if args.cache_dir else None
    client = LapisClient(cache_dir=cache_dir)

    try:
        rows = read_input_table(Path(args.input))
    except (ValueError, FileNotFoundError) as exc:
        print(f"Error reading input: {exc}", file=sys.stderr)
        return 1

    parsed_rows = []
    for row in rows:
        try:
            parsed_rows.append((row, parse_mutation(row.mutation)))
        except ValueError as exc:
            print(f"Skipping {row.mutation!r}: {exc}", file=sys.stderr)

    if not parsed_rows:
        print("No valid mutations to process.", file=sys.stderr)
        return 1

    groups: dict[tuple[date, int, str], list[tuple[InputRow, ParsedMutation]]] = defaultdict(list)
    for row, parsed in parsed_rows:
        key = (row.input_date, args.window_months, args.resolution)
        groups[key].append((row, parsed))

    summary_records: list[dict] = []
    minimal_plot_jobs: list[tuple[InputRow, ParsedMutation, date]] = []

    unique_queries = list(dict.fromkeys(p.lapis_query for _, p in parsed_rows))
    minimal_ranges = build_fixed_timeline(PLOT_MIN_DATE, MINIMAL_PLOT_MAX_DATE, args.resolution)
    try:
        minimal_result = client.fetch_mutations_over_time(unique_queries, minimal_ranges)
    except RuntimeError as exc:
        print(f"LAPIS API error (minimal timeline): {exc}", file=sys.stderr)
        return 1

    extended_ranges = build_fixed_timeline(PLOT_MIN_DATE, EXTENDED_PLOT_MAX_DATE, args.resolution)
    try:
        extended_result = client.fetch_mutations_over_time(unique_queries, extended_ranges)
    except RuntimeError as exc:
        print(f"LAPIS API error (extended timeline): {exc}", file=sys.stderr)
        return 1

    mutation_index_map = {q: i for i, q in enumerate(unique_queries)}

    for (input_date, window_months, resolution), group in groups.items():
        date_ranges = build_timeline(input_date, window_months, resolution)
        mutations = [p.lapis_query for _, p in group]

        try:
            result = client.fetch_mutations_over_time(mutations, date_ranges)
        except RuntimeError as exc:
            print(f"LAPIS API error: {exc}", file=sys.stderr)
            return 1

        mutation_map = {q: i for i, q in enumerate(mutations)}
        for row, parsed in group:
            idx = mutation_map[parsed.lapis_query]
            _process_row(
                client=client,
                row=row,
                parsed=parsed,
                result=result,
                mutation_index=idx,
                input_date=input_date,
                output_dir=output_dir,
                breakdown=args.breakdown,
                summary_records=summary_records,
            )
            minimal_plot_jobs.append((row, parsed, input_date))

    for subdir, timeline_result, plot_style in (
        ("minimal", minimal_result, "minimal"),
        ("extended", extended_result, "extended"),
    ):
        plot_dir = output_dir / subdir
        for row, parsed, input_date in minimal_plot_jobs:
            safe_name = _safe_filename(f"{row.mutation}_{input_date.isoformat()}")
            plot_path = plot_dir / f"{safe_name}_timeline.png"
            idx = mutation_index_map[parsed.lapis_query]
            plot_timeline(
                timeline_result,
                row.mutation,
                input_date,
                plot_path,
                idx,
                style=plot_style,
            )
            print(f"Wrote {plot_style} plot to {plot_path}")

    summary_path = output_dir / "summary.csv"
    pd.DataFrame(summary_records).to_csv(summary_path, index=False)
    print(f"Wrote summary to {summary_path}")
    return 0


def _process_row(
    *,
    client: LapisClient,
    row: InputRow,
    parsed,
    result: MutationsOverTimeResult,
    mutation_index: int,
    input_date: date,
    output_dir: Path,
    breakdown: bool,
    summary_records: list[dict],
) -> None:
    input_week_idx = week_containing(input_date, result.date_ranges)
    lapis_name = result.mutations[mutation_index]

    for j, dr in enumerate(result.date_ranges):
        dp = result.data[mutation_index][j]
        total = (
            result.total_counts_by_date_range[j]
            if j < len(result.total_counts_by_date_range)
            else None
        )
        summary_records.append(
            {
                "mutation": row.mutation,
                "lapis_mutation": lapis_name,
                "input_date": input_date.isoformat(),
                "week_start": dr.date_from.isoformat(),
                "week_end": dr.date_to.isoformat(),
                "count": dp.count,
                "coverage": dp.coverage,
                "frequency": dp.frequency,
                "total_sequences_in_week": total,
                "is_input_week": j == input_week_idx,
            }
        )

    if input_week_idx is not None:
        dp = result.data[mutation_index][input_week_idx]
        dr = result.date_ranges[input_week_idx]
        pct = dp.frequency * 100
        print(
            f"{row.mutation} @ {input_date} "
            f"(week {dr.date_from} to {dr.date_to}): "
            f"frequency {pct:.2f}% ({dp.count}/{dp.coverage})"
        )
    else:
        print(f"{row.mutation} @ {input_date}: input date outside timeline window")

    safe_name = _safe_filename(f"{row.mutation}_{input_date.isoformat()}")
    plot_path = output_dir / f"{safe_name}_timeline.png"
    plot_timeline(result, row.mutation, input_date, plot_path, mutation_index, style="full")
    print(f"Wrote plot to {plot_path}")

    if breakdown and parsed.kind == MutationKind.POSITION:
        pos = _extract_position(parsed.lapis_query)
        if pos is not None and input_week_idx is not None:
            dr = result.date_ranges[input_week_idx]
            try:
                top = client.fetch_position_breakdown(parsed.gene, pos, dr, top_n=10)
            except RuntimeError as exc:
                print(f"  Breakdown unavailable: {exc}")
                return
            if top:
                print(f"  Top substitutions at {parsed.gene}:{pos} during input week:")
                for entry in top:
                    mut = entry.get("mutation", "?")
                    prop = entry.get("proportion", 0) * 100
                    cnt = entry.get("count", 0)
                    print(f"    {mut}: {prop:.2f}% ({cnt})")


def _extract_position(lapis_query: str) -> int | None:
    match = re.search(r":([A-Z*-]?)(\d+)", lapis_query)
    if match:
        return int(match.group(2))
    return None


def _safe_filename(name: str) -> str:
    return re.sub(r"[^\w.\-]+", "_", name)


def _parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Query global SARS-CoV-2 mutation frequencies from covSPECTRUM/LAPIS."
    )
    parser.add_argument("-i", "--input", required=True, help="Input CSV/TSV with mutation and date columns")
    parser.add_argument("-o", "--output", default="./output", help="Output directory (default: ./output)")
    parser.add_argument(
        "--window-months",
        type=int,
        default=6,
        help="Months before/after input date for timeline (default: 6)",
    )
    parser.add_argument(
        "--resolution",
        choices=("weekly", "biweekly"),
        default="weekly",
        help="Timeline bucket size (default: weekly)",
    )
    parser.add_argument("--cache-dir", help="Directory for caching LAPIS responses")
    parser.add_argument(
        "--breakdown",
        action="store_true",
        help="Print top substitutions at position for input week",
    )
    return parser.parse_args(argv)


if __name__ == "__main__":
    raise SystemExit(main())
