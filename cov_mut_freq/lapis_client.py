"""LAPIS API client for covSPECTRUM mutation frequency queries."""

from __future__ import annotations

import hashlib
import json
import time
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from typing import Any

import requests

from cov_mut_freq.timeline import DateRange

DEFAULT_BASE_URL = "https://lapis.cov-spectrum.org/open/v2"
MUTATIONS_OVER_TIME_PATH = "/component/aminoAcidMutationsOverTime"
AMINO_ACID_MUTATIONS_PATH = "/sample/aminoAcidMutations"


@dataclass
class MutationDataPoint:
    count: int
    coverage: int

    @property
    def frequency(self) -> float:
        if self.coverage == 0:
            return 0.0
        return self.count / self.coverage


@dataclass
class MutationsOverTimeResult:
    mutations: list[str]
    date_ranges: list[DateRange]
    data: list[list[MutationDataPoint]]
    total_counts_by_date_range: list[int]
    input_mutations: list[str]

    def frequency_series(self, mutation_index: int = 0) -> list[float]:
        return [dp.frequency for dp in self.data[mutation_index]]


class LapisClient:
    def __init__(
        self,
        base_url: str = DEFAULT_BASE_URL,
        cache_dir: Path | None = None,
        request_delay: float = 0.2,
    ) -> None:
        self.base_url = base_url.rstrip("/")
        self.cache_dir = cache_dir
        self.request_delay = request_delay
        if cache_dir is not None:
            cache_dir.mkdir(parents=True, exist_ok=True)

    def fetch_mutations_over_time(
        self,
        mutations: list[str],
        date_ranges: list[DateRange],
        filters: dict[str, Any] | None = None,
    ) -> MutationsOverTimeResult:
        body = {
            "filters": filters or {},
            "includeMutations": mutations,
            "dateRanges": [dr.to_api() for dr in date_ranges],
            "dateField": "date",
        }
        payload = self._request("POST", MUTATIONS_OVER_TIME_PATH, body=body)
        return self._parse_mutations_over_time(payload, mutations)

    def fetch_amino_acid_mutations(
        self,
        date_from: str,
        date_to: str,
        min_proportion: float = 0.0,
        limit: int = 1000,
    ) -> list[dict[str, Any]]:
        params = {
            "dateFrom": date_from,
            "dateTo": date_to,
            "minProportion": str(min_proportion),
            "limit": str(limit),
        }
        payload = self._request("GET", AMINO_ACID_MUTATIONS_PATH, params=params)
        return payload.get("data", [])

    def fetch_position_breakdown(
        self,
        gene: str,
        position: int,
        date_range: DateRange,
        top_n: int = 10,
    ) -> list[dict[str, Any]]:
        all_mutations = self.fetch_amino_acid_mutations(
            date_range.date_from.isoformat(),
            date_range.date_to.isoformat(),
        )
        prefix = f"{gene}:"
        at_position = [
            m
            for m in all_mutations
            if m.get("sequenceName") == gene and m.get("position") == position
        ]
        at_position.sort(key=lambda m: m.get("proportion", 0), reverse=True)
        return at_position[:top_n]

    def _request(
        self,
        method: str,
        path: str,
        body: dict[str, Any] | None = None,
        params: dict[str, str] | None = None,
    ) -> dict[str, Any]:
        cache_key = self._cache_key(method, path, body, params)
        if self.cache_dir is not None:
            cached = self._read_cache(cache_key)
            if cached is not None:
                return cached

        url = f"{self.base_url}{path}"
        if method == "POST":
            response = requests.post(url, json=body, timeout=120)
        else:
            response = requests.get(url, params=params, timeout=120)

        if not response.ok:
            detail = _extract_error_detail(response)
            raise RuntimeError(f"LAPIS request failed ({response.status_code}): {detail}")

        payload = response.json()
        if self.cache_dir is not None:
            self._write_cache(cache_key, payload)

        if self.request_delay > 0:
            time.sleep(self.request_delay)

        return payload

    def _parse_mutations_over_time(
        self,
        payload: dict[str, Any],
        input_mutations: list[str],
    ) -> MutationsOverTimeResult:
        data = payload.get("data", payload)
        date_ranges = [
            DateRange(
                date_from=_parse_date(dr["dateFrom"]),
                date_to=_parse_date(dr["dateTo"]),
            )
            for dr in data["dateRanges"]
        ]
        points: list[list[MutationDataPoint]] = []
        for row in data["data"]:
            points.append(
                [
                    MutationDataPoint(count=p["count"], coverage=p["coverage"])
                    for p in row
                ]
            )
        return MutationsOverTimeResult(
            mutations=data["mutations"],
            date_ranges=date_ranges,
            data=points,
            total_counts_by_date_range=data.get("totalCountsByDateRange", []),
            input_mutations=input_mutations,
        )

    def _cache_key(
        self,
        method: str,
        path: str,
        body: dict[str, Any] | None,
        params: dict[str, str] | None,
    ) -> str:
        raw = json.dumps({"method": method, "path": path, "body": body, "params": params}, sort_keys=True)
        return hashlib.sha256(raw.encode()).hexdigest()

    def _read_cache(self, key: str) -> dict[str, Any] | None:
        assert self.cache_dir is not None
        path = self.cache_dir / f"{key}.json"
        if not path.exists():
            return None
        return json.loads(path.read_text(encoding="utf-8"))

    def _write_cache(self, key: str, payload: dict[str, Any]) -> None:
        assert self.cache_dir is not None
        path = self.cache_dir / f"{key}.json"
        path.write_text(json.dumps(payload), encoding="utf-8")


def _parse_date(value: str) -> date:
    from datetime import date as date_cls

    return date_cls.fromisoformat(value)


def _extract_error_detail(response: requests.Response) -> str:
    try:
        body = response.json()
        if isinstance(body, dict) and "error" in body:
            err = body["error"]
            if isinstance(err, dict) and "detail" in err:
                return str(err["detail"])
        return response.text[:500]
    except Exception:
        return response.text[:500]
