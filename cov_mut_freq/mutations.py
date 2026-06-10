"""Parse and normalize SARS-CoV-2 amino acid mutation strings for LAPIS."""

from __future__ import annotations

import re
from dataclasses import dataclass
from enum import Enum

VALID_GENES = frozenset(
    {"E", "M", "N", "ORF1a", "ORF1b", "ORF3a", "ORF6", "ORF7a", "ORF7b", "ORF8", "ORF9b", "S"}
)

# nsp proteins live inside ORF1a/1b; LAPIS uses polyprotein gene names and cumulative positions.
# nsp9 aa 35 -> ORF1a aa 3654 (nsp9 starts at ORF1a aa 3620).
NSP_TO_ORF1A_OFFSET = {
    "nsp1": 1,
    "nsp2": 181,
    "nsp3": 818,
    "nsp4": 2764,
    "nsp5": 3264,
    "nsp6": 3565,
    "nsp7": 3565,
    "nsp8": 3579,
    "nsp9": 3620,
    "nsp10": 3719,
    "nsp11": 3748,
    "nsp12": 3759,
    "nsp13": 4393,
    "nsp14": 5323,
    "nsp15": 5926,
    "nsp16": 6146,
}

AA_CODES = frozenset("ACDEFGHIKLMNPQRSTVWY")

_MUTATION_RE = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+):(?P<rest>.+)$",
    re.IGNORECASE,
)
_POSITION_ONLY_RE = re.compile(r"^\d+$")
_SHORT_FORM_RE = re.compile(r"^(?P<pos>\d+)(?P<alt>[A-Z*-])$", re.IGNORECASE)
_FULL_FORM_RE = re.compile(
    r"^(?P<ref>[A-Z*-])(?P<pos>\d+)(?P<alt>[A-Z*-])$",
    re.IGNORECASE,
)
_WILDTYPE_RE = re.compile(r"^(?P<ref>[A-Z*-])(?P<pos>\d+)\.$", re.IGNORECASE)


class MutationKind(Enum):
    POSITION = "position"
    SPECIFIC = "specific"
    WILDTYPE = "wildtype"


@dataclass(frozen=True)
class ParsedMutation:
    raw: str
    gene: str
    lapis_query: str
    kind: MutationKind

    @property
    def label(self) -> str:
        return self.raw


def parse_mutation(value: str) -> ParsedMutation:
    """Parse user mutation notation into a LAPIS query string."""
    raw = value.strip()
    if not raw:
        raise ValueError("Mutation string is empty")

    raw = _normalize_gene_prefix(raw)
    match = _MUTATION_RE.match(raw)
    if not match:
        raise ValueError(f"Invalid mutation format: {raw!r} (expected Gene:Position or Gene:RefPosAlt)")

    gene = match.group("gene")
    if gene not in VALID_GENES and gene.upper() not in {g.upper() for g in VALID_GENES}:
        canonical = _canonical_gene(gene)
    else:
        canonical = _canonical_gene(gene)

    rest = match.group("rest").strip()

    if _POSITION_ONLY_RE.match(rest):
        return ParsedMutation(
            raw=raw,
            gene=canonical,
            lapis_query=f"{canonical}:{rest}",
            kind=MutationKind.POSITION,
        )

    if _WILDTYPE_RE.match(rest):
        wt = _WILDTYPE_RE.match(rest)
        assert wt is not None
        ref, pos = wt.group("ref").upper(), wt.group("pos")
        _validate_aa(ref, "reference")
        return ParsedMutation(
            raw=raw,
            gene=canonical,
            lapis_query=f"{canonical}:{ref}{pos}.",
            kind=MutationKind.WILDTYPE,
        )

    full = _FULL_FORM_RE.match(rest)
    if full:
        ref, pos, alt = full.group("ref").upper(), full.group("pos"), full.group("alt").upper()
        _validate_aa(ref, "reference")
        _validate_aa(alt, "alternate")
        return ParsedMutation(
            raw=raw,
            gene=canonical,
            lapis_query=f"{canonical}:{ref}{pos}{alt}",
            kind=MutationKind.SPECIFIC,
        )

    short = _SHORT_FORM_RE.match(rest)
    if short:
        pos, alt = short.group("pos"), short.group("alt").upper()
        _validate_aa(alt, "alternate")
        return ParsedMutation(
            raw=raw,
            gene=canonical,
            lapis_query=f"{canonical}:{pos}{alt}",
            kind=MutationKind.SPECIFIC,
        )

    raise ValueError(
        f"Unrecognized mutation notation: {raw!r}. "
        "Use Gene:Position (e.g. S:371), Gene:RefPosAlt (e.g. S:S371F), or Gene:PosAlt (e.g. S:371F)."
    )


def _normalize_gene_prefix(value: str) -> str:
    cleaned = value.strip()
    cleaned = re.sub(r"\s*\(orf1ab\)\s*", "", cleaned, flags=re.IGNORECASE)
    cleaned = cleaned.rstrip(":").strip()

    nsp_match = re.match(r"^(nsp\d+):(\d+.*)$", cleaned, re.IGNORECASE)
    if nsp_match:
        nsp_name = nsp_match.group(1).lower()
        rest = nsp_match.group(2)
        offset = NSP_TO_ORF1A_OFFSET.get(nsp_name)
        if offset is None:
            raise ValueError(f"Unknown nsp gene {nsp_match.group(1)!r}")
        pos_match = re.match(r"^(\d+)(.*)$", rest)
        if not pos_match:
            raise ValueError(f"Invalid nsp position in {value!r}")
        orf1a_pos = str(int(pos_match.group(1)) + offset - 1)
        return f"ORF1a:{orf1a_pos}{pos_match.group(2)}"

    return cleaned


def _canonical_gene(gene: str) -> str:
    for valid in VALID_GENES:
        if gene.upper() == valid.upper():
            return valid
    raise ValueError(f"Unknown gene {gene!r}. Valid genes: {', '.join(sorted(VALID_GENES))}")


def _validate_aa(code: str, role: str) -> None:
    if code not in AA_CODES and code != "-":
        raise ValueError(f"Invalid {role} amino acid code: {code!r}")
