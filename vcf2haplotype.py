#!/usr/bin/env python3
"""
Infer per-sample diplotypes and optional family from a (multi-sample) VCF/BCF.

CSV format:
  SNP,id,pos,bases,haplotypes
  - pos: start-end (1-based, inclusive). For SNVs start==end.
  - bases: G>A (SNV), CCT>C (deletion), A>AGT (insertion), delCGA (legacy deletion).
  - haplotypes: haplotypes carrying the ALT allele (slash-separated).
    Any haplotype in ALL_HAPS not listed is REF.

Requires: bcftools in PATH, pysam. VCF/BCF must be indexed.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from collections import defaultdict
from collections.abc import Callable
from dataclasses import dataclass, field
from enum import IntEnum
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
from subprocess import run

import pysam


# --- Constants ---
ALL_HAPS: list[str] = []
HAP_FAMILIES: dict[str, str] = {}
HAP_ORDER: dict[str, int] = {}


def load_haplotype_config(
    path: str | Path,
) -> tuple[list[str], dict[str, str], bool]:
    """Read haplotypes in CSV order and report whether family values are present."""
    haplotypes: list[str] = []
    families: dict[str, str] = {}

    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)

        if reader.fieldnames is None:
            raise ValueError(f"{path}: CSV is empty or has no header")

        headers = [name.strip() for name in reader.fieldnames]
        if len(headers) != len(set(headers)):
            raise ValueError(f"{path}: duplicate column names")

        if "haplotype" not in headers:
            raise ValueError(f"{path}: required column 'haplotype' is missing")

        reader.fieldnames = headers
        has_family_column = "family" in headers
        family_values: dict[str, str] = {}
        blank_families: list[tuple[int, str]] = []

        for row in reader:
            # DictReader skips completely empty lines.
            if None in row:
                raise ValueError(
                    f"{path}: line {reader.line_num}: too many CSV fields"
                )

            haplotype = (row["haplotype"] or "").strip()
            if not haplotype:
                raise ValueError(
                    f"{path}: line {reader.line_num}: empty haplotype"
                )

            if haplotype in families:
                raise ValueError(
                    f"{path}: line {reader.line_num}: "
                    f"duplicate haplotype {haplotype!r}"
                )

            # "/" is already the separator used by parse_haps().
            if "/" in haplotype:
                raise ValueError(
                    f"{path}: line {reader.line_num}: "
                    f"haplotype {haplotype!r} cannot contain '/'"
                )

            if has_family_column:
                family_value = (row["family"] or "").strip()
                family_values[haplotype] = family_value
                if not family_value:
                    blank_families.append((reader.line_num, haplotype))
            else:
                family_value = haplotype

            haplotypes.append(haplotype)
            families[haplotype] = family_value

    if not haplotypes:
        raise ValueError(f"{path}: no haplotypes found")

    has_family = has_family_column and any(family_values.values())
    if has_family and blank_families:
        line_num, haplotype = blank_families[0]
        raise ValueError(
            f"{path}: line {line_num}: empty family for {haplotype!r}"
        )
    if has_family:
        unique_families = set(family_values.values())
        if len(unique_families) == 1:
            only_family = next(iter(unique_families))
            print(
                f"INFO: family column has a single unique value ({only_family!r}); "
                "family output disabled.",
                file=sys.stderr,
            )
            has_family = False
    if not has_family:
        families = {haplotype: haplotype for haplotype in haplotypes}

    return haplotypes, families, has_family


def family(h: str) -> str:
    try:
        return HAP_FAMILIES[h]
    except KeyError:
        raise ValueError(f"Unknown haplotype: {h!r}") from None


def format_family_ambiguity(pairs: set[tuple[str, str]]) -> str:
    """Collapse tied family pairs into one label.

    pairs: set of sorted (fam1, fam2) tuples.
    """
    if len(pairs) == 1:
        return " / ".join(next(iter(pairs)))
    shared = set.intersection(*(set(p) for p in pairs))
    if len(shared) == 1:          # two different pairs can share at most one family
        x = next(iter(shared))
        partners = sorted({p[1] if p[0] == x else p[0] for p in pairs})
        return f"({' or '.join(partners)}) / {x}"
    return " or ".join(" / ".join(p) for p in sorted(pairs))


def reported_family(
    best: list[tuple[int, int, int, str, str]],
    family: Callable[[str], str],
) -> tuple[str, str]:
    """Return the top-ranked family pair and distinct alternatives among ties."""
    best_pair = tuple(sorted((family(best[0][3]), family(best[0][4]))))
    tied_pairs: list[tuple[str, str]] = []
    seen = {best_pair}
    for _, _, _, h1, h2 in best[1:]:
        pair = tuple(sorted((family(h1), family(h2))))
        if pair not in seen:
            seen.add(pair)
            tied_pairs.append(pair)
    return " / ".join(best_pair), "; ".join(" / ".join(pair) for pair in tied_pairs)


def hap_sort_key(h: str) -> int:
    """Sort haplotypes by their row order in the haplotype CSV."""
    try:
        return HAP_ORDER[h]
    except KeyError:
        raise ValueError(
            f"Haplotype {h!r} is not defined in --haplotypes"
        ) from None


def parse_haps(s: str) -> frozenset[str]:
    return frozenset(x.strip() for x in s.split("/") if x.strip())


BASES_RE = re.compile(r"^([ACGTN]+)>([ACGTN]+|\*)$", re.I)
DEL_RE = re.compile(r"^del([ACGTN]+)$", re.I)
INS_RE = re.compile(r"^ins([ACGTN]+)$", re.I)


# --- Helpers ---
def run_cmd(cmd: list[str]) -> str:
    r = run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\n{r.stderr}")
    return r.stdout


def parse_bases(bases: str) -> tuple[str, str, str]:
    """
    Return (kind, exp_ref, exp_alt) where kind ∈ {'sub', 'del', 'ins'}.
    """
    bases = bases.strip()
    m = DEL_RE.match(bases)
    if m:
        return "del", m.group(1).upper(), ""
    m = INS_RE.match(bases)
    if m:
        return "ins", "", m.group(1).upper()
    m = BASES_RE.match(bases)
    if m:
        ref, alt = m.group(1).upper(), m.group(2).upper()
        if len(ref) > len(alt):
            return "del", ref, alt
        if len(alt) > len(ref):
            return "ins", ref, alt
        return "sub", ref, alt
    raise ValueError(f"Cannot parse bases '{bases}'")


# --- Data Structures ---
class AlleleState(IntEnum):
    NOT_ALT = 0
    ALT = 1
    UNKNOWN = -1


def build_allele_states(
    vcf_ref: str,
    vcf_alts: list[str] | tuple[str, ...],
    row_ref: str,
    row_alt: str,
    panel_alts_at_pos: set[str] | frozenset[str],
) -> dict[int, AlleleState]:
    """Classify record alleles relative to one panel row's target ALT."""
    if vcf_ref.upper() != row_ref.upper():
        return {}

    target = row_alt.upper()
    panel_alts = {a.upper() for a in panel_alts_at_pos}
    states = {0: AlleleState.NOT_ALT}
    for idx, allele in enumerate(vcf_alts, 1):
        allele_upper = allele.upper()
        if allele_upper in {"*", "<*>", "<NON_REF>", "."}:
            states[idx] = AlleleState.UNKNOWN
        elif allele_upper == target:
            states[idx] = AlleleState.ALT
        elif allele_upper in panel_alts:
            states[idx] = AlleleState.NOT_ALT
        else:
            states[idx] = AlleleState.UNKNOWN
    return states


def haplotype_states(
    alleles: tuple[int | None, ...] | list[int | None],
    states: dict[int, AlleleState],
) -> tuple[AlleleState, ...] | None:
    """Return allele states for a genotype, or None for missing/unmapped indices."""
    if not states or any(a is None or a not in states for a in alleles):
        return None
    return tuple(states[a] for a in alleles)


def build_panel_alts_at_pos(panel: list["PanelRow"]) -> dict[tuple[str, str, str], set[str]]:
    """Index panel-target ALTs by (chromosome, position, REF) once."""
    grouped: dict[tuple[str, str, str], set[str]] = defaultdict(set)
    for row in panel:
        for record in row.records:
            grouped[(record.chrom, record.pos, record.ref.upper())].add(row.exp_alt.upper())
    return grouped


@dataclass
class Record:
    chrom: str
    pos: str
    ref: str
    alt: str
    qual: str
    calls: dict[str, tuple[str, str, str, str, str]] = field(default_factory=dict)


@dataclass
class PanelRow:
    label: str
    pos_range: str
    alt_haps: frozenset[str]
    ref_haps: frozenset[str]
    exp_ref: str
    exp_alt: str
    kind: str
    records: list[Record] = field(default_factory=list)


@dataclass
class RowOut:
    label: str = ""
    pos_range: str = ""
    chrom: str = "N/A"
    pos: str = "N/A"
    ref: str = "N/A"
    alt: str = "N/A"
    qual: str = "."
    gt: str = "N/A"
    cls: str = "ABSENT"
    dp: str = "N/A"
    ad: str = "N/A"
    vaf: str = "N/A"

    def fmt(self) -> str:
        return (f"{self.label:<12} {self.pos_range:<22} {self.chrom:<8} {self.pos:<12} "
                f"{self.ref:<10} {self.alt:<10} {self.qual:<8} {self.gt:<6} {self.cls:<10} "
                f"{self.dp:<6} {self.ad:<10} {self.vaf}")


@dataclass(frozen=True)
class Resolved:
    alleles: tuple[int | None, int | None] | None  # None -> non-informative
    phased: bool
    source: str   # GT | PGT | PL | AD | NONE
    flag: str     # resolution or allele-index diagnostic
    phase_block: str = "."


HEADER = (f"{'SNP_ID':<12} {'POS_RANGE':<22} {'CHROM':<8} {'POS':<12} {'REF':<10} {'ALT':<10} "
          f"{'QUAL':<8} {'GT':<6} {'CLASS':<10} {'DP':<6} {'AD':<10} VAF")


# --- Vcf Record Matching ---
def match_record(kind: str, exp_ref: str, exp_alt: str, start: int,
                 p: int, ref: str, alts: list[str]) -> tuple[str, str | None]:
    ref = ref.upper()
    alts = [a.upper() for a in alts]

    if kind == "sub":
        if p != start:
            return "other", None
        if ref != exp_ref:
            return "refmismatch", None
        if exp_alt in alts:
            return "exact", exp_alt
        return "sibling", None

    if kind == "del":
        if exp_alt and exp_ref.startswith(exp_alt):
            deleted = exp_ref[len(exp_alt):]
        else:
            deleted = exp_ref

        if p == start - 1 and len(ref) == 1 + len(deleted) and ref[1:] == deleted:
            for a in alts:
                if a == ref[0]:
                    return "exact", a
        if p == start and ref == exp_ref:
            for a in alts:
                if a == exp_alt:
                    return "exact", a
        if p == start and len(ref) > 1 and ref == exp_ref:
            for a in alts:
                if a == exp_alt:
                    return "exact", a
        return "other", None

    if kind == "ins":
        if exp_ref and exp_alt.startswith(exp_ref):
            inserted = exp_alt[len(exp_ref):]
        else:
            inserted = exp_alt

        if p == start and ref == exp_ref:
            target = exp_ref + inserted
            for a in alts:
                if a == target:
                    return "exact", a
        if p == start and len(ref) == 1:
            for a in alts:
                if len(a) == 1 + len(inserted) and a[0] == ref and a[1:] == inserted:
                    return "exact", a
        return "other", None

    return "other", None


def site_dosage(
    pr: PanelRow,
    sample: str,
    panel_alts_at_pos: dict[tuple[str, str, str], set[str]] | None = None,
) -> tuple[str, int | None, Record | None]:
    if not pr.records:
        return "ABSENT", None, None

    r = pr.records[0]
    gt, _dp, _ad, _ps, _flag = r.calls[sample]
    alleles = re.split(r"[/|]", gt)
    if not alleles or any(a in (".", "") for a in alleles):
        return "MISSING", None, r

    alts = r.alt.split(",") if r.alt != "." else []
    panel_alts = (panel_alts_at_pos or {}).get(
        (r.chrom, r.pos, r.ref.upper()), {pr.exp_alt.upper()}
    )
    states = build_allele_states(r.ref, alts, pr.exp_ref, pr.exp_alt, panel_alts)
    if not states:
        return "UNKNOWN", None, r
    try:
        allele_indices = tuple(int(a) for a in alleles)
    except ValueError:
        return "MISSING", None, r
    hs = haplotype_states(allele_indices, states)
    if hs is None or AlleleState.UNKNOWN in hs:
        return "UNKNOWN", None, r
    alt_count = sum(state == AlleleState.ALT for state in hs)

    if alt_count == 0:
        return "HOM_REF", 0, r
    if alt_count == len(hs):
        return "HOM_ALT", 2, r
    return "HET", 1, r


def vaf(ad: str) -> str:
    if ad in (".", "", "N/A"):
        return "N/A"
    try:
        counts = [int(x) for x in ad.split(",")]
        tot = sum(counts)
        return f"{counts[1] / tot:.3f}" if tot > 0 and len(counts) > 1 else "N/A"
    except (ValueError, ZeroDivisionError):
        return "N/A"


def chromosome_support(
    obs: list[Obs],
    haplotype: str,
    chromosome: int,
) -> tuple[int, int]:
    """Return (matching alleles, contradicting alleles) on one chromosome."""
    if chromosome not in (0, 1):
        raise ValueError("chromosome must be 0 or 1")

    support = contradict = 0

    for alt_haps, ref_haps, _dosage, ordered, _block in obs:
        if haplotype in alt_haps:
            expected = 1
        elif haplotype in ref_haps:
            expected = 0
        else:
            continue

        if expected == ordered[chromosome]:
            support += 1
        else:
            contradict += 1

    return support, contradict


def diplotype_support(
    obs: list[Obs],
    h1: str,
    h2: str,
) -> tuple[int, int, int, int, int]:
    """Return chromosome support/contradictions and phase discordance.

    Each block is scored in both orientations, exactly as before. A real,
    heterozygous block votes for its strictly lower-cost orientation; ties are
    neutral. The minority vote count is invariant to flipping all GT columns.
    """
    blocks: dict[tuple[str, str], list[Obs]] = {}
    for row in obs:
        blocks.setdefault(row[4], []).append(row)

    def score_block(rows: list[Obs], flip: bool) -> tuple[int, int, int, int]:
        counts = [0, 0, 0, 0]
        for alt_h, ref_h, _dosage, ordered, _block in rows:
            if len(ordered) != 2 or any(a not in (0, 1) for a in ordered):
                raise ValueError(f"Invalid binary diploid observation: {ordered!r}")
            alleles = ordered[::-1] if flip else ordered
            for chromosome, hap in enumerate((h1, h2)):
                in_alt = hap in alt_h
                in_ref = hap in ref_h
                if in_alt and in_ref:
                    raise ValueError(f"Haplotype {hap!r} occurs in both ALT and REF sets")
                if not in_alt and not in_ref:
                    continue
                expected = int(in_alt)
                mismatch = int(alleles[chromosome] != expected)
                counts[2 * chromosome + mismatch] += 1
        return counts[0], counts[1], counts[2], counts[3]

    totals = [0, 0, 0, 0]
    prefer0 = prefer1 = 0
    for block, rows in blocks.items():
        same = score_block(rows, flip=False)
        reversed_ = score_block(rows, flip=True)
        same_cost = same[1] + same[3]
        reversed_cost = reversed_[1] + reversed_[3]
        if reversed_cost < same_cost:
            chosen = reversed_
            if not block[1].startswith("UNPHASED:") and any(
                ordered[0] != ordered[1] for _a, _r, _d, ordered, _b in rows
            ):
                prefer1 += 1
        else:
            chosen = same
            if same_cost < reversed_cost and not block[1].startswith("UNPHASED:") and any(
                ordered[0] != ordered[1] for _a, _r, _d, ordered, _b in rows
            ):
                prefer0 += 1
        for index, count in enumerate(chosen):
            totals[index] += count

    return totals[0], totals[1], totals[2], totals[3], min(prefer0, prefer1)


def _pl_index(j: int, k: int) -> int:
    """VCF Number=G ordering for diploid genotype j/k (j<=k)."""
    j, k = min(j, k), max(j, k)
    return k * (k + 1) // 2 + j


def _dosage(
    gt: tuple[int | None, ...] | None,
    alt_idx: int | None = None,
    states: dict[int, AlleleState] | None = None,
) -> int | None:
    if gt is None or any(a is None for a in gt):
        return None
    if states is not None:
        hs = haplotype_states(gt, states)
        if hs is None or AlleleState.UNKNOWN in hs:
            return None
        return sum(state == AlleleState.ALT for state in hs)
    if alt_idx is None:
        raise ValueError("alt_idx or states is required")
    return sum(1 for a in gt if a == alt_idx)


def call_from_pl(pl: tuple[int | None, ...] | None, alt_idx: int, min_gq: int
                 ) -> int | None:
    """Target-ALT dosage (0/1/2) supported by PL with margin >= min_gq, else None."""
    if not pl or any(v is None for v in pl):
        return None
    try:
        cand = {0: pl[_pl_index(0, 0)],
                1: pl[_pl_index(0, alt_idx)],
                2: pl[_pl_index(alt_idx, alt_idx)]}
    except IndexError:
        return None  # malformed / non-diploid PL
    ordered = sorted(cand.items(), key=lambda kv: kv[1])
    return ordered[0][0] if ordered[1][1] - ordered[0][1] >= min_gq else None


def call_from_ad(ad: tuple[int | None, ...] | None, alt_idx: int,
                 min_dp: int, min_gq: int, het_frac: float = 0.45,
                 err: float = 0.01) -> int | None:
    """Binomial genotype call from REF/target-ALT read counts (ignores other ALTs)."""
    if not ad or len(ad) <= alt_idx or ad[0] is None or ad[alt_idx] is None:
        return None
    r, a = ad[0], ad[alt_idx]
    if any(value is None or value < 0 for value in ad):
        return None
    total_dp = sum(ad)
    other_alt_reads = sum(ad[1:]) - a
    if total_dp > 0 and other_alt_reads / total_dp > 0.10:
        return None
    if r + a < min_dp:
        return None

    def ll(p: float) -> float:  # binomial coefficient cancels across genotypes
        return a * math.log(p) + r * math.log(1 - p)
    if not 0 < het_frac < 0.5:
        raise ValueError("het_frac must be between 0 and 0.5")
    phred = {g: -10 * ll(p) / math.log(10)
             for g, p in ((0, err), (1, het_frac), (2, 1 - err))}
    ordered = sorted(phred.items(), key=lambda kv: kv[1])
    return ordered[0][0] if ordered[1][1] - ordered[0][1] >= min_gq else None


def resolve_genotype(gt, gt_phased: bool, pgt, pid, pl, ad, alt_idx: int,
                     min_gq: int = 20, min_dp: int = 10,
                     states: dict[int, AlleleState] | None = None,
                     het_frac: float = 0.45, *, n_alt: int,
                     chrom: str = "", ps: str | None = None) -> Resolved:
    def valid_indices(genotype):
        return genotype is None or all(
            allele is None or (type(allele) is int and 0 <= allele <= n_alt)
            for allele in genotype
        )

    def block(kind: str) -> str:
        value = ps if kind == "PS" else pid
        if value in (None, "", "."):
            return "."
        return f"{chrom}:{kind}:{value}"

    if not valid_indices(gt):
        return Resolved(None, False, "NONE", "ALLELE_INDEX_OUT_OF_RANGE", ".")
    if gt_phased and gt is not None:
        pgt = None
    if pgt is not None and (
        not valid_indices(pgt)
        or len(pgt) != 2
        or any(type(allele) is not int for allele in pgt)
    ):
        print("WARNING: ignoring PGT with invalid allele index; falling back to GT",
              file=sys.stderr)
        pgt = None

    d_gt = _dosage(gt, alt_idx, states)
    d_pgt = _dosage(pgt, alt_idx, states) if (pgt is not None and pid) else None
    other_alt_reads = bool(
        ad
        and len(ad) > alt_idx
        and all(v is not None and v >= 0 for v in ad)
        and sum(ad) > 0
        and (sum(ad[1:]) - ad[alt_idx]) / sum(ad) > 0.10
    )

    def result(alleles, phased, source, flag, phase_block="."):
        flags = [value for value in (flag, "OTHER_ALT_READS" if other_alt_reads else "") if value]
        return Resolved(alleles, phased, source, ";".join(flags), phase_block)
    arb, arb_src = call_from_pl(pl, alt_idx, min_gq), "PL"
    if arb is None:
        arb, arb_src = call_from_ad(ad, alt_idx, min_dp, min_gq, het_frac), "AD"

    if d_pgt is None:
        if d_gt is None:
            return result(None, False, "NONE", "")
        flag = f"GT_{arb_src}_MISMATCH" if (arb is not None and arb != d_gt) else ""
        return result(tuple(gt), gt_phased, "GT", flag,
                      block("PS") if gt_phased else ".")  # report, don't override

    if d_gt == d_pgt:
        return result(tuple(pgt), True, "PGT", "", block("PID"))
    if arb == d_pgt:
        return result(tuple(pgt), True, arb_src, "GT_PGT_CONFLICT", block("PID"))
    if arb is not None and arb == d_gt:
        return result(tuple(gt), gt_phased, arb_src, "GT_PGT_CONFLICT",
                      block("PS") if gt_phased else ".")
    return result(None, False, "NONE", "GT_PGT_UNRESOLVED")


# --- Pysam-Based Site Location ---
@dataclass
class SiteMatch:
    rec: pysam.VariantRecord | None
    alt_idx: int = 0


def locate_site(pr: PanelRow, vf: pysam.VariantFile, contig: str | None) -> SiteMatch:
    if contig is None:
        return SiteMatch(None)

    parts = pr.pos_range.split("-")
    start = int(parts[0])
    end = int(parts[-1])
    exp_ref = pr.exp_ref.upper()
    exp_alt = pr.exp_alt.upper()
    kind = pr.kind

    fetch_start = start - 1 if kind == "del" else start
    try:
        recs = list(vf.fetch(contig, fetch_start - 1, end))
    except ValueError:
        return SiteMatch(None)

    for rec in recs:
        p = rec.pos
        ref = rec.ref.upper()
        alts = [a.upper() for a in (rec.alts or [])]

        if kind == "sub":
            if p == start and ref == exp_ref and exp_alt in alts:
                return SiteMatch(rec, alts.index(exp_alt) + 1)

        elif kind == "del":
            if exp_alt and exp_ref.startswith(exp_alt):
                deleted = exp_ref[len(exp_alt):]
            else:
                deleted = exp_ref

            if p == start - 1 and len(ref) == 1 + len(deleted) and ref[1:] == deleted:
                for i, a in enumerate(alts, 1):
                    if a == ref[0]:
                        return SiteMatch(rec, i)
            if p == start and ref == exp_ref and exp_alt in alts:
                return SiteMatch(rec, alts.index(exp_alt) + 1)
            if p == start and ref == deleted and any(len(a) < len(ref) for a in alts):
                for i, a in enumerate(alts, 1):
                    if len(a) < len(ref):
                        return SiteMatch(rec, i)

        elif kind == "ins":
            if exp_ref and exp_alt.startswith(exp_ref):
                inserted = exp_alt[len(exp_ref):]
            else:
                inserted = exp_alt

            if p == start and ref == exp_ref:
                target = exp_ref + inserted
                if target in alts:
                    return SiteMatch(rec, alts.index(target) + 1)
            if p == start and len(ref) == 1:
                for i, a in enumerate(alts, 1):
                    if len(a) > 1 and a[0] == ref and a[1:] == inserted:
                        return SiteMatch(rec, i)

    return SiteMatch(None)


def _parse_gt(value: str | None) -> tuple[tuple[int | None, ...] | None, bool]:
    """Parse a VCF GT/PGT string while preserving its phasing separator."""
    if value in (None, "", "."):
        return None, False
    phased = "|" in value
    parts = re.split(r"[/|]", value)
    alleles = tuple(
        None if part in ("", ".") else int(part) if part.isdecimal() else -1
        for part in parts
    )
    return alleles, phased


def _resolved_gt(resolved: Resolved) -> str:
    if resolved.alleles is None:
        return "."
    sep = "|" if resolved.phased else "/"
    return sep.join("." if allele is None else str(allele)
                    for allele in resolved.alleles)


def _int_tuple(value):
    if value is None:
        return None
    try:
        return tuple(None if item is None else int(item) for item in value)
    except (TypeError, ValueError):
        return None


def _parse_ints(value: str | None) -> tuple[int | None, ...] | None:
    if value in (None, "", "."):
        return None
    try:
        return tuple(None if item == "." else int(item) for item in value.split(","))
    except ValueError:
        return None


def _fill(
    row: RowOut,
    rec: pysam.VariantRecord,
    sample: str,
    alt_idx: int,
    prefix: str = "",
    states: dict[int, AlleleState] | None = None,
    min_gq: int = 20,
    min_dp: int = 10,
    het_frac: float = 0.45,
) -> RowOut:
    row.chrom = rec.chrom
    row.pos = str(rec.pos)
    row.ref = rec.ref
    row.alt = ",".join(rec.alts) if rec.alts else "."
    row.qual = f"{rec.qual:.0f}" if rec.qual is not None else "."

    call = rec.samples[sample]
    gt_tuple = call.get("GT")
    separator = "|" if call.phased else "/"
    raw_gt = (
        separator.join("." if a is None else str(a) for a in gt_tuple)
        if gt_tuple
        else "."
    )

    def optional_tag(tag: str) -> str | None:
        if tag not in rec.format:
            return None
        value = call.get(tag)
        return None if value is None else str(value)

    gt_tuple, gt_phased = _parse_gt(raw_gt)
    pgt_tuple, _pgt_phased = _parse_gt(optional_tag("PGT"))
    ad_values = _int_tuple(call.get("AD"))
    pl_values = _int_tuple(call.get("PL"))
    resolved = resolve_genotype(
        gt_tuple, gt_phased, pgt_tuple,
        optional_tag("PID") if optional_tag("PID") not in (None, "", ".") else None,
        pl_values, ad_values, alt_idx, min_gq=min_gq, min_dp=min_dp,
        states=states, het_frac=het_frac, n_alt=len(rec.alts or ()),
        chrom=rec.chrom, ps=optional_tag("PS"),
    )
    row.gt = _resolved_gt(resolved)

    parts = re.split(r"[/|]", row.gt)
    if any(part in ("", ".") for part in parts):
        row.cls = "MISSING"
    else:
        alleles = tuple(int(part) for part in parts)
        alt_count = sum(a == alt_idx for a in alleles)
        if alt_count == 0:
            row.cls = prefix + "HOM_REF"
        elif alt_count == len(alleles):
            row.cls = prefix + "HOM_ALT"
        else:
            row.cls = prefix + "HET"

    dp = call.get("DP")
    row.dp = str(dp) if dp is not None else "."

    ad = call.get("AD")
    row.ad = (
        ",".join("." if value is None else str(value) for value in ad)
        if ad is not None else "."
    )
    row.vaf = "."
    if (
        ad is not None
        and 0 < alt_idx < len(ad)
        and all(value is not None and value >= 0 for value in ad)
    ):
        total = sum(ad)
        if total > 0:
            row.vaf = f"{ad[alt_idx] / total:.2f}"

    return row


def build_row(
    pr: PanelRow, sample: str, m: SiteMatch,
    panel_alts_at_pos: dict[tuple[str, str, str], set[str]] | None = None,
    min_gq: int = 20, min_dp: int = 10, het_frac: float = 0.45,
) -> RowOut:
    parts = pr.pos_range.split("-")
    start = int(parts[0])
    end = int(parts[-1])

    if m.rec is None:
        ref_show = pr.exp_ref if pr.kind != "ins" else (pr.exp_ref or "-")
        alt_show = pr.exp_alt if pr.kind != "del" else (pr.exp_alt or "-")
        return RowOut(label=pr.label, pos_range=f"{start}-{end}",
                      ref=ref_show or "-", alt=alt_show or "-")

    rec_alts = list(m.rec.alts or ())
    panel_alts = (panel_alts_at_pos or {}).get(
        (m.rec.chrom, str(m.rec.pos), m.rec.ref.upper()), {pr.exp_alt.upper()}
    )
    states = build_allele_states(m.rec.ref, rec_alts, pr.exp_ref, pr.exp_alt, panel_alts)
    return _fill(RowOut(label=pr.label, pos_range=f"{start}-{end}"),
                 m.rec, sample, m.alt_idx, states=states,
                 min_gq=min_gq, min_dp=min_dp, het_frac=het_frac)


# --- Bcftools-Based Panel Loading ---
def list_samples(vcf: str) -> list[str]:
    s = [x for x in run_cmd(["bcftools", "query", "-l", vcf]).splitlines() if x]
    if not s:
        raise ValueError("No samples in input.")
    return s


@lru_cache(maxsize=None)
def format_tags(vcf: str) -> frozenset[str]:
    """Read FORMAT declarations once per VCF path and cache all tag IDs."""
    header = run_cmd(["bcftools", "view", "-h", vcf])
    return frozenset(
        match.group(1)
        for line in header.splitlines()
        if (match := re.match(r"##FORMAT=<ID=([^,>]+)(?:,|>)", line))
    )


def has_format_tag(vcf: str, tag: str) -> bool:
    return tag in format_tags(vcf)


def query_region(
    vcf: str,
    region: str,
    samples: list[str],
    has_ps: bool,
    has_ad: bool,
    has_dp: bool,
    has_pgt: bool,
    has_pid: bool,
    target_ref: str | None = None,
    target_alt: str | None = None,
    min_gq: int = 20,
    min_dp: int = 10,
    het_frac: float = 0.45,
) -> list[Record]:
    ps = "%PS" if has_ps else "."
    ad = "%AD" if has_ad else "."
    dp = "%DP" if has_dp else "."
    pgt = "%PGT" if has_pgt else "."
    pid = "%PID" if has_pid else "."
    pl = "%PL" if has_format_tag(vcf, "PL") else "."

    fmt = (
        f"%CHROM\t%POS\t%REF\t%ALT\t%QUAL"
        f"[\t%GT\t{dp}\t{ad}\t{ps}\t{pgt}\t{pid}\t{pl}]\n"
    )
    out = run_cmd([
        "bcftools", "query",
        "-r", region,
        "-s", ",".join(samples),
        "-f", fmt,
        vcf,
    ])

    records: list[Record] = []
    expected = 5 + 7 * len(samples)

    for line in out.splitlines():
        if not line:
            continue

        fields = line.split("\t")
        if len(fields) != expected:
            raise RuntimeError(
                f"Malformed bcftools line ({len(fields)} != {expected}): {line}"
            )

        chrom, pos, ref, alt, qual = fields[:5]
        calls: dict[str, tuple[str, str, str, str, str]] = {}

        for i, sample in enumerate(samples):
            offset = 5 + 7 * i
            gt, dp_value, ad_value, ps_value, pgt_value, pid_value, pl_value = (
                fields[offset:offset + 7]
            )
            gt_tuple, gt_phased = _parse_gt(gt)
            pgt_tuple, _pgt_phased = _parse_gt(pgt_value)
            alts = [] if alt == "." else alt.split(",")
            target_index = (alts.index(target_alt.upper()) + 1
                            if target_alt and target_alt.upper() in [a.upper() for a in alts]
                            else 0)
            states = (build_allele_states(ref, alts, target_ref or ref,
                                          target_alt or (alts[0] if alts else ""),
                                          {target_alt.upper()} if target_alt else set())
                      if target_index else None)
            resolved = resolve_genotype(
                gt_tuple, gt_phased, pgt_tuple,
                pid_value if pid_value not in ("", ".") else None,
                _parse_ints(pl_value), _parse_ints(ad_value), target_index,
                min_gq=min_gq, min_dp=min_dp, states=states,
                het_frac=het_frac, n_alt=len(alts), chrom=chrom, ps=ps_value,
            ) if target_index else Resolved(None, False, "NONE", "")
            phase_block = resolved.phase_block
            calls[sample] = (_resolved_gt(resolved), dp_value, ad_value,
                             phase_block, resolved.flag)

        records.append(Record(chrom, pos, ref, alt, qual, calls=calls))

    return records


def list_contigs(vcf: str) -> set[str]:
    try:
        names = {l.split("\t")[0]
                 for l in run_cmd(["bcftools", "index", "-s", vcf]).splitlines() if l}
        if names:
            return names
    except RuntimeError:
        pass
    hdr = run_cmd(["bcftools", "view", "-h", vcf])
    return set(re.findall(r"##contig=<ID=([^,>]+)", hdr))


def resolve_contig(chrom: str, contigs: set[str]) -> str:
    if chrom in contigs:
        return chrom
    alt = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
    if alt in contigs:
        return alt
    raise ValueError(f"Contig '{chrom}' (or '{alt}') not in input. "
                     f"Available (first 10): {sorted(contigs)[:10]}")


def load_panel(csv_path: str, vcf: str, chrom_default: str, samples: list[str],
               min_gq: int = 20, min_dp: int = 10,
               het_frac: float = 0.45) -> list[PanelRow]:
    has_ps = has_format_tag(vcf, "PS")
    has_ad = has_format_tag(vcf, "AD")
    has_dp = has_format_tag(vcf, "DP")
    has_pgt = has_format_tag(vcf, "PGT")
    has_pid = has_format_tag(vcf, "PID")
    contigs = list_contigs(vcf)
    panel: list[tuple[int, PanelRow]] = []

    with open(csv_path, newline="") as fh:
        reader = csv.DictReader(fh)
        cols = set(reader.fieldnames or [])
        if "pos" not in cols:
            raise ValueError("CSV must contain a 'pos' column.")
        # FIX: single 'haplotypes' column = ALT; missing from ALL_HAPS = REF
        alt_col = "haplotypes" if "haplotypes" in cols else "haplotypes_ALT"
        if alt_col not in cols:
            raise ValueError("CSV needs 'haplotypes' (ALT haplotypes, slash-separated).")

        for idx, row in enumerate(reader, start=1):
            label = (row.get("SNP") or row.get("id") or f"SNP_{idx}").strip()
            alt_h = parse_haps(row[alt_col])
            # FIX: REF = all haplotypes not in ALT
            ref_h = frozenset(ALL_HAPS) - alt_h
            if alt_h & ref_h:
                raise ValueError(
                    f"{label}: haplotypes in both ALT and REF: {sorted(alt_h & ref_h)}")

            pos_range = row["pos"].strip()
            parts = pos_range.split("-")
            if len(parts) != 2 or not all(p.strip().isdigit() for p in parts):
                raise ValueError(f"{label}: invalid pos '{pos_range}' (expected start-end)")
            start, end = int(parts[0]), int(parts[1])

            chrom = resolve_contig((row.get("chrom") or row.get("CHROM") or chrom_default).strip(),
                                   contigs)
            kind, exp_ref, exp_alt = parse_bases(row.get("bases", ""))

            q_start = start - 1 if kind == "del" else start
            recs = query_region(vcf, f"{chrom}:{q_start}-{end}", samples,
                                has_ps, has_ad, has_dp, has_pgt, has_pid,
                                target_ref=exp_ref or None, target_alt=exp_alt,
                                min_gq=min_gq, min_dp=min_dp, het_frac=het_frac)

            exact = []
            for r in recs:
                p, ref, alts = int(r.pos), r.ref.upper(), r.alt.upper().split(",")
                status, target = match_record(kind, exp_ref, exp_alt, start, p, ref, alts)
                if status == "exact":
                    exact.append(r)
                    if kind != "sub":
                        exp_ref, exp_alt = ref, target or exp_alt
                elif status == "refmismatch":
                    print(f"WARNING {label}: REF mismatch at {chrom}:{p} "
                          f"(file {ref}, csv {exp_ref}) - marking as ABSENT", file=sys.stderr)

            if kind != "sub" and not exact:
                print(f"WARNING {label}: {row.get('bases')} not found with exact "
                      f"representation (check left-normalisation)", file=sys.stderr)
            if len(exact) > 1:
                print(f"WARNING {label}: {len(exact)} identical records, using first",
                      file=sys.stderr)

            panel.append((start, PanelRow(label, pos_range, alt_h, ref_h, exp_ref, exp_alt,
                                          kind, exact)))

    panel.sort(key=lambda x: x[0])
    return [pr for _, pr in panel]


# --- Equivalence Classes & Scoring ---
def equivalence_classes(panel: list[PanelRow]) -> dict[str, list[str]]:
    groups: dict[tuple, list[str]] = defaultdict(list)
    for h in ALL_HAPS:
        prof = tuple(1 if h in r.alt_haps else 0 if h in r.ref_haps else None for r in panel)
        groups[prof].append(h)
    return {min(m, key=hap_sort_key): sorted(m, key=hap_sort_key) for m in groups.values()}


Obs = tuple[frozenset[str], frozenset[str], int, tuple[int, int], tuple[str, str], ]


def collect_obs(
    panel: list[PanelRow],
    sample: str,
    absent_mode: str,
    min_dp: int,
    panel_alts_at_pos: dict[tuple[str, str, str], set[str]] | None = None,
) -> tuple[list[Obs], int, dict[str, int]]:
    if absent_mode not in {"missing", "homref"}:
        raise ValueError(f"Unsupported absent_mode: {absent_mode!r}")
    obs: list[Obs] = []
    n_absent = 0
    sample_stats = {"n_unknown_allele": 0, "NOVEL_OR_STAR_ALLELE": 0,
                    "OTHER_ALT_READS": 0, "GT_PGT_CONFLICT": 0,
                    "GT_PGT_UNRESOLVED": 0, "GT_PL_MISMATCH": 0,
                    "GT_AD_MISMATCH": 0, "UNPHASED_HET": 0}
    for pr in panel:
        cls, d, record = site_dosage(pr, sample, panel_alts_at_pos)
        if record is not None:
            call_flags = record.calls[sample][4]
            for flag in filter(None, call_flags.split(";")):
                if flag in sample_stats:
                    sample_stats[flag] += 1
        if cls == "ABSENT":
            n_absent += 1
            if absent_mode == "homref":
                # Explicit assumption, not an observed reference call.
                obs.append((
                    pr.alt_haps, pr.ref_haps, 0,
                    (0, 0), ("", "ASSUMED_REF"),
                ))
            continue
        if d is None or record is None:
            unresolved = record is not None and "GT_PGT_UNRESOLVED" in record.calls[sample][4]
            if cls in {"UNKNOWN", "MISSING"} and not unresolved:
                sample_stats["n_unknown_allele"] += 1
                sample_stats["NOVEL_OR_STAR_ALLELE"] += 1
            continue
        gt, dp, _ad_text, ps, _resolved_flags = record.calls[sample]
        if dp.isdigit() and int(dp) < min_dp:
            continue
        fields = re.split(r"[/|]", gt)
        if any(a == "." for a in fields):
            continue
        if len(fields) != 2:
            raise ValueError(
                f"{sample}, {pr.label}: expected diploid GT, found {gt!r}"
            )
        try:
            allele_indices = tuple(int(a) for a in fields)
        except ValueError as exc:
            raise ValueError(
                f"{sample}, {pr.label}: invalid GT {gt!r}"
            ) from exc
        alts = record.alt.split(",") if record.alt != "." else []
        panel_alts = (panel_alts_at_pos or {}).get(
            (record.chrom, record.pos, record.ref.upper()), {pr.exp_alt.upper()}
        )
        states = build_allele_states(
            record.ref, alts, pr.exp_ref, pr.exp_alt, panel_alts
        )
        hs = haplotype_states(allele_indices, states)
        if hs is None or AlleleState.UNKNOWN in hs:
            sample_stats["n_unknown_allele"] += 1
            sample_stats["NOVEL_OR_STAR_ALLELE"] += 1
            continue
        ordered = tuple(int(state == AlleleState.ALT) for state in hs)
        # Unphased heterozygous calls constrain dosage, not phase orientation.
        unphased_het = "|" not in gt and allele_indices[0] != allele_indices[1]
        if unphased_het:
            print(
                f"WARNING {sample}, {pr.label}: unphased heterozygous GT {gt!r}; "
                "scored on dosage only (no phase constraint).",
                file=sys.stderr,
            )
            sample_stats["UNPHASED_HET"] += 1
            phase_set = f"UNPHASED:{pr.label}"
        else:
            phase_set = (
                ps.removeprefix(record.chrom + ":")
                if ps not in (None, "", ".") else "IMPLICIT"
            )
        obs.append((
            pr.alt_haps,
            pr.ref_haps,
            sum(ordered),
            ordered,
            (record.chrom, phase_set),
        ))
    return obs, n_absent, sample_stats


def score_diplotypes(
    obs: list[Obs],
    reps: list[str],
    support_by_diplotype: dict[tuple[str, str], tuple[int, int, int, int, int]] | None = None,
) -> list[tuple[int, int, int, str, str]]:
    """Rank by mismatches, wrong phase, then existing support/order keys."""
    results: list[tuple[int, int, int, str, str]] = []
    ordered_reps = sorted(reps, key=hap_sort_key)
    for h1, h2 in combinations_with_replacement(ordered_reps, 2):
        support = diplotype_support(obs, h1, h2)
        if support_by_diplotype is not None:
            support_by_diplotype[(h1, h2)] = support
        s1, c1, s2, c2, wrong_phase = support
        results.append((c1 + c2, wrong_phase, s1 + c1, h1, h2))
    results.sort(key=lambda result: (
        result[0], result[1], -result[2], hap_sort_key(result[3]), hap_sort_key(result[4])
    ))
    return results


def hap_support(obs: list[Obs], h: str) -> tuple[int, int]:
    """Single-haplotype compatibility; not a diplotype score."""
    support = contradict = 0
    for alt_h, ref_h, d, _ordered, _block in obs:
        if d not in (0, 1, 2):
            raise ValueError(f"Invalid diploid ALT dosage: {d}")
        if h in alt_h:
            compatible = d >= 1
        elif h in ref_h:
            compatible = d <= 1
        else:
            continue
        if compatible:
            support += 1
        else:
            contradict += 1
    return support, contradict


def hap_support_homozygous_only(obs: list[Obs], h: str) -> tuple[int, int]:
    """Single-haplotype match/mismatch counts for homozygous calls only."""
    support = contradict = 0
    for alt_h, ref_h, _d, ordered, block in obs:
        if ordered[0] != ordered[1] or block[1].startswith("UNPHASED:"):
            continue
        if h in alt_h:
            expected = 1
        elif h in ref_h:
            expected = 0
        else:
            continue
        if ordered[0] == expected:
            support += 1
        else:
            contradict += 1
    return support, contradict


# --- Report ---
def write_sample_report(out, sample: str, panel: list[PanelRow], classes: dict[str, list[str]],
                        absent_mode: str, min_dp: int,
                        precomputed_rows: list[RowOut] | None = None,
                        panel_alts_at_pos: dict[tuple[str, str, str], set[str]] | None = None,
                        show_haplotype_support: bool = False,
                        has_family: bool = True
                        ) -> tuple[str, str, str]:
    W = 130
    out.write("#" * W + f"\nSAMPLE: {sample}\n" + "#" * W + "\n")

    if precomputed_rows is not None:
        out.write(HEADER + "\n" + "-" * W + "\n")
        for row in precomputed_rows:
            out.write(row.fmt() + "\n")
    else:
        out.write(HEADER + "\n" + "-" * W + "\n")
        na = "N/A"
        for pr in panel:
            cls, _d, r = site_dosage(pr, sample, panel_alts_at_pos)
            if r is None:
                cls = "HOM_REF" if absent_mode == "homref" else "ABSENT"
                out.write(f"{pr.label:<12} {pr.pos_range:<22} {na:<8} {na:<12} "
                          f"{pr.exp_ref:<8} {pr.exp_alt:<8} {na:<8} {na:<8} {cls:<12} "
                          f"{na:<6} {na:<10} {na}\n")
                continue
            gt, dp, ad, _ps, _flag = r.calls[sample]
            if cls not in ("MISSING", "DEL_SPAN") and dp.isdigit() and int(dp) < min_dp:
                cls = "LOW_DP"
            out.write(f"{pr.label:<12} {pr.pos_range:<22} {r.chrom:<8} {r.pos:<12} "
                      f"{r.ref:<8} {r.alt:<8} {r.qual:<8} {gt:<6} {cls:<12} {dp:<8} "
                      f"{ad:<10} {vaf(ad)}\n")

    obs, n_absent, sample_stats = collect_obs(
        panel, sample, absent_mode, min_dp, panel_alts_at_pos
    )
    reps = sorted(classes, key=hap_sort_key)

    informative_groups: dict[tuple[int, ...], list[str]] = defaultdict(list)

    for h in ALL_HAPS:
        profile = tuple(int(h in alt_h) for alt_h, ref_h, d, _ordered, _block in obs)
        informative_groups[profile].append(h)

    equivalent_on_obs: dict[str, str] = {}
    for members in informative_groups.values():
        text = "/".join(sorted(members, key=hap_sort_key))
        for h in members:
            equivalent_on_obs[h] = text

    # Classify het phase blocks for display only. Diplotype scoring below is untouched.
    phased_het_blocks = {
        block for _alt_h, _ref_h, _d, ordered, block in obs
        if ordered[0] != ordered[1] and not block[1].startswith("UNPHASED:")
    }
    unphased_het_count = sum(
        ordered[0] != ordered[1] and block[1].startswith("UNPHASED:")
        for _alt_h, _ref_h, _d, ordered, block in obs
    )
    has_unphased_het = unphased_het_count > 0
    is_single_fully_phased_block = (
        len(phased_het_blocks) == 1 and not has_unphased_het
    )
    use_chromosome_columns = bool(phased_het_blocks)
    show_uninformative = has_unphased_het or len(phased_het_blocks) > 1
    show_hom_only_uninformative = has_unphased_het and not phased_het_blocks

    # Rank once, exactly as before, so the reported best-ranked diplotype can
    # anchor display-only phase-block orientation. This does not affect scoring.
    support_by_diplotype: dict[tuple[str, str], tuple[int, int, int, int, int]] = {}
    ranked = score_diplotypes(obs, reps, support_by_diplotype)
    best_diplotype = (ranked[0][3], ranked[0][4]) if ranked else None

    # In a single phased block, retain the VCF orientation. With multiple
    # blocks, choose each block's orientation once using the best-ranked pair.
    block_flips: dict[tuple[str, str], bool] = {}
    for block in phased_het_blocks:
        flip = False
        if len(phased_het_blocks) > 1 and best_diplotype is not None:
            h_a, h_b = best_diplotype
            same_cost = reversed_cost = 0
            for alt_h, ref_h, _d, ordered, row_block in obs:
                if row_block != block:
                    continue
                if len(ordered) != 2 or any(a not in (0, 1) for a in ordered):
                    raise ValueError(f"Invalid binary diploid observation: {ordered!r}")
                for chromosome, haplotype in enumerate((h_a, h_b)):
                    if haplotype in alt_h:
                        expected = 1
                    elif haplotype in ref_h:
                        expected = 0
                    else:
                        continue
                    same_cost += int(ordered[chromosome] != expected)
                    reversed_cost += int(ordered[1 - chromosome] != expected)
            # Keep the VCF orientation on a tie.
            flip = reversed_cost < same_cost
        block_flips[block] = flip

    def phased_block_support(haplotype: str) -> tuple[int, int, int, int, int]:
        """Return H1 m/mm, H2 m/mm and unphased-het count for this haplotype.

        Phase-block orientations are fixed sample-wide from the best-ranked
        diplotype. Homozygous calls count on both columns; unphased hets do not.
        """
        h1_m = h1_mm = h2_m = h2_mm = 0
        for alt_h, ref_h, _d, ordered, block in obs:
            if block[1].startswith("UNPHASED:"):
                continue
            if haplotype not in alt_h and haplotype not in ref_h:
                continue
            expected = int(haplotype in alt_h)
            if ordered[0] == ordered[1]:
                if ordered[0] == expected:
                    h1_m += 1
                    h2_m += 1
                else:
                    h1_mm += 1
                    h2_mm += 1
                continue
            alleles = ordered[::-1] if block_flips.get(block, False) else ordered
            if alleles[0] == expected:
                h1_m += 1
            else:
                h1_mm += 1
            if alleles[1] == expected:
                h2_m += 1
            else:
                h2_mm += 1
        return h1_m, h1_mm, h2_m, h2_mm, unphased_het_count

    # Compute per-haplotype metrics independently of the display flag. These are
    # report diagnostics only and do not participate in diplotype ranking.
    support_by_haplotype: dict[str, tuple[int, int, int, int, int]] = {}
    for h in sorted(ALL_HAPS, key=hap_sort_key):
        if use_chromosome_columns and is_single_fully_phased_block:
            s1, c1 = chromosome_support(obs, h, 0)
            s2, c2 = chromosome_support(obs, h, 1)
            support_by_haplotype[h] = (s1, c1, s2, c2, 0)
        elif use_chromosome_columns:
            support_by_haplotype[h] = phased_block_support(h)
        elif show_hom_only_uninformative:
            support, contradict = hap_support_homozygous_only(obs, h)
            support_by_haplotype[h] = (support, contradict, 0, 0, unphased_het_count)
        else:
            support, contradict = hap_support(obs, h)
            support_by_haplotype[h] = (support, contradict, 0, 0, 0)

    if show_haplotype_support:
        out.write(
            "\n" + "=" * W +
            "\nPER-HAPLOTYPE SUPPORT " +
            (
                "(per phase block; unphased het = uninformative)\n"
                if use_chromosome_columns and len(phased_het_blocks) > 1 and best_diplotype
                else "(single phase block: VCF orientation)\n"
                if use_chromosome_columns and len(phased_het_blocks) == 1
                else ""
            ) +
            "=" * W + "\n"
        )
        if use_chromosome_columns:
            if has_family:
                headers = (f"{'Haplotype':<20} {'Family':<12} "
                           f"{'H1 m/mm':<14} {'H2 m/mm':<14}")
            else:
                headers = f"{'Haplotype':<20} {'H1 m/mm':<14} {'H2 m/mm':<14}"
            if show_uninformative:
                headers += " Uninformative"
            out.write(headers + "\n" + "-" * W + "\n")
            for h in sorted(ALL_HAPS, key=hap_sort_key):
                s1, c1, s2, c2, uninf = support_by_haplotype[h]
                suffix = f" {uninf}" if show_uninformative else ""
                if has_family:
                    out.write(f"{h:<20} {family(h):<12} {f'{s1}/{c1}':<14} "
                              f"{f'{s2}/{c2}':<14}{suffix}\n")
                else:
                    out.write(f"{h:<20} {f'{s1}/{c1}':<14} "
                              f"{f'{s2}/{c2}':<14}{suffix}\n")
        elif show_hom_only_uninformative:
            if has_family:
                out.write(f"{'Haplotype':<20} {'Family':<12} {'m/mm':<14} Uninformative\n")
            else:
                out.write(f"{'Haplotype':<20} {'m/mm':<14} Uninformative\n")
            out.write("-" * W + "\n")
            for h in sorted(ALL_HAPS, key=hap_sort_key):
                support, contradict, _s2, _c2, uninf = support_by_haplotype[h]
                if has_family:
                    out.write(f"{h:<20} {family(h):<12} {f'{support}/{contradict}':<14} "
                              f"{uninf}\n")
                else:
                    out.write(f"{h:<20} {f'{support}/{contradict}':<14} {uninf}\n")
        else:
            if has_family:
                out.write(f"{'Haplotype':<20} {'Family':<12} m/mm\n" + "-" * W + "\n")
            else:
                out.write(f"{'Haplotype':<20} m/mm\n" + "-" * W + "\n")
            for h in sorted(ALL_HAPS, key=hap_sort_key):
                support, contradict, _s2, _c2, _uninf = support_by_haplotype[h]
                if has_family:
                    out.write(f"{h:<20} {family(h):<12} {support}/{contradict}\n")
                else:
                    out.write(f"{h:<20} {support}/{contradict}\n")

    out.write(
        "\n" + "=" * W
        + "\nDIPLOTYPE MATCHING " "(mismatches = chromosome-level allele disagreements)\n"
        + "=" * W + "\n"
    )

    dip_width, family_width, gt_width, phase_width = 24, 18, 12, 12
    if has_family:
        table_header = (
            f"{'Diplotype':<{dip_width}} {'Family':<{family_width}} "
            f"{'GT1 m/mm':<{gt_width}} {'GT2 m/mm':<{gt_width}} "
            f"{'Wrong phase':<{phase_width}}\n"
        )
    else:
        table_header = (
            f"{'Diplotype':<{dip_width}} "
            f"{'GT1 m/mm':<{gt_width}} {'GT2 m/mm':<{gt_width}} "
            f"{'Wrong phase':<{phase_width}}\n"
        )
    out.write(table_header + "-" * W + "\n")
    scored_sites = len(obs)
    absent_label = "absent->REF" if absent_mode == "homref" else "absent"
    score_field = f"[scored {scored_sites}/{len(panel)} sites; {n_absent} {absent_label}]"
    best_m = ranked[0][0] if ranked else 0
    best_wrong_phase = ranked[0][1] if ranked else 0
    best = [x for x in ranked if (x[0], x[1]) == (best_m, best_wrong_phase)]
    shown = [x for x in ranked if x[0] <= best_m + 1][:15]
    for mismatches, wrong_phase, informative, h1, h2 in shown:
        support = support_by_diplotype.get((h1, h2))
        if support is None:
            support = diplotype_support(obs, h1, h2)
        s1, c1, s2, c2, computed_wrong_phase = support
        assert mismatches == c1 + c2, (
            f"Inconsistent scoring for {h1}/{h2}: score={mismatches}, contradictions={c1 + c2}"
        )
        assert wrong_phase == computed_wrong_phase
        if has_family:
            family_pair = " / ".join(sorted((family(h1), family(h2))))
            out.write(
                f"{h1 + ' / ' + h2:<{dip_width}} {family_pair:<{family_width}} "
                f"{f'{s1}/{c1}':<{gt_width}} {f'{s2}/{c2}':<{gt_width}} "
                f"{wrong_phase:<{phase_width}}\n"
            )
        else:
            out.write(
                f"{h1 + ' / ' + h2:<{dip_width}} "
                f"{f'{s1}/{c1}':<{gt_width}} {f'{s2}/{c2}':<{gt_width}} "
                f"{wrong_phase:<{phase_width}}\n"
            )

    if n_absent and absent_mode == "missing":
        out.write(f"\nWARNING: {n_absent} panel site(s) absent -> unknown (not scored). "
                  f"Ties may reflect missing discriminating sites.\n")
    if not obs:
        out.write("\nWARNING: no informative calls - diplotype not inferable.\n")

    if not obs or not best:
        dip = "NA"
        fam = "" if not has_family else "NA"
        ties = ""
        call_summary = "NA"
        out.write(f"\nBest diplotype:        NA (not inferable)  {score_field}\n")
        if has_family:
            out.write("Best family:           NA\n")
        out.write("Call status:           NOT_INFERABLE\n")
    else:
        # combinations_with_replacement already avoids A/B versus B/A duplicates.
        dip = f"{best[0][3]} / {best[0][4]}"
        ties = "; ".join(f"{h1}/{h2}" for _, _, _, h1, h2 in best[1:])

        # Families are presentation-only; diplotype scores and call status use
        # the ranked diplotypes exclusively.
        if has_family:
            fam, tied_families = reported_family(best, family)
        else:
            fam, tied_families = "", ""

        if best_m == 0:
            status = (
                "TIES"
                if len(best) > 1
                else "MATCH"
            )
        else:
            status = "MISMATCH"

        call_summary = f"{dip} (mm={best_m})"

        out.write(
            f"\nBest diplotype:        {dip}  (mismatches={best_m})  {score_field}\n"
        )
        if has_family:
            out.write(f"Best family:           {fam}\n")
        out.write(f"Call status:           {status}\n")
        if ties:
            out.write(f"Tied diplotypes:       {ties}\n")
            if has_family:
                out.write(f"Tied families:         {tied_families or '-'}\n")
    # Sample-specific distinguishability on informative sites
    obs_profiles: dict[str, tuple[int, ...]] = {}
    for h in ALL_HAPS:
        obs_profiles[h] = tuple(
            1 if h in alt_h else 0
            for alt_h, _ref_h, _d, _ordered, _block in obs
        )
    obs_groups: dict[tuple, list[str]] = defaultdict(list)
    for h, prof in obs_profiles.items():
        obs_groups[prof].append(h)
    flag_names = (
        'NOVEL_OR_STAR_ALLELE',
        'OTHER_ALT_READS',
        'GT_PGT_CONFLICT',
        'GT_PGT_UNRESOLVED',
        'GT_PL_MISMATCH',
        'GT_AD_MISMATCH',
        'UNPHASED_HET',
    )
    flags_str = '; '.join(name for name in flag_names if sample_stats[name]) or '-'
    out.write(
        f"\nSAMPLE_STATS: n_unknown_allele = {sample_stats['n_unknown_allele']}   "
        f"flags = {flags_str}\n"
    )
    merged_obs = [sorted(m, key=hap_sort_key) for m in obs_groups.values() if len(m) > 1]
    if merged_obs:
        out.write(
            "\nNote: indistinguishable on informative sites: "
            + "; ".join("/".join(m) for m in merged_obs)
            + "\n\n"
        )
    else:
        out.write("\nNote: all haplotypes distinguishable on informative sites.\n\n")
    return call_summary, fam, ties


def write_summary(out, summary: list[tuple[str, str, str, str]],
                  has_family: bool = True) -> None:
    """Write the compact cross-sample summary."""
    if has_family:
        family_width = max(
            len("BEST FAMILY"),
            max((len(fam) for _sample, _dip, fam, _ties in summary), default=0),
        )
        out.write(
            f"{'SAMPLE':<30} {'DIPLOTYPE':<18} {'FAMILY':<{family_width}} "
            f"{'TIES':<24}\n"
        )
        for sample, dip, fam, ties in summary:
            out.write(
                f"{sample:<30} {dip:<18} {fam:<{family_width}} "
                f"{(ties or '-'):<24}\n"
            )
    else:
        out.write(f"{'SAMPLE':<30} {'DIPLOTYPE':<18} {'TIES':<24}\n")
        for sample, dip, _fam, ties in summary:
            out.write(f"{sample:<30} {dip:<18} {(ties or '-'):<24}\n")


# --- Main ---
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Diplotype inference from VCF/BCF panel SNPs.")
    p.add_argument("--vcf", required=True, help="Indexed (.tbi/.csi) VCF/BCF.gz file")
    p.add_argument("--variants", required=True, help="Variant panel CSV")
    p.add_argument("--haplotypes", required=True,
                   help="CSV with required 'haplotype' and optional 'family' columns")
    p.add_argument("--out", required=True, help="Name of the output txt file, with .txt suffix")
    p.add_argument(
        "--chrom",
        required=True,
        help=(
            "Chromosome number, in the same format as in the VCF/BCF file "
            "(ex: chr20 or 20)"
        ),
    )
    p.add_argument("--samples", default=None,
                   help="Comma-separated subset of samples, if left empty keeps all samples")
    p.add_argument("--absent", choices=("missing", "homref"), default="missing",
                   help="Sites absent from file: unknown (default) or HOM_REF for all samples")
    p.add_argument("--min-dp", type=int, default=0,
                   help="Calls with FORMAT/DP below this are not scored (default 0 = off)")
    p.add_argument("--show-haplotype-support", action="store_true", default=False,
                   help="Include per-haplotype support tables in sample reports")
    p.add_argument("--min-gq", type=int, default=20,
                   help="Minimum PL/AD confidence margin for genotype arbitration (default 20)")
    p.add_argument("--het-frac", type=float, default=0.45,
                   help="Expected ALT fraction for heterozygous AD arbitration (default 0.45)")
    return p.parse_args()


def main() -> None:
    global ALL_HAPS, HAP_FAMILIES, HAP_ORDER

    args = parse_args()

    ALL_HAPS, HAP_FAMILIES, has_family = load_haplotype_config(args.haplotypes)
    HAP_ORDER = {h: index for index, h in enumerate(ALL_HAPS)}

    if not Path(args.vcf).exists():
        raise FileNotFoundError(f"VCF/BCF not found: {args.vcf}")

    samples = list_samples(args.vcf)
    if args.samples:
        wanted = [s.strip() for s in args.samples.split(",") if s.strip()]
        missing = set(wanted) - set(samples)
        if missing:
            raise ValueError(f"Samples not in file: {sorted(missing)}")
        samples = wanted

    panel = load_panel(args.variants, args.vcf, args.chrom, samples,
                       args.min_gq, args.min_dp, args.het_frac)
    panel_alts_at_pos = build_panel_alts_at_pos(panel)
    classes = equivalence_classes(panel)

    summary: list[tuple] = []
    with pysam.VariantFile(args.vcf) as vf:
        contig = args.chrom
        if contig not in vf.header.contigs:
            alt = contig[3:] if contig.startswith("chr") else f"chr{contig}"
            if alt in vf.header.contigs:
                contig = alt
            else:
                raise ValueError(f"Contig '{args.chrom}' not found in VCF. "
                                 f"Available: {sorted(vf.header.contigs)[:10]}...")

        if len(samples) < len(list(vf.header.samples)):
            vf.subset_samples(samples)

        matches = [locate_site(pr, vf, contig) for pr in panel]

        with open(args.out, "w") as out:
            out.write(
                f"# input={args.vcf}\n# variants={args.variants}\n"
                f"# haplotypes={args.haplotypes}\n# absent_mode={args.absent}\n"
                f"# min_dp={args.min_dp}\n# min_gq={args.min_gq}\n"
                f"# het_frac={args.het_frac}\n\n"
            )

            for sample in samples:
                precomputed_rows = [build_row(pr, sample, m, panel_alts_at_pos,
                                              args.min_gq, args.min_dp, args.het_frac)
                                    for pr, m in zip(panel, matches)]
                summary.append((sample, *write_sample_report(
                    out, sample, panel, classes, args.absent, args.min_dp,
                    precomputed_rows=precomputed_rows,
                    panel_alts_at_pos=panel_alts_at_pos,
                    show_haplotype_support=args.show_haplotype_support,
                    has_family=has_family)))
                out.write("\n")

            out.write("=" * 130 + "\nSUMMARY\n" + "=" * 130 + "\n")
            write_summary(out, summary, has_family)

    print(f"Done. {len(samples)} sample(s) -> {args.out}")


if __name__ == "__main__":
    main()
