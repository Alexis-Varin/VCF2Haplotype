#!/usr/bin/env python3
"""Convert one or more vcf2haplotype text reports to a sample-by-SNP CSV."""

import argparse
import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple


@dataclass
class Sample:
    """Parsed report fields for one sample."""
    name: str
    genotypes: Dict[str, str] = field(default_factory=dict)
    diplotype: Optional[str] = None
    family: Optional[str] = None
    mismatches: Optional[int] = None
    call: Optional[str] = None
    flags: Optional[str] = None
    has_table: bool = False
    has_family: bool = False


def normalize_call(value: str) -> str:
    """Remove whitespace around '/' while retaining other annotations."""
    return re.sub(r"\s*/\s*", "/", value.strip())


def parse_report(path: Path) -> Tuple[List[Sample], List[str]]:
    """Parse samples and union SNP order from a vcf2haplotype report."""
    samples = []  # type: List[Sample]
    sample_names = set()  # type: Set[str]
    variant_order = {}  # type: Dict[str, None]
    current = None  # type: Optional[Sample]
    table_header = None  # type: Optional[List[str]]
    table_kind = None  # type: Optional[str]

    def finish_sample() -> None:
        if current is None:
            return
        if not current.has_table:
            raise ValueError("Sample {!r}: missing SNP table".format(current.name))
        if current.diplotype is None or current.call is None:
            raise ValueError(
                "Sample {!r}: missing Best diplotype or Call status".format(
                    current.name
                )
            )
        samples.append(current)

    try:
        handle = path.open(encoding="utf-8-sig")
    except OSError as exc:
        raise ValueError("Cannot read input {!s}: {}".format(path, exc))

    with handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.strip()
            if line.startswith("SAMPLE:"):
                finish_sample()
                name = line.partition(":")[2].strip()
                if not name:
                    raise ValueError("Line {}: empty sample name".format(line_number))
                if name in sample_names:
                    raise ValueError(
                        "Line {}: duplicate sample {!r}".format(line_number, name)
                    )
                sample_names.add(name)
                current = Sample(name=name)
                table_header = None
                table_kind = None
                continue

            if current is None:
                continue

            if line.startswith("PER-HAPLOTYPE SUPPORT"):
                table_header = None
                table_kind = "support"
                continue
            if line.startswith("DIPLOTYPE MATCHING"):
                table_header = None
                table_kind = "matching"
                continue

            fields = line.split()
            if fields and fields[0] == "SNP_ID":
                if current.has_table:
                    raise ValueError(
                        "Line {}: duplicate SNP table for {!r}".format(
                            line_number, current.name
                        )
                    )
                if "GT" not in fields or len(fields) != len(set(fields)):
                    raise ValueError("Line {}: invalid SNP table header".format(line_number))
                table_header = fields
                current.has_table = True
                table_kind = "snps"
                continue

            if table_kind in ("support", "matching") and fields:
                first_column = "Haplotype" if table_kind == "support" else "Diplotype"
                if fields[0] == first_column:
                    if "Family" in fields:
                        current.has_family = True
                    continue

            if table_kind == "snps" and table_header is not None:
                if not line or set(line) == {"-"}:
                    continue
                if set(line) == {"="}:
                    table_header = None
                    table_kind = None
                    continue
                if len(fields) != len(table_header):
                    raise ValueError(
                        "Line {}: expected {} SNP fields, found {}".format(
                            line_number, len(table_header), len(fields)
                        )
                    )
                row = dict(zip(table_header, fields))
                variant = row["SNP_ID"]
                if variant in current.genotypes:
                    raise ValueError(
                        "Line {}: duplicate SNP_ID {!r} for sample {!r}".format(
                            line_number, variant, current.name
                        )
                    )
                current.genotypes[variant] = row["GT"]
                variant_order.setdefault(variant, None)
                continue

            if line.startswith("Best diplotype:"):
                if current.diplotype is not None:
                    raise ValueError("Line {}: duplicate Best diplotype".format(line_number))
                value = line.partition(":")[2].strip()
                if value.startswith("NA (not inferable)"):
                    current.diplotype = "NA"
                else:
                    match = re.fullmatch(
                        r"(.+?)\s*\(mismatches=(\d+)\)\s*"
                        r"\[scored (\d+)/(\d+) sites; (\d+) (?:absent|absent->REF)\]",
                        value,
                    )
                    if match is None or not match.group(1).strip():
                        raise ValueError(
                            "Line {}: invalid Best diplotype field: {!r}".format(
                                line_number, value
                            )
                        )
                    current.diplotype = normalize_call(match.group(1))
                    current.mismatches = int(match.group(2))

            elif line.startswith("Best family:"):
                if current.family is not None:
                    raise ValueError("Line {}: duplicate Best family".format(line_number))
                value = line.partition(":")[2].strip()
                if not value:
                    raise ValueError("Line {}: empty Best family".format(line_number))
                current.family = normalize_call(value)
                current.has_family = True

            elif line.startswith("Call status:"):
                if current.call is not None:
                    raise ValueError("Line {}: duplicate Call status".format(line_number))
                value = line.partition(":")[2].strip()
                if not value:
                    raise ValueError("Line {}: empty Call status".format(line_number))
                current.call = value

            elif line.startswith("SAMPLE_STATS:"):
                match = re.search(r"(?:^|\s)flags\s*=\s*(.*?)\s*$", line)
                if match is None:
                    raise ValueError("Line {}: SAMPLE_STATS has no flags field".format(line_number))
                current.flags = match.group(1)

            elif line.startswith("=") or line.startswith("-"):
                # Section rules of any width terminate the SNP table.
                if table_kind == "snps":
                    table_header = None
                    table_kind = None

            # The SNP table uses spaces as separators; after its divider, its
            # header state is cleared above so report prose is not interpreted as rows.

    finish_sample()
    if not samples:
        raise ValueError("No sample reports found in {!s}".format(path))

    for sample in samples:
        if sample.has_family and sample.family is None:
            raise ValueError(
                "Sample {!r}: family header is present but Best family is missing".format(
                    sample.name
                )
            )
        if sample.flags is None:
            raise ValueError(
                "Sample {!r}: missing SAMPLE_STATS flags".format(sample.name)
            )

    reserved = {"sample", "diplotype", "family", "mismatches", "call", "flags"}
    conflicts = reserved.intersection(variant_order)
    if conflicts:
        raise ValueError("SNP_ID values conflict with output columns: {}".format(sorted(conflicts)))
    return samples, list(variant_order)


def write_csv(path: Path, samples: List[Sample], variants: List[str], missing_gt: str) -> None:
    """Write parsed samples with a stable union of variant columns."""
    missing_values = {"N/A", "NA", ".", "./.", ".|."}
    include_family = any(sample.has_family for sample in samples)
    columns = ["sample", "diplotype"]
    if include_family:
        columns.append("family")
    columns.extend(["mismatches", "call", "flags"])
    columns.extend(variants)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        for sample in samples:
            row = [sample.name, sample.diplotype]
            if include_family:
                row.append(sample.family or "")
            row.extend(
                [
                    "" if sample.mismatches is None else sample.mismatches,
                    sample.call,
                    sample.flags,
                ]
            )
            row.extend(
                missing_gt
                if sample.genotypes.get(variant, "N/A") in missing_values
                else sample.genotypes[variant]
                for variant in variants
            )
            writer.writerow(row)


def main() -> None:
    """Parse command-line arguments and convert the report."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="Diplotype text report")
    parser.add_argument("--output", required=True, type=Path, help="Output CSV")
    parser.add_argument(
        "--missing-gt",
        default="NA",
        help="Replacement for N/A or absent table entries (default: NA)",
    )
    args = parser.parse_args()
    if args.input.resolve() == args.output.resolve():
        parser.error("--input and --output must be different files")
    try:
        samples, variants = parse_report(args.input)
        write_csv(args.output, samples, variants, args.missing_gt)
    except (OSError, ValueError) as exc:
        parser.exit(1, "Error: {}\n".format(exc))
    print("Wrote {} samples and {} variants to {}".format(len(samples), len(variants), args.output))


if __name__ == "__main__":
    main()
