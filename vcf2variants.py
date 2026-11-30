#!/usr/bin/env python3
"""
Derive haplotypes from a phased reference VCF over one or more regions of a single chromosome.

Variants CSV:
Output columns: SNP,id,pos,bases,haplotypes
  v1 = all-REF haplotype (never listed in the CSV)
  v2..vN = ALT-carrying haplotypes, ranked by frequency (desc)
  
Haplotypes CSV:
Output column: haplotype
  v1..vN = all-REF haplotype, followed by ALT-carrying haplotypes, ranked by frequency (desc)

These two CSV files are necessary inputs to the vcf2haplotype.py pipeline.

Summary TSV:
Output columns: haplotype count frequency n_alt_alleles SNP1...SNPN
  SNP1..SNPN = REF or ALT allele of each variant found within the region(s)

This optional summary file can be used to visualize the frequency of the different haplotypes as well as the variants sequences.

Coordinates: --region is 1-based, inclusive (same as VCF POS).

Annotation and reference VCFs must be in the same alignment, or many indels will not be properly annotated. VCFs from 1000 Genomes or GATK HaplotypeCaller are typically left-aligned (5'), while NCBI's dbSNP VCFs are right-aligned (3').
Running bcftools norm -f GCF_000001405.40_GRCh38.p14_genomic.fna -m -any -d exact GCF_000001405.40.gz -Oz -o GCF_000001405.40.norm.gz and tabix GCF_000001405.40.norm.gz will ensure perfect alignment. Normalization will typically last a few hours given the size of the dbSNP 157.
The NCBI genomic sequence has to be used because of the chromosome names (RefSeq) which must correspond with the ones in the dbSNP 157. This script handles conversion between RefSeq, UCSC and Ensembl chromosome names (NC_000001.11, chr1 and 1 are all supported in any VCF).

The 1000 Genomes VCFs per chromosome can be downloaded from: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/
Or: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/
The NCBI genomic fasta can be downloaded from: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/
The dbSNP 157 VCF can be downloaded from: https://ftp.ncbi.nih.gov/snp/archive/b157/VCF/

Example:
  python vcf2variants.py \
    --vcf CCDG_14151_B01_GRM_WGS_2020-08-05_chr1.filtered.shapeit2-duohmm-phased.vcf.gz \
    --annotate GCF_000001405.40.norm.gz \
    --chr 1 --region 10296899-10297077 --region 10297174-10297246 --prefix Var \
    --variants example_variants.csv --haplotypes example_haplotypes.csv --summary example_summary.tsv
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from collections import Counter
from dataclasses import dataclass
from typing import Dict, List, Optional, Set, Tuple

import pysam


# Haplotype status codes
OK, MISSING, UNPHASED, ABSENT = 0, 1, 2, 3


# RefSeq chromosome accession versions for GRCh38; GRCh37 = GRCh38 version - 1 (chr1-22, X, Y)
_GRCH38_VER = {
    **dict(
        zip(
            map(str, range(1, 23)),
            [
                11,
                12,
                12,
                12,
                10,
                12,
                14,
                11,
                12,
                11,
                10,
                12,
                11,
                9,
                10,
                10,
                11,
                10,
                10,
                11,
                9,
                11,
            ],
        )
    ),
    "X": 11,
    "Y": 10,
}


_REGION_RE = re.compile(r"^(?:(?:chr)?[\w.]+:)?(\d+)-(\d+)$")


@dataclass(frozen=True)
class Site:
    pos: int  # 1-based VCF POS
    ref: str
    alts: Tuple[str, ...]
    vid: str  # VCF ID or "."


def refseq_accession(chrom: str, build: str) -> Optional[str]:
    c = re.sub(r"^chr", "", chrom, flags=re.I).upper()
    if c in ("M", "MT"):
        return "NC_012920.1"
    if c not in _GRCH38_VER:
        return None
    num = {"X": 23, "Y": 24}.get(c, None) or int(c)
    ver = _GRCH38_VER[c] - (1 if build == "GRCh37" else 0)
    return f"NC_{num:06d}.{ver}"


def resolve_dbsnp_contig(tbx: pysam.TabixFile, chrom: str, build: str) -> str:
    contigs = set(tbx.contigs)
    bare = re.sub(r"^chr", "", chrom, flags=re.I)
    acc = refseq_accession(chrom, build)
    for cand in (f"chr{bare}", bare, acc):
        if cand and cand in contigs:
            return cand
    if acc:
        prefix = acc.split(".")[0] + "."
        other = sorted(c for c in contigs if c.startswith(prefix))
        if other:
            raise SystemExit(
                f"ERROR: dbSNP has {other[0]} but {build} expects {acc}: assembly mismatch "
                f"(GRCh37 vs GRCh38?). Use a matching dbSNP or set --build."
            )
    raise SystemExit(
        f"ERROR: chromosome '{chrom}' not found in dbSNP index "
        f"(tried chr{bare}, {bare}, {acc})."
    )


def load_dbsnp(
    path: str, chrom: str, regions: List[Tuple[int, int]], build: str
) -> Dict[Tuple[int, str, str], str]:
    """Return dbSNP IDs with POS inside any region (1-based inclusive)."""
    if not any(os.path.exists(path + ext) for ext in (".tbi", ".csi")):
        raise SystemExit(f"ERROR: {path} is not indexed. Run: tabix -p vcf {path}")
    tbx = pysam.TabixFile(path)
    contig = resolve_dbsnp_contig(tbx, chrom, build)
    ann: Dict[Tuple[int, str, str], List[str]] = {}
    for start, end in regions:
        for line in tbx.fetch(contig, start - 1, end):  # 0-based half-open
            f = line.split("\t", 5)
            pos = int(f[1])
            if not (start <= pos <= end) or f[2] == ".":
                continue
            for alt in f[4].split(","):
                ids = ann.setdefault((pos, f[3], alt), [])
                for rs in f[2].split(";"):
                    if rs not in ids:
                        ids.append(rs)
    tbx.close()
    return {k: ";".join(v) for k, v in ann.items()}


def clean_id(vid: str) -> str:
    """Keep only rsIDs from a (possibly ';'-separated) VCF ID; otherwise '.'."""
    rs = [t for t in vid.split(";") if t.lower().startswith("rs")]
    return ";".join(rs) if rs else "."


def parse_region(s: str) -> Tuple[int, int]:
    """'start-end' (1-based, inclusive; commas allowed) -> (start, end)."""
    m = re.fullmatch(r"(\d+)-(\d+)", s.strip().replace(",", ""))
    if not m:
        sys.exit(f"ERROR: invalid region {s!r}; expected START-END")
    start, end = int(m.group(1)), int(m.group(2))
    if start < 1 or end < start:
        sys.exit(f"ERROR: invalid interval {s!r}")
    return start, end


def read_regions_file(path: str, chrom: str) -> List[str]:
    """Read one 'start-end' region per line (1-based, inclusive).

    Ignores blank lines and '#' comments. Accepts an optional 'chrN:' prefix,
    which must match --chr. Returns normalised 'start-end' strings.
    """
    out: List[str] = []
    norm_chrom = chrom[3:] if chrom.startswith("chr") else chrom
    try:
        fh = open(path, encoding="utf-8-sig")  # utf-8-sig strips a BOM (Excel exports)
    except OSError as e:
        sys.exit(f"ERROR: cannot read --regions-file {path}: {e}")
    with fh:
        for ln, raw in enumerate(fh, 1):
            line = raw.split("#", 1)[0].strip().replace(",", "")
            if not line:
                continue
            m = _REGION_RE.match(line)
            if not m:
                sys.exit(
                    f"ERROR: {path}:{ln}: expected 'start-end', got {raw.strip()!r}"
                )
            if ":" in line:
                file_chrom = line.split(":", 1)[0].replace("chr", "", 1)
                if file_chrom != norm_chrom:
                    sys.exit(
                        f"ERROR: {path}:{ln}: chromosome {file_chrom} != --chr {chrom}"
                    )
            start, end = int(m.group(1)), int(m.group(2))
            if start < 1 or end < start:
                sys.exit(f"ERROR: {path}:{ln}: invalid interval {start}-{end}")
            out.append(f"{start}-{end}")
    if not out:
        sys.exit(f"ERROR: --regions-file {path} contains no regions")
    return out


def resolve_contig(vf: pysam.VariantFile, chrom: str) -> str:
    """Accept '1' or 'chr1' regardless of VCF naming convention."""
    if "," in chrom or " " in chrom:
        raise SystemExit("ERROR: --chr accepts a single chromosome.")
    bare = chrom[3:] if chrom.startswith("chr") else chrom
    contigs = set(vf.header.contigs)
    for cand in (chrom, bare, f"chr{bare}"):
        if cand in contigs:
            return cand
    # Some VCFs lack ##contig lines; fall back to the index
    idx_contigs = set(vf.index.keys()) if vf.index is not None else set()
    for cand in (chrom, bare, f"chr{bare}"):
        if cand in idx_contigs:
            return cand
    raise SystemExit(f"ERROR: chromosome '{chrom}' not found in VCF header/index.")


def _parse_phased_gt(value: object, n_alleles: int) -> Optional[Tuple[int, int]]:
    """Parse a diploid PGT string if it is fully phased and allele indices are valid."""
    if not isinstance(value, str) or "|" not in value or "/" in value:
        return None
    fields = value.split("|")
    if len(fields) != 2 or any(not field.isdigit() for field in fields):
        return None
    alleles = (int(fields[0]), int(fields[1]))
    if any(allele > n_alleles for allele in alleles):
        return None
    return alleles


def collect(
    vcf_path: str, chrom: str, regions: List[Tuple[int, int]], pass_only: bool
) -> Tuple[List[Site], List[str], List[List[int]], List[int]]:
    """Return sites, sample names, per-haplotype allele vectors, per-haplotype status."""
    vf = pysam.VariantFile(vcf_path)
    if vf.index is None:
        raise SystemExit("ERROR: VCF must be bgzipped and indexed (.tbi or .csi).")
    contig = resolve_contig(vf, chrom)
    samples = list(vf.header.samples)
    if not samples:
        raise SystemExit("ERROR: VCF has no samples.")
    n_hap = 2 * len(samples)

    sites: List[Site] = []
    hap_alleles: List[List[int]] = [[] for _ in range(n_hap)]
    status = [OK] * n_hap
    seen: Set[Tuple[int, str, Tuple[str, ...]]] = set()
    any_phased_genotype = False

    for start, end in sorted(regions):
        # pysam fetch: 0-based half-open
        for rec in vf.fetch(contig, start - 1, end):
            if not (start <= rec.pos <= end):
                continue  # e.g. deletions starting upstream of the region
            alts = tuple(rec.alts or ())
            key = (rec.pos, rec.ref, alts)
            if key in seen or not alts:
                continue
            if (
                pass_only
                and "PASS" not in rec.filter.keys()
                and len(rec.filter.keys()) > 0
            ):
                continue
            seen.add(key)
            # '*' (spanning deletion) is not a variant at this site -> treat as REF-equivalent
            star = {i + 1 for i, a in enumerate(alts) if a == "*"}
            sites.append(Site(rec.pos, rec.ref, alts, rec.id if rec.id else "."))

            conflict_samples = 0
            rejected_samples = 0
            for i, sample in enumerate(samples):
                call = rec.samples[sample]
                gt = call.get("GT")
                h0, h1 = 2 * i, 2 * i + 1
                if gt is None or all(allele is None for allele in gt):
                    for hap in (h0, h1):
                        if status[hap] == OK:
                            status[hap] = MISSING
                    hap_alleles[h0].append(0)
                    hap_alleles[h1].append(0)
                    continue
                if len(gt) > 2:
                    raise SystemExit(
                        f"ERROR: ploidy >2 for {sample} at {contig}:{rec.pos}"
                    )
                if len(gt) == 1:
                    gt = (gt[0], None)
                    status[h1] = ABSENT if status[h1] in (OK, ABSENT) else status[h1]
                    phased_gt = False
                else:
                    phased_gt = bool(call.phased)
                if phased_gt:
                    any_phased_genotype = True

                gt_alleles = tuple(gt)
                gt_complete = all(allele is not None for allele in gt_alleles)
                pgt = (
                    _parse_phased_gt(call.get("PGT"), len(alts))
                    if gt_complete
                    else None
                )
                if pgt is not None:
                    any_phased_genotype = True
                pgt_usable = pgt is not None
                conflict = (
                    pgt_usable
                    and all(a is not None for a in gt_alleles)
                    and sorted(gt_alleles) != sorted(pgt)
                )
                if conflict:
                    conflict_samples += 1

                if pgt_usable and (not phased_gt or conflict):
                    alleles = pgt
                else:
                    alleles = gt_alleles

                unphased_het = (
                    not phased_gt
                    and pgt is None
                    and len(gt_alleles) == 2
                    and all(a is not None for a in gt_alleles)
                    and gt_alleles[0] != gt_alleles[1]
                )
                if unphased_het:
                    rejected_samples += 1
                    for hap in (h0, h1):
                        if status[hap] == OK:
                            status[hap] = UNPHASED
                    # Preserve vector lengths, but these haplotypes are never ranked.
                    alleles = (0, 0)

                for hap, allele in ((h0, alleles[0]), (h1, alleles[1])):
                    if allele is None:
                        if status[hap] == OK:
                            status[hap] = MISSING
                        allele = 0
                    hap_alleles[hap].append(0 if allele in star else allele)

            if conflict_samples:
                sys.stderr.write(
                    f"WARNING: {contig}:{rec.pos}: PGT allele set conflicts with GT for "
                    f"{conflict_samples} sample(s); using PGT.\n"
                )
            if rejected_samples:
                sys.stderr.write(
                    f"WARNING: {contig}:{rec.pos}: rejected unphased heterozygous GT for "
                    f"{rejected_samples} sample(s); affected samples' haplotypes excluded.\n"
                )
    vf.close()
    if not any_phased_genotype:
        raise SystemExit(
            "ERROR: no phased GT or usable phased PGT found in the requested VCF regions."
        )
    if not sites:
        raise SystemExit("ERROR: no variant records found in the requested region(s).")
    return sites, samples, hap_alleles, status


def rank_haplotypes(
    hap_alleles: List[List[int]], status: List[int], n_sites: int, prefix: str
) -> Tuple[Dict[Tuple[int, ...], str], Counter]:
    counts: Counter = Counter(
        tuple(v) for v, st in zip(hap_alleles, status) if st == OK
    )
    ref = tuple([0] * n_sites)
    alt_haps = sorted((h for h in counts if h != ref), key=lambda h: (-counts[h], h))
    labels = {ref: f"{prefix}1"}
    for k, h in enumerate(alt_haps, start=2):
        labels[h] = f"{prefix}{k}"
    return labels, counts


def write_csv(
    path: str,
    sites: List[Site],
    labels: Dict[Tuple[int, ...], str],
    prefix: str,
    ann: Optional[Dict[Tuple[int, str, str], str]] = None,
) -> List[int]:
    """Write CSV; return site index j for each SNP row (SNP1..SNPn order)."""

    def num(lbl: str) -> int:
        return int(lbl[len(prefix) :])

    rows = []
    for j, site in enumerate(sites):
        end = site.pos + len(site.ref) - 1
        for k, alt in enumerate(site.alts, start=1):
            if alt == "*":
                continue
            carriers = sorted((lbl for h, lbl in labels.items() if h[j] == k), key=num)
            if not carriers:
                continue  # ALT not carried by any usable haplotype
            vid = (ann or {}).get((site.pos, site.ref, alt)) or clean_id(site.vid)
            rows.append(
                (
                    site.pos,
                    alt,
                    j,
                    vid,
                    f"{site.pos}-{end}",
                    f"{site.ref}>{alt}",
                    "/".join(carriers),
                )
            )
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["SNP", "id", "pos", "bases", "haplotypes"])
        for n, (_, _, _, vid, pos, bases, haps) in enumerate(rows, start=1):
            w.writerow([f"SNP{n}", vid, pos, bases, haps])
    return [r[2] for r in rows]


def write_summary(
    path: Optional[str],
    labels: Dict[Tuple[int, ...], str],
    counts: Counter,
    prefix: str,
    sites: List[Site],
    snp_sites: List[int],
) -> None:
    def allele(site: Site, a: int) -> str:
        return site.ref if a == 0 else site.alts[a - 1]

    total = sum(counts.values())
    header = ["haplotype", "count", "frequency", "n_alt_alleles"] + [
        f"SNP{n}" for n in range(1, len(snp_sites) + 1)
    ]
    lines = ["\t".join(header)]
    for h, lbl in sorted(labels.items(), key=lambda x: int(x[1][len(prefix) :])):
        c = counts.get(h, 0)
        bases = [allele(sites[j], h[j]) for j in snp_sites]
        lines.append(
            "\t".join(
                [lbl, str(c), f"{c / total:.6f}", str(sum(a != 0 for a in h)), *bases]
            )
        )
    text = "\n".join(lines) + "\n"
    if path:
        with open(path, "w") as fh:
            fh.write(text)
    else:
        sys.stderr.write(text)


def write_haplotypes(
    path: str, labels: Dict[Tuple[int, ...], str], prefix: str
) -> None:
    """One-column CSV listing all haplotype labels in numerical order."""
    ordered = sorted(labels.values(), key=lambda lbl: int(lbl[len(prefix) :]))
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["haplotype"])
        w.writerows([lbl] for lbl in ordered)


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--vcf", required=True, help="Phased, bgzipped + indexed VCF/BCF")
    p.add_argument(
        "--chr", required=True, dest="chrom", help="Single chromosome (1 or chr1)"
    )
    p.add_argument(
        "--region",
        dest="regions",
        action="append",
        default=[],
        metavar="START-END",
        help="1-based inclusive region; repeatable",
    )
    p.add_argument(
        "--regions-file",
        metavar="FILE",
        help="text file with one START-END region per line "
        "(blank lines and '#' comments ignored); combinable with --region",
    )
    p.add_argument(
        "--annotate",
        metavar="DBSNP_VCF",
        help="bgzipped + tabix/CSI-indexed dbSNP VCF; fills the 'id' column with rsIDs",
    )
    p.add_argument(
        "--build",
        choices=["GRCh38", "GRCh37"],
        default="GRCh38",
        help="assembly, used only to map chromosomes to RefSeq accessions (default GRCh38)",
    )
    p.add_argument("--prefix", default="v", help="Haplotype label prefix (default: v)")
    p.add_argument(
        "--variants",
        required=True,
        metavar="CSV",
        help="output variants CSV (SNP,id,pos,bases,haplotypes)",
    )
    p.add_argument(
        "--haplotypes",
        required=True,
        metavar="CSV",
        help="output haplotypes CSV with a single 'haplotype' column (v1, v2, ...)",
    )
    p.add_argument(
        "--summary",
        default=None,
        help="Optional TSV of haplotype counts/frequencies (default: stderr)",
    )
    p.add_argument(
        "--pass-only",
        action="store_true",
        help="Keep only FILTER=PASS (or '.') records",
    )
    a = p.parse_args(argv)

    if a.regions_file:
        a.regions = a.regions + read_regions_file(a.regions_file, a.chrom)
    if not a.regions:
        sys.exit("ERROR: provide at least one --region or --regions-file")
    # str -> (start, end); dedupe after parsing so '1,000-2,000' == '1000-2000'
    a.regions = sorted(set(parse_region(r) for r in a.regions))

    if not a.prefix or a.prefix[-1].isdigit():
        p.error("--prefix must be non-empty and must not end with a digit")

    sites, samples, hap_alleles, status = collect(
        a.vcf, a.chrom, a.regions, a.pass_only
    )
    labels, counts = rank_haplotypes(hap_alleles, status, len(sites), a.prefix)
    ann = load_dbsnp(a.annotate, a.chrom, a.regions, a.build) if a.annotate else None
    if ann is not None:
        sys.stderr.write(
            f"dbSNP: {len(ann)} allele records loaded from {len(a.regions)} region(s)\n"
        )
    snp_sites = write_csv(a.variants, sites, labels, a.prefix, ann)
    n_rows = len(snp_sites)

    st = Counter(status)
    sys.stderr.write(
        f"Sites: {len(sites)} | CSV rows: {n_rows} | samples: {len(samples)}\n"
        f"Haplotypes used: {st[OK]} | dropped missing: {st[MISSING]} | "
        f"dropped unphased-het: {st[UNPHASED]} | absent (haploid): {st[ABSENT]}\n"
        f"Distinct haplotypes: {len(labels)} (incl. {a.prefix}1 all-REF, "
        f"n={counts.get(tuple([0] * len(sites)), 0)})\n"
    )
    write_summary(a.summary, labels, counts, a.prefix, sites, snp_sites)
    write_haplotypes(a.haplotypes, labels, a.prefix)


if __name__ == "__main__":
    main()
