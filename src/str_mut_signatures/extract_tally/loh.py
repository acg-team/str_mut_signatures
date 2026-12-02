"""Potential STR loss of heterozygosity and supporting VCF evidence."""

from __future__ import annotations

import math
import re
from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
from statistics import median

from .quality import INTEGER, allele_depths, parse_length_histogram
from .validate import open_maybe_gzip, parse_info

DNA = re.compile(r"[ACGT]+", re.IGNORECASE)


def potential_loh_lengths(normal_genotype, tumor_genotype) -> tuple[int, int] | None:
    """Return the retained and disappearing repeat lengths of a candidate."""
    _, _, normal_lengths = normal_genotype
    tumor_indices, _, tumor_lengths = tumor_genotype
    if normal_lengths is None or tumor_lengths is None:
        return None
    first, second = normal_lengths
    retained = tumor_lengths[0]
    if first == second or tumor_indices[0] != tumor_indices[1] or retained not in normal_lengths:
        return None
    return retained, second if retained == first else first


def _integer(value: str) -> int | None:
    return int(value) if INTEGER.fullmatch(value) else None


def _reference_length(value: str) -> float | None:
    try:
        length = float(value)
    except ValueError:
        return None
    return length if math.isfinite(length) and length >= 0 else None


def _enclosing_evidence(sample, retained, disappearing):
    counts = parse_length_histogram(sample.get("ENCLREADS", ""))
    retained_reads = disappearing_reads = total_reads = fraction = None
    if counts is not None:
        retained_reads = counts.get(retained, 0)
        disappearing_reads = counts.get(disappearing, 0)
        total_reads = sum(counts.values())
        called_reads = retained_reads + disappearing_reads
        if called_reads:
            fraction = disappearing_reads / called_reads
    return {
        "dp": _integer(sample.get("DP", "")),
        "enclosing_reads_total": total_reads,
        "retained_enclosing_reads": retained_reads,
        "disappearing_enclosing_reads": disappearing_reads,
        "disappearing_enclosing_fraction": fraction,
    }


def _disappearing_haplotype(genotype, alleles, info, reference, disappearing):
    indices, separator, lengths = genotype
    if separator != "|" or reference is None or not reference.is_integer():
        return None
    ref = alleles[0]
    called_alleles = [alleles[index] for index in indices]
    if not all(DNA.fullmatch(allele) for allele in [ref, *called_alleles]):
        return None
    motif = info.get("RU", "")
    period = _integer(info.get("PERIOD", ""))
    if not period and DNA.fullmatch(motif):
        period = len(motif)
    if not period:
        return None
    offsets = [len(allele) - len(ref) for allele in called_alleles]
    if any(offset % period for offset in offsets):
        return None
    phased_lengths = [int(reference) + offset // period for offset in offsets]
    if sorted(phased_lengths) == sorted(lengths):
        return phased_lengths.index(disappearing)
    return None


@dataclass
class LOHCandidateEvidence:
    chromosome: str
    start: int | None
    end: int | None
    phase_set: int | None
    disappearing_haplotype: int | None
    report: dict


def loh_candidate_evidence(
    chromosome, position, candidate_lengths, info, normal, tumor, normal_genotype, alleles
) -> LOHCandidateEvidence:
    retained, disappearing = candidate_lengths
    reference = _reference_length(info.get("REF", ""))
    start = _integer(position)
    end = _integer(info.get("END", ""))
    if start is None or end is None or end < start:
        end = start
    phase_set = _integer(normal.get("PS", ""))
    haplotype = (
        _disappearing_haplotype(normal_genotype, alleles, info, reference, disappearing)
        if phase_set is not None
        else None
    )
    return LOHCandidateEvidence(
        chromosome=chromosome,
        start=start,
        end=end,
        phase_set=phase_set,
        disappearing_haplotype=haplotype,
        report={
            "retained_length": retained,
            "disappearing_length": disappearing,
            "retained_matches_reference": retained == reference if reference is not None else None,
            "counted_in_matrix": False,
            "normal": _enclosing_evidence(normal, retained, disappearing),
            "tumor": _enclosing_evidence(tumor, retained, disappearing),
        },
    )


def _single_base_allele(value: str) -> bool:
    return len(value) == 1 and value.upper() in "ACGT"


def is_snp_record(ref, alt, info, format_keys, copy_number_field) -> bool:
    """Recognize SNPs without a record-level STR annotation."""
    if copy_number_field in format_keys and "RU" in info and "REF" in info:
        return False
    return _single_base_allele(ref) and all(
        _single_base_allele(allele) and allele.upper() != ref.upper() for allele in alt.split(",")
    )


@dataclass
class _SNP:
    pos: int
    ref: str
    alt: str
    normal_gt: str
    phase_set: int | None
    tumor_ad: tuple[int, int] | None

    def evidence(self, candidate: LOHCandidateEvidence) -> dict:
        alt_fraction = minor_fraction = disappearing_fraction = None
        if self.tumor_ad is not None:
            total = sum(self.tumor_ad)
            if total:
                alt_fraction = self.tumor_ad[1] / total
                minor_fraction = min(self.tumor_ad) / total
                haplotype = candidate.disappearing_haplotype
                if haplotype is not None and self.phase_set == candidate.phase_set:
                    snp_allele = int(self.normal_gt.split("|")[haplotype])
                    disappearing_fraction = self.tumor_ad[snp_allele] / total
        return {
            "pos": self.pos,
            "ref": self.ref,
            "alt": self.alt,
            "normal_gt": self.normal_gt,
            "tumor_ad": list(self.tumor_ad) if self.tumor_ad is not None else None,
            "tumor_alt_fraction": alt_fraction,
            "tumor_minor_allele_fraction": minor_fraction,
            "tumor_disappearing_haplotype_fraction": disappearing_fraction,
        }


def _candidate_windows(candidates, window_bp):
    bounds = defaultdict(list)
    for candidate in candidates:
        if candidate.start is not None:
            bounds[candidate.chromosome].append(
                (candidate.start - window_bp, candidate.end + window_bp)
            )
    merged = {}
    for chromosome, windows in bounds.items():
        intervals = []
        for start, end in sorted(windows):
            if intervals and start <= intervals[-1][1]:
                earlier_start, earlier_end = intervals[-1]
                intervals[-1] = earlier_start, max(end, earlier_end)
            else:
                intervals.append((start, end))
        merged[chromosome] = ([start for start, _ in intervals], [end for _, end in intervals])
    return merged


def _read_nearby_snps(path, windows, copy_number_field, filter_by_pass):
    snps = defaultdict(list)
    with open_maybe_gzip(path) as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            cols = line.split()
            if len(cols) < 11 or cols[0] not in windows:
                continue
            ref, alt = cols[3:5]
            if not (_single_base_allele(ref) and _single_base_allele(alt)):
                continue
            if filter_by_pass and cols[6] not in {"PASS", "."}:
                continue
            pos = _integer(cols[1])
            if pos is None:
                continue
            starts, ends = windows[cols[0]]
            interval = bisect_right(starts, pos) - 1
            if interval < 0 or pos > ends[interval]:
                continue
            format_keys = cols[8].split(":")
            if not is_snp_record(ref, alt, parse_info(cols[7]), format_keys, copy_number_field):
                continue
            normal = dict(zip(format_keys, cols[9].split(":")))
            gt = normal.get("GT", "")
            if gt not in {"0/1", "1/0", "0|1", "1|0"}:
                continue
            tumor = dict(zip(format_keys, cols[10].split(":")))
            snps[cols[0]].append(
                _SNP(
                    pos=pos,
                    ref=ref,
                    alt=alt,
                    normal_gt=gt,
                    phase_set=_integer(normal.get("PS", "")) if "|" in gt else None,
                    tumor_ad=allele_depths(tumor, (0, 1), 2, []),
                )
            )
    return snps


def add_nearby_snp_evidence(path, candidates, copy_number_field, window_bp, filter_by_pass):
    """Read SNPs once for overlapping candidate windows, then summarize each locus."""
    windows = _candidate_windows(candidates, window_bp)
    indexed_snps = {}
    if windows:
        for chromosome, snps in _read_nearby_snps(
            path, windows, copy_number_field, filter_by_pass
        ).items():
            snps.sort(key=lambda snp: (snp.pos, snp.ref, snp.alt))
            indexed_snps[chromosome] = ([snp.pos for snp in snps], snps)

    for candidate in candidates:
        records = []
        if candidate.start is not None and candidate.chromosome in indexed_snps:
            positions, snps = indexed_snps[candidate.chromosome]
            left = bisect_left(positions, candidate.start - window_bp)
            right = bisect_right(positions, candidate.end + window_bp)
            records = [snp.evidence(candidate) for snp in snps[left:right]]
        fractions = [
            row["tumor_minor_allele_fraction"]
            for row in records
            if row["tumor_minor_allele_fraction"] is not None
        ]
        candidate.report["nearby_snps"] = {
            "normal_heterozygous_count": len(records),
            "usable_count": len(fractions),
            "median_tumor_minor_allele_fraction": median(fractions) if fractions else None,
            "records": records,
        }
