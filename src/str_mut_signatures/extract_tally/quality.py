"""Quality checks for paired STR calls."""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, fields
from numbers import Integral, Real
from pathlib import Path


@dataclass(frozen=True)
class LOHConfig:
    """Settings for potential LOH counting and its supporting evidence."""

    snp_window_bp: int = 100_000

    def __post_init__(self):
        if (
            not isinstance(self.snp_window_bp, Integral)
            or isinstance(self.snp_window_bp, bool)
            or self.snp_window_bp < 0
        ):
            raise ValueError("snp_window_bp must be a non-negative integer.")


@dataclass(frozen=True)
class QualityFilterConfig:
    """Opt-in site, sample, and locus filters for paired STR calls.

    An empty config uses the starting quality thresholds. Use None to
    disable an individual numeric sample metric, or set
    filter_by_sample_quality=False to disable all sample checks.
    Use zero for min_locus_callability to disable the cohort cutoff.
    """

    gangstr_min_dp: int | None = 25
    gangstr_min_q: float | None = 0.95
    gangstr_min_enclosing_reads: int | None = 3
    gangstr_min_het_balance: float | None = 0.15
    constrain_min_dp: int | None = 25
    constrain_require_ft: bool = True
    constrain_min_spanning_reads: int | None = 3
    constrain_min_het_balance: float | None = 0.15
    annotated_min_dp: int | None = 25
    annotated_min_gq: int | None = None
    annotated_min_allele_reads: int | None = 3
    annotated_min_het_balance: float | None = 0.15
    min_locus_callability: float = 0.20
    filter_by_pass: bool = True
    filter_by_perfect: bool = True
    filter_by_sample_quality: bool = True
    loh: LOHConfig | None = None

    def __post_init__(self):
        for name, value in vars(self).items():
            if name == "loh":
                if value is not None and not isinstance(value, LOHConfig):
                    raise ValueError("loh must be an LOHConfig or None.")
                continue
            if name.startswith("filter_by_") or name == "constrain_require_ft":
                if not isinstance(value, bool):
                    raise ValueError(f"{name} must be a boolean.")
                continue
            if value is None and name != "min_locus_callability":
                continue
            if name.endswith("_balance"):
                maximum = 0.5
            elif name in {"gangstr_min_q", "min_locus_callability"}:
                maximum = 1
            else:
                if not isinstance(value, Integral) or isinstance(value, bool) or value < 0:
                    raise ValueError(f"{name} must be a non-negative integer or None.")
                continue
            if not isinstance(value, Real) or isinstance(value, bool) or not 0 <= value <= maximum:
                raise ValueError(f"{name} must be between 0 and {maximum}.")

    @classmethod
    def from_file(cls, path: str | Path) -> QualityFilterConfig:
        """Load a JSON object whose keys match the configuration fields."""
        with Path(path).open(encoding="utf-8") as stream:
            values = json.load(stream)
        if not isinstance(values, dict):
            raise ValueError("The quality config must be a JSON object.")
        unknown = values.keys() - {field.name for field in fields(cls)}
        if unknown:
            raise ValueError(f"Unknown quality config fields: {', '.join(sorted(unknown))}.")
        loh = values.get("loh")
        if loh is not None:
            if not isinstance(loh, dict):
                raise ValueError("The loh configuration must be a JSON object or null.")
            unknown = loh.keys() - {field.name for field in fields(LOHConfig)}
            if unknown:
                raise ValueError(f"Unknown loh config fields: {', '.join(sorted(unknown))}.")
            values["loh"] = LOHConfig(**loh)
        return cls(**values)


MISSING_VALUES = {"", "."}
INTEGER = re.compile(r"[0-9]+")
GENOTYPE = re.compile(r"([0-9]+)([/|])([0-9]+)")


def check_genotype(sample, alleles, copy_number_field, reasons):
    """Return the two GT indices, separator and repeat copy numbers, when usable."""
    gt = sample.get("GT", "")
    match = GENOTYPE.fullmatch(gt)
    indices = None
    separator = None
    if match:
        first, separator, second = match.groups()
        indices = int(first), int(second)
        if any(index >= len(alleles) or not alleles[index] or alleles[index] == "." for index in indices):
            reasons.append("invalid_allele_index")
            indices = None
    else:
        parts = re.split(r"[/|]", gt)
        if gt in MISSING_VALUES or "." in parts:
            reasons.append("missing_GT")
        elif all(INTEGER.fullmatch(part) for part in parts):
            reasons.append("unsupported_ploidy")
        else:
            reasons.append("invalid_GT")

    numbers = sample.get(copy_number_field, "").split(",")
    lengths = None
    if any(number in MISSING_VALUES for number in numbers):
        reasons.append(f"missing_{copy_number_field}")
    elif len(numbers) > 2 or any(not INTEGER.fullmatch(number) for number in numbers):
        reasons.append(f"invalid_{copy_number_field}")
    elif indices is not None:
        values = tuple(map(int, numbers))
        heterozygous = indices[0] != indices[1]
        if (heterozygous and len(values) == 1) or (not heterozygous and values[0] != values[-1]):
            reasons.append(f"invalid_{copy_number_field}")
        else:
            lengths = values[0], values[-1]

    return indices, separator, lengths


def sample_metric(sample, field, reasons):
    value = sample.get(field, "")
    if value in MISSING_VALUES or (field == "Q" and value == "-1"):
        reasons.append(f"missing_{field}")
        return None
    if field == "Q":
        try:
            number = float(value)
        except ValueError:
            number = math.nan
        if 0 <= number <= 1:
            return number
    elif INTEGER.fullmatch(value):
        return int(value)
    reasons.append(f"invalid_{field}")
    return None


def check_minimum(sample, field, minimum, reasons):
    if minimum is not None:
        value = sample_metric(sample, field, reasons)
        if value is not None and value < minimum:
            reasons.append(f"low_{field}")


def parse_length_histogram(raw_counts: str) -> dict[int, int] | None:
    """Read observed repeat lengths and counts from a caller histogram."""
    if raw_counts == "NULL":
        return {}
    if raw_counts in MISSING_VALUES:
        return None
    counts = {}
    for entry in raw_counts.split("|"):
        parts = entry.split(",")
        if len(parts) != 2 or any(not INTEGER.fullmatch(part) for part in parts):
            return None
        length, count = map(int, parts)
        if length in counts:
            return None
        counts[length] = count
    return counts


def length_counts(sample, field, lengths, reasons):
    raw_counts = sample.get(field, "")
    if raw_counts in MISSING_VALUES or raw_counts == "NULL":
        reasons.append(f"missing_{field}")
        return None
    counts = parse_length_histogram(raw_counts)
    if counts is None:
        reasons.append(f"invalid_{field}")
        return None
    first, second = lengths
    if first == second:
        reasons.append("indistinguishable_called_lengths")
        return None
    return counts.get(first, 0), counts.get(second, 0)


def allele_depths(sample, indices, allele_count, reasons):
    raw_depths = sample.get("AD", "")
    if raw_depths in MISSING_VALUES:
        reasons.append("missing_AD")
        return None
    depths = raw_depths.split(",")
    if len(depths) != allele_count:
        reasons.append("invalid_AD")
        return None
    called = [depths[index] for index in indices]
    if any(depth in MISSING_VALUES for depth in called):
        reasons.append("missing_AD")
    elif all(INTEGER.fullmatch(depth) for depth in called):
        return int(called[0]), int(called[1])
    else:
        reasons.append("invalid_AD")
    return None


def pindel_fragment_counts(sample, depth, allele_count, reasons):
    if allele_count != 2:
        reasons.append("unsupported_multiallelic_FC")
        return None
    alternate = sample_metric(sample, "FC", reasons)
    if depth is None or alternate is None:
        return None
    if alternate > depth:
        reasons.append("invalid_FC")
        return None
    return depth - alternate, alternate


def check_support(counts, field, minimum, balance, reasons):
    if counts is None:
        return
    smaller = min(counts)
    if minimum is not None and smaller < minimum:
        reasons.append(f"low_{field}")
    total = sum(counts)
    if balance is not None and (not total or smaller / total < balance):
        reasons.append("low_het_balance" if total else "undefined_het_balance")


def check_sample_quality(sample, alleles, copy_number_field, caller, config):
    """Check a sample and return its parsed genotype and rejection reasons."""
    reasons = []
    genotype = check_genotype(sample, alleles, copy_number_field, reasons)
    indices, _, lengths = genotype
    heterozygous = lengths is not None and indices[0] != indices[1]
    fragment_depth = None
    if caller == "gangstr":
        check_minimum(sample, "DP", config.gangstr_min_dp, reasons)
        check_minimum(sample, "Q", config.gangstr_min_q, reasons)
        field = "ENCLREADS"
        minimum = config.gangstr_min_enclosing_reads
        balance = config.gangstr_min_het_balance
    elif caller == "constrain":
        check_minimum(sample, "DP", config.constrain_min_dp, reasons)
        if config.constrain_require_ft:
            ft = sample.get("FT", "")
            if ft in MISSING_VALUES:
                reasons.append("missing_FT")
            elif ft != "PASS":
                reasons.append("failed_FT")
        field = "FREQS"
        minimum = config.constrain_min_spanning_reads
        balance = config.constrain_min_het_balance
    else:
        check_minimum(sample, "GQ", config.annotated_min_gq, reasons)
        field = "FC" if caller == "pindel" else "AD"
        minimum = config.annotated_min_allele_reads
        balance = config.annotated_min_het_balance
        if caller != "pindel":
            check_minimum(sample, "DP", config.annotated_min_dp, reasons)
        elif config.annotated_min_dp is not None or (heterozygous and (minimum is not None or balance is not None)):
            fragment_depth = sample_metric(sample, "FD", reasons)
            if (
                config.annotated_min_dp is not None
                and fragment_depth is not None
                and fragment_depth < config.annotated_min_dp
            ):
                reasons.append("low_FD")

    if heterozygous and (minimum is not None or balance is not None):
        if field == "AD":
            counts = allele_depths(sample, indices, len(alleles), reasons)
        elif field == "FC":
            counts = pindel_fragment_counts(sample, fragment_depth, len(alleles), reasons)
        else:
            counts = length_counts(sample, field, lengths, reasons)
        check_support(counts, field, minimum, balance, reasons)

    return genotype, reasons
