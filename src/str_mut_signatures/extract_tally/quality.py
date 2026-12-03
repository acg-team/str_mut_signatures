"""Quality checks for paired STR calls."""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, fields
from numbers import Integral, Real
from pathlib import Path


_PRESET_CALLABILITY = 0.20
_SHARED_PRESET_SETTINGS = {
    "min_het_balance": 0.15,
    "filter_by_pass": True,
    "filter_by_perfect": True,
    "filter_by_sample_quality": True,
}
_SAMPLE_PRESET_SETTINGS = {
    "min_dp": 25,
    "min_fd": 25,
    "min_q": 0.95,
    "min_enclosing_reads": 3,
    "min_spanning_reads": 3,
    "min_allele_reads": 3,
    "require_ft": True,
}
_CALLER_SAMPLE_FIELDS = {
    "gangstr": ("min_dp", "min_q", "min_enclosing_reads"),
    "constrain": ("min_dp", "min_spanning_reads", "require_ft"),
    "annotated": ("min_dp", "min_allele_reads"),
    "pindel": ("min_fd", "min_allele_reads"),
}
_CALLER_ALIASES = {"mutect2": "annotated", "cgppindel": "pindel"}


@dataclass(frozen=True)
class LOHConfig:
    """Configure evidence collection for potential loss of heterozygosity.

    Pass this config as ``loh`` in a :class:`QualityFilterConfig` to enable
    potential LOH counting.

    :param snp_window_bp: Number of base pairs to search on each side of the
        STR interval for SNPs that are heterozygous in the paired normal.
        A window of zero limits the search to the STR interval.
    """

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
    """Quality filtering settings for paired tumor–normal STR calls.

    An empty config leaves quality filtering off. Set individual options
    or use :meth:`defaults` or :meth:`for_caller` to select a preset. Pass
    the resulting config as ``quality_filter`` when parsing VCF files.

    Sample-level filters are applied to both tumor and normal samples.
    Calls that fail an enabled quality check are excluded. Missing quality
    metrics are recorded in the quality report but do not automatically
    lead to exclusion if the repeat copy numbers are usable.

    For example, ``min_q=None`` turns the ``Q`` check off.

    :param min_dp:
        Minimum read depth (``FORMAT/DP``), where applicable.

    :param min_fd:
        Minimum fragment depth (``FORMAT/FD``), where applicable.
        Fragment depth can still be used to calculate allele support
        when this filter is disabled.

    :param min_q:
        Minimum genotype quality (``FORMAT/Q``), ranging from 0 to 1.

    :param min_gq:
        Minimum Phred-scaled genotype quality (``FORMAT/GQ``),
        where applicable.

    :param min_enclosing_reads:
        Minimum number of enclosing reads supporting each called allele
        in a heterozygous sample (``FORMAT/ENCLREADS``).

    :param min_spanning_reads:
        Minimum number of spanning reads supporting each called allele
        in a heterozygous sample (``FORMAT/FREQS``).

    :param min_allele_reads:
        Minimum read or fragment support for each called allele in a
        heterozygous sample. Support is obtained from ``FORMAT/AD``
        or calculated using ``FORMAT/FD`` and ``FORMAT/FC``.

    :param min_het_balance:
        Minimum fraction of support for the less-supported allele in
        a heterozygous sample. For example, a value of 0.15 requires
        each allele to have at least 15% of the total allele support.

    :param require_ft:
        Enable the conSTRain sample-level filter check
        (``FORMAT/FT=PASS``).

    :param min_locus_callability:
        Minimum fraction of successfully parsed tumor–normal pairs
        with an eligible call at a given STR locus.
        Both mutated and unchanged STR calls are counted.

        For example, a threshold of 0.20 requires eligible calls
        in at least 20 out of 100 successfully parsed pairs.
        Pairs with missing records are included in the total number
        of pairs but do not count as eligible calls.

        Set to 0 to disable this filter. This is recommended for
        variant-only VCFs, where unchanged loci may not be reported.

    :param filter_by_pass:
        Check the site-level ``FILTER`` status. Also check supported
        sample-level ``FORMAT/FILTER`` fields when sample quality
        filtering is enabled.

    :param filter_by_perfect:
        Exclude imperfect STRs marked as ``INFO/PERFECT=FALSE``.

    :param filter_by_sample_quality:
        Set to ``True`` to enable sample-level quality checks or ``False``
        to disable them. With ``None``, a configured sample cutoff or
        ``require_ft=True`` enables sample checks.

    :param loh:
        Configuration for counting potential loss of heterozygosity
        (LOH) events. Pass an ``LOHConfig`` object to enable LOH
        counting. Disabled by default.
    """

    min_dp: int | None = None
    min_fd: int | None = None
    min_q: float | None = None
    min_gq: int | None = None
    min_enclosing_reads: int | None = None
    min_spanning_reads: int | None = None
    min_allele_reads: int | None = None
    min_het_balance: float | None = None
    require_ft: bool = False
    min_locus_callability: float = 0.0
    filter_by_pass: bool = False
    filter_by_perfect: bool = False
    filter_by_sample_quality: bool | None = None
    loh: LOHConfig | None = None

    def __post_init__(self):
        for name, value in vars(self).items():
            if name == "loh":
                if value is not None and not isinstance(value, LOHConfig):
                    raise ValueError("loh must be an LOHConfig or None.")
                continue
            if name == "filter_by_sample_quality" and value is None:
                continue
            if name.startswith("filter_by_") or name == "require_ft":
                if not isinstance(value, bool):
                    raise ValueError(f"{name} must be a boolean.")
                continue
            if value is None and name != "min_locus_callability":
                continue
            if name.endswith("_balance"):
                maximum = 0.5
            elif name in {"min_q", "min_locus_callability"}:
                maximum = 1
            else:
                if not isinstance(value, Integral) or isinstance(value, bool) or value < 0:
                    raise ValueError(f"{name} must be a non-negative integer or None.")
                continue
            if not isinstance(value, Real) or isinstance(value, bool) or not 0 <= value <= maximum:
                raise ValueError(f"{name} must be between 0 and {maximum}.")

    @property
    def _sample_checks_enabled(self) -> bool:
        if self.filter_by_sample_quality is not None:
            return self.filter_by_sample_quality
        return self.require_ft or any(
            cutoff is not None
            for cutoff in (
                self.min_dp,
                self.min_fd,
                self.min_q,
                self.min_gq,
                self.min_enclosing_reads,
                self.min_spanning_reads,
                self.min_allele_reads,
                self.min_het_balance,
            )
        )

    @classmethod
    def defaults(cls, **overrides) -> QualityFilterConfig:
        """Create the general preset for paired STR VCFs.

        The preset enables site, sample, and locus callability checks.

        :param overrides: Keyword arguments that replace values in the preset.
        :returns: The resolved quality filter configuration.
        """
        settings = {
            **_SHARED_PRESET_SETTINGS,
            **_SAMPLE_PRESET_SETTINGS,
            "min_locus_callability": _PRESET_CALLABILITY,
            **overrides,
        }
        return cls(**settings)

    @classmethod
    def for_caller(cls, caller: str, **overrides) -> QualityFilterConfig:
        """Select the preset for a caller's VCF fields.

        The presets for STR-annotated VCFs leave the locus cutoff off so
        they can be used with variant-only inputs.

        :param caller: Case-insensitive preset name. Choose GangSTR,
            conSTRain, annotated, Mutect2, Pindel, or cgpPindel.
        :param overrides: Keyword arguments that replace values in the preset.
        :returns: The resolved quality filter configuration.
        :raises ValueError: If the preset name or a setting is invalid.
        """
        if not isinstance(caller, str):
            raise ValueError("A quality preset name must be a string.")
        name = caller.strip().lower()
        name = _CALLER_ALIASES.get(name, name)
        if name not in _CALLER_SAMPLE_FIELDS:
            choices = ", ".join(sorted(_CALLER_SAMPLE_FIELDS.keys() | _CALLER_ALIASES.keys()))
            raise ValueError(f"Unknown quality preset {caller!r}. Choose from {choices}.")
        settings = {
            **_SHARED_PRESET_SETTINGS,
            **{field: _SAMPLE_PRESET_SETTINGS[field] for field in _CALLER_SAMPLE_FIELDS[name]},
            "min_locus_callability": _PRESET_CALLABILITY if name in {"gangstr", "constrain"} else 0,
            **overrides,
        }
        return cls(**settings)

    @classmethod
    def from_file(cls, path: str | Path) -> QualityFilterConfig:
        """Load a quality filter configuration from a JSON object.

        The optional ``preset`` key selects ``"default"`` or a name accepted by
        :meth:`for_caller`. Explicit settings override any preset values. A
        nested ``loh`` object configures :class:`LOHConfig`. An empty JSON object
        leaves quality filtering off.

        :param path: Path to the UTF-8 JSON file.
        :returns: The resolved quality filter configuration.
        :raises OSError: If the file cannot be read.
        :raises ValueError: If the JSON or configuration is invalid.
        """
        with Path(path).open(encoding="utf-8") as stream:
            values = json.load(stream)
        if not isinstance(values, dict):
            raise ValueError("The quality config must be a JSON object.")
        preset = values.pop("preset", None)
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
        if isinstance(preset, str) and preset.strip().lower() == "default":
            return cls.defaults(**values)
        if preset is not None:
            return cls.for_caller(preset, **values)
        return cls(**values)


MISSING_VALUES = {"", "."}
INTEGER = re.compile(r"[0-9]+")
GENOTYPE = re.compile(r"([0-9]+)([/|])([0-9]+)")


def check_genotype(sample, alleles, copy_number_field, reasons):
    """Return usable GT indices, phasing, and repeat counts."""
    gt = sample.get("GT", "")
    match = GENOTYPE.fullmatch(gt)
    indices = None
    separator = None
    present_indices = ()
    missing_gt = False
    if match:
        first, separator, second = match.groups()
        indices = int(first), int(second)
        present_indices = indices
    else:
        parts = re.split(r"[/|]", gt)
        valid_parts = all(part == "." or INTEGER.fullmatch(part) for part in parts)
        missing_gt = gt in MISSING_VALUES or (len(parts) == 2 and valid_parts)
        if missing_gt:
            reasons.append("missing_GT")
            present_indices = tuple(int(part) for part in parts if part not in MISSING_VALUES)
        elif valid_parts:
            reasons.append("unsupported_ploidy")
        else:
            reasons.append("invalid_GT")

    if any(index >= len(alleles) or alleles[index] in MISSING_VALUES for index in present_indices):
        reasons.append("invalid_allele_index")
        indices = None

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
    elif missing_gt and len(numbers) == 2:
        # Two explicit repeat counts can be compared without allele indices.
        lengths = int(numbers[0]), int(numbers[1])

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


def allele_depths(sample, indices, allele_count, reasons, *, allow_partial=False):
    raw_depths = sample.get("AD", "")
    if raw_depths in MISSING_VALUES:
        reasons.append("missing_AD")
        return None
    depths = raw_depths.split(",")
    if len(depths) != allele_count:
        reasons.append("invalid_AD")
        return None
    if indices is None:
        return None
    called = [depths[index] for index in indices]
    known_depths = [depth for depth in called if depth not in MISSING_VALUES]
    if len(known_depths) < len(called):
        reasons.append("missing_AD")
        if not allow_partial:
            return None
    if any(not INTEGER.fullmatch(depth) for depth in known_depths):
        reasons.append("invalid_AD")
        return None
    return tuple(None if depth in MISSING_VALUES else int(depth) for depth in called)


def pindel_fragment_counts(sample, depth, allele_count, reasons):
    if allele_count != 2:
        reasons.append("unsupported_multiallelic_FC")
        return None
    alternate = sample_metric(sample, "FC", reasons)
    if alternate is None:
        return None
    if depth is None:
        return None, alternate
    if alternate > depth:
        reasons.append("invalid_FC")
        return None
    return depth - alternate, alternate


def check_support(counts, field, minimum, balance, reasons):
    if counts is None:
        return
    if minimum is not None and any(count is not None and count < minimum for count in counts):
        reasons.append(f"low_{field}")
    if balance is not None and None not in counts:
        total = sum(counts)
        if not total or min(counts) / total < balance:
            reasons.append("low_het_balance" if total else "undefined_het_balance")


def check_sample_quality(sample, alleles, copy_number_field, caller, config):
    """Check a sample and return its parsed genotype and diagnostic codes."""
    reasons = []
    genotype = check_genotype(sample, alleles, copy_number_field, reasons)
    indices, _, lengths = genotype
    called = lengths if indices is None else indices
    heterozygous = lengths is not None and called[0] != called[1]
    balance = config.min_het_balance
    fragment_depth = None
    if caller == "gangstr":
        check_minimum(sample, "DP", config.min_dp, reasons)
        check_minimum(sample, "Q", config.min_q, reasons)
        field = "ENCLREADS"
        minimum = config.min_enclosing_reads
    elif caller == "constrain":
        check_minimum(sample, "DP", config.min_dp, reasons)
        if config.require_ft:
            ft = sample.get("FT", "")
            if ft in MISSING_VALUES:
                reasons.append("missing_FT")
            elif ft != "PASS":
                reasons.append("failed_FT")
        field = "FREQS"
        minimum = config.min_spanning_reads
    else:
        check_minimum(sample, "GQ", config.min_gq, reasons)
        field = "FC" if caller == "pindel" else "AD"
        minimum = config.min_allele_reads
        if caller != "pindel":
            check_minimum(sample, "DP", config.min_dp, reasons)
        elif config.min_fd is not None or (heterozygous and (minimum is not None or balance is not None)):
            fragment_depth = sample_metric(sample, "FD", reasons)
            if config.min_fd is not None and fragment_depth is not None and fragment_depth < config.min_fd:
                reasons.append("low_FD")

    if heterozygous and (minimum is not None or balance is not None):
        if field == "AD":
            counts = allele_depths(sample, indices, len(alleles), reasons, allow_partial=True)
        elif field == "FC":
            counts = pindel_fragment_counts(sample, fragment_depth, len(alleles), reasons)
        else:
            counts = length_counts(sample, field, lengths, reasons)
        check_support(counts, field, minimum, balance, reasons)

    return genotype, reasons
