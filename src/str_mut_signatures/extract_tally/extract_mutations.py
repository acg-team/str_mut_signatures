from __future__ import annotations

import logging
import os
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from functools import partial
from pathlib import Path

import pandas as pd
from trtools.utils.utils import GetCanonicalMotif

from .loh import (
    add_nearby_snp_evidence,
    is_snp_record,
    loh_candidate_evidence,
    potential_loh_lengths,
)
from .quality import GENOTYPE, QualityFilterConfig, check_genotype, check_sample_quality
from .validate import open_maybe_gzip, parse_info, validate_vcf

logger = logging.getLogger(__name__)

MUTATION_COLUMNS = [
    "sample",
    "tmp_id",
    "tumor_allele_a",
    "tumor_allele_b",
    "normal_allele_a",
    "normal_allele_b",
    "end",
    "period",
    "ref",
    "motif",
    "genotype_separator",
]


def normalize_motif(raw_motif: str | None) -> str:
    """
    Normalize motif string.

    Normalization steps:

    - Convert to uppercase
    - Remove spaces and non-letter characters
    - Canonicalize using ``trtools.utils.utils.GetCanonicalMotif``

    Returns an empty string if nothing usable remains.

    Parameters
    ----------
    raw_motif : str or None
        Input motif string to normalize. If ``None``, an empty string is returned.

    Returns
    -------
    str
        Normalized canonical motif, or an empty string if invalid.
    """
    if raw_motif is None or pd.isna(raw_motif):
        return ""

    # Uppercase and keep only letters (A–Z)
    cleaned = "".join(ch for ch in str(raw_motif).upper() if ch.isalpha())

    if not cleaned:
        return ""

    # Canonical motif
    canonical = GetCanonicalMotif(cleaned)
    return canonical


def parse_copy_number(cn_str: str):
    """
    Parse copy-number field (``REPCN`` / ``REPLEN``) into two alleles.

    The input is expected to be a comma-separated string, e.g. ``"10,11"``.

    Rules:

    - If a single value is provided, it is treated as homozygous (``a == b``).
    - If two values are provided, they are returned as-is.
    - If more than two values are provided, returns ``(".", ".")`` (caller can skip).

    Parameters
    ----------
    cn_str : str
        Copy-number string to parse (e.g. ``"10,11"``).

    Returns
    -------
    tuple[str, str]
        Two allele values as strings.
    """
    parts = cn_str.split(",")
    if len(parts) == 2:
        return parts[0], parts[1]
    elif len(parts) == 1:
        return parts[0], parts[0]
    else:
        return ".", "."


@dataclass
class _VCFCalls:
    mutations: list[dict] = field(default_factory=list)
    callable_loci: set[str] = field(default_factory=set)
    report: list[dict] = field(default_factory=list)
    rejections: Counter[str] = field(default_factory=Counter)
    missing_values: Counter[str] = field(default_factory=Counter)
    records_seen: int = 0
    records_rejected: int = 0

    def reject(self, reasons: list[str]) -> None:
        self.records_rejected += 1
        self.rejections.update(reasons)


def _read_vcf(path, *, quality_filter, collect_report):
    validation = validate_vcf(path)
    cn_field = validation.copy_number_field
    if not validation.has_str_annotations or cn_field is None:
        raise ValueError(
            f"VCF '{path}' is missing required STR annotations "
            "(INFO/RU, INFO/REF, and either FORMAT/REPCN or FORMAT/REPLEN). "
            "Run 'strvcf_annotator' on your VCF (including cgpPindel output), "
            "or use native STR output from GangSTR or conSTRain."
        )
    if not validation.has_paired_samples:
        raise ValueError(
            f"VCF '{path}' must contain at least two samples "
            "(normal and tumor) after the FORMAT column."
        )

    loh_config = quality_filter.loh if quality_filter is not None else None
    loh_candidates = []
    filter_by_pass = quality_filter is not None and quality_filter.filter_by_pass
    filter_by_perfect = quality_filter is not None and quality_filter.filter_by_perfect
    check_quality = quality_filter is not None and quality_filter._sample_checks_enabled
    track_callability = collect_report or (
        quality_filter is not None and quality_filter.min_locus_callability > 0
    )
    calls = _VCFCalls()
    sample_name = path.name.replace(".vcf", "")
    caller = "annotated" if validation.caller == "unknown" else validation.caller
    needed_for_repeat_counts = {"missing_GT", f"missing_{cn_field}"}
    allowed_filters = {"PASS"}
    if caller in {"gangstr", "constrain"}:
        allowed_filters.add(".")

    with open_maybe_gzip(path) as vcf:
        for line in vcf:
            if line.startswith("#"):
                continue
            cols = line.split()
            if not cols:
                continue
            if len(cols) < 8:
                calls.records_seen += 1
                calls.reject(["malformed_record"])
                continue

            info = parse_info(cols[7])
            format_keys = cols[8].split(":") if len(cols) > 8 else []
            if loh_config is not None and is_snp_record(
                cols[3], cols[4], info, format_keys, cn_field
            ):
                continue
            calls.records_seen += 1
            locus = f"{cols[0]}_{cols[1]}"
            reasons = []
            if filter_by_pass and cols[6] not in allowed_filters:
                reasons.append("missing_FILTER" if cols[6] == "." else "failed_FILTER")
            if filter_by_perfect and info.get("PERFECT") == "FALSE":
                reasons.append("failed_PERFECT")
            normal = dict(zip(format_keys, cols[9].split(":"))) if len(cols) > 9 else {}
            tumor = dict(zip(format_keys, cols[10].split(":"))) if len(cols) > 10 else {}
            if check_quality or loh_config is not None:
                alleles = [cols[3]]
                if cols[4] != ".":
                    alleles.extend(cols[4].split(","))

            if not check_quality:
                normal_lengths = parse_copy_number(normal.get(cn_field, "."))
                tumor_lengths = parse_copy_number(tumor.get(cn_field, "."))
                phased = all(
                    "|" in sample.get("GT", "") and GENOTYPE.fullmatch(sample["GT"])
                    for sample in (normal, tumor)
                )
                separator = "|" if phased else "/"
                for role, lengths in (("normal", normal_lengths), ("tumor", tumor_lengths)):
                    if not all(length.isnumeric() for length in lengths):
                        reasons.append(f"{role}:unusable_{cn_field}")
                if loh_config is not None:
                    normal_genotype = check_genotype(normal, alleles, cn_field, [])
                    tumor_genotype = check_genotype(tumor, alleles, cn_field, [])
            else:
                normal_genotype, normal_reasons = check_sample_quality(
                    normal, alleles, cn_field, caller, quality_filter
                )
                tumor_genotype, tumor_reasons = check_sample_quality(
                    tumor, alleles, cn_field, caller, quality_filter
                )
                _, normal_sep, normal_lengths = normal_genotype
                _, tumor_sep, tumor_lengths = tumor_genotype
                for role, sample, sample_reasons in (
                    ("normal", normal, normal_reasons),
                    ("tumor", tumor, tumor_reasons),
                ):
                    if filter_by_pass and caller == "gangstr" and "FILTER" in format_keys:
                        if sample.get("FILTER") in {None, "", "."}:
                            sample_reasons.append("missing_FILTER")
                        elif sample["FILTER"] != "PASS":
                            sample_reasons.append("failed_FILTER")
                    reasons.extend(f"{role}:{reason}" for reason in sample_reasons)
                separator = "|" if normal_sep == tumor_sep == "|" else "/"

            rejections = []
            if reasons:
                sample_lengths = {"normal": normal_lengths, "tumor": tumor_lengths}
                for reason in reasons:
                    role, _, code = reason.rpartition(":")
                    if code.startswith("missing_"):
                        calls.missing_values[reason] += 1
                        if code not in needed_for_repeat_counts or sample_lengths[role] is not None:
                            continue
                    rejections.append(reason)

            candidate_lengths = (
                potential_loh_lengths(normal_genotype, tumor_genotype)
                if loh_config is not None
                else None
            )
            if collect_report:
                report_row = {
                    "sample": sample_name,
                    "tmp_id": locus,
                    "caller": caller,
                    "eligible": not rejections,
                    "reasons": ";".join(reasons),
                }
                if loh_config is not None:
                    report_row["loh"] = None
                if candidate_lengths is not None:
                    candidate = loh_candidate_evidence(
                        cols[0], cols[1], candidate_lengths, info, normal, tumor,
                        normal_genotype, alleles,
                    )
                    loh_candidates.append(candidate)
                    report_row["loh"] = candidate.report
                calls.report.append(report_row)
            if rejections:
                calls.reject(rejections)
                continue
            if track_callability:
                calls.callable_loci.add(locus)

            if sorted(normal_lengths) == sorted(tumor_lengths):
                continue
            n_a, n_b = map(str, normal_lengths)
            t_a, t_b = map(str, tumor_lengths)
            mutation = {
                "sample": sample_name,
                "tmp_id": locus,
                "tumor_allele_a": t_a,
                "tumor_allele_b": t_b,
                "normal_allele_a": n_a,
                "normal_allele_b": n_b,
                "end": info.get("END", ""),
                "period": info.get("PERIOD", ""),
                "ref": info.get("REF", ""),
                "motif": normalize_motif(info.get("RU", "")),
                "genotype_separator": separator,
            }
            if loh_config is not None:
                mutation["potential_loh"] = candidate_lengths is not None
            calls.mutations.append(mutation)
    if loh_candidates:
        add_nearby_snp_evidence(
            path, loh_candidates, cn_field, loh_config.snp_window_bp, filter_by_pass
        )
    return calls


def _fraction(count: int, total: int) -> float | None:
    return count / total if total else None


def _finalize_calls(outcomes, quality_filter, collect_report):
    callable_pairs = Counter()
    rejections = Counter()
    missing_values = Counter()
    mutations = []
    report_rows = []
    skipped_files = []
    total_pairs = 0
    records_seen = 0
    records_rejected = 0
    for result, error in outcomes:
        if error is not None:
            logger.warning("%s", error)
            if collect_report:
                skipped_files.append(error)
            continue
        callable_pairs.update(result.callable_loci)
        mutations.extend(result.mutations)
        total_pairs += 1
        if collect_report:
            rejections.update(result.rejections)
            missing_values.update(result.missing_values)
            report_rows.extend(result.report)
            records_seen += result.records_seen
            records_rejected += result.records_rejected

    cutoff = quality_filter.min_locus_callability if quality_filter is not None else 0
    retained = mutations
    callability_summary = None
    if cutoff > 0:
        passing_loci = {
            locus for locus, count in callable_pairs.items() if count / total_pairs >= cutoff
        }
        retained = [row for row in mutations if row["tmp_id"] in passing_loci]
        removed = len(mutations) - len(retained)
        callability_summary = {
            "minimum": cutoff,
            "eligible_loci": len(callable_pairs),
            "rejected_loci": len(callable_pairs) - len(passing_loci),
            "eligible_mutation_records": len(mutations),
            "rejected_mutation_records": removed,
            "rejected_mutation_fraction": _fraction(removed, len(mutations)),
        }

    if not collect_report:
        return retained, None

    loh_totals = {"candidates": 0, "counted": 0}
    for row in report_rows:
        count = callable_pairs[row["tmp_id"]]
        callability = count / total_pairs
        locus_pass = callability >= cutoff
        if row["eligible"] and not locus_pass:
            reason = "low_locus_callability"
            row["reasons"] = f'{row["reasons"]};{reason}' if row["reasons"] else reason
        row.update(
            callable_pairs=count,
            total_pairs=total_pairs,
            callability=callability,
            locus_pass=locus_pass,
        )
        loh = row.get("loh")
        if loh is not None:
            loh["counted_in_matrix"] = row["eligible"] and locus_pass
            loh_totals["candidates"] += 1
            loh_totals["counted"] += int(loh["counted_in_matrix"])

    unchanged = records_seen - records_rejected - len(mutations)
    report = {
        "summary": {
            "paired_vcfs": total_pairs,
            "records_seen": records_seen,
            "records_rejected": records_rejected,
            "records_rejected_fraction": _fraction(records_rejected, records_seen),
            "rejection_reasons": {
                reason: {"count": count, "fraction": _fraction(count, records_seen)}
                for reason, count in sorted(rejections.items())
            },
            "missing_values": {
                reason: {"count": count, "fraction": _fraction(count, records_seen)}
                for reason, count in sorted(missing_values.items())
            },
            "eligible_unchanged_records": unchanged,
            "eligible_unchanged_fraction": _fraction(unchanged, records_seen),
            "retained_mutation_records": len(retained),
            "retained_mutation_fraction": _fraction(len(retained), records_seen),
            "locus_callability": callability_summary,
            "skipped_files": skipped_files,
        },
        "records": report_rows,
    }
    if quality_filter is not None and quality_filter.loh is not None:
        report["summary"]["potential_loh"] = loh_totals
    return retained, report


def process_vcf_to_rows(
    path: str | Path,
    *,
    quality_filter: QualityFilterConfig | None = None,
    return_quality_report: bool = False,
) -> list[dict] | tuple[list[dict], dict]:
    """Extract tumor–normal STR changes from a single annotated VCF.

    The first two sample columns are normal and tumor, in that order.
    Pass a QualityFilterConfig to apply site, sample, and locus filters.
    By default, extraction only requires usable repeat counts and a change.

    With return_quality_report=True, return (mutation_rows, report).
    The report contains aggregate counts and per-record diagnostics,
    including unchanged calls. Callability is evaluated over this one pair.
    With LOH counting enabled, mutation rows also carry potential_loh flags.
    """
    result = _read_vcf(
        Path(path), quality_filter=quality_filter, collect_report=return_quality_report
    )
    rows, report = _finalize_calls([(result, None)], quality_filter, return_quality_report)
    return (rows, report) if return_quality_report else rows


def _read_vcf_worker(path, **kwargs):
    try:
        return _read_vcf(path, **kwargs), None
    except (OSError, EOFError, ValueError) as exc:
        return None, f"Skipping {path.name} due to error: {exc}"


def parse_vcf_files(
    input_dir: str | Path,
    *,
    n_jobs: int | None = None,
    quality_filter: QualityFilterConfig | None = None,
    return_quality_report: bool = False,
) -> pd.DataFrame | tuple[pd.DataFrame, dict]:
    """Extract tumor–normal STR changes from paired VCFs in a directory.

    Each successfully parsed .vcf or .vcf.gz contributes one pair to the
    callability denominator. Eligible unchanged calls count toward the
    numerator, and absent records contribute only to the denominator.
    Unreadable or invalid files are skipped with a warning.

    Optional filtering is disabled unless a QualityFilterConfig is supplied.
    With return_quality_report=True, return (mutations, report).
    The report contains aggregate counts and per-record diagnostics,
    including eligibility, rejection reasons, and cohort callability.
    With LOH counting enabled, the mutation table includes a potential_loh column.
    Set n_jobs to 1 for sequential processing. The default uses CPU count.
    """
    files = sorted(
        path
        for path in Path(input_dir).iterdir()
        if path.is_file() and path.name.endswith((".vcf", ".vcf.gz"))
    )
    if n_jobs is None:
        n_jobs = os.cpu_count() or 1
    if files and n_jobs < 1:
        raise ValueError("n_jobs must be a positive integer.")

    read_file = partial(
        _read_vcf_worker,
        quality_filter=quality_filter,
        collect_report=return_quality_report,
    )

    if n_jobs == 1 or len(files) <= 1:
        outcomes = map(read_file, files)
        rows, report = _finalize_calls(outcomes, quality_filter, return_quality_report)
    else:
        with ProcessPoolExecutor(max_workers=min(n_jobs, len(files))) as executor:
            outcomes = executor.map(read_file, files)
            rows, report = _finalize_calls(outcomes, quality_filter, return_quality_report)
    mutations = pd.DataFrame(rows, columns=MUTATION_COLUMNS)
    if quality_filter is not None and quality_filter.loh is not None:
        mutations["potential_loh"] = pd.Series(
            (row["potential_loh"] for row in rows), index=mutations.index, dtype=bool
        )
    return (mutations, report) if return_quality_report else mutations


def save_counts_matrix(mutations_data: pd.DataFrame, output_csv: str | Path):
    """
    Save a mutation counts matrix to a CSV file.

    Parameters
    ----------
    mutations_data : pandas.DataFrame
        DataFrame containing mutation count data to be written to disk.
    output_csv : str or pathlib.Path
        Path to the output CSV file.

    Returns
    -------
    None
    """
    mutations_data.to_csv(output_csv, index=False)
