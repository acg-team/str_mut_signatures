from __future__ import annotations

import json
import subprocess
import sys

import pandas as pd
import pytest


GANGSTR_HEADER = """\
##fileformat=VCFv4.2
##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">
##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=REPCN,Number=2,Type=Integer,Description="Called repeat counts">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=Q,Number=1,Type=Float,Description="Genotype quality">
##FORMAT=<ID=ENCLREADS,Number=1,Type=String,Description="Enclosing reads by repeat length">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR
"""


def _record(
    position, *, repeat_count=11, tumor_quality="1", unchanged=False, site_filter="PASS", perfect="TRUE"
):
    normal = "0/0:10,10:25:1:."
    tumor = (
        normal if unchanged else f"0/1:10,{repeat_count}:25:{tumor_quality}:10,10|{repeat_count},10"
    )
    return (
        f"chr1\t{position}\t.\tAAAAAAAAAA\t{'A' * repeat_count}\t.\t{site_filter}"
        f"\tRU=A;REF=10;PERFECT={perfect}"
        f"\tGT:REPCN:DP:Q:ENCLREADS\t{normal}\t{tumor}\n"
    )


@pytest.fixture
def quality_vcf_dir(tmp_path):
    vcf_dir = tmp_path / "vcfs"
    vcf_dir.mkdir()
    (vcf_dir / "one.vcf").write_text(
        GANGSTR_HEADER
        + _record(100)
        + _record(101, repeat_count=12, tumor_quality=".")
        + _record(102, unchanged=True),
        encoding="utf-8",
    )
    (vcf_dir / "two.vcf").write_text(
        GANGSTR_HEADER + _record(101, repeat_count=12) + _record(102, unchanged=True),
        encoding="utf-8",
    )
    return vcf_dir


def _run_build_command(vcf_dir, *options):
    return subprocess.run(
        [
            sys.executable,
            "-m",
            "str_mut_signatures.cli",
            "build_mutation_matrix",
            "--vcf-dir",
            str(vcf_dir),
            "--change",
            "--n-jobs",
            "1",
            *options,
        ],
        capture_output=True,
        text=True,
        timeout=30,
    )


def _build_matrix(vcf_dir, tmp_path, *, configuration=None):
    matrix_path = tmp_path / "counts.tsv"
    report_path = tmp_path / "quality.json"
    config_argument = []
    if configuration is not None:
        config_path = tmp_path / "config.json"
        config_path.write_text(json.dumps(configuration), encoding="utf-8")
        config_argument = ["--quality-config", str(config_path)]
    result = _run_build_command(
        vcf_dir,
        "--out-matrix",
        str(matrix_path),
        "--quality-report",
        str(report_path),
        *config_argument,
    )
    return result, matrix_path, report_path


def _read_report(report_path):
    report = json.loads(report_path.read_text(encoding="utf-8"))
    records = {(row["sample"], row["tmp_id"]): row for row in report["records"]}
    return report["summary"], records


def test_matrix_quality_config_reports_missing_metrics(quality_vcf_dir, tmp_path):
    result, matrix_path, report_path = _build_matrix(
        quality_vcf_dir, tmp_path, configuration={"preset": "default"}
    )
    assert result.returncode == 0, result.stderr
    assert "STR extraction summary" not in result.stderr
    matrix = pd.read_csv(matrix_path, sep="\t", index_col=0)
    assert matrix.loc["one", "+1"] == 1
    assert matrix.loc["one", "+2"] == 1
    assert matrix.loc["two", "+2"] == 1

    summary, records = _read_report(report_path)
    assert summary["paired_vcfs"] == 2
    assert summary["records_seen"] == 5
    assert summary["records_rejected"] == 0
    assert summary["records_rejected_fraction"] == 0.0
    assert summary["rejection_reasons"] == {}
    assert summary["missing_values"] == {"tumor:missing_Q": {"count": 1, "fraction": 0.2}}
    assert summary["eligible_unchanged_records"] == 2
    assert summary["retained_mutation_records"] == 3
    assert summary["locus_callability"]["rejected_loci"] == 0
    accepted = records["one", "chr1_101"]
    assert accepted["eligible"] is True
    assert accepted["reasons"] == "tumor:missing_Q"
    assert accepted["callable_pairs"] == 2
    assert accepted["total_pairs"] == 2
    assert accepted["callability"] == 1.0
    assert accepted["locus_pass"] is True
    assert records["one", "chr1_102"]["eligible"] is True


def test_matrix_reports_low_callability_when_no_mutations_remain(quality_vcf_dir, tmp_path):
    (quality_vcf_dir / "two.vcf").write_text(
        GANGSTR_HEADER
        + _record(101, repeat_count=12, tumor_quality="0.94")
        + _record(102, unchanged=True),
        encoding="utf-8",
    )
    result, matrix_path, report_path = _build_matrix(
        quality_vcf_dir, tmp_path, configuration={"preset": "default", "min_locus_callability": 0.6}
    )
    assert result.returncode == 1, result.stderr
    assert "No mutations parsed" in result.stderr
    assert not matrix_path.exists()

    summary, records = _read_report(report_path)
    assert summary["retained_mutation_records"] == 0
    assert summary["rejection_reasons"] == {"tumor:low_Q": {"count": 1, "fraction": 0.2}}
    assert summary["missing_values"] == {"tumor:missing_Q": {"count": 1, "fraction": 0.2}}
    assert summary["locus_callability"] == {
        "minimum": 0.6,
        "eligible_loci": 3,
        "rejected_loci": 2,
        "eligible_mutation_records": 2,
        "rejected_mutation_records": 2,
        "rejected_mutation_fraction": 1.0,
    }
    rejected = records["one", "chr1_100"]
    assert rejected["eligible"] is True
    assert rejected["locus_pass"] is False
    assert rejected["reasons"] == "low_locus_callability"
    missing_quality = records["one", "chr1_101"]
    assert missing_quality["eligible"] is True
    assert missing_quality["locus_pass"] is False
    assert missing_quality["reasons"] == "tumor:missing_Q;low_locus_callability"
    low_quality = records["two", "chr1_101"]
    assert low_quality["eligible"] is False
    assert low_quality["reasons"] == "tumor:low_Q"


def test_build_matrix_can_disable_a_caller_preset_metric(quality_vcf_dir, tmp_path):
    (quality_vcf_dir / "two.vcf").write_text(
        GANGSTR_HEADER
        + _record(101, repeat_count=12, tumor_quality="0.94")
        + _record(102, unchanged=True),
        encoding="utf-8",
    )
    result, matrix_path, report_path = _build_matrix(
        quality_vcf_dir,
        tmp_path,
        configuration={
            "preset": "GangSTR", "min_locus_callability": 0.6, "min_q": None, "min_het_balance": 0.5
        },
    )
    assert result.returncode == 0, result.stderr
    matrix = pd.read_csv(matrix_path, sep="\t", index_col=0)
    assert matrix.to_dict() == {"+2": {"one": 1, "two": 1}}

    summary, records = _read_report(report_path)
    assert summary["missing_values"] == {}
    assert summary["rejection_reasons"] == {}
    accepted = records["one", "chr1_101"]
    assert accepted["eligible"] is True
    assert accepted["locus_pass"] is True
    assert accepted["reasons"] == ""


@pytest.mark.parametrize("configuration", [None, {}], ids=["omitted", "empty"])
def test_build_matrix_without_filter_settings_does_not_apply_filters(
    quality_vcf_dir, tmp_path, configuration
):
    with (quality_vcf_dir / "one.vcf").open("a", encoding="utf-8") as vcf:
        vcf.write(_record(103, site_filter="LowQual", perfect="FALSE"))

    result, matrix_path, report_path = _build_matrix(
        quality_vcf_dir, tmp_path, configuration=configuration
    )
    assert result.returncode == 0, result.stderr
    assert "STR extraction summary" not in result.stderr
    matrix = pd.read_csv(matrix_path, sep="\t", index_col=0)
    assert matrix.to_dict() == {"+1": {"one": 2, "two": 0}, "+2": {"one": 1, "two": 1}}

    summary, records = _read_report(report_path)
    assert summary["records_rejected"] == 0
    assert summary["missing_values"] == {}
    assert summary["locus_callability"] is None
    assert summary["retained_mutation_records"] == 4
    assert records["one", "chr1_101"]["eligible"] is True
    assert records["one", "chr1_103"]["eligible"] is True


def test_build_matrix_rejects_unknown_preset(quality_vcf_dir, tmp_path):
    result, matrix_path, _ = _build_matrix(
        quality_vcf_dir, tmp_path, configuration={"preset": "not-a-caller"}
    )
    assert result.returncode == 1
    assert "preset" in result.stderr.lower()
    assert "not-a-caller" in result.stderr
    assert not matrix_path.exists()


@pytest.mark.parametrize("loh_enabled, feature", [(False, "-1"), (True, "LOH")])
def test_matrix_uses_loh_feature_only_when_configured(quality_vcf_dir, tmp_path, loh_enabled, feature):
    with (quality_vcf_dir / "one.vcf").open("a", encoding="utf-8") as vcf:
        vcf.write(
            "chr1\t104\t.\tAAAAAAAAAA\tAAAAAAAAAAA\t.\tLowQual\tRU=A;REF=10"
            "\tGT:REPCN:DP:Q:ENCLREADS\t0/1:10,11:30:1:10,12|11,8\t0/0:10,10:30:1:10,21|11,2\n"
        )

    configuration = {"loh": {}} if loh_enabled else {}
    result, matrix_path, report_path = _build_matrix(
        quality_vcf_dir, tmp_path, configuration=configuration
    )
    assert result.returncode == 0, result.stderr
    matrix = pd.read_csv(matrix_path, sep="\t", index_col=0)
    assert matrix.to_dict() == {
        "+1": {"one": 1, "two": 0},
        "+2": {"one": 1, "two": 1},
        feature: {"one": 1, "two": 0},
    }

    summary, records = _read_report(report_path)
    assert summary["locus_callability"] is None
    assert records["one", "chr1_104"]["eligible"] is True
    candidate = records["one", "chr1_104"].get("loh")
    if loh_enabled:
        assert summary["potential_loh"] == {"candidates": 1, "counted": 1}
        assert candidate["retained_length"] == 10
        assert candidate["disappearing_length"] == 11
        assert candidate["retained_matches_reference"] is True
        assert candidate["counted_in_matrix"] is True
        assert candidate["normal"]["disappearing_enclosing_fraction"] == pytest.approx(8 / 20)
        assert candidate["tumor"]["disappearing_enclosing_fraction"] == pytest.approx(2 / 23)
    else:
        assert candidate is None


@pytest.mark.parametrize("conflicting_output", ["--out-matrix", "--quality-report"])
def test_matrix_output_paths_cannot_overwrite_quality_config(
    quality_vcf_dir, tmp_path, conflicting_output
):
    config_path = tmp_path / "config.json"
    config_path.write_text("{}\n", encoding="utf-8")
    output_paths = {
        "--out-matrix": tmp_path / "counts.tsv",
        "--quality-report": tmp_path / "quality.json",
    }
    output_paths[conflicting_output] = config_path

    result = _run_build_command(
        quality_vcf_dir,
        "--quality-config",
        str(config_path),
        "--out-matrix",
        str(output_paths["--out-matrix"]),
        "--quality-report",
        str(output_paths["--quality-report"]),
    )

    assert result.returncode == 1, result.stderr
    assert "--quality-config must use a different path" in result.stderr
    assert config_path.read_text(encoding="utf-8") == "{}\n"
