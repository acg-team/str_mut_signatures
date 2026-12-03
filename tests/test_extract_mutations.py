from __future__ import annotations

import gzip
import hashlib
import textwrap
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest

from str_mut_signatures import LOHConfig, QualityFilterConfig
from str_mut_signatures.extract_tally.extract_mutations import (
    parse_copy_number,
    parse_info,
    parse_vcf_files,
    process_vcf_to_rows,
)


GANGSTR_FORMAT = "GT:REPCN:DP:Q:ENCLREADS"
GANGSTR_NORMAL = "0/0:10,10:25:0.95:."
GANGSTR_TUMOR = "0/1:10,11:25:0.95:10,17|11,3|12,5"
CONSTRAIN_FORMAT = "GT:FT:CN:DP:FREQS:REPLEN"
CONSTRAIN_NORMAL = "0/0:PASS:2:25:.:10,10"
ANNOTATED_FORMAT = "GT:AD:DP:REPCN"
ANNOTATED_NORMAL = "0/0:25,0:25:10,10"
PINDEL_FORMAT = "GT:FD:FC:REPCN"
PINDEL_NORMAL = "0/0:25:0:10,10"
SITE_FILTERS = QualityFilterConfig(filter_by_pass=True, filter_by_perfect=True)
PAIR_QUALITY = QualityFilterConfig.defaults()
LOH_ONLY = QualityFilterConfig(loh=LOHConfig())


def file_hash(path: str) -> str:
    """Calculate MD5 hash of a file."""
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()

class TestHelpers:
    def test_parse_info_basic(self):
        info = parse_info("RU=A;REF=10;SOMETHING=foo")
        assert info["RU"] == "A"
        assert info["REF"] == "10"
        assert info["SOMETHING"] == "foo"

    def test_parse_info_handles_missing_equals(self):
        info = parse_info("FLAG;RU=A")
        # 'FLAG' should be ignored; RU parsed correctly
        assert "FLAG" not in info
        assert info["RU"] == "A"

    def test_parse_copy_number_two_values(self):
        a, b = parse_copy_number("10,11")
        assert a == "10"
        assert b == "11"

    def test_parse_copy_number_single_value(self):
        a, b = parse_copy_number("7")
        assert a == "7"
        assert b == "7"  # homozygous assumption

    def test_parse_copy_number_more_than_two_values(self):
        a, b = parse_copy_number("5,6,7")
        assert a == "."
        assert b == "."


class TestProcessVCFToRows:
    # ---------- helpers ----------

    def write_vcf(self, output_dir: str, name: str, content: str) -> Path:
        path = Path(output_dir) / name
        path.write_text(textwrap.dedent(content).lstrip("\n"))
        return path

    def write_vcf_gz(self, output_dir: str, name: str, content: str) -> Path:
        path = Path(output_dir) / name
        with gzip.open(path, "wt") as fh:
            fh.write(textwrap.dedent(content).lstrip("\n"))
        return path

    # ---------- core behaviour ----------

    def test_process_vcf_basic_phased(self, output_dir: str, capsys):
        """
        Single STR-annotated variant, FILTER=PASS, numeric REPCN.
        Should produce exactly one row with expected fields and phased GT info.
        """
        vcf_content = """
        ##fileformat=VCFv4.3
        ##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">
        ##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=REPCN,Number=R,Type=Integer,Description="Per-allele repeat copy number">
        #CHROM POS ID REF ALT QUAL FILTER INFO                         FORMAT        NORMAL         TUMOR
        chr1  100 .  A   T   .    PASS RU=A;REF=10;PERFECT=TRUE      GT:REPCN      0|0:10,10      0|1:10,11
        """
        path = self.write_vcf(output_dir, "one_variant.vcf", vcf_content)

        rows = process_vcf_to_rows(path)
        assert len(rows) == 1
        row = rows[0]

        # sample name from file base name
        assert row["sample"] == "one_variant"

        assert row["tmp_id"] == "chr1_100"
        assert row["normal_allele_a"] == "10"
        assert row["normal_allele_b"] == "10"
        assert row["tumor_allele_a"] == "10"
        assert row["tumor_allele_b"] == "11"
        assert row["motif"] == "A"
        assert row["ref"] == "10"
        assert row["genotype_separator"] == "|"  # phased

    def test_filter_by_pass_flag(self, output_dir: str):
        """
        When filter_by_pass=True, only FILTER=PASS variants should be kept.
        When filter_by_pass=False, both are kept (if other checks pass).
        """
        vcf_content = """
        ##fileformat=VCFv4.3
        ##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">
        ##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=REPCN,Number=R,Type=Integer,Description="Per-allele repeat copy number">
        #CHROM POS ID REF ALT QUAL FILTER   INFO                         FORMAT        NORMAL        TUMOR
        chr1  100 .  A   T   .    PASS     RU=A;REF=10;PERFECT=TRUE     GT:REPCN      0/0:10,10     0/1:10,11
        chr1  200 .  A   T   .    LowQual  RU=A;REF=12;PERFECT=TRUE     GT:REPCN      0/0:12,12     0/1:12,13
        """
        path = self.write_vcf(output_dir, "filter_pass.vcf", vcf_content)

        # strict: only FILTER=PASS
        rows_pass = process_vcf_to_rows(path, quality_filter=SITE_FILTERS)
        assert len(rows_pass) == 1
        assert rows_pass[0]["tmp_id"] == "chr1_100"

        # relaxed: ignore FILTER field
        rows_all = process_vcf_to_rows(
            path, quality_filter=replace(SITE_FILTERS, filter_by_pass=False)
        )
        assert len(rows_all) == 2
        tmp_ids = {r["tmp_id"] for r in rows_all}
        assert tmp_ids == {"chr1_100", "chr1_200"}

    def test_filter_by_perfect_flag(self, output_dir: str):
        """
        When filter_by_perfect=True, variants with PERFECT=FALSE should be dropped.
        """
        vcf_content = """
        ##fileformat=VCFv4.3
        ##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">
        ##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">
        ##INFO=<ID=PERFECT,Number=1,Type=String,Description="perfect flag">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=REPCN,Number=R,Type=Integer,Description="Per-allele repeat copy number">
        #CHROM POS ID REF ALT QUAL FILTER INFO                              FORMAT        NORMAL        TUMOR
        chr1  100 .  A   T   .    PASS RU=A;REF=10;PERFECT=TRUE            GT:REPCN      0/0:10,10     0/1:10,11
        chr1  200 .  A   T   .    PASS RU=A;REF=12;PERFECT=FALSE           GT:REPCN      0/0:12,12     0/1:12,13
        chr1  300 .  A   T   .    PASS RU=A;REF=14                         GT:REPCN      0/0:14,14     0/1:14,15
        """
        path = self.write_vcf(output_dir, "filter_perfect.vcf", vcf_content)

        # strict PERFECT filter: drop PERFECT=FALSE; line without PERFECT is kept
        rows_strict = process_vcf_to_rows(path, quality_filter=SITE_FILTERS)
        tmp_ids_strict = {r["tmp_id"] for r in rows_strict}
        assert tmp_ids_strict == {"chr1_100", "chr1_300"}

        # relaxed PERFECT filter: keep all
        rows_relaxed = process_vcf_to_rows(
            path, quality_filter=replace(SITE_FILTERS, filter_by_perfect=False)
        )
        tmp_ids_relaxed = {r["tmp_id"] for r in rows_relaxed}
        assert tmp_ids_relaxed == {"chr1_100", "chr1_200", "chr1_300"}

    def test_non_numeric_repcn_is_skipped(self, output_dir: str):
        """
        If any allele REPCN is non-numeric, the variant should be skipped.
        """
        vcf_content = """
        ##fileformat=VCFv4.3
        ##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">
        ##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=REPCN,Number=R,Type=Integer,Description="Per-allele repeat copy number">
        #CHROM POS ID REF ALT QUAL FILTER INFO                         FORMAT        NORMAL          TUMOR
        chr1  100 .  A   T   .    PASS RU=A;REF=10;PERFECT=TRUE      GT:REPCN      0/0:10,10       0/1:10,11
        chr1  200 .  A   T   .    PASS RU=A;REF=12;PERFECT=TRUE      GT:REPCN      0/0:12,NA       0/1:12,13
        """
        path = self.write_vcf(output_dir, "non_numeric.vcf", vcf_content)

        rows = process_vcf_to_rows(path)

        # Only the first variant should be kept
        assert len(rows) == 1
        assert rows[0]["tmp_id"] == "chr1_100"

    def test_invalid_vcf_missing_str_annotations_raises(self, output_dir: str):
        """
        VCF without RU/REF/REPCN should cause process_vcf_to_rows to raise,
        because validate_vcf fails has_str_annotations.
        """
        vcf_content = """
        ##fileformat=VCFv4.3
        ##INFO=<ID=SOMEOTHER,Number=1,Type=String,Description="Not RU/REF">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM POS ID REF ALT QUAL FILTER INFO   FORMAT  NORMAL  TUMOR
        chr1  300 .  A   T   .    PASS .        GT      0/0     0/1
        """
        path = self.write_vcf(output_dir, "missing_str.vcf", vcf_content)

        with pytest.raises(ValueError) as excinfo:
            process_vcf_to_rows(path)

        msg = str(excinfo.value)
        assert "missing required STR annotations" in msg
        assert "'strvcf_annotator'" in msg
        assert "cgpPindel" in msg

    def test_invalid_vcf_single_sample_raises(self, output_dir: str):
        """
        VCF with only one sample should cause process_vcf_to_rows to raise,
        because validate_vcf has_paired_samples is False.
        """
        vcf_content = """
        ##fileformat=VCFv4.3
        ##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">
        ##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=REPCN,Number=R,Type=Integer,Description="Per-allele repeat copy number">
        #CHROM POS ID REF ALT QUAL FILTER INFO                         FORMAT        ONLYSAMPLE
        chr1  400 .  A   T   .    PASS RU=A;REF=10;PERFECT=TRUE      GT:REPCN      0|1:10,11
        """
        path = self.write_vcf(output_dir, "single_sample.vcf", vcf_content)

        with pytest.raises(ValueError) as excinfo:
            process_vcf_to_rows(path)

        msg = str(excinfo.value)
        assert "must contain at least two samples" in msg


class TestParseVCFFiles:
    def test_parse_vcf_files_on_real_vcf_dir(
        self,
        vcf_dir: str,
        output_dir: str,
    ):
        """
        Integration test on real VCFs:

        - Run parse_vcf_files on vcf_dir.
        - Check basic schema / content.
        - Save to a deterministic TSV.
        - Compare SHA256 hash to a known expected value.
        """
        df = parse_vcf_files(vcf_dir, n_jobs=1, quality_filter=SITE_FILTERS)

        # --- basic content checks ---
        expected_cols = {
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
        }
        assert expected_cols.issubset(df.columns)

        assert len(df) > 0

        unique_seps = set(df["genotype_separator"].unique())
        assert unique_seps.issubset({"|", "/"})

        # --- write and hash output ---
        out_path = Path(output_dir) / "mutation_information.tsv"
        # be explicit to make hash stable
        df.to_csv(out_path, sep="\t", index=False)

        actual_hash = file_hash(out_path)

        EXPECTED_SHA256 = "8dcd3da9641eac63d2f76640bc0b0a8c"

        # Temporary assertion so test fails clearly until you plug in hash
        assert (
            actual_hash == EXPECTED_SHA256
        ), f"SHA256 mismatch for {out_path}: {actual_hash} != {EXPECTED_SHA256}"


class TestConSTRainVCFs:
    """
    Integration tests on single real VCFs from conSTRain.
    """
    def test_constrain_vcf_single(
        self,
        data_dir: str,
        tmp_path: Path,
    ):
        """
        This specifically checks that support for FORMAT/REPLEN works
        end-to-end and that variants are parsed correctly.
        """
        vcf_path = Path(data_dir) / "constrain_example.vcf.gz"
        assert vcf_path.exists(), f"Missing test file: {vcf_path}"

        rows = process_vcf_to_rows(vcf_path)

        # Basic checks
        assert len(rows) > 0, "Expected at least one parsed variant from conSTRain VCF"

        df = pd.DataFrame(rows)
        expected_cols = {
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
        }
        assert expected_cols.issubset(df.columns)

        # All alleles should be numeric strings
        for col in ["tumor_allele_a", "tumor_allele_b", "normal_allele_a", "normal_allele_b"]:
            assert df[col].map(str.isnumeric).all(), f"Non-numeric values in {col} for conSTRain VCF"

        unique_seps = set(df["genotype_separator"].unique())
        assert unique_seps.issubset({"|", "/"})

        # RU/REF must not be empty
        assert (df["motif"] != "").all()
        assert (df["ref"] != "").all()

        # Hash regression for this single file
        out_path = tmp_path / "constrain_mutations.tsv"
        df.to_csv(out_path, sep="\t", index=False)

        actual_hash = file_hash(out_path)
        EXPECTED_MD5 = "0903e4cc10aac5bc58068efc67692ed8"
        assert actual_hash == EXPECTED_MD5


def _write_quality_vcf(path, fields, records, source=None):
    header = [
        "##fileformat=VCFv4.2",
        '##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">',
        '##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">',
    ]
    if source:
        header.append(f"##source={source}")
    for key in fields.split(":"):
        header.append(f'##FORMAT=<ID={key},Number=1,Type=String,Description="{key}">')
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR")
    lines = "\n".join([*header, *records]) + "\n"
    if path.suffix == ".gz":
        with gzip.open(path, "wt") as stream:
            stream.write(lines)
    else:
        path.write_text(lines)


def _quality_record(
    pos,
    normal=GANGSTR_NORMAL,
    tumor=GANGSTR_TUMOR,
    *,
    fields=GANGSTR_FORMAT,
    alt="AAAAAAAAAAA",
    site_filter=".",
    perfect="TRUE",
):
    return "\t".join(
        [
            "chr1", str(pos), ".", "AAAAAAAAAA", alt, ".", site_filter,
            f"RU=A;REF=10;PERFECT={perfect}", fields, normal, tumor,
        ]
    )


@pytest.mark.parametrize(
    ("normal", "tumor", "retained"),
    [
        ("0/1:10,11", "0/0:10,10", 10),
        ("0/1:10,11", "1/1:11,11", 11),
        ("1|0:11,10", "1|1:11,11", 11),
        ("0/1:10,11", "2/2:12,12", None),
        ("0/1:10,11", "0/2:10,12", None),
        ("0/1:10,11", "1/2:11,11", None),
        ("0/0:10,10", "1/1:11,11", None),
        ("0/1:10,11", "1:11", None),
        ("0/1:10,11", "./1:11,11", None),
        ("0/1:10,11", "3/3:11,11", None),
        ("./1:10,11", "1/1:11,11", None),
    ],
)
def test_potential_loh_requires_complete_matching_diploid_calls(tmp_path, normal, tumor, retained):
    path = tmp_path / "sample.vcf"
    _write_quality_vcf(
        path,
        GANGSTR_FORMAT,
        [_quality_record(100, normal, tumor, alt="AAAAAAAAAAA,AAAAAAAAAAAA")],
    )
    rows, report = process_vcf_to_rows(
        path, quality_filter=LOH_ONLY, return_quality_report=True
    )

    assert len(rows) == 1
    assert rows[0]["potential_loh"] is (retained is not None)
    event = report["records"][0]["loh"]
    if retained is None:
        assert event is None
    else:
        assert event["retained_length"] == retained
        assert event["disappearing_length"] == (11 if retained == 10 else 10)
        assert event["retained_matches_reference"] is (retained == 10)
        assert event["counted_in_matrix"] is True
        assert event["nearby_snps"]["usable_count"] == 0


@pytest.mark.parametrize(
    ("histogram", "total", "retained", "lost", "fraction"),
    [
        ("10,20|11,2|12,8", 30, 20, 2, 2 / 22),
        ("10,30", 30, 30, 0, 0.0),
        ("12,30", 30, 0, 0, None),
        ("NULL", 0, 0, 0, None),
        (".", None, None, None, None),
        ("10,invalid", None, None, None, None),
    ],
)
def test_loh_enclosing_reads_distinguish_observed_zero_and_missing(
    tmp_path, histogram, total, retained, lost, fraction
):
    path = tmp_path / "sample.vcf"
    _write_quality_vcf(
        path,
        GANGSTR_FORMAT,
        [
            _quality_record(
                100, "0/1:10,11:30:1:10,12|11,15", f"0/0:10,10:32:1:{histogram}"
            )
        ],
    )
    _, report = process_vcf_to_rows(path, quality_filter=LOH_ONLY, return_quality_report=True)
    event = report["records"][0]["loh"]
    assert event["normal"]["disappearing_enclosing_reads"] == 15
    assert event["normal"]["disappearing_enclosing_fraction"] == pytest.approx(15 / 27)
    assert event["tumor"] == {
        "dp": 32,
        "enclosing_reads_total": total,
        "retained_enclosing_reads": retained,
        "disappearing_enclosing_reads": lost,
        "disappearing_enclosing_fraction": fraction,
    }


def test_loh_snp_window_and_phase_link(tmp_path):
    path = tmp_path / "mixed.vcf.gz"
    fields = GANGSTR_FORMAT + ":PS"
    str_call = _quality_record(
        100,
        "1|0:11,10:30:1:10,12|11,15:42",
        "0|0:10,10:30:1:10,30:42",
        fields=fields,
    ).replace("REF=10;", "REF=10;END=104;")
    ordinary_str_call = _quality_record(
        150,
        "0/1:10,11:30:1:10,15|11,15:.",
        "2/0:12,10:30:1:10,15|12,15:.",
        fields=fields,
        alt="AAAAAAAAAAA,AAAAAAAAAAAA",
    )

    def snp(pos, gt, ad, phase, *, chrom="chr1", site_filter="PASS", alt="T"):
        return (
            f"{chrom}\t{pos}\t.\tC\t{alt}\t.\t{site_filter}\t.\tGT:AD:PS\t"
            f"{gt}:.:{phase}\t0/1:{ad}:."
        )

    _write_quality_vcf(
        path,
        fields + ":AD",
        [
            snp(124, "1|0", "18,2", 42),
            snp(79, "0|1", "2,18", 42),
            str_call,
            snp(80, "0|1", "2,18", 42),
            snp(112, "1/0", "10,10", 42),
            snp(113, "1|0", "8,2", 43),
            snp(114, "1|0", "10,.", 42),
            snp(115, "1|0", "0,0", 42),
            snp(116, "0/0", "10,10", 42),
            snp(117, "1|0", "2,18", 42, alt="A,T"),
            snp(118, "1|0", "2,18", 42, site_filter="LowQual"),
            snp(119, "1|0", "2,18", 42, chrom="chr2"),
            snp(125, "1|0", "2,18", 42),
            ordinary_str_call,
        ],
    )
    config = QualityFilterConfig.defaults(loh=LOHConfig(snp_window_bp=20))
    rows, report = process_vcf_to_rows(path, quality_filter=config, return_quality_report=True)
    assert len(rows) == report["summary"]["records_seen"] == 2
    nearby = report["records"][0]["loh"]["nearby_snps"]
    assert [row["pos"] for row in nearby["records"]] == [80, 112, 113, 114, 115, 124]
    assert nearby["normal_heterozygous_count"] == 6
    assert nearby["usable_count"] == 4
    assert nearby["median_tumor_minor_allele_fraction"] == pytest.approx(0.15)
    assert [
        row["tumor_disappearing_haplotype_fraction"] for row in nearby["records"]
    ] == [0.1, None, None, None, None, 0.1]
    assert nearby["records"][3]["tumor_ad"] is None
    assert nearby["records"][4]["tumor_ad"] == [0, 0]

    loh_only_rows = process_vcf_to_rows(path, quality_filter=LOH_ONLY)
    assert loh_only_rows[1]["genotype_separator"] == "/"
    assert loh_only_rows[1]["potential_loh"] is False


def test_loh_locus_callability_exclusion_stays_in_report(tmp_path):
    loh_record = _quality_record(100, "0/1:10,11:30:1:10,15|11,15", "0/0:10,10:30:1:10,30")
    loh_record = loh_record.replace("REF=10;", "REF=.;")
    _write_quality_vcf(tmp_path / "one.vcf", GANGSTR_FORMAT, [loh_record])
    _write_quality_vcf(tmp_path / "two.vcf", GANGSTR_FORMAT, [])
    config = replace(LOH_ONLY, min_locus_callability=0.75)
    rows, report = parse_vcf_files(
        tmp_path, n_jobs=2, quality_filter=config, return_quality_report=True
    )
    assert rows.empty and rows["potential_loh"].dtype == bool
    assert report["summary"]["potential_loh"] == {"candidates": 1, "counted": 0}
    record = report["records"][0]
    assert record["eligible"] and not record["locus_pass"]
    assert record["reasons"] == "low_locus_callability"
    assert record["loh"]["counted_in_matrix"] is False
    assert record["loh"]["retained_matches_reference"] is None


@pytest.mark.parametrize(
    "config_text",
    ['{"loh": true}', '{"loh": {"unknown": 10}}', '{"loh": {"snp_window_bp": -1}}'],
)
def test_invalid_loh_config_file(tmp_path, config_text):
    path = tmp_path / "quality.json"
    path.write_text(config_text, encoding="utf-8")
    with pytest.raises(ValueError, match="loh|snp_window_bp"):
        QualityFilterConfig.from_file(path)


def test_gangstr_quality_and_record_specific_phasing(tmp_path):
    path = tmp_path / "sample.vcf"
    _write_quality_vcf(
        path,
        GANGSTR_FORMAT,
        [
            _quality_record(1, normal=".", tumor="."),
            _quality_record(2),
            _quality_record(3, normal=GANGSTR_NORMAL.replace("/", "|"), tumor=GANGSTR_TUMOR.replace("/", "|")),
            _quality_record(4, tumor=GANGSTR_TUMOR.replace("/", "|")),
            _quality_record(5, tumor=GANGSTR_NORMAL, alt="."),
        ],
    )
    rows, quality = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)
    report = quality["records"]
    assert [(row["tmp_id"], row["genotype_separator"]) for row in rows] == [
        ("chr1_2", "/"),
        ("chr1_3", "|"),
        ("chr1_4", "/"),
    ]
    assert "normal:missing_GT" in report[0]["reasons"]
    assert "tumor:missing_DP" in report[0]["reasons"]
    assert "tumor:missing_Q" in report[0]["reasons"]
    assert [row["eligible"] for row in report] == [False, True, True, True, True]
    assert report[-1]["callable_pairs"] == 1


@pytest.mark.parametrize(
    ("value", "role", "reason"),
    [
        ("1:11:25:0.95:.", "tumor", "unsupported_ploidy"),
        ("0/1/1:10,11,11:25:0.95:10,17|11,3", "tumor", "unsupported_ploidy"),
        ("0/2:10,11:25:0.95:10,17|11,3", "tumor", "invalid_allele_index"),
        ("-1/1:10,11:25:0.95:10,17|11,3", "tumor", "invalid_GT"),
        ("0/1:11:25:0.95:10,17|11,3", "tumor", "invalid_REPCN"),
        ("0/1:10,.:25:0.95:10,17|11,3", "tumor", "missing_REPCN"),
        ("0/0:10,10:24:0.95:.", "normal", "low_DP"),
        ("0/0:10,10:25:0.94:.", "normal", "low_Q"),
        ("0/1:10,11:25:nan:10,17|11,3", "tumor", "invalid_Q"),
        ("0/1:10,11:25:0.95:10,18|11,bad", "tumor", "invalid_ENCLREADS"),
        ("0/1:10,11:25:0.95:10,17|11,3|11,1", "tumor", "invalid_ENCLREADS"),
        ("0/1:10,11:25:0.95:10,17|12,8", "tumor", "low_ENCLREADS"),
        ("0/1:10,11:25:0.95:12,25", "tumor", "undefined_het_balance"),
        ("0/1:10,11:25:0.95:10,18|11,3", "tumor", "low_het_balance"),
    ],
)
def test_gangstr_rejection_reasons(tmp_path, value, role, reason):
    path = tmp_path / "sample.vcf"
    calls = {"normal": GANGSTR_NORMAL, "tumor": GANGSTR_TUMOR, role: value}
    _write_quality_vcf(path, GANGSTR_FORMAT, [_quality_record(1, **calls)])
    rows, quality = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)
    report = quality["records"]
    assert not rows
    assert not report[0]["eligible"]
    assert f"{role}:{reason}" in report[0]["reasons"].split(";")


@pytest.mark.parametrize(
    ("tumor", "reason"),
    [
        ("0/1:10,11:.:0.95:10,17|11,3", "missing_DP"),
        ("0/1:10,11:25:-1:10,17|11,3", "missing_Q"),
        ("0/1:10,11:25:0.95", "missing_ENCLREADS"),
    ],
)
def test_gangstr_missing_metrics_are_reported_and_retained(tmp_path, tumor, reason):
    path = tmp_path / "sample.vcf"
    _write_quality_vcf(path, GANGSTR_FORMAT, [_quality_record(1, tumor=tumor)])
    rows, report = process_vcf_to_rows(
        path, quality_filter=PAIR_QUALITY, return_quality_report=True
    )

    assert [row["tmp_id"] for row in rows] == ["chr1_1"]
    record = report["records"][0]
    assert record["eligible"] and record["locus_pass"]
    assert record["callable_pairs"] == 1
    assert record["reasons"] == f"tumor:{reason}"
    summary = report["summary"]
    assert summary["records_rejected"] == 0
    assert summary["rejection_reasons"] == {}
    assert summary["missing_values"] == {f"tumor:{reason}": {"count": 1, "fraction": 1.0}}


@pytest.mark.parametrize(
    ("gt", "counts", "reason", "eligible"),
    [
        (".", "10,11", "missing_GT", True),
        (".|1", "10,11", "missing_GT", True),
        ("./2", "10,11", "invalid_allele_index", False),
        ("./1", "11", "missing_GT", False),
        ("./1", "10,.", "missing_REPCN", False),
    ],
)
def test_missing_gt_can_use_two_explicit_repeat_counts(tmp_path, gt, counts, reason, eligible):
    path = tmp_path / "sample.vcf"
    tumor = f"{gt}:{counts}:25:0.95:10,17|11,3"
    _write_quality_vcf(
        path,
        GANGSTR_FORMAT,
        [_quality_record(1, normal=GANGSTR_NORMAL.replace("/", "|"), tumor=tumor)],
    )

    rows, report = process_vcf_to_rows(
        path, quality_filter=PAIR_QUALITY, return_quality_report=True
    )

    record = report["records"][0]
    assert record["eligible"] is eligible
    assert f"tumor:{reason}" in record["reasons"].split(";")
    assert bool(rows) is eligible
    if eligible:
        assert rows[0]["genotype_separator"] == "/"
        assert (rows[0]["tumor_allele_a"], rows[0]["tumor_allele_b"]) == ("10", "11")


@pytest.mark.parametrize("missing_in", ["normal", "tumor"])
def test_missing_gt_is_retained_without_counting_loh(tmp_path, missing_in):
    path = tmp_path / "sample.vcf"
    calls = {
        "normal": "0/1:10,11:25:0.95:10,20|11,5",
        "tumor": "0/0:10,10:25:0.95:10,25",
    }
    calls[missing_in] = ".:" + calls[missing_in].split(":", 1)[1]
    _write_quality_vcf(path, GANGSTR_FORMAT, [_quality_record(1, **calls)])
    config = replace(PAIR_QUALITY, loh=LOHConfig())

    rows, report = process_vcf_to_rows(path, quality_filter=config, return_quality_report=True)

    assert len(rows) == 1
    assert rows[0]["potential_loh"] is False
    assert report["records"][0]["loh"] is None
    assert report["records"][0]["reasons"] == f"{missing_in}:missing_GT"


def test_gangstr_record_filters_and_missing_fields_can_be_configured(tmp_path):
    path = tmp_path / "sample.vcf"
    fields = "GT:REPCN:DP"
    _write_quality_vcf(
        path,
        fields,
        [_quality_record(1, "0/0:10,10:25", "0/1:10,11:25", fields=fields, site_filter="LowQual", perfect="FALSE")],
        source="GangSTR",
    )
    rows, quality = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)
    report = quality["records"]
    assert not rows
    assert set(report[0]["reasons"].split(";")) == {
        "normal:missing_Q",
        "tumor:missing_Q",
        "tumor:missing_ENCLREADS",
        "failed_FILTER",
        "failed_PERFECT",
    }
    config = QualityFilterConfig.defaults(
        filter_by_pass=False,
        filter_by_perfect=False,
        min_q=None,
        min_enclosing_reads=None,
        min_het_balance=None,
    )
    assert len(process_vcf_to_rows(path, quality_filter=config)) == 1


@pytest.mark.parametrize(
    ("sample_filter", "reason", "eligible"),
    [("LowQ", "failed_FILTER", False), (".", "missing_FILTER", True)],
)
def test_gangstr_sample_filter(tmp_path, sample_filter, reason, eligible):
    path = tmp_path / "sample.vcf"
    fields = GANGSTR_FORMAT + ":FILTER"
    _write_quality_vcf(
        path,
        fields,
        [_quality_record(1, GANGSTR_NORMAL + ":PASS", f"{GANGSTR_TUMOR}:{sample_filter}", fields=fields)],
    )
    rows, quality = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)
    report = quality["records"]
    assert bool(rows) is eligible
    assert report[0]["eligible"] is eligible
    assert report[0]["reasons"] == f"tumor:{reason}"
    config = replace(PAIR_QUALITY, filter_by_pass=False)
    assert len(process_vcf_to_rows(path, quality_filter=config)) == 1


def test_constrain_quality_uses_native_ft_and_frequencies(tmp_path):
    path = tmp_path / "sample.vcf"
    fields = CONSTRAIN_FORMAT
    _write_quality_vcf(
        path,
        fields,
        [
            _quality_record(1, "0/0:PASS:2:25:.:10,10", "0/1:PASS:2:25:10,17|11,3:10,11", fields=fields),
            _quality_record(2, "0/0:AMBGT:2:25:.:10,10", "0/1:.:2:24:10,19|11,3:10,11", fields=fields),
            _quality_record(3, "0/0:PASS:2:25:.:10,10", "0/1:PASS:2:25:.:10,11", fields=fields),
            _quality_record(4, CONSTRAIN_NORMAL, "0/1:.:2:25:10,17|11,3:10,11", fields=fields),
        ],
    )
    rows, quality = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)
    report = quality["records"]
    assert [row["tmp_id"] for row in rows] == ["chr1_1", "chr1_3", "chr1_4"]
    assert all(row["caller"] == "constrain" for row in report)
    assert set(report[1]["reasons"].split(";")) == {
        "normal:failed_FT", "tumor:missing_FT", "tumor:low_DP", "tumor:low_het_balance"
    }
    assert report[2]["reasons"] == "tumor:missing_FREQS"
    assert report[3]["reasons"] == "tumor:missing_FT"


def test_annotated_allelic_depth_uses_called_indices_and_optional_gq(tmp_path):
    path = tmp_path / "sample.vcf"
    fields = ANNOTATED_FORMAT
    _write_quality_vcf(
        path,
        fields,
        [
            _quality_record(
                1, "0/0:.:25:10,10", "2/1:90,3,17:110:12,11",
                fields=fields, alt="AAAAAAAAAAA,AAAAAAAAAAAA", site_filter="PASS",
            ),
            _quality_record(
                2, "0/0:.:25:10,10", "2/1:90,3,.:110:12,11",
                fields=fields, alt="AAAAAAAAAAA,AAAAAAAAAAAA", site_filter="PASS",
            ),
            _quality_record(3, "0/0:.:25:10,10", "0/1:17,3:25:10,11", fields=fields),
            _quality_record(
                4, ANNOTATED_NORMAL, "0/1:17,3,5:25:10,11", fields=fields, site_filter="PASS"
            ),
        ],
    )
    rows, quality = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)
    report = quality["records"]
    assert [row["tmp_id"] for row in rows] == ["chr1_1", "chr1_2", "chr1_3"]
    assert report[0]["caller"] == "annotated"
    assert report[1]["reasons"] == "tumor:missing_AD"
    assert report[2]["reasons"] == "missing_FILTER"
    assert report[3]["reasons"] == "tumor:invalid_AD"
    config = QualityFilterConfig.defaults(min_gq=20)
    rows, quality = process_vcf_to_rows(path, quality_filter=config, return_quality_report=True)
    report = quality["records"]
    assert [row["tmp_id"] for row in rows] == ["chr1_1", "chr1_2", "chr1_3"]
    assert report[0]["eligible"]
    assert report[0]["reasons"] == "normal:missing_GQ;tumor:missing_GQ"


def test_annotated_gq_threshold_in_both_samples(tmp_path):
    path = tmp_path / "sample.vcf"
    fields = ANNOTATED_FORMAT + ":GQ"
    tumor = "0/1:20,5:25:10,11"
    _write_quality_vcf(
        path,
        fields,
        [
            _quality_record(
                1, f"{ANNOTATED_NORMAL}:20", f"{tumor}:20", fields=fields, site_filter="PASS"
            ),
            _quality_record(
                2, f"{ANNOTATED_NORMAL}:19", f"{tumor}:20", fields=fields, site_filter="PASS"
            ),
            _quality_record(
                3, f"{ANNOTATED_NORMAL}:20", f"{tumor}:19", fields=fields, site_filter="PASS"
            ),
        ],
    )
    assert len(process_vcf_to_rows(path, quality_filter=PAIR_QUALITY)) == 3

    rows, quality = process_vcf_to_rows(
        path, quality_filter=QualityFilterConfig.defaults(min_gq=20), return_quality_report=True
    )
    assert [row["tmp_id"] for row in rows] == ["chr1_1"]
    assert [row["reasons"] for row in quality["records"]] == ["", "normal:low_GQ", "tumor:low_GQ"]


def test_pindel_fragment_depth_and_support(tmp_path):
    path = tmp_path / "sample.vcf"
    fields = PINDEL_FORMAT
    _write_quality_vcf(
        path,
        fields,
        [
            _quality_record(1, "0/0:40:0:10,10", "0/1:40:6:10,11", fields=fields, site_filter="PASS"),
            _quality_record(2, "0/0:40:0:10,10", "0/1:40:41:10,11", fields=fields, site_filter="PASS"),
            _quality_record(3, "0/0:40:0:10,10", "0/1:.:6:10,11", fields=fields, site_filter="PASS"),
            _quality_record(4, PINDEL_NORMAL, "0/1:40:.:10,11", fields=fields, site_filter="PASS"),
            _quality_record(
                5, PINDEL_NORMAL, "0/2:40:6:10,12",
                fields=fields, alt="AAAAAAAAAAA,AAAAAAAAAAAA", site_filter="PASS",
            ),
        ],
    )
    rows, quality = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)
    report = quality["records"]
    assert [row["tmp_id"] for row in rows] == ["chr1_1", "chr1_3", "chr1_4"]
    assert all(row["caller"] == "pindel" for row in report)
    assert report[1]["reasons"] == "tumor:invalid_FC"
    assert report[2]["reasons"] == "tumor:missing_FD"
    assert report[3]["reasons"] == "tumor:missing_FC"
    assert report[4]["reasons"] == "tumor:unsupported_multiallelic_FC"



@pytest.mark.parametrize(
    ("fields", "normal", "tumor", "missing_reason", "failed_reason"),
    [
        (ANNOTATED_FORMAT, ANNOTATED_NORMAL, "0/1:.,2:25:10,11", "missing_AD", "low_AD"),
        (ANNOTATED_FORMAT, ANNOTATED_NORMAL, "0/1:.,bad:25:10,11", "missing_AD", "invalid_AD"),
        (PINDEL_FORMAT, PINDEL_NORMAL, "0/1:.:2:10,11", "missing_FD", "low_FC"),
    ],
)
def test_missing_support_does_not_mask_known_failures(
    tmp_path, fields, normal, tumor, missing_reason, failed_reason
):
    path = tmp_path / "sample.vcf"
    _write_quality_vcf(
        path,
        fields,
        [_quality_record(1, normal, tumor, fields=fields, site_filter="PASS")],
    )

    rows, report = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)

    assert not rows
    assert report["records"][0]["reasons"] == f"tumor:{missing_reason};tumor:{failed_reason}"
    assert set(report["summary"]["missing_values"]) == {f"tumor:{missing_reason}"}
    assert set(report["summary"]["rejection_reasons"]) == {f"tumor:{failed_reason}"}


def test_pindel_requires_support_for_the_reference_allele(tmp_path):
    path = tmp_path / "sample.vcf"
    row = _quality_record(
        1, PINDEL_NORMAL, "0/1:25:23:10,11", fields=PINDEL_FORMAT, site_filter="PASS"
    )
    _write_quality_vcf(path, PINDEL_FORMAT, [row])

    rows, quality = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)
    report = quality["records"]
    assert not rows
    assert report[0]["reasons"] == "tumor:low_FC;tumor:low_het_balance"

    config = QualityFilterConfig.defaults(min_het_balance=None)
    rows, quality = process_vcf_to_rows(path, quality_filter=config, return_quality_report=True)
    report = quality["records"]
    assert not rows
    assert report[0]["reasons"] == "tumor:low_FC"

    config = QualityFilterConfig.defaults(min_het_balance=None, min_allele_reads=2)
    assert len(process_vcf_to_rows(path, quality_filter=config)) == 1


@pytest.mark.parametrize(
    ("fields", "normal", "tumor", "option", "threshold", "reason"),
    [
        pytest.param(
            GANGSTR_FORMAT, GANGSTR_NORMAL, "0/1:10,11:24:0.95:10,17|11,3",
            "min_dp", 24, "low_DP", id="gangstr-depth",
        ),
        pytest.param(
            GANGSTR_FORMAT, GANGSTR_NORMAL, "0/1:10,11:25:0.94:10,17|11,3",
            "min_q", 0.94, "low_Q", id="gangstr-q",
        ),
        pytest.param(
            GANGSTR_FORMAT, GANGSTR_NORMAL, "0/1:10,11:25:0.95:10,8|11,2",
            "min_enclosing_reads", 2, "low_ENCLREADS", id="gangstr-enclosing-reads",
        ),
        pytest.param(
            GANGSTR_FORMAT, GANGSTR_NORMAL, "0/1:10,11:30:0.95:10,27|11,3",
            "min_het_balance", 0.10, "low_het_balance", id="gangstr-balance",
        ),
        pytest.param(
            CONSTRAIN_FORMAT, CONSTRAIN_NORMAL, "0/1:DPOOR:2:25:10,20|11,5:10,11",
            "require_ft", False, "failed_FT", id="constrain-ft",
        ),
        pytest.param(
            CONSTRAIN_FORMAT, CONSTRAIN_NORMAL, "0/1:PASS:2:24:10,19|11,5:10,11",
            "min_dp", 24, "low_DP", id="constrain-depth",
        ),
        pytest.param(
            CONSTRAIN_FORMAT, CONSTRAIN_NORMAL, "0/1:PASS:2:25:10,8|11,2|12,15:10,11",
            "min_spanning_reads", 2, "low_FREQS", id="constrain-spanning-reads",
        ),
        pytest.param(
            CONSTRAIN_FORMAT, CONSTRAIN_NORMAL, "0/1:PASS:2:30:10,27|11,3:10,11",
            "min_het_balance", 0.10, "low_het_balance", id="constrain-balance",
        ),
        pytest.param(
            ANNOTATED_FORMAT, ANNOTATED_NORMAL, "0/1:19,5:24:10,11",
            "min_dp", 24, "low_DP", id="annotated-depth",
        ),
        pytest.param(
            ANNOTATED_FORMAT, ANNOTATED_NORMAL, "0/1:10,2:25:10,11",
            "min_allele_reads", 2, "low_AD", id="annotated-allele-depth",
        ),
        pytest.param(
            ANNOTATED_FORMAT, ANNOTATED_NORMAL, "0/1:27,3:30:10,11",
            "min_het_balance", 0.10, "low_het_balance", id="annotated-balance",
        ),
        pytest.param(
            PINDEL_FORMAT, PINDEL_NORMAL, "0/1:24:5:10,11",
            "min_fd", 24, "low_FD", id="pindel-fragment-depth",
        ),
        pytest.param(
            PINDEL_FORMAT, PINDEL_NORMAL, "0/1:30:3:10,11",
            "min_het_balance", 0.10, "low_het_balance", id="pindel-balance",
        ),
    ],
)
def test_caller_threshold_overrides(tmp_path, fields, normal, tumor, option, threshold, reason):
    path = tmp_path / "sample.vcf"
    _write_quality_vcf(
        path, fields, [_quality_record(1, normal, tumor, fields=fields, site_filter="PASS")]
    )
    rows, quality = process_vcf_to_rows(path, quality_filter=PAIR_QUALITY, return_quality_report=True)
    report = quality["records"]
    assert not rows
    assert report[0]["reasons"] == f"tumor:{reason}"

    config = QualityFilterConfig.defaults(**{option: threshold})
    rows, quality = process_vcf_to_rows(path, quality_filter=config, return_quality_report=True)
    report = quality["records"]
    assert len(rows) == 1
    assert report[0]["eligible"]
    assert report[0]["reasons"] == ""


@pytest.mark.parametrize(
    ("min_dp", "min_fd", "expected_samples", "rejected_reason"),
    [
        (26, 25, {"pindel"}, "normal:low_DP;tumor:low_DP"),
        (25, 26, {"gangstr", "constrain", "annotated"}, "normal:low_FD;tumor:low_FD"),
    ],
)
def test_dp_and_fd_thresholds_for_mixed_callers(
    tmp_path, min_dp, min_fd, expected_samples, rejected_reason
):
    callers = [
        ("gangstr", GANGSTR_FORMAT, GANGSTR_NORMAL, GANGSTR_TUMOR),
        ("constrain", CONSTRAIN_FORMAT, CONSTRAIN_NORMAL, "0/1:PASS:2:25:10,20|11,5:10,11"),
        ("annotated", ANNOTATED_FORMAT, ANNOTATED_NORMAL, "0/1:20,5:25:10,11"),
        ("pindel", PINDEL_FORMAT, PINDEL_NORMAL, "0/1:25:5:10,11"),
    ]
    for name, fields, normal, tumor in callers:
        _write_quality_vcf(
            tmp_path / f"{name}.vcf",
            fields,
            [_quality_record(1, normal, tumor, fields=fields, site_filter="PASS")],
        )

    config = QualityFilterConfig.defaults(min_dp=min_dp, min_fd=min_fd)
    mutations, report = parse_vcf_files(
        tmp_path, n_jobs=1, quality_filter=config, return_quality_report=True
    )
    assert set(mutations["sample"]) == expected_samples
    assert {record["sample"]: record["reasons"] for record in report["records"]} == {
        name: "" if name in expected_samples else rejected_reason for name, _, _, _ in callers
    }


def test_locus_callability_counts_unchanged_calls_and_unique_pairs(tmp_path):
    _write_quality_vcf(tmp_path / "a.vcf", GANGSTR_FORMAT, [_quality_record(1), _quality_record(1), _quality_record(2), _quality_record(3)])
    unchanged_with_missing_q = GANGSTR_NORMAL.replace(":0.95:", ":.:")
    _write_quality_vcf(
        tmp_path / "b.vcf.gz",
        GANGSTR_FORMAT,
        [_quality_record(2, tumor=unchanged_with_missing_q), _quality_record(3, tumor=".")],
    )
    for sample in "cdef":
        _write_quality_vcf(tmp_path / f"{sample}.vcf", GANGSTR_FORMAT, [])
    (tmp_path / "bad.vcf.gz").write_bytes(b"\x1f\x8b\x08")

    sequential, sequential_report = parse_vcf_files(
        tmp_path, n_jobs=1, quality_filter=PAIR_QUALITY, return_quality_report=True
    )
    parallel, parallel_report = parse_vcf_files(
        tmp_path, n_jobs=2, quality_filter=PAIR_QUALITY, return_quality_report=True
    )
    pd.testing.assert_frame_equal(sequential, parallel)
    assert sequential_report == parallel_report
    assert sequential["tmp_id"].tolist() == ["chr1_2"]
    skipped_files = parallel_report["summary"]["skipped_files"]
    assert len(skipped_files) == 1
    assert "bad.vcf.gz" in skipped_files[0]

    report = {(row["sample"], row["tmp_id"]): row for row in parallel_report["records"]}
    low = report["a", "chr1_1"]
    assert low["eligible"] and not low["locus_pass"]
    assert low["total_pairs"] == 6
    assert low["callable_pairs"] == 1
    assert low["callability"] == pytest.approx(1 / 6)
    assert low["reasons"] == "low_locus_callability"
    unchanged = report["b.gz", "chr1_2"]
    assert unchanged["eligible"] and unchanged["locus_pass"]
    assert unchanged["callable_pairs"] == 2
    assert unchanged["reasons"] == "tumor:missing_Q"
    assert not report["b.gz", "chr1_3"]["eligible"]

    disabled = parse_vcf_files(
        tmp_path,
        n_jobs=1,
        quality_filter=QualityFilterConfig.defaults(min_locus_callability=0),
    )
    assert disabled["tmp_id"].tolist() == ["chr1_1", "chr1_1", "chr1_2", "chr1_3"]
    unfiltered = parse_vcf_files(tmp_path, n_jobs=1)
    pd.testing.assert_frame_equal(unfiltered, disabled)
    (tmp_path / "f.vcf").unlink()
    boundary = parse_vcf_files(tmp_path, n_jobs=1, quality_filter=PAIR_QUALITY)
    pd.testing.assert_frame_equal(boundary, disabled)


def test_empty_vcf_inputs_return_empty_quality_report(tmp_path):
    mutations, report = parse_vcf_files(tmp_path, n_jobs=1, return_quality_report=True)
    assert mutations.empty
    assert report["records"] == []
    assert report["summary"]["paired_vcfs"] == 0
    assert report["summary"]["records_seen"] == 0
    assert report["summary"]["records_rejected_fraction"] is None

    path = tmp_path / "empty.vcf"
    _write_quality_vcf(path, GANGSTR_FORMAT, [])
    rows, report = process_vcf_to_rows(path, return_quality_report=True)
    assert rows == []
    assert report["records"] == []
    assert report["summary"]["paired_vcfs"] == 1
    assert report["summary"]["records_seen"] == 0
    assert report["summary"]["retained_mutation_fraction"] is None


def test_vcf_parsers_apply_no_optional_filters_without_a_config(tmp_path, capsys):
    path = tmp_path / "sample.vcf"
    _write_quality_vcf(
        path,
        GANGSTR_FORMAT,
        [
            _quality_record(1, normal=".:10,10:25:0.95:.", tumor=".:10,11:25:0.95:10,17|11,3"),
            _quality_record(2, tumor="0/1:10,11:25:.:10,17|11,3"),
            _quality_record(3, site_filter="LowQual", perfect="FALSE"),
            _quality_record(4, tumor="0/1:.:25:0.95:10,17|11,3"),
            _quality_record(5, tumor=GANGSTR_NORMAL),
        ],
    )

    assert isinstance(process_vcf_to_rows(path), list)
    assert isinstance(parse_vcf_files(tmp_path, n_jobs=1), pd.DataFrame)
    rows, report = process_vcf_to_rows(path, return_quality_report=True)
    mutations, cohort_report = parse_vcf_files(tmp_path, n_jobs=1, return_quality_report=True)
    pd.testing.assert_frame_equal(mutations, pd.DataFrame(rows))
    assert cohort_report == report

    empty_config = QualityFilterConfig()
    assert process_vcf_to_rows(path, quality_filter=empty_config, return_quality_report=True) == (
        rows, report
    )
    unfiltered_mutations, empty_report = parse_vcf_files(
        tmp_path, n_jobs=1, quality_filter=empty_config, return_quality_report=True
    )
    pd.testing.assert_frame_equal(unfiltered_mutations, mutations)
    assert empty_report == cohort_report

    assert [row["tmp_id"] for row in rows] == ["chr1_1", "chr1_2", "chr1_3"]
    assert rows[0]["genotype_separator"] == "/"
    assert [row["eligible"] for row in report["records"]] == [True, True, True, False, True]

    summary = report["summary"]
    assert summary["records_rejected"] == 1
    assert summary["rejection_reasons"] == {"tumor:unusable_REPCN": {"count": 1, "fraction": 0.2}}
    assert summary["eligible_unchanged_records"] == 1
    assert summary["retained_mutation_records"] == 3
    assert summary["locus_callability"] is None
    captured = capsys.readouterr()
    assert not captured.out and not captured.err


def test_cohort_quality_summary_counts_each_rejected_record_once(tmp_path, capsys):
    missing_q = "0/1:10,11:25:.:10,17|11,3"
    low_depth_and_missing_q = "0/1:10,11:24:.:10,17|11,3"
    _write_quality_vcf(
        tmp_path / "a.vcf",
        GANGSTR_FORMAT,
        [
            _quality_record(1),
            _quality_record(2),
            _quality_record(3, tumor=low_depth_and_missing_q),
            _quality_record(4, site_filter="LowQual", perfect="FALSE"),
        ],
    )
    _write_quality_vcf(
        tmp_path / "b.vcf.gz",
        GANGSTR_FORMAT,
        [_quality_record(1, tumor=GANGSTR_NORMAL), _quality_record(3, tumor=missing_q)],
    )
    _write_quality_vcf(tmp_path / "c.vcf", GANGSTR_FORMAT, [])
    config = QualityFilterConfig.defaults(min_locus_callability=0.50)

    sequential, sequential_report = parse_vcf_files(
        tmp_path, n_jobs=1, quality_filter=config, return_quality_report=True
    )
    parallel, parallel_report = parse_vcf_files(
        tmp_path, n_jobs=2, quality_filter=config, return_quality_report=True
    )

    pd.testing.assert_frame_equal(sequential, parallel)
    assert sequential["tmp_id"].tolist() == ["chr1_1"]
    assert parallel_report == sequential_report
    records = {(row["sample"], row["tmp_id"]): row for row in sequential_report["records"]}
    low_callability = records["b.gz", "chr1_3"]
    assert low_callability["eligible"] and not low_callability["locus_pass"]
    assert low_callability["reasons"] == "tumor:missing_Q;low_locus_callability"
    captured = capsys.readouterr()
    assert not captured.out and not captured.err

    assert sequential_report["summary"] == {
        "paired_vcfs": 3,
        "records_seen": 6,
        "records_rejected": 2,
        "records_rejected_fraction": 1 / 3,
        "rejection_reasons": {
            "failed_FILTER": {"count": 1, "fraction": 1 / 6},
            "failed_PERFECT": {"count": 1, "fraction": 1 / 6},
            "tumor:low_DP": {"count": 1, "fraction": 1 / 6},
        },
        "missing_values": {"tumor:missing_Q": {"count": 2, "fraction": 1 / 3}},
        "eligible_unchanged_records": 1,
        "eligible_unchanged_fraction": 1 / 6,
        "retained_mutation_records": 1,
        "retained_mutation_fraction": 1 / 6,
        "locus_callability": {
            "minimum": 0.5,
            "eligible_loci": 3,
            "rejected_loci": 2,
            "eligible_mutation_records": 3,
            "rejected_mutation_records": 2,
            "rejected_mutation_fraction": 2 / 3,
        },
        "skipped_files": [],
    }


def test_quality_defaults_enable_original_cutoffs():
    assert QualityFilterConfig.defaults() == QualityFilterConfig(
        min_dp=25,
        min_fd=25,
        min_q=0.95,
        min_enclosing_reads=3,
        min_spanning_reads=3,
        min_allele_reads=3,
        min_het_balance=0.15,
        require_ft=True,
        min_locus_callability=0.20,
        filter_by_pass=True,
        filter_by_perfect=True,
        filter_by_sample_quality=True,
    )


@pytest.mark.parametrize(
    ("caller", "callability", "settings"),
    [
        ("GangSTR", 0.20, {"min_dp": 25, "min_q": 0.95, "min_enclosing_reads": 3}),
        ("conSTRain", 0.20, {"min_dp": 25, "min_spanning_reads": 3, "require_ft": True}),
        ("annotated", 0, {"min_dp": 25, "min_allele_reads": 3}),
        ("Mutect2", 0, {"min_dp": 25, "min_allele_reads": 3}),
        ("cgpPindel", 0, {"min_fd": 25, "min_allele_reads": 3}),
        ("pindel", 0, {"min_fd": 25, "min_allele_reads": 3}),
    ],
)
def test_caller_presets_select_relevant_checks(caller, callability, settings):
    assert QualityFilterConfig.for_caller(caller) == QualityFilterConfig(
        **settings,
        min_het_balance=0.15,
        min_locus_callability=callability,
        filter_by_pass=True,
        filter_by_perfect=True,
        filter_by_sample_quality=True,
    )


def test_load_quality_config_with_presets(tmp_path):
    path = tmp_path / "quality.json"
    path.write_text("{}", encoding="utf-8")
    assert QualityFilterConfig.from_file(path) == QualityFilterConfig()

    path.write_text('{"preset": "default", "min_dp": 30, "min_q": null}', encoding="utf-8")
    assert QualityFilterConfig.from_file(path) == replace(PAIR_QUALITY, min_dp=30, min_q=None)

    path.write_text('{"preset": "cgpPindel", "min_fd": 30, "loh": {}}', encoding="utf-8")
    assert QualityFilterConfig.from_file(path) == replace(
        QualityFilterConfig.for_caller("pindel"), min_fd=30, loh=LOHConfig()
    )

    path.write_text('{"preset": "unknown"}', encoding="utf-8")
    with pytest.raises(ValueError, match="unknown"):
        QualityFilterConfig.from_file(path)


def test_explicit_sample_cutoff_filters_with_no_preset(tmp_path):
    path = tmp_path / "sample.vcf"
    _write_quality_vcf(
        path,
        GANGSTR_FORMAT,
        [
            _quality_record(1, tumor="0/1:10,11:25:0.80:10,17|11,3"),
            _quality_record(
                2, tumor="0/1:10,11:24:0.95:10,17|11,3", site_filter="LowQual", perfect="FALSE"
            ),
        ],
    )
    config = QualityFilterConfig(min_q=0.95)
    rows, report = process_vcf_to_rows(path, quality_filter=config, return_quality_report=True)
    assert [row["tmp_id"] for row in rows] == ["chr1_2"]
    assert [record["reasons"] for record in report["records"]] == ["tumor:low_Q", ""]
    assert report["summary"]["locus_callability"] is None

    disabled = replace(config, filter_by_sample_quality=False)
    assert process_vcf_to_rows(path, quality_filter=disabled) == process_vcf_to_rows(path)


@pytest.mark.parametrize(
    "overrides",
    [
        {"min_locus_callability": 1.01},
        {"min_q": float("nan")},
        {"min_dp": 2.5},
        {"min_fd": -1},
        {"min_het_balance": 0.51},
    ],
)
def test_config_rejects_invalid_thresholds(overrides):
    with pytest.raises(ValueError):
        QualityFilterConfig(**overrides)
