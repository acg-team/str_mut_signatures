from __future__ import annotations

import hashlib
from collections.abc import Sequence
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from str_mut_signatures import (
    LOHConfig,
    QualityFilterConfig,
    build_mutation_matrix,
    filter_mutation_matrix,
    load_nmf_result,
    parse_vcf_files,
    plot_exposures,
    plot_pca_samples,
    plot_signatures,
    process_vcf_to_rows,
    project_onto_signatures,
    run_nmf,
    save_nmf_result,
)

# ----------------------------------------------------------------------
# Helpers: hash manifest of everything under a root directory
# ----------------------------------------------------------------------


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def build_hash_manifest(root: str | Path) -> str:
    """
    Walk `root` recursively, and build a stable text manifest:

        <relative_path>\t<sha256>

    sorted by path, one per line.

    Skips dynamic files like metadata.json.
    """
    root = Path(root)
    entries: list[tuple[str, str]] = []

    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue

        # Skip dynamic metadata with timestamps
        if path.name == "metadata.json":
            continue

        rel = path.relative_to(root).as_posix()
        h = sha256_file(path)
        entries.append((rel, h))

    lines = [f"{rel}\t{h}" for rel, h in entries]
    return "\n".join(lines) + ("\n" if lines else "")


# ----------------------------------------------------------------------
# Core pipeline helper
# ----------------------------------------------------------------------


def to_figures(obj):
    """
    Normalize various possible return types from plotting functions to
    a flat list of matplotlib Figures.

    Accepts:
      - Figure
      - Axes (uses .figure)
      - sequence of Figures/Axes
    """
    if isinstance(obj, Figure):
        return [obj]
    if isinstance(obj, Axes):
        return [obj.figure]
    if isinstance(obj, Sequence):
        figs = []
        for x in obj:
            if isinstance(x, Figure):
                figs.append(x)
            elif isinstance(x, Axes):
                figs.append(x.figure)
        return figs
    # fallback: anything with savefig()
    if hasattr(obj, "savefig"):
        return [obj]
    return []


def run_full_pipeline(vcf_dir: str, output_dir: str) -> Path:
    """
    Run the full end-to-end pipeline ...
    (docstring unchanged)
    """
    pipeline_dir = Path(output_dir) / "integration_pipeline"
    pipeline_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # 1) Parse all VCF files into mutations dataframe
    # ------------------------------------------------------------------
    site_filters = QualityFilterConfig(filter_by_pass=True, filter_by_perfect=True)
    mutations = parse_vcf_files(vcf_dir, n_jobs=1, quality_filter=site_filters)
    assert isinstance(mutations, pd.DataFrame)
    assert not mutations.empty

    (pipeline_dir / "mutations.tsv").parent.mkdir(parents=True, exist_ok=True)
    mutations.to_csv(pipeline_dir / "mutations.tsv", sep="\t")

    # ------------------------------------------------------------------
    # 2) Build mutation matrix (samples x features)
    # ------------------------------------------------------------------
    matrix = build_mutation_matrix(
        mutations,
        ru_length=True,
        ru=None,
        ref_length=True,
        change=True,
    )
    assert isinstance(matrix, pd.DataFrame)
    assert not matrix.empty

    matrix.to_csv(pipeline_dir / "matrix_raw.tsv", sep="\t")

    # ------------------------------------------------------------------
    # 3) Filter matrix with all filter methods
    # ------------------------------------------------------------------
    matrix_manual, summary_manual = filter_mutation_matrix(
        matrix,
        feature_method="manual",
        min_feature_total=1,
        min_samples_with_feature=1,
        min_sample_total=1,
    )
    assert not matrix_manual.empty
    assert summary_manual.feature_threshold_used == 1
    matrix_manual.to_csv(pipeline_dir / "matrix_manual.tsv", sep="\t")

    matrix_elbow, summary_elbow = filter_mutation_matrix(
        matrix,
        feature_method="elbow",
        min_samples_with_feature=1,
        min_sample_total=1,
    )
    assert isinstance(matrix_elbow, pd.DataFrame)
    matrix_elbow.to_csv(pipeline_dir / "matrix_elbow.tsv", sep="\t")

    matrix_pct, summary_pct = filter_mutation_matrix(
        matrix,
        feature_method="percentile",
        feature_percentile=0.5,
        min_samples_with_feature=1,
        min_sample_total=1,
    )
    assert isinstance(matrix_pct, pd.DataFrame)
    matrix_pct.to_csv(pipeline_dir / "matrix_percentile.tsv", sep="\t")

    nmf_input = matrix_manual
    assert nmf_input.shape[0] >= 2
    assert nmf_input.shape[1] >= 2

    # ------------------------------------------------------------------
    # 4) Run NMF on filtered matrix
    # ------------------------------------------------------------------
    nmf_res = run_nmf(nmf_input, n_signatures=2, random_state=0)

    assert nmf_res.signatures.shape[1] == 2
    assert nmf_res.exposures.shape[1] == 2
    assert list(nmf_res.signatures.index) == list(nmf_input.columns)
    assert list(nmf_res.exposures.index) == list(nmf_input.index)

    nmf_res.signatures.to_csv(pipeline_dir / "nmf_signatures.tsv", sep="\t")
    nmf_res.exposures.to_csv(pipeline_dir / "nmf_exposures.tsv", sep="\t")

    # ------------------------------------------------------------------
    # 5) Plot signatures, exposures, PCA  (UPDATED)
    # ------------------------------------------------------------------
    sig_obj = plot_signatures(nmf_res, top_n=10)
    exp_obj = plot_exposures(nmf_res, max_samples_per_fig=200)
    coords, var_ratio, pca_obj = plot_pca_samples(nmf_res, title="PCA of exposures")

    # Basic PCA checks unchanged
    assert coords.shape[1] == 2
    assert len(var_ratio) == 2
    coords.to_csv(pipeline_dir / "pca_coords.tsv", sep="\t")
    pd.Series(var_ratio, index=[f"PC{i + 1}" for i in range(len(var_ratio))]).to_csv(
        pipeline_dir / "pca_explained_variance.tsv",
        sep="\t",
    )

    # Normalize to lists of Figures
    sig_figs = to_figures(sig_obj)
    exp_figs = to_figures(exp_obj["absolute"])
    pca_figs = to_figures(pca_obj)

    # Save only the first figure of each type for the integration test
    if sig_figs:
        sig_figs[0].savefig(pipeline_dir / "plot_signatures.png", dpi=150)
    if not exp_figs:
        raise AssertionError("plot_exposures did not return any figures")

    # Save all exposure figures
    if len(exp_figs) == 1:
        # keep old filename for backward compatibility
        exp_figs[0].savefig(pipeline_dir / "plot_exposures.png", dpi=150)
    else:
        for i, f in enumerate(exp_figs, start=1):
            f.savefig(pipeline_dir / f"plot_exposures_{i}.png", dpi=150)

    if pca_figs:
        pca_figs[0].savefig(pipeline_dir / "plot_pca.png", dpi=150)

    # Close all figures to avoid leaking resources
    for fig in sig_figs + exp_figs + pca_figs:
        plt.close(fig)

    # ------------------------------------------------------------------
    # 6) Save & reload NMF result (standard format)
    # ------------------------------------------------------------------
    outdir = Path(output_dir) / "integration_nmf"
    save_nmf_result(nmf_res, outdir)

    assert (outdir / "signatures.tsv").is_file()
    assert (outdir / "exposures.tsv").is_file()
    assert (outdir / "metadata.json").is_file()

    nmf_loaded = load_nmf_result(outdir)

    assert nmf_loaded.signatures.shape == nmf_res.signatures.shape
    assert nmf_loaded.exposures.shape == nmf_res.exposures.shape
    assert list(nmf_loaded.signatures.index) == list(nmf_res.signatures.index)
    assert list(nmf_loaded.exposures.index) == list(nmf_res.exposures.index)

    # ------------------------------------------------------------------
    # 7) Project a *new* VCF onto learned signatures
    # ------------------------------------------------------------------
    vcf_files = sorted(Path(vcf_dir).glob("*.vcf*"))
    assert vcf_files, f"No VCF files found in {vcf_dir}"
    first_vcf = vcf_files[0]

    rows = process_vcf_to_rows(first_vcf, quality_filter=site_filters)
    new_mut_df = pd.DataFrame(rows)
    assert isinstance(new_mut_df, pd.DataFrame)
    assert not new_mut_df.empty

    new_mut_df.to_csv(pipeline_dir / "new_mutations_single_vcf.tsv", sep="\t")

    new_matrix = build_mutation_matrix(
        new_mut_df,
        ru_length=True,
        ru=None,
        ref_length=True,
        change=True,
    )
    assert isinstance(new_matrix, pd.DataFrame)
    assert not new_matrix.empty

    new_matrix.to_csv(pipeline_dir / "new_matrix_single_vcf.tsv", sep="\t")

    exposures_new = project_onto_signatures(
        new_matrix=new_matrix,
        signatures=nmf_loaded.signatures,
        method="nnls",
    )

    assert list(exposures_new.columns) == list(nmf_loaded.signatures.columns)
    assert exposures_new.shape[0] == new_matrix.shape[0]
    assert np.all(exposures_new.to_numpy() >= -1e-10)

    exposures_new.to_csv(pipeline_dir / "new_exposures_single_vcf.tsv", sep="\t")

    return pipeline_dir


@pytest.mark.integration
def test_potential_loh_matrix_uses_quality_gates_and_reports_nearby_snps(tmp_path):
    (tmp_path / "pair.vcf").write_text(
        """\
##fileformat=VCFv4.2
##FILTER=<ID=LowQual,Description="Failed record filter">
##INFO=<ID=RU,Number=1,Type=String,Description="Repeat motif">
##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=REPCN,Number=2,Type=Integer,Description="Called repeat counts">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR
"""
        "chr1\t990\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:17,18\t0/0:35,0\n"
        "chr1\t1000\t.\tAAAAAAAAAA\tAAAAAAAAAAA\t.\tPASS\tRU=A;REF=10"
        "\tGT:REPCN:DP:AD\t0/1:10,11:35:18,17\t0/0:10,10:35:34,1\n"
        "chr1\t1005\t.\tC\tT\t.\tPASS\t.\tGT:AD\t0/1:17,17\t0/1:17,17\n"
        "chr1\t1010\t.\tG\tA\t.\tPASS\t.\tGT:AD\t0/1:17,17\t0/1:.\n"
        "chr1\t1030\t.\tT\tC\t.\tPASS\t.\tGT:AD\t0/1:17,17\t0/1:17,17\n"
        "chr1\t2000\t.\tAAAAAAAAAA\tAAAAAAAAAAAA\t.\tPASS\tRU=A;REF=10"
        "\tGT:REPCN:DP:AD\t0/0:10,10:35:35,0\t0/1:10,12:35:18,17\n"
        "chr1\t3000\t.\tAAAAAAAAAA\tAAAAAAAAAAA\t.\tLowQual\tRU=A;REF=10"
        "\tGT:REPCN:DP:AD\t0/1:10,11:35:18,17\t0/0:10,10:35:34,1\n",
        encoding="utf-8",
    )

    config = QualityFilterConfig.defaults(loh=LOHConfig(snp_window_bp=20))
    mutations, report = parse_vcf_files(
        tmp_path, n_jobs=1, quality_filter=config, return_quality_report=True
    )
    pd.testing.assert_frame_equal(mutations, parse_vcf_files(tmp_path, n_jobs=1, quality_filter=config))
    assert set(mutations["tmp_id"]) == {"chr1_1000", "chr1_2000"}
    matrix = build_mutation_matrix(mutations, ru_length=False, ref_length=False, change=True)
    assert matrix.to_dict() == {"+2": {"pair": 1}, "LOH": {"pair": 1}}

    assert report["summary"]["potential_loh"] == {"candidates": 2, "counted": 1}
    records = {row["tmp_id"]: row for row in report["records"]}
    accepted = records["chr1_1000"]["loh"]
    assert accepted["counted_in_matrix"] is True
    snps = accepted["nearby_snps"]
    assert snps["normal_heterozygous_count"] == 3
    assert snps["usable_count"] == 2
    assert snps["median_tumor_minor_allele_fraction"] == 0.25
    nearby = {snp["pos"]: snp for snp in snps["records"]}
    assert nearby[990]["tumor_minor_allele_fraction"] == 0.0
    assert nearby[1005]["tumor_minor_allele_fraction"] == 0.5
    assert nearby[990]["tumor_disappearing_haplotype_fraction"] is None
    assert 1030 not in nearby

    rejected = records["chr1_3000"]
    assert rejected["eligible"] is False
    assert rejected["reasons"] == "failed_FILTER"
    assert rejected["loh"]["counted_in_matrix"] is False


class TestFullPipelineIntegration:
    @pytest.mark.integration
    def test_full_pipeline_core(self, vcf_dir: str, output_dir: str):
        """
        Full functional integration test that must pass on all Python versions.
        Runs the entire pipeline and checks core invariants, but does NOT
        enforce exact file hashes.
        """
        pipeline_dir = run_full_pipeline(vcf_dir, output_dir)
        # Sanity: some key files exist
        assert (pipeline_dir / "mutations.tsv").is_file()
        assert (pipeline_dir / "matrix_raw.tsv").is_file()
        assert (pipeline_dir / "nmf_signatures.tsv").is_file()
        assert (pipeline_dir / "nmf_exposures.tsv").is_file()

    @pytest.mark.integration
    def test_full_pipeline_with_quality_filters(self, tmp_path: Path):
        header = (
            "##fileformat=VCFv4.2\n"
            "##source=GangSTR\n"
            '##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">\n'
            '##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=REPCN,Number=2,Type=Integer,Description="Allele repeat counts">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
            '##FORMAT=<ID=Q,Number=1,Type=Float,Description="GangSTR quality">\n'
            '##FORMAT=<ID=ENCLREADS,Number=1,Type=String,Description="Enclosing reads">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR\n"
        )

        def record(position, tumor_length, *, normal_depth=30, tumor_q="0.95", reads=(15, 15)):
            normal = f"0/0:10,10:{normal_depth}:0.95:."
            if tumor_length == 10:
                alt = "."
                tumor = "0/0:10,10:30:0.95:."
            else:
                alt = "A" * tumor_length
                tumor = f"0/1:10,{tumor_length}:30:{tumor_q}:10,{reads[0]}|{tumor_length},{reads[1]}"
            return (
                f"chr1\t{position}\t.\tAAAAAAAAAA\t{alt}\t.\t.\tRU=A;REF=10"
                f"\tGT:REPCN:DP:Q:ENCLREADS\t{normal}\t{tumor}\n"
            )

        vcf_dir = tmp_path / "cohort"
        vcf_dir.mkdir()
        cohort = {
            "pair_a": [record(100, 11), record(200, 14, tumor_q="."), record(300, 13, tumor_q=".")],
            "pair_b": [record(100, 15, normal_depth=24), record(200, 12), record(210, 12)],
            "pair_c": [record(100, 10), record(200, 10), record(210, 10)],
            "pair_d": [record(100, 16, reads=(27, 3))],
            "pair_e": [],
            "pair_f": [],
        }
        for sample, records in cohort.items():
            (vcf_dir / f"{sample}.vcf").write_text(header + "".join(records))

        quality_filter = QualityFilterConfig.defaults()
        mutations, report = parse_vcf_files(
            vcf_dir, n_jobs=1, quality_filter=quality_filter, return_quality_report=True
        )
        assert set(zip(mutations["sample"], mutations["tmp_id"])) == {
            ("pair_a", "chr1_100"),
            ("pair_a", "chr1_200"),
            ("pair_b", "chr1_200"),
            ("pair_b", "chr1_210"),
        }
        assert report["summary"]["missing_values"] == {"tumor:missing_Q": {"count": 2, "fraction": 0.2}}

        calls = {(row["sample"], row["tmp_id"]): row for row in report["records"]}
        unchanged = calls["pair_c", "chr1_100"]
        assert unchanged["eligible"] and unchanged["locus_pass"]
        assert unchanged["callable_pairs"] == 2
        assert unchanged["total_pairs"] == 6
        missing_quality = calls["pair_a", "chr1_200"]
        assert missing_quality["eligible"] and missing_quality["locus_pass"]
        assert missing_quality["callable_pairs"] == 3
        assert missing_quality["reasons"] == "tumor:missing_Q"
        for key, reason in (
            (("pair_b", "chr1_100"), "normal:low_DP"),
            (("pair_d", "chr1_100"), "tumor:low_het_balance"),
        ):
            rejected = calls[key]
            assert not rejected["eligible"]
            assert rejected["locus_pass"]
            assert rejected["reasons"] == reason
        rare = calls["pair_a", "chr1_300"]
        assert rare["eligible"] and not rare["locus_pass"]
        assert rare["callable_pairs"] == 1
        assert rare["reasons"] == "tumor:missing_Q;low_locus_callability"

        matrix = build_mutation_matrix(mutations)
        assert matrix.to_dict() == {
            "LEN1_10_+1": {"pair_a": 1, "pair_b": 0},
            "LEN1_10_+2": {"pair_a": 0, "pair_b": 2},
            "LEN1_10_+4": {"pair_a": 1, "pair_b": 0},
        }
        filtered, _ = filter_mutation_matrix(
            matrix,
            feature_method="manual",
            min_feature_total=1,
            min_samples_with_feature=1,
            min_sample_total=1,
        )
        pd.testing.assert_frame_equal(filtered, matrix)

        fitted = run_nmf(filtered, n_signatures=2, random_state=0)
        outdir = tmp_path / "nmf"
        save_nmf_result(fitted, outdir)
        loaded = load_nmf_result(outdir)
        assert loaded.signatures.shape == (3, 2)
        assert loaded.exposures.shape == (2, 2)
        assert list(loaded.signatures.index) == list(matrix.columns)
        assert list(loaded.exposures.index) == list(matrix.index)

        new_vcf = tmp_path / "incoming.vcf"
        new_vcf.write_text(header + record(100, 11) + record(200, 12) + record(300, 14, tumor_q="."))
        new_rows = process_vcf_to_rows(new_vcf, quality_filter=quality_filter)
        new_matrix = build_mutation_matrix(pd.DataFrame(new_rows))
        assert new_matrix.to_dict() == {
            "LEN1_10_+1": {"incoming": 1},
            "LEN1_10_+2": {"incoming": 1},
            "LEN1_10_+4": {"incoming": 1},
        }
        exposure = project_onto_signatures(new_matrix, loaded.signatures, method="nnls")
        assert exposure.index.tolist() == ["incoming"]
        assert exposure.columns.tolist() == loaded.signatures.columns.tolist()
        np.testing.assert_allclose(
            exposure.to_numpy() @ loaded.signatures.to_numpy().T, new_matrix.to_numpy(), atol=1e-6
        )

    # @pytest.mark.integration
    # @pytest.mark.skipif(
    #     sys.version_info < (3, 9),
    #     reason="NMF numerical differences on Python <3.9 change snapshot hashes",
    # )
    # def test_full_pipeline_snapshot(self, vcf_dir: str, output_dir: str, data_dir: str):
    #     """
    #     Snapshot/hash test: compare the manifest of all files under
    #     the pipeline directory to a stored golden file.

    #     This is only enforced on Python >= 3.9, where NMF numerics
    #     are stable enough for exact hash comparison.
    #     """
    #     pipeline_dir = run_full_pipeline(vcf_dir, output_dir)
    #     manifest = build_hash_manifest(pipeline_dir)

    #     gold_path = (
    #         Path(data_dir) / "test_full_pipeline_from_vcf_to_projection_and_snapshot.txt"
    #     )

    #     # If it's somehow missing, bootstrap it once
    #     if not gold_path.exists():
    #         gold_path.write_text(manifest)
    #         pytest.skip(f"Bootstrapped golden manifest at {gold_path}")

    #     expected = gold_path.read_text()
    #     assert manifest == expected
