==================
str_mut_signatures
==================

.. image:: https://img.shields.io/badge/docs-GitHub%20Pages-blue
   :target: https://acg-team.github.io/str_mut_signatures/

.. image:: https://github.com/acg-team/str_mut_signatures/actions/workflows/ci.yml/badge.svg
   :target: https://github.com/acg-team/str_mut_signatures/actions/workflows/ci.yml
   :alt: Tests

.. image:: https://codecov.io/gh/acg-team/str_mut_signatures/branch/main/graph/badge.svg
   :target: https://codecov.io/gh/acg-team/str_mut_signatures
   :alt: Coverage

STR Mutation Signature Analysis.

Python package for analysis of Short Tandem Repeat (STR) mutation signatures from VCF files.
It extracts somatic STR mutation events from paired tumor–normal VCFs, builds
count matrices, filters them, performs NMF-based signature decomposition, and
projects new samples onto learned STR mutation signatures.

Contents
========

- `Installation`_
- `Quick start`_
- `Command line interface`_
- `Input format`_
- `VCF quality filtering`_
- `Potential loss of heterozygosity`_
- `Matrix construction`_
- `Filtering mutation matrices`_
- `NMF and visualization`_
- `Documentation`_
- `Output`_
- `Contributing`_
- `License`_


Installation
============

From PyPI
---------

The package is available through `PyPI <https://pypi.org/project/str_mut_signatures/>`_. Install with:

.. code-block:: shell

    pip install str_mut_signatures


From source
-----------

.. code-block:: shell

    git clone https://github.com/acg-team/str_mut_signatures
    cd str_mut_signatures
    pip install -e .

Development installation
------------------------

.. code-block:: shell

    pip install -r requirements_dev.txt

Quick start
===========

Basic Python pipeline
---------------------

.. code-block:: python

    import json

    from str_mut_signatures import (
        QualityFilterConfig,
        LOHConfig,
        parse_vcf_files,
        build_mutation_matrix,
        filter_mutation_matrix,
        run_nmf,
        save_nmf_result,
        plot_signatures,
        plot_exposures,
        plot_pca_samples,
    )

    # 1. Extract STR mutations from paired tumor–normal VCFs

    # Select quality filters for GangSTR and enable potential LOH counting.
    # Both quality filtering and LOH counting are optional.
    quality_config = QualityFilterConfig.for_caller(
        "gangstr",
        loh=LOHConfig(),
    )

    mutations, report = parse_vcf_files(
        "data/vcfs/",                  # Directory containing paired VCF files
        quality_filter=quality_config, # Quality filtering and LOH settings
        return_quality_report=True,    # Return detailed quality statistics
        n_jobs=4,                      # Number of parallel processes
    )

    # Save the quality report as a JSON file
    with open("quality_report.json", "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)


    # 2. Build a mutation count matrix (samples x mutation features)

    matrix = build_mutation_matrix(
        mutations,
        ru_length=True,    # Include repeat unit length (e.g. LEN1, LEN2)
        ru="class",        # Include base composition (AT_only, GC_only, mixed)
                           # Use "ru" for the full motif or None to exclude it
        ref_length=True,   # Include the matched normal allele's repeat count
        change=True,       # Include tumor–normal repeat-length change
    )

    # Example mutation feature: LEN2_AT_only_10_+1
    # Repeat unit length = 2 bp, motif contains only A/T,
    # normal allele repeat count = 10, insertion of one repeat unit.

    matrix.to_csv("counts_raw.tsv", sep="\t")


    # 3. Filter the mutation count matrix

    matrix_filt, summary = filter_mutation_matrix(
        matrix,
        feature_method="manual",    # Other methods: "elbow", "percentile"
        min_feature_total=10,       # Minimum total count across all samples
        min_samples_with_feature=3, # Minimum samples containing the feature
        min_sample_total=0,         # Minimum total mutation count per sample
    )

    # Save the filtered matrix
    matrix_filt.to_csv("counts_filtered.tsv", sep="\t")


    # 4. Extract STR mutation signatures using NMF

    nmf_res = run_nmf(
        matrix_filt,
        n_signatures=5,   # Number of signatures to extract
        random_state=11,  # Random seed for reproducible results
        max_clusters=4,   # Maximum number of sample clusters
                          # Set to 1 to disable clustering
    )

    # Access NMF results
    signatures = nmf_res.signatures  # Features x signatures
    exposures = nmf_res.exposures    # Samples x signatures
    groups = nmf_res.groups          # Sample group assignments


    # 5. Visualize the results

    # Plot the 20 most important mutation features for each signature
    fig = plot_signatures(nmf_res, top_n=20)

    # Plot signature contributions for each sample
    figs = plot_exposures(
        nmf_res,
        stacked=True,            # Display exposures as stacked bars
        max_samples_per_fig=40,  # Split large cohorts into multiple figures
    )

    # figs["absolute"]: absolute signature exposures
    # figs["proportion"]: relative signature exposures (sum to 1 per sample)

    # Perform PCA on signature exposures and color samples by their groups
    coords, var_ratio, ax = plot_pca_samples(nmf_res)

    # coords: PCA coordinates for each sample
    # var_ratio: fraction of variance explained by each component
    # ax: matplotlib Axes object


    # 6. Save the NMF results for further analysis or sample projection

    save_nmf_result(nmf_res, "nmf_results")

    # Output files:
    # signatures.tsv - STR mutation signatures
    # exposures.tsv  - signature exposures for each sample
    # groups.tsv     - sample group assignments
    # metadata.json  - NMF parameters and model information

Project new samples
-------------------

To calculate signature exposures for a new cohort, use the same mutation
feature settings as in the original analysis. Use the same quality and LOH
settings when appropriate for the new VCFs.

.. code-block:: python

    from str_mut_signatures import load_nmf_result, project_onto_signatures

    new_mutations = parse_vcf_files(
        "data/new_vcfs/", quality_filter=quality_config, n_jobs=4
    )
    new_matrix = build_mutation_matrix(
        new_mutations,
        ru_length=True,
        ru="class",
        ref_length=True,
        change=True,
    )
    new_matrix.to_csv("new_counts.tsv", sep="\t")

    nmf_loaded = load_nmf_result("nmf_results")
    new_exposures = project_onto_signatures(
        new_matrix=new_matrix,
        signatures=nmf_loaded.signatures,
        method="nnls",
    )
    new_exposures.to_csv("new_exposures.tsv", sep="\t")

Rows in ``new_exposures`` represent samples and columns represent signatures.

Command line interface
======================

The commands below repeat the Python workflow with the same extraction,
matrix filtering, and NMF settings. Use the Python plotting functions to
visualize the results.

1. Create a quality configuration file called ``quality_config.json``:

.. code-block:: json

    {"preset": "gangstr", "loh": {}}

2. Extract STR mutations, build a count matrix, and save a quality report:

.. code-block:: shell

    str_mut_signatures build_mutation_matrix \
        --vcf-dir data/vcfs/ \
        --out-matrix counts_raw.tsv \
        --ru-length \
        --ru class \
        --ref-length \
        --change \
        --n-jobs 4 \
        --quality-config quality_config.json \
        --quality-report quality_report.json

For extraction without quality filtering or LOH counting, omit
``--quality-config`` or use a JSON file containing ``{}``.

3. Filter the mutation count matrix:

.. code-block:: shell

    str_mut_signatures filter \
        --matrix counts_raw.tsv \
        --out-matrix counts_filtered.tsv \
        --feature-method manual \
        --min-feature-total 10 \
        --min-samples-with-feature 3 \
        --min-sample-total 0

4. Extract STR mutation signatures and save the results:

.. code-block:: shell

    str_mut_signatures nmf \
        --matrix counts_filtered.tsv \
        --outdir nmf_results \
        --n-signatures 5 \
        --random-state 11

5. Build a count matrix for new samples and project them onto the signatures:

.. code-block:: shell

    str_mut_signatures build_mutation_matrix \
        --vcf-dir data/new_vcfs/ \
        --out-matrix new_counts.tsv \
        --ru-length \
        --ru class \
        --ref-length \
        --change \
        --n-jobs 4 \
        --quality-config quality_config.json

    str_mut_signatures project \
        --matrix new_counts.tsv \
        --nmf-dir nmf_results \
        --out-exposures new_exposures.tsv

Use a suitable quality configuration for the caller and input type of the new cohort.
For all available CLI parameters, use:

.. code-block:: shell

    str_mut_signatures --help
    str_mut_signatures build_mutation_matrix --help
    str_mut_signatures filter --help
    str_mut_signatures nmf --help
    str_mut_signatures project --help

Input format
============

The package supports paired STR VCFs from:

- `GangSTR <https://github.com/gymreklab/GangSTR>`_
- `conSTRain <https://github.com/acg-team/ConSTRain>`_
- `strvcf_annotator <https://github.com/acg-team/strvcf_annotator/>`__
  (STR-annotated VCFs from standard variant callers).

The first two sample columns after ``FORMAT`` must be in this order:
**normal, tumor**.

The following STR annotations are used:

- ``INFO/RU``: repeat unit (e.g. ``A`` or ``AT``).
- ``INFO/REF``: number of repeat copies in the reference genome. The
  parser checks that the VCF header declares it and saves the value in the
  extracted ``ref`` column.
- ``FORMAT/REPCN``: repeat copy number for each allele (GangSTR and annotated VCFs).
- ``FORMAT/REPLEN``: repeat length in repeat units for each allele (conSTRain).

The parser automatically selects the available repeat copy-number field and
compares the normal and tumor genotypes. For example, ``10/10`` in the normal
and ``10/11`` in the tumor gives a one-copy insertion (``+1``).

If your standard VCFs do not contain STR annotations, use
`strvcf_annotator <https://github.com/acg-team/strvcf_annotator/>`__ to add them.

VCF quality filtering
=====================

Quality filtering is optional and disabled by default. It checks VCF site
status, repeat perfection, and sample quality in both normal and tumor samples.
It can also exclude loci with insufficient genotyping completeness.

Choose a quality preset
-----------------------

.. code-block:: python

    from str_mut_signatures import QualityFilterConfig, parse_vcf_files

    quality_config = QualityFilterConfig.for_caller("gangstr")
    mutations = parse_vcf_files("data/vcfs/", quality_filter=quality_config)

Available presets:

- ``QualityFilterConfig.defaults()``: general quality preset.
- ``QualityFilterConfig.for_caller(name)``: caller-specific preset. Supported
  names are ``gangstr``, ``constrain``, ``mutect2``, ``pindel`` (or ``cgppindel``),
  and ``annotated`` for other STR-annotated VCFs.
- ``QualityFilterConfig()``: no quality filters.

Customize a configuration
-------------------------

Override a preset parameter or define your own filters:

.. code-block:: python

    # GangSTR preset with a higher minimum read depth (FORMAT/DP)
    quality_config = QualityFilterConfig.for_caller("gangstr", min_dp=30)

    # Custom configuration with site status and read depth checks
    quality_config = QualityFilterConfig(filter_by_pass=True, min_dp=30)

    # Disable the read depth check in a preset
    quality_config = QualityFilterConfig.for_caller("gangstr", min_dp=None)

For the CLI, save the settings in a JSON file and pass its path to
``--quality-config``. The following example overrides the GangSTR read depth:

.. code-block:: json

    {"preset": "gangstr", "min_dp": 30}

Use ``{"preset": "default"}`` for the general preset, or ``{}`` to skip
quality filtering. Explicit settings override preset values. The same JSON
file can be loaded in Python with ``QualityFilterConfig.from_file(path)``.

All filter parameters and corresponding VCF fields are described in the
``QualityFilterConfig`` class documentation. To view them or inspect the
settings of a preset in Python:

.. code-block:: python

    help(QualityFilterConfig)
    print(QualityFilterConfig.for_caller("gangstr"))

Locus callability
-----------------

The ``min_locus_callability`` parameter sets the minimum fraction of
successfully parsed tumor–normal pairs with an eligible call at a given locus.
Both mutated and unchanged STR genotypes contribute to this fraction.

For example, if a locus has 10 mutated calls, 70 unchanged eligible calls,
and 20 missing or rejected calls across 100 pairs, its callability is 80%.
It passes a threshold of 0.80.

.. code-block:: python

    quality_config = QualityFilterConfig.for_caller(
        "gangstr", min_locus_callability=0.80
    )

For variant-only VCFs, missing records do not indicate poor genotyping.
Set ``min_locus_callability=0`` to disable this filter. The ``annotated``,
``mutect2``, and ``pindel`` presets already leave it disabled.

Quality reports
---------------

Quality reports are available with or without filtering. Set
``return_quality_report=True`` in ``parse_vcf_files()`` to return the mutations
and a report dictionary:

.. code-block:: python

    mutations, report = parse_vcf_files(
        "data/vcfs/",
        quality_filter=quality_config,
        return_quality_report=True,
    )
    print(report["summary"])
    print(report["summary"]["missing_values"])

The report contains a ``summary`` with filtering counts, fractions, and missing
quality values, and ``records`` with the results for individual VCF records.
Missing quality metrics are reported but do not automatically exclude a call
with usable repeat counts. Present values that fail an enabled check or are
invalid cause rejection.

To save a report in the CLI, add ``--quality-report quality_report.json`` to
``build_mutation_matrix``. See the complete `Command line interface`_ example.

Potential loss of heterozygosity
================================

LOH counting is optional and disabled by default. A potential LOH event is
identified when a heterozygous normal STR genotype becomes homozygous for
one of its original repeat lengths in the tumor.

For example:

.. list-table::
   :header-rows: 1

   * - Normal
     - Tumor
     - Standard counting
     - LOH counting enabled
   * - 8/14
     - 8/8
     - -6
     - LOH
   * - 8/14
     - 14/14
     - +6
     - LOH
   * - 8/14
     - 8/13
     - -1
     - -1

Eligible LOH candidates contribute one count to the separate ``LOH`` column
instead of a repeat-length change. These are potential LOH events, not
confirmed LOH: the same genotype pattern can result from a repeat-length
mutation or a genotyping error.

Enable LOH counting by passing ``LOHConfig`` to the ``loh`` parameter of
``QualityFilterConfig``:

.. code-block:: python

    from str_mut_signatures import LOHConfig, QualityFilterConfig, parse_vcf_files

    quality_config = QualityFilterConfig.for_caller(
        "gangstr", loh=LOHConfig(snp_window_bp=100_000)
    )
    mutations, report = parse_vcf_files(
        "data/vcfs/",
        quality_filter=quality_config,
        return_quality_report=True,
    )
    print(report["summary"]["potential_loh"])

The quality report includes LOH candidates, whether they were counted,
enclosing-read support, and nearby SNP evidence when available. The
``retained_matches_reference`` field records whether the retained allele's
repeat count equals ``INFO/REF`` when a reference count is available.
``snp_window_bp`` controls the search distance on each side of the STR for
SNPs in the same paired VCF (100 kb by default).

For LOH counting without quality filtering, use
``QualityFilterConfig(loh=LOHConfig())``. To view the available LOH parameters,
use ``help(LOHConfig)`` or see the `API documentation <https://acg-team.github.io/str_mut_signatures/>`_.

For the CLI, add a ``loh`` object to the quality configuration JSON file:

.. code-block:: json

    {"preset": "gangstr", "loh": {"snp_window_bp": 100000}}

Use ``{"loh": {}}`` for LOH counting alone. Pass the file to
``--quality-config`` and use ``--quality-report`` to save the evidence.

Matrix construction
===================

``build_mutation_matrix()`` returns a count matrix with samples as rows and
STR mutation features as columns. Feature components can be selected
independently:

- ``ru_length``: include repeat-unit length in base pairs.
- ``ru``: use ``"ru"`` for the full motif, ``"class"`` for its base composition
  (``AT_only``, ``GC_only``, or ``mixed``), or ``None`` to omit motif content.
- ``ref_length``: include the matched normal allele's repeat count from
  ``FORMAT/REPCN`` or ``FORMAT/REPLEN``.
- ``change``: include the tumor–normal change in repeat copies.

.. code-block:: python

    # Motif length, base class, normal allele repeat count and change
    matrix = build_mutation_matrix(
        mutations, ru_length=True, ru="class", ref_length=True, change=True
    )
    # Example feature: LEN2_AT_only_15_+1

    # Full motif, normal allele repeat count and change
    matrix = build_mutation_matrix(
        mutations, ru_length=False, ru="ru", ref_length=True, change=True
    )
    # Example feature: AC_4_-1

    # Motif length and change only
    matrix = build_mutation_matrix(
        mutations, ru_length=True, ru=None, ref_length=False, change=True
    )
    # Example feature: LEN2_+1

``LEN2_AT_only_15_+1`` describes an STR with a two-base motif containing only
A and T, 15 repeat copies in the normal allele, and a one-copy gain in the
paired tumor allele.

At a locus with motif ``AC`` and ``INFO/REF=8``, repeat counts of ``4/6`` in
the normal sample and ``3/6`` in the tumor sample produce ``AC_4_-1``.

For unphased genotypes, shared repeat lengths are matched first. For example,
``13/19`` in the normal and ``12/13`` in the tumor gives one inferred change
from 19 to 12 (``-7``). If both genotypes are phased, alleles are compared
in their reported order.

Filtering mutation matrices
===========================

``filter_mutation_matrix()`` removes rare mutation features and optionally
samples with low mutation counts before NMF. This is independent of VCF
quality filtering.

.. code-block:: python

    matrix_filt, summary = filter_mutation_matrix(
        matrix,
        feature_method="manual",
        min_feature_total=10,
        min_samples_with_feature=3,
        min_sample_total=0,
    )

This example keeps features with at least 10 mutations in total and present
in at least three samples. No minimum sample mutation count is required.

Other methods are ``feature_method="elbow"`` (automatically selects a feature
count threshold) and ``feature_method="percentile"`` (uses a percentile of
feature totals, for example ``feature_percentile=0.9``). Both also support the
minimum sample count settings. The returned ``summary`` describes the filtering
results.

NMF and visualization
=====================

``run_nmf()`` extracts mutation signatures (mutation patterns) and exposures
(the contribution of each signature to each sample). The number of signatures
is selected using ``n_signatures``.

Optional clustering and sample groups
-------------------------------------

Use ``max_clusters`` to enable clustering based on signature exposures:

.. code-block:: python

    nmf_res = run_nmf(matrix_filt, n_signatures=5, random_state=11, max_clusters=4)

A value of 1 or less disables clustering. Groups are stored in
``nmf_res.groups`` and used by exposure and PCA plots. You can also supply
your own groups using clinical metadata indexed by sample ID:

.. code-block:: python

    nmf_res.groups["group"] = clinical_df.loc[nmf_res.exposures.index, "MSI_status"]

Plotting
--------

The plotting functions are used in the `Quick start`_ example.

``plot_signatures()`` shows the main features of each signature.
``plot_exposures()`` returns lists of figures in ``figs["absolute"]`` and
``figs["proportion"]`` for absolute and relative exposures, respectively.
``plot_pca_samples()`` shows the samples in PCA space and returns coordinates,
explained variance ratios, and matplotlib axes.

Output files
------------

``save_nmf_result()`` and the CLI ``nmf`` command save the following files:

- ``signatures.tsv``: mutation features x signatures.
- ``exposures.tsv``: samples x signatures.
- ``groups.tsv``: sample groups.
- ``metadata.json``: NMF parameters and metadata.

Use ``load_nmf_result()`` to reload the results for plotting or projection.

Documentation
=============

See the full `documentation <https://acg-team.github.io/str_mut_signatures/>`__
for function descriptions and all available parameters. Python users can
also view the docstrings directly, for example:

.. code-block:: python

    import str_mut_signatures as sms

    help(sms.QualityFilterConfig)
    help(sms.LOHConfig)
    help(sms.parse_vcf_files)
    help(sms.build_mutation_matrix)
    help(sms.filter_mutation_matrix)
    help(sms.run_nmf)

Output
======

Typical outputs include:

- **Count matrices** (TSV): samples x STR mutation features.
- **Quality reports** (JSON) with filtering totals, pair eligibility, locus
  callability, reasons for exclusion, and optional potential LOH evidence.
- **Filtered matrices** (TSV): reduced feature space for robust NMF.
- **NMF signatures** and **exposures** (TSV).
- **Metadata** (JSON) describing NMF runs and parameters.
- **Figures** (from visualization helpers) for exploratory analysis and reporting.

These can be used to:

- Characterize somatic STR mutation processes.
- Compare STR signatures across cohorts.
- Associate STR signatures with clinical or genomic features.
- Apply learned STR signatures to new datasets.
- Visualize and communicate STR mutation signatures in manuscripts and presentations.


Contributing
============

Contributions are welcome!

For major changes, please open an issue first
to discuss what you’d like to change.

Please ensure:

1. All tests pass (including integration tests).
2. Code follows existing style and module structure.
3. New features include unit tests and, where appropriate, integration tests.
4. Documentation and examples are updated.


License
=======

MIT License
