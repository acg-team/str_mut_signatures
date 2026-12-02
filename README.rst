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
- `Input format`_
- `VCF quality filtering`_
- `Potential loss of heterozygosity`_
- `Annotating standard VCFs`_
- `Matrix construction`_
- `Filtering mutation matrices`_
- `NMF signatures and projection`_
- `Visualization`_
- `Command line interface`_
- `Python API`_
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

Python Library Usage
--------------------

Basic pipeline
~~~~~~~~~~~~~~

.. code-block:: python

    from str_mut_signatures import (
        parse_vcf_files,
        build_mutation_matrix,
        filter_mutation_matrix,
        run_nmf,
        save_nmf_result,
        load_nmf_result,
        project_onto_signatures,
        plot_exposures,
        plot_pca_samples,
        plot_signatures,
    )

    # 1) Parse annotated paired tumor–normal VCF files into a long table
    mutations = parse_vcf_files("vcf_directory/", n_jobs=4)

    # 2) Build a mutation count matrix
    # ru_length:
    #   include repeat-unit length (LEN{len(motif)})
    # ru:
    #   None     -> ignore motif
    #   "ru"     -> use full repeat unit sequence (e.g. AT, AAT)
    #   "class"  -> AT-only, GC-only or mixed classification
    # ref_length:
    #   include reference repeat length as a feature component
    # change:
    #   include tumor–normal repeat-length change
    matrix = build_mutation_matrix(
        mutations,
        ru_length=True,
        ru="class",
        ref_length=True,
        change=True,
    )

    # 3) Filter the matrix (e.g. manual thresholds)
    matrix_filt, summary = filter_mutation_matrix(
        matrix,
        feature_method="manual",
        min_feature_total=10,
        min_samples_with_feature=3,
        min_sample_total=0,
    )

    # 4) Run NMF
    # Optional clustering is performed here and stored in nmf_res.groups
    nmf_res = run_nmf(
        matrix_filt, 
        n_signatures=5, 
        random_state=11, 
        max_clusters=4 # <= 1 disables clustering
    )

    # Access signatures and exposures
    signatures = nmf_res.signatures   # features x K
    exposures  = nmf_res.exposures    # samples x K
    groups     = nmf_res.groups       # samples x 1 ("group")

    # 4a) Plot mutation signatures
    fig = plot_signatures(nmf_res, top_n=20)

    # 4b) Visualize sample exposures to signatures (ordered by group, then total exposure)
    figs = plot_exposures(
        nmf_res,
        stacked=True,
        max_samples_per_fig=40,  # paginate if many samples
    )

    # figs["absolute"]   -> list of figures with absolute exposures
    # figs["proportion"] -> list of figures with exposures normalized per sample

    # 4c) Visualize samples in PCA space based on exposures (colored by stored groups)
    coords, var_ratio, ax = plot_pca_samples(nmf_res)

    # coords   -> DataFrame with PC1, PC2, ...
    # var_ratio-> variance explained by PC1 and PC2
    # ax       -> matplotlib Axes with the scatter plot

    # 5) Save NMF result for reuse
    save_nmf_result(nmf_res, "nmf_results")

    # 6) Load NMF result and project new samples
    nmf_loaded = load_nmf_result("nmf_results")
    new_exposures = project_onto_signatures(
        new_matrix=new_counts_df,
        signatures=nmf_loaded.signatures,
        method="nnls",
    )

Command Line
------------

1. **Build a mutation count matrix** from paired tumor–normal VCFs:

.. code-block:: shell

    str_mut_signatures build_mutation_matrix \
        --vcf-dir data/vcfs/ \
        --out-matrix counts_raw.tsv \
        --ru-length \
        --ru class \
        --ref-length \
        --change \
        --n-jobs 4

This command counts somatic changes from usable repeat copy numbers. Add
``--quality-config`` to apply `VCF quality filtering`_ before counting.
The count matrix (TSV) has:

- rows = samples
- columns = STR mutation features such as:

.. code-block:: text

    LEN{motif_length}_{motif class}_{ref_length}_{change}

For example: ``LEN1_AT_only_10_+1`` means:

- motif length = 1 bp
- motif base class = AT-only
- reference repeat length = 10 copies
- tumor has +1 copy relative to normal.

2. **Filter** the matrix to remove extremely rare features/samples:

.. code-block:: shell

    str_mut_signatures filter \
        --matrix counts_raw.tsv \
        --out-matrix counts_filtered.tsv \
        --feature-method elbow

3. **Run NMF** to learn STR mutation signatures:

.. code-block:: shell

    str_mut_signatures nmf \
        --matrix counts_filtered.tsv \
        --outdir nmf_results \
        --n-signatures 5

This writes:

- ``nmf_results/signatures.tsv`` – STR mutation signatures (features x K)
- ``nmf_results/exposures.tsv`` – sample exposures (samples x K)
- ``nmf_results/metadata.json`` – parameters and metadata.

4. **Project new samples** onto existing signatures:

.. code-block:: shell

    str_mut_signatures project \
        --matrix new_counts.tsv \
        --nmf-dir nmf_results \
        --out-exposures new_exposures.tsv

Input format
============

To be processed by ``str_mut_signatures``, VCF files must:

1. Contain **paired samples** (normal and tumor) per record.
2. Be annotated with STR-specific fields that describe the repeat motif and
   **allele-level repeat copy numbers**.

Supported sources
-----------------

``str_mut_signatures`` currently supports STR VCFs produced by:

- `GangSTR  <https://github.com/gymreklab/GangSTR>`_
- `conSTRain  <https://github.com/acg-team/ConSTRain>`_
- VCFs annotated with the `strvcf_annotator  <https://github.com/acg-team/strvcf_annotator/>`_ tool

as long as they satisfy the requirements below.

Required structure
------------------

- Each VCF record must contain at least two samples:

  - **Sample 1 (first column after FORMAT): normal**
  - **Sample 2 (second column after FORMAT): tumor**

  By default, ``str_mut_signatures`` assumes this order and computes **somatic**
  changes as tumor vs normal. Only loci with differences between tumor and normal
  are used (somatic STR mutations).

- Required annotations:

  **INFO fields**

  - ``RU``: Repeat unit / motif (e.g. ``A``, ``AT``, ``AAT``).
  - ``REF``: Reference repeat count (copy number of the motif in the reference genome).

  **FORMAT fields (copy number)**

  One of the following per sample:

  - ``REPCN``: Per-allele repeat copy number (used by GangSTR and ``strvcf_annotator``).
  - ``REPLEN``: Per-allele repeat length in repeat units (used by conSTRain).

  ``str_mut_signatures`` automatically detects which field is present and uses it
  as the source of allele copy numbers.

Example schemas
---------------

**GangSTR**

.. code-block:: text

    ##fileformat=VCFv4.2
    ##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">
    ##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">
    ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
    ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Informative read depth">
    ##FORMAT=<ID=Q,Number=1,Type=Float,Description="GangSTR genotype quality">
    ##FORMAT=<ID=REPCN,Number=.,Type=Integer,Description="Per-allele repeat copy number">
    ##FORMAT=<ID=ENCLREADS,Number=1,Type=String,Description="Enclosing reads by repeat count">
    #CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	NORMAL	TUMOR
    chr1	100	.	AAAAAAAAAA	AAAAAAAAAAA	.	.	RU=A;REF=10	GT:DP:Q:REPCN:ENCLREADS	0/0:30:0.99:10,10:10,25	0/1:30:0.98:10,11:10,18|11,8

**conSTRain-style**

.. code-block:: text

    ##fileformat=VCFv4.2
    ##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">
    ##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference repeat count">
    ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
    ##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype filter status">
    ##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">
    ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Fully spanning read depth">
    ##FORMAT=<ID=FREQS,Number=1,Type=String,Description="Spanning reads by repeat length">
    ##FORMAT=<ID=REPLEN,Number=1,Type=String,Description="Per-allele repeat length">
    #CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	NORMAL	TUMOR
    chr1	100	.	AAAAAAAAAA	AAAAAAAAAAA	0	.	RU=A;REF=10	GT:FT:CN:DP:FREQS:REPLEN	0/0:PASS:2:30:10,30:10,10	0/1:PASS:2:30:10,22|11,8:10,11

From such records, ``str_mut_signatures``:

- Extracts **allele-level repeat copy numbers** from ``REPCN`` or ``REPLEN``.
- Compares NORMAL vs TUMOR allele counts at each locus.
- Identifies loci where tumor repeat copy number differs from normal.
- Encodes the net repeat-length **change** as tumor–normal (e.g. ``+1``).
- Uses only these somatic STR events for downstream count matrices and signature extraction.


VCF quality filtering
=====================

VCF quality filtering is opt-in. Pass ``QualityFilterConfig()`` to the Python
API to use the starting quality thresholds. The CLI loads quality settings
from a JSON file supplied with ``--quality-config``. With sample quality
checks enabled, each sample needs a complete diploid ``GT`` with indices
that refer to the record's ``REF`` or ``ALT`` alleles and valid repeat copy
numbers for both alleles. A missing or invalid required value makes the
pair ineligible and is recorded in the quality report. For a heterozygous
genotype, balance is the smaller support count divided by the sum of
support for the two called alleles.

Caller-specific checks
----------------------

- **GangSTR** requires ``DP`` ≥ 25 informative reads and native ``Q`` ≥ 0.95 in
  both samples. For a heterozygote, ``ENCLREADS`` must contain at least three
  enclosing reads for each called length and the balance must be ≥ 0.15.
  The sample-level ``FORMAT/FILTER`` must pass when present. GangSTR writes
  ``Q=-1`` when it skips quality scoring, which counts as missing ``Q``.
  `GangSTR FORMAT fields <https://github.com/gymreklab/GangSTR#format-fields>`__,
  `GangSTR quality score handling <https://github.com/gymreklab/GangSTR/blob/master/src/genotyper.cpp#L184-L193>`__
- **conSTRain** requires ``DP`` ≥ 25 fully spanning reads and ``FT=PASS`` in both
  samples. For a heterozygote, ``FREQS`` must contain at least three spanning
  reads for each called length and the balance must be ≥ 0.15.
  `conSTRain FORMAT fields and filter tags <https://github.com/acg-team/ConSTRain#constrain-info-and-format-fields>`_
- **STR-annotated VCFs**, including annotated Mutect2 calls, use the source
  caller's ``DP`` ≥ 25 and site ``FILTER=PASS``. For a heterozygote, ``AD``
  supplies counts for the called ``GT`` indices, with at least three reads per
  called allele and balance ≥ 0.15. A minimum Phred-scaled ``GQ`` is optional and
  requires that the caller emits it for both samples.
  `strvcf_annotator output fields <https://github.com/acg-team/strvcf_annotator#output-format>`__,
  `VCF specification <https://samtools.github.io/hts-specs/VCFv4.3.pdf>`__,
  `GATK FilterMutectCalls <https://gatk.broadinstitute.org/hc/en-us/articles/4404607509403-FilterMutectCalls>`__
- **STR-annotated cgpPindel VCFs** use fragment depth ``FD`` ≥ 25 and site
  ``FILTER=PASS``. For a biallelic heterozygote, ``FC`` supplies alternate
  fragment support and ``FD - FC`` estimates reference support. Each count
  must be ≥ 3 and the balance must be ≥ 0.15. A heterozygote with ``FC > FD``
  is ineligible because the reference support estimate is undefined.
  `cgpPindel fragment counting <https://github.com/cancerit/cgpPindel/blob/dev/perl/lib/Sanger/CGP/Pindel/OutputGen/CombinedRecordGenerator.pm#L187-L217>`_

The starting configuration rejects named site ``FILTER`` failures and
``INFO/PERFECT=FALSE``. A site ``FILTER`` of ``.`` is accepted for native
GangSTR and conSTRain when the site check is enabled.

Locus callability and reporting
-------------------------------

A locus is identified by chromosome and position. The starting configuration
retains loci where at least 20% of the successfully parsed tumor–normal pairs
pass quality checks. The numerator includes eligible pairs with unchanged
repeat counts. The denominator includes every successfully parsed paired VCF,
including files with no record at that position. Set ``min_locus_callability``
to ``0`` for variant-only inputs such as annotated Mutect2 callsets when absent
records provide no evidence of callability.

Use ``--quality-report PATH`` with ``build_mutation_matrix`` to write a JSON
report. In Python, pass ``return_quality_report=True`` to either extraction
function to return ``(mutations, report)``. Both interfaces can report with or
without a filter configuration. The report has two keys.

- ``summary`` contains counts and fractions for rejection reasons, changes
  removed by the locus cutoff, unchanged calls, and retained mutations. One
  record can have multiple reasons and contributes once to the overall
  rejection count. Fractions range from 0 to 1 and use ``None`` in Python or
  ``null`` in JSON when the denominator is zero. The ``locus_callability``
  summary also uses that value when the cutoff is disabled.
- ``records`` contains one entry per parsed locus record, including unchanged
  calls. Each entry has ``sample``, ``tmp_id``, ``caller``, ``eligible``,
  ``callable_pairs``, ``total_pairs``, ``callability``, ``locus_pass``, and
  ``reasons``. ``eligible`` describes pair-level checks and ``locus_pass``
  describes the locus cutoff. ``reasons`` uses semicolons to separate reasons
  and prefixes sample-specific reasons with ``normal:`` or ``tumor:``. Absent
  records count toward the denominator.

Filtering totals and reasons are available in the requested report. The CLI
writes the report even if no somatic mutations pass and a count matrix cannot
be built.

Configuring filters
-------------------

The first Python call uses the default extraction behavior. The second
applies the starting GangSTR quality thresholds and returns a report.

.. code-block:: python

    from str_mut_signatures import QualityFilterConfig, parse_vcf_files

    mutations = parse_vcf_files("vcf_directory/", n_jobs=4)

    quality_config = QualityFilterConfig(
        filter_by_pass=True,
        filter_by_perfect=True,
        filter_by_sample_quality=True,
        gangstr_min_dp=25,
        gangstr_min_q=0.95,
        gangstr_min_enclosing_reads=3,
        gangstr_min_het_balance=0.15,
        min_locus_callability=0.20,
    )
    filtered_mutations, report = parse_vcf_files(
        "vcf_directory/",
        quality_filter=quality_config,
        return_quality_report=True,
        n_jobs=4,
    )

Use the same field names in a JSON configuration file. Save the following
settings as ``quality_config.json`` and use it with the CLI or load it in Python
with ``QualityFilterConfig.from_file("quality_config.json")``. Omitted fields
use the values from ``QualityFilterConfig()``. An empty JSON object ``{}``
activates that configuration unchanged.

.. code-block:: json

    {
      "filter_by_pass": true,
      "filter_by_perfect": true,
      "filter_by_sample_quality": true,
      "gangstr_min_dp": 25,
      "gangstr_min_q": 0.95,
      "gangstr_min_enclosing_reads": 3,
      "gangstr_min_het_balance": 0.15,
      "min_locus_callability": 0.20
    }

- ``filter_by_pass`` controls the site ``FILTER`` check and the GangSTR sample
  ``FILTER`` check when sample quality filtering is enabled.
  ``filter_by_perfect`` controls repeat perfection.
  ``filter_by_sample_quality`` controls genotype and sample quality checks,
  including native sample filter fields.
- conSTRain settings are ``constrain_min_dp``, ``constrain_require_ft``,
  ``constrain_min_spanning_reads``, and ``constrain_min_het_balance``.
- Settings for annotated VCFs are ``annotated_min_dp``, ``annotated_min_gq``,
  ``annotated_min_allele_reads``, and ``annotated_min_het_balance``. These also
  apply to annotated cgpPindel VCFs using fragment depth and support.
- Use ``None`` in Python or ``null`` in JSON to disable a numeric sample
  threshold. Use ``0`` for ``min_locus_callability`` to disable the locus cutoff.


Potential loss of heterozygosity
================================

Use ``LOHConfig`` to count potential loss of heterozygosity in supported paired
STR VCFs. Set ``loh`` in the same ``QualityFilterConfig`` used for extraction.
Each candidate that passes the configured checks contributes one count to the
``LOH`` matrix column in place of its repeat-length delta. Request a quality
report to inspect supporting evidence. The default ``loh`` setting is
``None`` in Python or ``null`` in JSON.

Candidates and evidence
-----------------------

A candidate has a complete, valid diploid genotype in each sample. The normal
has two different repeat lengths and the tumor is homozygous for one of those
lengths. Both ``8/14 → 8/8`` and ``8/14 → 14/14`` qualify.
The candidate is reported even when another configured quality check rejects
the pair. Matrix eligibility still follows the configured pair and locus
filters.

GangSTR ``DP`` counts informative reads, while ``ENCLREADS`` counts reads that
fully enclose a specific repeat length. A length absent from a valid histogram
has zero enclosing reads. Native ``NULL`` means the histogram is empty, so
there are no enclosing reads to assess allele loss. High total depth alone
provides limited evidence if few reads enclose the repeat.
`GangSTR FORMAT fields <https://github.com/gymreklab/GangSTR#format-fields>`__,
`GangSTR empty histogram handling <https://github.com/gymreklab/GangSTR/blob/master/src/likelihood_maximizer.cpp#L319-L324>`__

SNP evidence comes from the same paired VCF and chromosome within
``snp_window_bp`` bases on either side of the STR's ``POS``–``END`` interval.
The default is 100,000 bases. The window is centered on ``POS`` when
``END`` is unavailable. Nearby biallelic SNPs where the normal is heterozygous
contribute their tumor allelic depth when available. With the site filter
enabled, SNP records with named site failures are excluded. A shift toward one allele
can support an interpretation of local allelic imbalance. Tumor purity affects
the residual allele fraction, and sparse SNP coverage or low enclosing-read
support limits interpretation. The report supplies read counts and fractions
for review.
`VCF genotype and allelic-depth specification <https://samtools.github.io/hts-specs/VCFv4.3.pdf>`_

Report fields
-------------

When LOH reporting is enabled, ``records[].loh`` contains a dictionary for each
candidate and ``None`` in Python or ``null`` in JSON for other records.

- ``retained_length``, ``disappearing_length``, and
  ``retained_matches_reference`` describe the change in called repeat lengths.
  The reference comparison uses numeric ``INFO/REF`` and reports a missing
  value when that field is absent or invalid. Preferential reference retention
  can reflect genotyping bias.
  ``counted_in_matrix`` indicates whether the candidate's mutation row passed
  the configured extraction filters.
- ``normal`` and ``tumor`` each contain ``dp``, ``enclosing_reads_total``,
  ``retained_enclosing_reads``, ``disappearing_enclosing_reads``, and
  ``disappearing_enclosing_fraction``. The fraction divides support for the
  disappearing length by support for the two normal called lengths. The total
  sums reads across all observed lengths.
- ``nearby_snps`` contains ``normal_heterozygous_count``, ``usable_count``,
  ``median_tumor_minor_allele_fraction``, and ``records`` with the SNP's
  ``pos``, ``ref``, ``alt``, ``normal_gt``, ``tumor_ad``,
  ``tumor_alt_fraction``, ``tumor_minor_allele_fraction``, and
  ``tumor_disappearing_haplotype_fraction``. The last field divides tumor
  support for the SNP allele on the disappearing STR haplotype by total SNP
  allele depth. It is available when the normal SNP and STR have phased
  genotypes in the same explicit ``PS``. The indexed STR alleles must also
  agree with the reported repeat lengths after converting sequence length
  differences from the VCF reference allele into repeat units and adding them
  to ``INFO/REF``.
- ``summary.potential_loh`` gives the total number of ``candidates`` and the
  number ``counted`` after filtering.

Enabling LOH counts
-------------------

.. code-block:: python

    from str_mut_signatures import (
        LOHConfig, QualityFilterConfig, build_mutation_matrix, parse_vcf_files,
    )

    quality_with_loh = QualityFilterConfig(loh=LOHConfig(snp_window_bp=100_000))
    mutations, report = parse_vcf_files(
        "vcf_directory/", quality_filter=quality_with_loh, return_quality_report=True
    )
    matrix = build_mutation_matrix(mutations)

To use the starting quality thresholds with LOH counting in the CLI, save the
following as ``quality_with_loh.json``.

.. code-block:: json

    {"loh": {}}

To use the same CLI command with only LOH counting enabled, save the following as
``loh_only.json`` and pass that file to ``--quality-config``. In Python, pass
the same fields to ``QualityFilterConfig`` and set ``loh=LOHConfig()``.

.. code-block:: json

    {
      "filter_by_pass": false,
      "filter_by_perfect": false,
      "filter_by_sample_quality": false,
      "min_locus_callability": 0,
      "loh": {}
    }

.. code-block:: shell

    str_mut_signatures build_mutation_matrix \
        --vcf-dir data/vcfs/ \
        --out-matrix counts.tsv \
        --quality-config quality_with_loh.json \
        --quality-report extraction_qc.json


Annotating standard VCFs
========================

If your VCFs lack ``RU``, ``REF``, or copy-number fields, you can annotate them using
the tool ``strvcf_annotator``:

- Takes standard VCF + STR reference.
- Produces STR-annotated VCFs with repeat annotations. Quality checks use
  fields from the original variant caller.

For details see: `strvcf_annotator  <https://github.com/acg-team/strvcf_annotator/>`_.


Matrix construction
===================

``build_mutation_matrix`` defines feature keys using independent options.

Core components
---------------

Each feature key can include:

- repeat-unit length (``LEN{len(motif)}``) via ``ru_length``
- repeat-unit content via ``ru`` (optional)
- reference repeat count via ``ref_length``
- tumor–normal delta via ``change``

For unphased calls, shared repeat lengths are matched first, one copy at a
time. Any remaining normal and tumor lengths are paired in ascending
order to infer the changes. For example, ``13/19 → 12/13`` matches one
copy of ``13`` and tallies a single inferred ``19 → 12`` change (``-7``).
Each VCF record is compared in allele order when both calls are phased.

Repeat-unit content modes
-------------------------

- ``ru`` omitted (``ru=None``):
  no repeat-unit content is included.

- ``ru="class"``:
  base composition class is used:

  - ``AT_only``: motif contains only A/T
  - ``GC_only``: motif contains only G/C
  - ``mixed``: mixed A/T and G/C

- ``ru="ru"``:
  full repeat-unit sequence is used (e.g. ``A``, ``AT``, ``AAT``).

Examples
--------

1. Motif length + base class + ref length + somatic change:

.. code-block:: python

    m = build_mutation_matrix(
        mutations,
        ru_length=True,
        ru="class",
        ref_length=True,
        change=True,
    )
    # e.g. LEN2_AT_only_15_+1

2. Full motif + ref length + somatic change:

.. code-block:: python

    m = build_mutation_matrix(
        mutations,
        ru_length=False,
        ru="ru",
        ref_length=True,
        change=True,
    )
    # e.g. AT_15_+1

3. Length only:

.. code-block:: python

    m = build_mutation_matrix(
        mutations,
        ru_length=True,
        ru=None,
        ref_length=False,
        change=True,
    )
    # e.g. LEN1_+1

4. Presence/absence-style summaries (no delta term):

.. code-block:: python

    m = build_mutation_matrix(
        mutations,
        ru_length=True,
        ru=None,
        ref_length=True,
        change=False,
    )
    # e.g. LEN1_10




Filtering mutation matrices
===========================

Large STR feature spaces can be sparse. ``filter_mutation_matrix`` provides
several strategies to reduce noise before NMF.

Supported methods
-----------------

.. code-block:: python

    from str_mut_signatures import filter_mutation_matrix

    filtered, summary = filter_mutation_matrix(
        matrix,
        feature_method="manual",
        min_feature_total=10,
        min_samples_with_feature=3,
        min_sample_total=0,
        feature_percentile=0.9,  # used for percentile method
    )

Methods:

- ``feature_method="manual"``

  - Keep features with:

    - total count across samples >= ``min_feature_total``
    - present (non-zero) in at least ``min_samples_with_feature`` samples.

  - Drop samples with total counts < ``min_sample_total``.

- ``feature_method="elbow"``

  - Compute feature totals.
  - Use an "elbow" heuristic to choose a count threshold.
  - Keep features above that threshold.
  - Apply ``min_samples_with_feature`` and ``min_sample_total`` as in manual mode.

- ``feature_method="percentile"``

  - Compute feature totals.
  - Keep features above a chosen percentile of totals
    (e.g. ``feature_percentile=0.9`` keeps the top 10% by total count).
  - Apply ``min_samples_with_feature`` and ``min_sample_total`` as in manual mode.

The function returns:

- ``filtered`` – filtered count matrix.
- ``summary`` – small dataclass with filtering statistics (e.g. numbers of features/samples before/after, thresholds used).


NMF signatures and projection
=============================

NMF decomposition
-----------------

NMF is used to decompose the filtered matrix into:

- **Signatures**: STR mutation patterns (features x K)
- **Exposures**: how much each sample uses each signature (samples x K)

.. code-block:: python

    from str_mut_signatures import run_nmf

    nmf_res = run_nmf(
        matrix,
        n_signatures=5,
        init="nndsvd",
        max_iter=200,
        random_state=0,
        alpha_W=0.0,
        alpha_H=0.0,
        l1_ratio=0.0,
    )

    signatures = nmf_res.signatures  # DataFrame: features x K
    exposures  = nmf_res.exposures   # DataFrame: samples x K
    params     = nmf_res.model_params

Saving and loading NMF results
------------------------------

You can save and reload NMF results in a stable format (TSV + JSON):

.. code-block:: python

    from str_mut_signatures import save_nmf_result, load_nmf_result

    save_nmf_result(nmf_res, "nmf_results")

    nmf_loaded = load_nmf_result("nmf_results")
    # nmf_loaded.signatures, nmf_loaded.exposures, nmf_loaded.model_params

Projecting new samples
----------------------

Given a previously learned set of signatures, you can compute exposures for
new samples (e.g. a new cohort or single sample):

.. code-block:: python

    from str_mut_signatures import project_onto_signatures

    new_exposures = project_onto_signatures(
        new_matrix=new_counts_df,
        signatures=nmf_loaded.signatures,
        method="nnls",  # non-negative least squares
    )

Rows in ``new_exposures`` are new samples, columns are signatures.


Visualization
=============

Overview
--------

After fitting NMF, ``str_mut_signatures`` provides convenience functions to:

- **Visualize signature exposures per sample** (bar plots).
- **Visualize samples in PCA space** (scatter plots of PC1 vs PC2).

These plots are useful for:

- Checking whether signatures separate known biological groups.
- Detecting outlier samples or batch effects.
- Inspecting clusters of samples with similar STR mutation patterns.
- Communicating results in figures for manuscripts or presentations.

Exposure bar plots
------------------

Use ``plot_exposures`` to visualize how much each sample uses each signature.

Key features:

- Stacked or grouped bars.
- Optional pagination when there are many samples.
- Samples are ordered by:
  1. group (ascending)
  2. total exposure within each group (descending)

.. code-block:: python

    from str_mut_signatures import plot_exposures

    # nmf_res is the result of run_nmf(...)
    figs = plot_exposures(
        nmf_res,
        stacked=True,
        max_samples_per_fig=40,  # paginate if many samples
    )

    # figs["absolute"]   -> list of figures with absolute exposures
    # figs["proportion"] -> list of figures with exposures normalized per sample

Typical use:

- **Absolute exposures**: how much each signature contributes in raw counts.
- **Proportions**: composition of each sample (bars sum to 1), easier for comparing
  relative contributions across samples.

Signature plots
---------------

Use ``plot_signatures`` to visualize STR mutation signatures.

Each signature is shown as a bar plot of its top contributing features.

.. code-block:: python

    from str_mut_signatures import plot_signatures

    fig = plot_signatures(
        nmf_res,
        top_n=25,
    )

This is useful for:

- Interpreting biological meaning of signatures
- Comparing mutation patterns across signatures
- Selecting signatures for downstream analysis


PCA of samples
--------------

Use ``plot_pca_samples`` to see how samples cluster in PCA space based on their
exposures (or any other sample x feature matrix).

Key features:

- Takes ``NMFResult`` directly and computes PCA internally.
- Samples are colored by ``NMFResult.groups["group"]``

.. code-block:: python

    from str_mut_signatures import plot_pca_samples
    # PCA on exposures, color by "group"
    coords, var_ratio, ax = plot_pca_samples(nmf_res)

    # coords      -> DataFrame with PC1, PC2, ...
    # var_ratio   -> fraction of variance explained by each PC
    # ax          -> matplotlib Axes with the scatter plot

Why use PCA plots?

- To see whether samples separate according to known phenotypes
- To detect subgroups that may correspond to novel STR-driven biology.
- To identify outliers or potential QC issues (samples far away from the main cloud).

Using custom groups
-------------------

You can replace or augment groups manually:

.. code-block:: python

    nmf_res.groups["group"] = clinical_df.loc[nmf_res.exposures.index, "MSI_status"]

All plotting functions will automatically use the updated groups.

Command line interface
======================

Global options
--------------

- ``-v / --verbose``: Enable verbose logging.
- ``--version``: Show package version.

``build_mutation_matrix``
-------------------------

.. code-block:: shell

    str_mut_signatures build_mutation_matrix \
        --vcf-dir PATH \
        --out-matrix OUTPUT.tsv \
        [--ru-length] \
        [--ru {class,ru}] \
        [--ref-length] \
        [--change] \
        [--quality-config PATH] \
        [--quality-report PATH]

Key options:

- ``--vcf-dir``: Directory with STR-annotated, paired tumor–normal VCF files.
- ``--ru-length``: include motif length (``LEN{len(motif)}``)
- ``--ru``:

  - ``ru``: use full motif sequence.
  - ``class``: use AT-only, GC-only or mixed labeling.

- ``--ref-length``: Include reference repeat length in feature labels.
- ``--change``: Encode tumor–normal repeat-length change and restrict to somatic events.
- ``--out-matrix``: Output TSV with samples as rows and STR mutation features as columns.

- ``--quality-config PATH`` enables `VCF quality filtering`_ with settings
  from a JSON file.
- ``--quality-report PATH`` writes the summary and record-level outcomes to a
  JSON file. It can be used on its own or with ``--quality-config``.

.. code-block:: shell

    str_mut_signatures build_mutation_matrix \
        --vcf-dir data/vcfs/ \
        --out-matrix counts_filtered.tsv \
        --quality-config quality_config.json \
        --quality-report extraction_qc.json


Filter
------

.. code-block:: shell

    str_mut_signatures filter \
        --matrix INPUT.tsv \
        --out-matrix FILTERED.tsv \
        [--feature-method {manual,elbow,percentile}] \
        [--min-feature-total INT] \
        [--min-samples-with-feature INT] \
        [--min-sample-total INT] \
        [--feature-percentile FLOAT]

Examples:

.. code-block:: shell

    # Simple manual thresholds
    str_mut_signatures filter \
        --matrix counts_raw.tsv \
        --out-matrix counts_filtered.tsv \
        --feature-method manual \
        --min-feature-total 10 \
        --min-samples-with-feature 3 \
        --min-sample-total 0

    # Percentile-based filtering
    str_mut_signatures filter \
        --matrix counts_raw.tsv \
        --out-matrix counts_filtered.tsv \
        --feature-method percentile \
        --feature-percentile 0.9


NMF
---

.. code-block:: shell

    str_mut_signatures nmf \
        --matrix counts_filtered.tsv \
        --outdir nmf_results \
        --n-signatures 5 \
        [--max-iter 200] \
        [--random-state 0] \
        [--init nndsvd] \
        [--alpha-W 0.0] \
        [--alpha-H 0.0] \
        [--l1-ratio 0.0]

Outputs:

- ``nmf_results/signatures.tsv`` – signatures (features x K)
- ``nmf_results/exposures.tsv`` – exposures (samples x K)
- ``nmf_results/metadata.json`` – parameters and metadata


Project
-------

.. code-block:: shell

    str_mut_signatures project \
        --matrix NEW_COUNTS.tsv \
        --nmf-dir nmf_results \
        --out-exposures NEW_EXPOSURES.tsv

- ``--matrix``: New count matrix (samples x features).
- ``--nmf-dir``: Directory with an existing NMF result (``signatures.tsv``, ``metadata.json``).
- ``--out-exposures``: Output TSV with new sample exposures.


Python API
==========

Main functions
--------------

.. code-block:: python

    from str_mut_signatures import (
        LOHConfig,
        QualityFilterConfig,
        parse_vcf_files,
        process_vcf_to_rows,
        build_mutation_matrix,
        filter_mutation_matrix,
        run_nmf,
        save_nmf_result,
        load_nmf_result,
        project_onto_signatures,
    )

- ``parse_vcf_files(vcf_dir, ...)`` → DataFrame of STR mutations across paired
  VCFs. A quality configuration can apply cohort callability filtering.
- ``process_vcf_to_rows(vcf_path, ...)`` → list of STR mutation dictionaries for
  one paired VCF. When enabled, callability is computed using that pair.
- Either extraction function returns ``(mutations, report)`` when called with
  ``return_quality_report=True``.
- ``QualityFilterConfig(...)`` configures quality checks for both extraction
  functions. ``QualityFilterConfig.from_file(path)`` loads the CLI's JSON
  configuration format for use in Python.
- ``LOHConfig(...)`` enables potential LOH counting when supplied
  as the ``loh`` field of ``QualityFilterConfig``.
- ``build_mutation_matrix(mutations, ...)`` → samples x features count matrix.
- ``filter_mutation_matrix(matrix, ...)`` → filtered matrix + summary.
- ``run_nmf(matrix, n_signatures, ...)`` → ``NMFResult(signatures, exposures, model_params)``.
- ``save_nmf_result(result, outdir)`` / ``load_nmf_result(outdir)`` for persistence.
- ``project_onto_signatures(new_matrix, signatures, method="nnls")`` → new exposures.

Visualization helpers
---------------------

.. code-block:: python

    from str_mut_signatures import (
        plot_exposures,
        plot_pca_samples,
        plot_signatures,
    )

- ``plot_signatures(result, ...)``  
  Plot STR mutation signatures (feature loadings).

- ``plot_exposures(result, ...)``  
  Plot per-sample exposures, ordered and grouped using ``result.groups``.

- ``plot_pca_samples(result, ...)``  
  PCA of samples, colored by ``result.groups``.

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
