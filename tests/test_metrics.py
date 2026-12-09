"""Tests for metric computation.

The minimal VCF fixture was constructed so that every expected value here
can be verified by reading the file, not by trusting the code.
"""

import random

import pytest

from variantscope.metrics import (
    StreamingNumeric,
    classify_allele,
    compute_stats,
    is_transition,
    substitution_class,
)
from variantscope.vcf import read_vcf


@pytest.mark.parametrize(
    "ref,alt,kind,length_change",
    [
        ("A", "G", "SNV", 0),
        ("C", "T", "SNV", 0),
        ("A", "AT", "INS", 1),
        ("A", "ATTT", "INS", 3),
        ("GTT", "G", "DEL", -2),
        ("AC", "GT", "MNP", 0),
        ("A", "<DEL>", "SYMBOLIC", 0),
        ("A", "*", "SYMBOLIC", 0),
        ("A", "N", "COMPLEX", 0),
        # Length changes but the shared-anchor convention is broken:
        # neither a clean insertion nor a clean deletion.
        ("AC", "GTT", "COMPLEX", 1),
    ],
)
def test_classify_allele(ref, alt, kind, length_change):
    assert classify_allele(ref, alt) == (kind, length_change)


@pytest.mark.parametrize(
    "ref,alt,expected",
    [
        ("A", "G", True), ("G", "A", True), ("C", "T", True), ("T", "C", True),
        ("A", "T", False), ("A", "C", False), ("G", "T", False), ("C", "G", False),
        ("A", "AT", None), ("A", "A", None),
    ],
)
def test_is_transition(ref, alt, expected):
    assert is_transition(ref, alt) is expected


@pytest.mark.parametrize(
    "ref,alt,expected",
    [
        ("C", "T", "C>T"),
        ("G", "A", "C>T"),   # reverse complement of C>T
        ("C", "A", "C>A"),
        ("G", "T", "C>A"),   # reverse complement of C>A
        ("A", "G", "T>C"),
        ("T", "A", "T>A"),
    ],
)
def test_substitution_class_folds_to_pyrimidine(ref, alt, expected):
    assert substitution_class(ref, alt) == expected


def test_counts_match_hand_worked_fixture(minimal_vcf):
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants)

    assert stats.sites_total == 6
    assert stats.sites_pass == 5
    assert stats.sites_filtered == 1
    assert stats.sites_multiallelic == 1
    assert stats.sites_with_id == 3
    # Seven alternate alleles across six sites, because chr2:600 has two.
    assert stats.alleles_total == 7
    assert stats.by_kind["SNV"] == 5
    assert stats.by_kind["INS"] == 1
    assert stats.by_kind["DEL"] == 1


def test_ti_tv_known_answer(minimal_vcf):
    """Two transitions (A>G, C>T) and three transversions (G>T, C>A, C>G)."""
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants)
    assert stats.transitions == 2
    assert stats.transversions == 3
    assert stats.ti_tv == pytest.approx(2 / 3)


def test_indel_lengths(minimal_vcf):
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants)
    assert dict(stats.indel_lengths) == {1: 1, -2: 1}
    assert stats.snv_indel_ratio == pytest.approx(5 / 2)


def test_per_chromosome_and_density(minimal_vcf):
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants)
    assert dict(stats.per_chrom) == {"chr1": 5, "chr2": 1}
    assert stats.genome_length == 3000
    assert stats.variants_per_mb == pytest.approx(6 / 0.003)


def test_pass_only_filters_records(minimal_vcf):
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants, pass_only=True)
    assert stats.sites_total == 5
    # The filtered record was a transversion (G>T), so excluding it changes Ti/Tv.
    assert stats.transversions == 2


def test_min_qual_filters_records(minimal_vcf):
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants, min_qual=50.0)
    # QUAL values are 50, 60, 20, 55, 45, 70; four are >= 50.
    assert stats.sites_total == 4


def test_sample_genotype_counts(minimal_vcf):
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants)

    s1 = stats.samples["S1"]
    # S1 genotypes: 0/1, 1/1, 0/1, 0/1, 0/0, 1/2 -> 4 het (1/2 counts as het),
    # 1 hom-alt, 1 hom-ref, 0 missing.
    assert s1.called == 6 and s1.missing == 0
    assert s1.het == 4 and s1.hom_alt == 1 and s1.hom_ref == 1
    assert s1.call_rate == 1.0

    s2 = stats.samples["S2"]
    # S2 has one './.' call, so 5 of 6 sites are genotyped.
    assert s2.called == 5 and s2.missing == 1
    assert s2.call_rate == pytest.approx(5 / 6)


def test_depth_is_accumulated(minimal_vcf):
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants)
    # INFO/DP values: 30, 40, 10, 25, 20, 50
    assert stats.depth.n == 6
    assert stats.depth.mean == pytest.approx(175 / 6)
    assert stats.depth.minimum == 10 and stats.depth.maximum == 50


class TestStreamingNumeric:
    """Welford's algorithm must agree with a direct two-pass computation."""

    def test_mean_and_stdev_match_statistics_module(self):
        import statistics

        values = [random.Random(7).gauss(50, 12) for _ in range(5000)]
        accumulator = StreamingNumeric()
        for value in values:
            accumulator.add(value)

        assert accumulator.n == len(values)
        assert accumulator.mean == pytest.approx(statistics.fmean(values), rel=1e-9)
        assert accumulator.stdev == pytest.approx(statistics.stdev(values), rel=1e-9)

    def test_quantiles_are_exact_below_capacity(self):
        accumulator = StreamingNumeric(capacity=1000)
        for value in range(1, 101):
            accumulator.add(float(value))
        assert accumulator.is_exact is True
        assert accumulator.median == pytest.approx(50.5)
        assert accumulator.quantile(0.25) == pytest.approx(25.75)

    def test_reservoir_is_bounded(self):
        """Memory must not grow with input size; that is the whole point."""
        accumulator = StreamingNumeric(capacity=100)
        for value in range(10_000):
            accumulator.add(float(value))
        assert accumulator.n == 10_000
        assert len(accumulator.sample()) == 100
        assert accumulator.is_exact is False
        # Exact statistics are unaffected by the sampling.
        assert accumulator.mean == pytest.approx(4999.5)
        assert accumulator.minimum == 0.0 and accumulator.maximum == 9999.0

    def test_empty_accumulator_returns_none(self):
        accumulator = StreamingNumeric()
        assert accumulator.mean is None
        assert accumulator.stdev is None
        assert accumulator.median is None


def test_singletons_withheld_below_a_real_cohort(minimal_vcf):
    """Two samples cannot define a singleton, so no number is reported.

    Every alternate allele in a one- or two-sample VCF is private to its
    carrier, which would make the count equal the variant count and look
    like a result while carrying no information.
    """
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants)

    for sample in stats.samples.values():
        assert sample.cohort_size == 2
        assert sample.reportable_singletons is None
        assert sample.to_dict()["singletons"] is None


def test_singletons_counted_for_a_three_sample_cohort(cohort_vcf):
    header, variants = read_vcf(str(cohort_vcf))
    stats = compute_stats(header, variants)

    assert stats.samples["S1"].reportable_singletons == 1
    assert stats.samples["S2"].reportable_singletons == 1
    assert stats.samples["S3"].reportable_singletons == 0


def test_site_depth_falls_back_to_summed_format_dp(format_depth_vcf):
    """With no INFO/DP, site depth is the sum across samples.

    INFO/DP is defined as the depth combined across samples, so summing
    FORMAT/DP reconstructs the same quantity: 12+8 and 18+22, mean 30.
    """
    header, variants = read_vcf(str(format_depth_vcf))
    stats = compute_stats(header, variants)

    assert stats.depth_source == "FORMAT/DP"
    assert stats.depth.mean == pytest.approx(30.0)
    # Each sample's own depth is untouched by the site-level reconstruction.
    assert stats.samples["S1"].depth.mean == pytest.approx(15.0)
    assert stats.samples["S2"].depth.mean == pytest.approx(15.0)


def test_info_dp_is_preferred_over_format_dp(minimal_vcf):
    """When the caller wrote INFO/DP, that is what gets used."""
    header, variants = read_vcf(str(minimal_vcf))
    stats = compute_stats(header, variants)

    assert stats.depth_source == "INFO/DP"
    # The INFO values are 30, 40, 10, 25, 20, 50.
    assert stats.depth.mean == pytest.approx(175 / 6)


def test_density_uses_only_contigs_carrying_variants(partial_genome_vcf):
    """A single-chromosome extract is not divided by the whole reference.

    The header declares 10 kb; only the 1 kb chr1 carries records, so two
    variants are 2000 per Mb and not the 200 that the full header total
    would give.
    """
    header, variants = read_vcf(str(partial_genome_vcf))
    stats = compute_stats(header, variants)

    assert stats.genome_length == 10_000
    assert stats.density_basis == 1_000
    assert stats.variants_per_mb == pytest.approx(2000.0)
