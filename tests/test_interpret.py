"""Tests for the interpretation layer."""

import pytest

from variantscope.interpret import evaluate, overall_verdict
from variantscope.metrics import compute_stats
from variantscope.vcf import read_vcf


def _findings_for(stats, assay="unknown"):
    return {f.metric: f for f in evaluate(stats, assay=assay)}


def _stats(minimal_vcf):
    header, variants = read_vcf(str(minimal_vcf))
    return compute_stats(header, variants)


def test_near_random_ti_tv_fails_without_assay_knowledge(minimal_vcf):
    """Ti/Tv of 0.67 is close to the 0.5 of random mutation, so it must fail
    even when the assay is unknown and no expected range applies."""
    stats = _stats(minimal_vcf)
    assert stats.ti_tv == pytest.approx(2 / 3)
    findings = _findings_for(stats, assay="unknown")
    assert findings["ti_tv"].level == "fail"
    level, _ = overall_verdict(evaluate(stats))
    assert level == "fail"


def test_unknown_assay_withholds_judgement(minimal_vcf):
    """With a healthy ratio but no stated assay, the tool reports rather than
    judges, because expected ranges differ by an order of magnitude."""
    stats = _stats(minimal_vcf)
    stats.transitions, stats.transversions = 200, 100   # Ti/Tv = 2.0
    findings = _findings_for(stats, assay="unknown")
    assert findings["ti_tv"].level == "info"
    assert "--assay" in findings["ti_tv"].message


def test_ti_tv_in_range_for_wgs(minimal_vcf):
    stats = _stats(minimal_vcf)
    stats.transitions, stats.transversions = 205, 100   # Ti/Tv = 2.05
    assert _findings_for(stats, assay="wgs")["ti_tv"].level == "ok"


def test_ti_tv_below_wes_range_warns(minimal_vcf):
    """2.05 is healthy for a genome but low for an exome; the same number
    must be judged differently depending on the assay."""
    stats = _stats(minimal_vcf)
    stats.transitions, stats.transversions = 205, 100
    finding = _findings_for(stats, assay="wes")["ti_tv"]
    assert finding.level == "warn"
    assert "WES" in finding.message


def test_low_depth_warns(minimal_vcf):
    stats = _stats(minimal_vcf)
    stats.depth._mean = 6.0   # below the 10x reliability threshold
    assert _findings_for(stats)["depth"].level == "warn"


def test_high_het_hom_blames_contamination(minimal_vcf):
    """The two directions have opposite causes and must say so."""
    stats = _stats(minimal_vcf)
    stats.transitions, stats.transversions = 205, 100
    sample = stats.samples["S1"]
    sample.het, sample.hom_alt = 90, 10   # ratio 9.0, far above range
    findings = _findings_for(stats, assay="wgs")
    message = findings["het_hom[S1]"].message
    assert "contamination" in message.lower()


def test_low_het_hom_blames_under_calling(minimal_vcf):
    stats = _stats(minimal_vcf)
    stats.transitions, stats.transversions = 205, 100
    sample = stats.samples["S1"]
    sample.het, sample.hom_alt = 10, 90   # ratio 0.11, far below range
    message = _findings_for(stats, assay="wgs")["het_hom[S1]"].message
    assert "homozygous" in message.lower()


def test_low_call_rate_warns(minimal_vcf):
    stats = _stats(minimal_vcf)
    sample = stats.samples["S2"]
    sample.called, sample.missing = 50, 50   # call rate 0.5
    assert _findings_for(stats)["call_rate[S2]"].level == "warn"


def test_findings_are_sorted_by_severity(minimal_vcf):
    stats = _stats(minimal_vcf)
    levels = [f.level for f in evaluate(stats, assay="wgs")]
    order = {"fail": 0, "warn": 1, "info": 2, "ok": 3}
    assert levels == sorted(levels, key=lambda level: order[level])


def test_verdict_is_ok_when_nothing_is_wrong():
    from variantscope.interpret import Finding

    level, message = overall_verdict([Finding("ok", "x", 1.0, "-", "fine")])
    assert level == "ok"
    assert "No quality problems" in message


_DEEP_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t100\t.\tA\tG\t50\tPASS\tDP=800\tGT\t0/1
chr1\t200\t.\tC\tT\t50\tPASS\tDP=800\tGT\t0/1
"""


def _stats_from_text(tmp_path, text):
    path = tmp_path / "deep.vcf"
    path.write_text(text, encoding="utf-8")
    header, variants = read_vcf(str(path))
    return compute_stats(header, variants)


def test_implausible_germline_depth_is_flagged_for_wgs(tmp_path):
    """800x is not whole-genome coverage, and saying "adequate" would mislead.

    The usual cause is a DP field that sums several callsets or platforms, in
    which case the number is not a coverage figure at all.
    """
    stats = _stats_from_text(tmp_path, _DEEP_VCF)
    finding = _findings_for(stats, assay="wgs")["depth"]

    assert finding.level == "info"
    assert "aggregates" in finding.message
    assert "adequate" not in finding.message


def test_implausible_depth_is_not_flagged_without_an_assay(tmp_path):
    """Targeted sequencing really does run this deep, so `unknown` withholds."""
    stats = _stats_from_text(tmp_path, _DEEP_VCF)
    finding = _findings_for(stats, assay="unknown")["depth"]

    assert finding.level == "ok"


def test_reconstructed_depth_says_so(format_depth_vcf):
    """A figure summed from FORMAT/DP is labelled, not passed off as INFO/DP."""
    header, variants = read_vcf(str(format_depth_vcf))
    stats = compute_stats(header, variants)
    finding = _findings_for(stats, assay="wgs")["depth"]

    assert "FORMAT/DP" in finding.message


_NO_DEPTH_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	100	.	A	G	50	PASS	.	GT	0/1
chr1	200	.	C	T	50	PASS	.	GT	0/1
"""


def test_absent_depth_names_both_fields(tmp_path):
    """With no DP anywhere, the message must not claim only INFO/DP was sought."""
    stats = _stats_from_text(tmp_path, _NO_DEPTH_VCF)
    finding = _findings_for(stats, assay="wgs")["depth"]

    assert stats.depth_source is None
    assert finding.level == "info"
    assert "INFO/DP" in finding.message
    assert "FORMAT/DP" in finding.message
