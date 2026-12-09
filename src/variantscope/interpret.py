"""Turn raw metrics into judgements a reviewer can act on.

Most VCF summarisers stop at printing numbers.  The hard part for anyone
actually using a call set is knowing which numbers are *wrong*, and the
expected ranges differ sharply by assay: an exome has a much higher Ti/Tv
than a whole genome because coding sequence is CpG-rich and selection has
shaped it, so a single universal threshold would be useless.

Every expectation below is annotated with where it comes from.  They are
rules of thumb from the human-genomics literature and from GATK's own
variant-filtering guidance, not hard biological constants, and they are
close to meaningless outside human germline sequencing.  The ``--assay``
flag therefore defaults to ``unknown``, under which VariantScope reports
metrics but withholds most pass/fail judgements.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Any, Literal

from variantscope.metrics import VariantStats

Level = Literal["ok", "info", "warn", "fail"]

# Expected ranges by assay type.
#
#   ti_tv      Transition/transversion ratio.  Random mutation gives 0.5;
#              real human variation gives ~2.0-2.1 genome-wide and ~3.0 in
#              exons.  False-positive calls are close to random, so they
#              drag the ratio towards 0.5 - which makes Ti/Tv the single
#              most useful one-number check on a call set.
#   het_hom    Heterozygous to homozygous-alternate ratio.
#   snv_indel  SNVs per indel.
#
# Sources: GATK germline short-variant best-practice documentation; Wang et al.
# (2015) Sci Rep 5:17875 on Ti/Tv as a quality metric; 1000 Genomes Project
# Phase 3 summary statistics.  Values are approximate and population-dependent.
ASSAY_EXPECTATIONS: dict[str, dict[str, tuple[float, float]]] = {
    "wgs": {"ti_tv": (1.95, 2.15), "het_hom": (1.3, 2.1), "snv_indel": (4.0, 10.0)},
    "wes": {"ti_tv": (2.80, 3.30), "het_hom": (1.0, 2.0), "snv_indel": (6.0, 20.0)},
    "panel": {"ti_tv": (2.00, 3.50), "het_hom": (0.5, 3.0), "snv_indel": (3.0, 30.0)},
    "unknown": {},
}

# Below this, a heterozygous call is being made with too few reads for the
# binomial sampling of the two alleles to be reliable.
MIN_RELIABLE_DEPTH = 10.0

# A germline genome or exome sequenced to this depth is unusual enough to
# be worth a note: in practice it almost always means DP aggregates several
# datasets, or that the file is targeted data mislabelled as whole-genome.
IMPLAUSIBLE_GERMLINE_DEPTH = 500.0

# A call rate below this usually means the sample failed, not that the
# genome is unusual.
MIN_CALL_RATE = 0.90

# Multi-allelic sites above this fraction suggest the VCF has not been
# normalised (bcftools norm -m -any), which breaks many downstream tools.
MAX_MULTIALLELIC_FRACTION = 0.10


@dataclass
class Finding:
    """One quality judgement about the call set."""

    level: Level
    metric: str
    value: float | None
    expected: str
    message: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _in_range(value: float, bounds: tuple[float, float]) -> bool:
    return bounds[0] <= value <= bounds[1]


def _format(value: float | None, places: int = 3) -> str:
    return "not available" if value is None else f"{value:.{places}f}"


def evaluate(stats: VariantStats, assay: str = "unknown") -> list[Finding]:
    """Produce an ordered list of findings, most severe first.

    Parameters
    ----------
    stats:
        Metrics from :func:`variantscope.metrics.compute_stats`.
    assay:
        One of ``wgs``, ``wes``, ``panel`` or ``unknown``.  Determines which
        expected ranges apply; ``unknown`` suppresses assay-specific
        judgements rather than guessing.
    """
    assay = assay.lower()
    expectations = ASSAY_EXPECTATIONS.get(assay, {})
    findings: list[Finding] = []

    findings.extend(_check_ti_tv(stats, assay, expectations))
    findings.extend(_check_snv_indel(stats, assay, expectations))
    findings.extend(_check_depth(stats, assay))
    findings.extend(_check_filters(stats))
    findings.extend(_check_multiallelic(stats))
    findings.extend(_check_known_fraction(stats))
    findings.extend(_check_samples(stats, expectations))

    severity = {"fail": 0, "warn": 1, "info": 2, "ok": 3}
    findings.sort(key=lambda f: severity[f.level])
    return findings


def _check_ti_tv(stats: VariantStats, assay: str, exp: dict) -> list[Finding]:
    ratio = stats.ti_tv
    if ratio is None:
        return [
            Finding(
                "info",
                "ti_tv",
                None,
                "n/a",
                "No transversions were observed, so Ti/Tv is undefined. "
                "This is normal for very small or heavily filtered call sets.",
            )
        ]

    # This check needs no assay knowledge: a ratio near 0.5 is the signature
    # of essentially random base changes, i.e. noise rather than biology.
    if ratio < 1.0:
        return [
            Finding(
                "fail",
                "ti_tv",
                ratio,
                "> 1.0 for any real variant set",
                f"Ti/Tv is {ratio:.2f}, approaching the 0.5 expected if base changes "
                "were random. This strongly suggests the call set is dominated by "
                "false positives, or that REF/ALT have been mis-assigned.",
            )
        ]

    bounds = exp.get("ti_tv")
    if not bounds:
        return [
            Finding(
                "info",
                "ti_tv",
                ratio,
                "assay-dependent",
                f"Ti/Tv is {ratio:.2f}. Re-run with --assay wgs or --assay wes "
                "to have this compared against an expected range.",
            )
        ]

    if _in_range(ratio, bounds):
        return [
            Finding(
                "ok",
                "ti_tv",
                ratio,
                f"{bounds[0]}-{bounds[1]} ({assay})",
                f"Ti/Tv is {ratio:.2f}, within the range expected for {assay.upper()}.",
            )
        ]

    direction = "below" if ratio < bounds[0] else "above"
    level: Level = "warn" if ratio < bounds[0] else "info"
    explanation = (
        "A depressed ratio usually means false positives are diluting real "
        "variants; consider raising the quality or depth threshold."
        if ratio < bounds[0]
        else "An elevated ratio is less often a problem, but can indicate "
        "over-aggressive filtering that has removed real transversions, or "
        "that the target region is more coding-dense than assumed."
    )
    return [
        Finding(
            level,
            "ti_tv",
            ratio,
            f"{bounds[0]}-{bounds[1]} ({assay})",
            f"Ti/Tv is {ratio:.2f}, {direction} the {bounds[0]}-{bounds[1]} expected "
            f"for {assay.upper()}. {explanation}",
        )
    ]


def _check_snv_indel(stats: VariantStats, assay: str, exp: dict) -> list[Finding]:
    ratio = stats.snv_indel_ratio
    bounds = exp.get("snv_indel")
    if ratio is None or not bounds:
        return []
    if _in_range(ratio, bounds):
        return [
            Finding(
                "ok",
                "snv_indel_ratio",
                ratio,
                f"{bounds[0]}-{bounds[1]} ({assay})",
                f"{ratio:.1f} SNVs per indel, as expected for {assay.upper()}.",
            )
        ]
    return [
        Finding(
            "warn",
            "snv_indel_ratio",
            ratio,
            f"{bounds[0]}-{bounds[1]} ({assay})",
            f"{ratio:.1f} SNVs per indel is outside the expected range. A low value "
            "often means indels are being over-called in low-complexity or repeat "
            "regions, where alignment is unreliable.",
        )
    ]


def _check_depth(stats: VariantStats, assay: str = "unknown") -> list[Finding]:
    mean_depth = stats.depth.mean
    if mean_depth is None:
        return [
            Finding(
                "info",
                "depth",
                None,
                "DP present",
                "Neither INFO/DP nor FORMAT/DP was found, so depth could not "
                "be assessed. Depth is the main determinant of whether "
                "heterozygous sites can be called at all.",
            )
        ]
    # Where the number came from changes how much weight it deserves, so it
    # is stated rather than left for the reader to guess.
    origin = (
        " The figure is the sum of FORMAT/DP across samples, since INFO/DP is "
        "absent."
        if stats.depth_source == "FORMAT/DP"
        else ""
    )

    if mean_depth < MIN_RELIABLE_DEPTH:
        return [
            Finding(
                "warn",
                "depth",
                mean_depth,
                f">= {MIN_RELIABLE_DEPTH:.0f}x",
                f"Mean site depth is {mean_depth:.1f}x. Below about "
                f"{MIN_RELIABLE_DEPTH:.0f}x, heterozygous sites are systematically "
                "missed because one of the two alleles may not be sampled at all."
                + origin,
            )
        ]

    if assay in ("wgs", "wes") and mean_depth > IMPLAUSIBLE_GERMLINE_DEPTH:
        return [
            Finding(
                "info",
                "depth",
                mean_depth,
                f"<= {IMPLAUSIBLE_GERMLINE_DEPTH:.0f}x for {assay.upper()}",
                f"Mean site depth is {mean_depth:.1f}x, far above what "
                f"{assay.upper()} sequencing delivers. DP most likely aggregates "
                "several callsets or platforms, in which case it is not a "
                "coverage figure and the depth checks below do not apply to it."
                + origin,
            )
        ]

    return [
        Finding(
            "ok",
            "depth",
            mean_depth,
            f">= {MIN_RELIABLE_DEPTH:.0f}x",
            f"Mean site depth is {mean_depth:.1f}x, adequate for confident "
            "heterozygous calling." + origin,
        )
    ]


def _check_filters(stats: VariantStats) -> list[Finding]:
    rate = stats.pass_rate
    if rate is None:
        return []
    if stats.sites_filtered == 0:
        return [
            Finding(
                "info",
                "pass_rate",
                1.0,
                "n/a",
                "No record carries a FILTER value other than PASS. Either filtering "
                "has not been applied yet, or filtered records were removed from "
                "the file - the two are indistinguishable from the VCF alone, and "
                "they mean very different things for downstream analysis.",
            )
        ]
    if rate < 0.5:
        return [
            Finding(
                "warn",
                "pass_rate",
                rate,
                "> 0.5",
                f"Only {rate:.1%} of sites pass filtering. That much rejection "
                "usually points to a problem upstream in alignment or library "
                "preparation rather than to unusually strict thresholds.",
            )
        ]
    return [
        Finding(
            "ok",
            "pass_rate",
            rate,
            "> 0.5",
            f"{rate:.1%} of sites pass filtering.",
        )
    ]


def _check_multiallelic(stats: VariantStats) -> list[Finding]:
    if not stats.sites_total:
        return []
    fraction = stats.sites_multiallelic / stats.sites_total
    if fraction > MAX_MULTIALLELIC_FRACTION:
        return [
            Finding(
                "warn",
                "multiallelic_fraction",
                fraction,
                f"< {MAX_MULTIALLELIC_FRACTION:.0%}",
                f"{fraction:.1%} of sites are multi-allelic. Many annotation and "
                "association tools silently consider only the first ALT allele, so "
                "splitting these first (bcftools norm -m -any) is advisable.",
            )
        ]
    return [
        Finding(
            "ok",
            "multiallelic_fraction",
            fraction,
            f"< {MAX_MULTIALLELIC_FRACTION:.0%}",
            f"{fraction:.1%} of sites are multi-allelic.",
        )
    ]


def _check_known_fraction(stats: VariantStats) -> list[Finding]:
    fraction = stats.known_fraction
    if not fraction:
        return [
            Finding(
                "info",
                "known_fraction",
                0.0,
                "n/a",
                "The ID column is empty throughout, so the proportion of previously "
                "reported variants cannot be assessed. Annotating against dbSNP "
                "would make this check available.",
            )
        ]
    return [
        Finding(
            "info",
            "known_fraction",
            fraction,
            "assay-dependent",
            f"{fraction:.1%} of sites carry a database identifier. For human "
            "germline data a low value is a warning sign, since most common "
            "variation is already catalogued; for a non-model organism it "
            "carries no information at all.",
        )
    ]


def _check_samples(stats: VariantStats, exp: dict) -> list[Finding]:
    findings: list[Finding] = []
    if not stats.samples:
        return findings

    for sample in stats.samples.values():
        rate = sample.call_rate
        if rate is not None and rate < MIN_CALL_RATE:
            findings.append(
                Finding(
                    "warn",
                    f"call_rate[{sample.name}]",
                    rate,
                    f">= {MIN_CALL_RATE:.0%}",
                    f"Sample {sample.name} has genotypes at only {rate:.1%} of sites. "
                    "A sample this incomplete will distort any cohort-level analysis "
                    "and is usually better excluded than imputed.",
                )
            )

        bounds = exp.get("het_hom")
        ratio = sample.het_hom_ratio
        if bounds and ratio is not None and not _in_range(ratio, bounds):
            # The two directions have opposite causes, so they get opposite
            # explanations rather than one hedged sentence covering both.
            if ratio < bounds[0]:
                cause = (
                    "A depressed ratio can reflect genuine consanguinity or "
                    "population history, but at low depth it more often means "
                    "heterozygous sites are being called as homozygous, because "
                    "only one of the two alleles was sampled."
                )
            else:
                cause = (
                    "An elevated ratio points to excess heterozygosity, which is "
                    "the classic signature of sample contamination or of two "
                    "individuals' reads being merged. Paralogous sequence "
                    "collapsing onto one locus produces the same pattern."
                )
            findings.append(
                Finding(
                    "warn",
                    f"het_hom[{sample.name}]",
                    ratio,
                    f"{bounds[0]}-{bounds[1]}",
                    f"Sample {sample.name} has a het/hom-alt ratio of {ratio:.2f}, "
                    f"outside {bounds[0]}-{bounds[1]}. {cause}",
                )
            )

    # Singleton outliers only mean something when there is a cohort to compare
    # against; with one or two samples every variant looks like a singleton.
    if len(stats.samples) >= 3:
        counts = sorted(s.singletons for s in stats.samples.values())
        median = counts[len(counts) // 2]
        if median > 0:
            for sample in stats.samples.values():
                if sample.singletons > 3 * median:
                    findings.append(
                        Finding(
                            "warn",
                            f"singletons[{sample.name}]",
                            float(sample.singletons),
                            f"~{median} (cohort median)",
                            f"Sample {sample.name} carries {sample.singletons} private "
                            f"variants against a cohort median of {median}. An excess "
                            "of this size is more often contamination or a batch "
                            "effect than real private variation.",
                        )
                    )
    return findings


def overall_verdict(findings: list[Finding]) -> tuple[Level, str]:
    """Collapse the findings into one headline status."""
    if any(f.level == "fail" for f in findings):
        return "fail", "Serious problems detected; this call set should not be used as is."
    warnings = [f for f in findings if f.level == "warn"]
    if warnings:
        plural = "s" if len(warnings) > 1 else ""
        return "warn", f"{len(warnings)} issue{plural} worth reviewing before downstream analysis."
    return "ok", "No quality problems detected in the checks performed."
