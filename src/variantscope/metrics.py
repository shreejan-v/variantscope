"""Streaming computation of variant quality-control metrics.

Every metric here is accumulated in a single pass over the VCF.  That is a
deliberate constraint: a whole-genome VCF for one human sample is tens of
millions of records, and holding them in memory to compute a median is not
an option on a laptop.  Where a distribution is genuinely needed (histograms,
quantiles), a bounded reservoir sample stands in for the full data.
"""

from __future__ import annotations

import random
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Any, Iterable

from variantscope.vcf import Variant, VcfHeader

# Purines and pyrimidines.  A transition swaps like for like (A<->G, C<->T);
# anything else is a transversion.  There are twice as many possible
# transversions as transitions, so a purely random mutational process gives
# Ti/Tv = 0.5.  Real genomes sit far above that, which is exactly why the
# ratio is such a sensitive false-positive detector.
_TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}

_BASES = {"A", "C", "G", "T"}

# Complement used to fold a substitution onto its pyrimidine representative,
# so that C>A and its reverse-complement G>T are counted together.
_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}

# The six strand-folded substitution classes, in the order conventionally
# used in mutational-signature plots.
SUBSTITUTION_CLASSES = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]

# How many values to retain per distribution for quantiles and histograms.
# 200k is far more than any plot resolves, and bounds memory at a few MB.
RESERVOIR_SIZE = 200_000

# Below this many samples a singleton count carries no information: every
# alternate allele in a one- or two-sample VCF is private by definition.
MIN_COHORT_FOR_SINGLETONS = 3


class StreamingNumeric:
    """Exact count/mean/variance/min/max, plus a reservoir for quantiles.

    Mean and variance use Welford's online algorithm, which is numerically
    stable and needs no second pass.  Quantiles cannot be computed exactly
    in one pass without unbounded memory, so they are estimated from a
    uniform reservoir sample (Vitter's Algorithm R).
    """

    def __init__(self, seed: int = 0, capacity: int = RESERVOIR_SIZE) -> None:
        self.n = 0
        self._mean = 0.0
        self._m2 = 0.0
        self.minimum: float | None = None
        self.maximum: float | None = None
        self._reservoir: list[float] = []
        self._capacity = capacity
        self._rng = random.Random(seed)

    def add(self, value: float) -> None:
        self.n += 1
        delta = value - self._mean
        self._mean += delta / self.n
        self._m2 += delta * (value - self._mean)

        if self.minimum is None or value < self.minimum:
            self.minimum = value
        if self.maximum is None or value > self.maximum:
            self.maximum = value

        if len(self._reservoir) < self._capacity:
            self._reservoir.append(value)
        else:
            j = self._rng.randint(0, self.n - 1)
            if j < self._capacity:
                self._reservoir[j] = value

    @property
    def mean(self) -> float | None:
        return self._mean if self.n else None

    @property
    def stdev(self) -> float | None:
        if self.n < 2:
            return None
        return (self._m2 / (self.n - 1)) ** 0.5

    def quantile(self, q: float) -> float | None:
        """Estimate a quantile from the reservoir sample.

        Exact when the number of observations never exceeded the reservoir
        capacity, which covers most exome and panel VCFs.
        """
        if not self._reservoir:
            return None
        ordered = sorted(self._reservoir)
        if len(ordered) == 1:
            return ordered[0]
        position = q * (len(ordered) - 1)
        lower = int(position)
        upper = min(lower + 1, len(ordered) - 1)
        weight = position - lower
        return ordered[lower] * (1 - weight) + ordered[upper] * weight

    @property
    def median(self) -> float | None:
        return self.quantile(0.5)

    @property
    def is_exact(self) -> bool:
        """True when the reservoir held every observation."""
        return self.n <= self._capacity

    def sample(self) -> list[float]:
        """The retained values, for histogram plotting."""
        return list(self._reservoir)

    def summary(self) -> dict[str, Any]:
        return {
            "n": self.n,
            "mean": self.mean,
            "stdev": self.stdev,
            "min": self.minimum,
            "q1": self.quantile(0.25),
            "median": self.median,
            "q3": self.quantile(0.75),
            "max": self.maximum,
            "quantiles_exact": self.is_exact,
        }


def classify_allele(ref: str, alt: str) -> tuple[str, int]:
    """Classify one REF/ALT pair.

    Returns
    -------
    (kind, length_change)
        ``kind`` is one of SNV, INS, DEL, MNP, SYMBOLIC or COMPLEX.
        ``length_change`` is len(alt) - len(ref), so it is positive for an
        insertion, negative for a deletion and zero for a substitution.

    Notes
    -----
    This is deliberately a per-allele classification, not a per-site one.
    A multi-allelic site such as ``REF=A ALT=G,AT`` contains both an SNV and
    an insertion, and counting it as a single "variant" of one type would
    misreport the call set.
    """
    # Symbolic (<DEL>, <NON_REF>, <*>) and breakend notation carry no
    # sequence, so no base-level classification is possible.
    if alt.startswith("<") or "[" in alt or "]" in alt or alt == "*":
        return "SYMBOLIC", 0

    if len(ref) == 1 and len(alt) == 1:
        if ref in _BASES and alt in _BASES:
            return "SNV", 0
        return "COMPLEX", 0

    if len(ref) == len(alt):
        # Equal-length, multi-base: a multi-nucleotide polymorphism.
        return "MNP", 0

    # VCF represents indels with a shared anchor base.  A clean insertion has
    # the REF as a prefix of the ALT; a clean deletion the reverse.  Anything
    # else changes length *and* sequence, which we call complex.
    if len(alt) > len(ref):
        kind = "INS" if alt.startswith(ref) else "COMPLEX"
    else:
        kind = "DEL" if ref.startswith(alt) else "COMPLEX"
    return kind, len(alt) - len(ref)


def is_transition(ref: str, alt: str) -> bool | None:
    """True for a transition, False for a transversion, None if not an SNV."""
    if len(ref) != 1 or len(alt) != 1 or ref not in _BASES or alt not in _BASES:
        return None
    if ref == alt:
        return None
    return (ref, alt) in _TRANSITIONS


def substitution_class(ref: str, alt: str) -> str | None:
    """Fold an SNV onto one of the six pyrimidine-referenced classes.

    A C>A change on the forward strand is indistinguishable from a G>T change
    on the reverse strand when you do not know which strand was damaged, so
    by convention both are reported as C>A.
    """
    if is_transition(ref, alt) is None:
        return None
    if ref in ("A", "G"):  # purine reference: flip to the complementary strand
        ref, alt = _COMPLEMENT[ref], _COMPLEMENT[alt]
    label = f"{ref}>{alt}"
    return label if label in SUBSTITUTION_CLASSES else None


@dataclass
class SampleStats:
    """Per-sample genotype counts."""

    name: str
    called: int = 0
    missing: int = 0
    hom_ref: int = 0
    het: int = 0
    hom_alt: int = 0
    transitions: int = 0
    transversions: int = 0
    singletons: int = 0
    depth: StreamingNumeric = field(default_factory=StreamingNumeric)

    # How many samples the file declares, needed to decide whether this
    # sample's singleton count means anything.
    cohort_size: int = 1

    @property
    def reportable_singletons(self) -> int | None:
        """Singleton count, or None when the cohort is too small to define one.

        A singleton is an alternate allele carried by exactly one sample.  In a
        one- or two-sample VCF every variant qualifies, so the count simply
        equals the number of variants called and says nothing about the sample.
        Reported as absent rather than as a number that looks like a result.
        """
        if self.cohort_size < MIN_COHORT_FOR_SINGLETONS:
            return None
        return self.singletons

    @property
    def call_rate(self) -> float | None:
        total = self.called + self.missing
        return self.called / total if total else None

    @property
    def het_hom_ratio(self) -> float | None:
        """Heterozygous / homozygous-alternate ratio.

        A standard sanity check: human whole-genome samples sit near 1.5-2.0.
        A strongly depressed value suggests either genuine inbreeding or,
        more often, under-calling of heterozygous sites at low depth.
        """
        return self.het / self.hom_alt if self.hom_alt else None

    @property
    def ti_tv(self) -> float | None:
        return self.transitions / self.transversions if self.transversions else None

    def to_dict(self) -> dict[str, Any]:
        return {
            "sample": self.name,
            "variants_called": self.called,
            "missing_genotypes": self.missing,
            "call_rate": self.call_rate,
            "hom_ref": self.hom_ref,
            "het": self.het,
            "hom_alt": self.hom_alt,
            "het_hom_alt_ratio": self.het_hom_ratio,
            "ti_tv": self.ti_tv,
            "singletons": self.reportable_singletons,
            "mean_depth": self.depth.mean,
            "median_depth": self.depth.median,
        }


@dataclass
class VariantStats:
    """All quality-control metrics for one VCF, accumulated in one pass."""

    # Site-level counts
    sites_total: int = 0
    sites_pass: int = 0
    sites_filtered: int = 0
    sites_multiallelic: int = 0
    sites_with_id: int = 0

    # Allele-level counts, because a multi-allelic site holds several variants
    alleles_total: int = 0
    by_kind: Counter = field(default_factory=Counter)

    transitions: int = 0
    transversions: int = 0
    substitutions: Counter = field(default_factory=Counter)
    indel_lengths: Counter = field(default_factory=Counter)

    per_chrom: Counter = field(default_factory=Counter)
    filters: Counter = field(default_factory=Counter)

    qual: StreamingNumeric = field(default_factory=StreamingNumeric)
    depth: StreamingNumeric = field(default_factory=StreamingNumeric)
    allele_freq: StreamingNumeric = field(default_factory=StreamingNumeric)

    samples: dict[str, SampleStats] = field(default_factory=dict)
    contig_lengths: dict[str, int | None] = field(default_factory=dict)

    # Which field the site depths were read from, so the report can say
    # whether the figure was written by the caller or reconstructed here.
    depth_source: str | None = None

    # Records we could not interpret, kept so the report can be honest
    # about coverage rather than silently dropping them.
    skipped_symbolic: int = 0

    @property
    def ti_tv(self) -> float | None:
        """Transition/transversion ratio across all SNVs."""
        return self.transitions / self.transversions if self.transversions else None

    @property
    def snv_count(self) -> int:
        return self.by_kind.get("SNV", 0)

    @property
    def indel_count(self) -> int:
        return self.by_kind.get("INS", 0) + self.by_kind.get("DEL", 0)

    @property
    def snv_indel_ratio(self) -> float | None:
        return self.snv_count / self.indel_count if self.indel_count else None

    @property
    def known_fraction(self) -> float | None:
        """Fraction of sites carrying a database ID (usually an rsID)."""
        return self.sites_with_id / self.sites_total if self.sites_total else None

    @property
    def pass_rate(self) -> float | None:
        return self.sites_pass / self.sites_total if self.sites_total else None

    @property
    def genome_length(self) -> int | None:
        lengths = [v for v in self.contig_lengths.values() if v]
        return sum(lengths) if lengths else None

    @property
    def density_basis(self) -> int | None:
        """Summed length of the contigs that actually carry variants.

        The header of a human VCF declares every contig in the reference,
        including alternate scaffolds, decoys and the chromosomes the file
        does not cover.  Dividing by that total understates density for any
        file restricted to part of the genome: a chromosome-22 VCF would be
        divided by three gigabases.  Restricting the denominator to contigs
        carrying at least one variant makes the figure mean what it says.
        """
        lengths = [
            self.contig_lengths[name]
            for name in self.per_chrom
            if self.contig_lengths.get(name)
        ]
        return sum(lengths) if lengths else None

    @property
    def variants_per_mb(self) -> float | None:
        """Variant density over the contigs present in the file.

        Available only when the header declares a length for them.
        """
        length = self.density_basis
        if not length:
            return None
        return self.sites_total / (length / 1_000_000)


def _extract_depth(variant: Variant) -> float | None:
    """Pull a site depth from INFO/DP, which is where most callers put it."""
    value = variant.info.get("DP")
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, list):
        value = value[0]
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _extract_site_depth(variant: Variant) -> tuple[float, str] | None:
    """Site depth and the field it came from.

    INFO/DP is the usual home, and the specification defines it as the depth
    combined across samples.  Several widely used call sets omit it while
    carrying FORMAT/DP for every sample, so the per-sample values are summed
    to reconstruct the same quantity.  The source travels with the number,
    because a reconstructed figure should not be mistaken for one the caller
    wrote itself.
    """
    info_depth = _extract_depth(variant)
    if info_depth is not None:
        return info_depth, "INFO/DP"

    total = 0.0
    seen = False
    for sample in variant.samples:
        raw = sample.get("DP")
        if not raw or raw == ".":
            continue
        try:
            total += float(raw)
        except ValueError:
            continue
        seen = True
    return (total, "FORMAT/DP") if seen else None


def _extract_allele_freq(variant: Variant) -> list[float]:
    """Read INFO/AF, falling back to AC/AN when AF is absent.

    Many callers emit AC (allele count) and AN (allele number) but not AF,
    and AF = AC/AN by definition, so computing it costs nothing and avoids
    an empty allele-frequency plot.
    """
    raw = variant.info.get("AF")
    values: list[float] = []
    if raw is not None and not isinstance(raw, bool):
        items = raw if isinstance(raw, list) else [raw]
        for item in items:
            try:
                values.append(float(item))
            except (TypeError, ValueError):
                continue
        if values:
            return values

    ac_raw, an_raw = variant.info.get("AC"), variant.info.get("AN")
    if ac_raw is None or an_raw is None:
        return []
    try:
        an = float(an_raw[0] if isinstance(an_raw, list) else an_raw)
    except (TypeError, ValueError):
        return []
    if an <= 0:
        return []
    ac_items = ac_raw if isinstance(ac_raw, list) else [ac_raw]
    for item in ac_items:
        try:
            values.append(float(item) / an)
        except (TypeError, ValueError):
            continue
    return values


def compute_stats(
    header: VcfHeader,
    variants: Iterable[Variant],
    pass_only: bool = False,
    min_qual: float | None = None,
) -> VariantStats:
    """Accumulate every metric in a single streaming pass over the VCF.

    Parameters
    ----------
    header:
        Parsed VCF header; supplies sample names and contig lengths.
    variants:
        Iterator of Variant records, as returned by :func:`read_vcf`.
    pass_only:
        Skip records whose FILTER is neither PASS nor '.'.  Note that the
        filtered-site counter is still incremented first, so the report can
        state how many records the filter removed.
    min_qual:
        Skip records with QUAL below this threshold.  Records with no QUAL
        are retained, since absence of a score is not evidence of a bad call.
    """
    stats = VariantStats(contig_lengths=dict(header.contigs))
    for name in header.samples:
        stats.samples[name] = SampleStats(
            name=name, cohort_size=len(header.samples)
        )

    for variant in variants:
        # Record filter status before applying any user filtering, so the
        # denominator in the report reflects the file as it was delivered.
        if variant.passed:
            stats.sites_pass += 1
        else:
            stats.sites_filtered += 1
            for label in variant.filters:
                stats.filters[label] += 1

        if pass_only and not variant.passed:
            continue
        if min_qual is not None and variant.qual is not None and variant.qual < min_qual:
            continue

        stats.sites_total += 1
        stats.per_chrom[variant.chrom] += 1

        if variant.passed:
            stats.filters["PASS"] += 1
        if variant.is_multiallelic:
            stats.sites_multiallelic += 1
        if variant.has_id:
            stats.sites_with_id += 1

        if variant.qual is not None:
            stats.qual.add(variant.qual)

        site_depth = _extract_site_depth(variant)
        if site_depth is not None:
            value, source = site_depth
            stats.depth.add(value)
            stats.depth_source = source

        for freq in _extract_allele_freq(variant):
            if 0.0 <= freq <= 1.0:
                stats.allele_freq.add(freq)

        # Allele-level classification.
        for alt in variant.alts:
            stats.alleles_total += 1
            kind, length_change = classify_allele(variant.ref, alt)
            stats.by_kind[kind] += 1

            if kind == "SYMBOLIC":
                stats.skipped_symbolic += 1
                continue

            if kind in ("INS", "DEL") and length_change:
                stats.indel_lengths[length_change] += 1

            if kind == "SNV":
                transition = is_transition(variant.ref, alt)
                if transition is True:
                    stats.transitions += 1
                elif transition is False:
                    stats.transversions += 1
                label = substitution_class(variant.ref, alt)
                if label:
                    stats.substitutions[label] += 1

        _accumulate_samples(stats, variant)

    return stats


def _accumulate_samples(stats: VariantStats, variant: Variant) -> None:
    """Update per-sample genotype counters for one record."""
    if not stats.samples:
        return

    names = list(stats.samples)
    genotypes = list(variant.genotypes())

    # A singleton is an alternate allele seen in exactly one sample across
    # the cohort.  It is the classic signal of a sample-specific artefact
    # when one sample carries far more of them than its peers.
    carriers = [
        index
        for index, gt in enumerate(genotypes)
        if gt is not None and any(allele > 0 for allele in gt)
    ]
    singleton_carrier = carriers[0] if len(carriers) == 1 else None

    for index, genotype in enumerate(genotypes):
        if index >= len(names):
            break
        sample = stats.samples[names[index]]

        raw_depth = variant.samples[index].get("DP") if index < len(variant.samples) else None
        if raw_depth and raw_depth != ".":
            try:
                sample.depth.add(float(raw_depth))
            except ValueError:
                pass

        if genotype is None:
            sample.missing += 1
            continue

        sample.called += 1
        alt_alleles = {a for a in genotype if a > 0}

        if not alt_alleles:
            sample.hom_ref += 1
            continue

        if len(set(genotype)) == 1:
            sample.hom_alt += 1
        else:
            sample.het += 1

        if singleton_carrier == index:
            sample.singletons += 1

        # Per-sample Ti/Tv counts only the alleles this sample actually carries.
        for allele_index in alt_alleles:
            if allele_index - 1 >= len(variant.alts):
                continue
            alt = variant.alts[allele_index - 1]
            transition = is_transition(variant.ref, alt)
            if transition is True:
                sample.transitions += 1
            elif transition is False:
                sample.transversions += 1
