"""Figure generation.

Each function draws one figure and returns the paths it wrote.  Figures are
saved in every requested format from a single render, so the raster and
vector versions are guaranteed identical.

Every plotting function returns an empty list when it has nothing to draw,
rather than emitting a blank axis.  An empty figure in a report is worse
than a missing one: it looks like a result.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from variantscope import style
from variantscope.metrics import SUBSTITUTION_CLASSES, VariantStats

# Variant kinds in the order we want them presented.
KIND_ORDER = ["SNV", "INS", "DEL", "MNP", "COMPLEX", "SYMBOLIC"]


def _save(fig, outdir: Path, name: str, formats: list[str]) -> list[str]:
    """Write one figure in each requested format and close it."""
    outdir.mkdir(parents=True, exist_ok=True)
    written: list[str] = []
    for extension in formats:
        path = outdir / f"{name}.{extension}"
        fig.savefig(path)
        written.append(str(path))
    plt.close(fig)
    return written


def plot_variant_types(stats: VariantStats, outdir: Path, formats: list[str]) -> list[str]:
    """Counts of each variant class, at the allele level."""
    labels = [k for k in KIND_ORDER if stats.by_kind.get(k)]
    if not labels:
        return []
    counts = [stats.by_kind[k] for k in labels]

    fig, axis = plt.subplots(figsize=(5.0, 3.2))
    bars = axis.bar(labels, counts, color=style.PRIMARY, width=0.62)
    # SNVs usually dwarf everything else, so annotate rather than rely on height.
    for bar, count in zip(bars, counts):
        axis.annotate(
            f"{count:,}",
            (bar.get_x() + bar.get_width() / 2, bar.get_height()),
            ha="center",
            va="bottom",
            fontsize=7.5,
            color="#444",
        )
    axis.set_ylim(0, max(counts) * 1.15)
    style.finish(fig, axis, "Variant classes", ylabel="Alternate alleles")
    return _save(fig, outdir, "variant_types", formats)


def plot_substitution_spectrum(
    stats: VariantStats, outdir: Path, formats: list[str]
) -> list[str]:
    """The six strand-folded substitution classes.

    Transitions are highlighted, because their share relative to
    transversions is the quality signal being read off this plot.
    """
    counts = [stats.substitutions.get(c, 0) for c in SUBSTITUTION_CLASSES]
    if not any(counts):
        return []
    total = sum(counts)
    fractions = [c / total for c in counts]
    colours = [style.SUBSTITUTION_COLOURS[c] for c in SUBSTITUTION_CLASSES]

    fig, axis = plt.subplots(figsize=(5.0, 3.2))
    axis.bar(SUBSTITUTION_CLASSES, fractions, color=colours, width=0.62)
    axis.set_ylim(0, max(fractions) * 1.2)
    axis.yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")

    ratio = stats.ti_tv
    subtitle = f"Ti/Tv = {ratio:.2f}" if ratio else "Ti/Tv undefined"
    axis.annotate(
        subtitle,
        xy=(0.98, 0.95),
        xycoords="axes fraction",
        ha="right",
        va="top",
        fontsize=8.5,
        color="#444",
    )
    # Explain the colour coding without a legend box.
    axis.annotate(
        "darker = transition",
        xy=(0.98, 0.86),
        xycoords="axes fraction",
        ha="right",
        va="top",
        fontsize=7.5,
        color=style.MUTED,
    )
    style.finish(fig, axis, "Substitution spectrum", ylabel="Share of SNVs")
    return _save(fig, outdir, "substitution_spectrum", formats)


def plot_quality_distribution(
    stats: VariantStats, outdir: Path, formats: list[str]
) -> list[str]:
    """Histogram of QUAL scores, with the median marked."""
    values = stats.qual.sample()
    if len(values) < 2:
        return []
    array = np.asarray(values, dtype=float)

    fig, axis = plt.subplots(figsize=(5.0, 3.2))
    # QUAL is heavily right-skewed; clipping at the 99th percentile keeps the
    # bulk of the distribution legible instead of compressing it into one bin.
    upper = float(np.percentile(array, 99))
    axis.hist(np.clip(array, None, upper), bins=50, color=style.PRIMARY, edgecolor="white",
              linewidth=0.3)
    median = stats.qual.median
    if median is not None:
        axis.axvline(median, color=style.ACCENT, linewidth=1.2, linestyle="--")
        axis.annotate(
            f"median {median:,.0f}",
            xy=(median, axis.get_ylim()[1] * 0.92),
            xytext=(4, 0),
            textcoords="offset points",
            fontsize=8,
            color=style.ACCENT,
        )
    style.finish(
        fig, axis, "Variant quality (QUAL)",
        xlabel="QUAL (clipped at 99th percentile)", ylabel="Sites",
    )
    return _save(fig, outdir, "quality_distribution", formats)


def plot_depth_distribution(stats: VariantStats, outdir: Path, formats: list[str]) -> list[str]:
    """Histogram of site read depth."""
    values = stats.depth.sample()
    if len(values) < 2:
        return []
    array = np.asarray(values, dtype=float)

    fig, axis = plt.subplots(figsize=(5.0, 3.2))
    upper = float(np.percentile(array, 99))
    axis.hist(np.clip(array, None, upper), bins=50, color=style.PRIMARY, edgecolor="white",
              linewidth=0.3)
    # The 10x line is where heterozygous calling becomes unreliable.
    axis.axvline(10, color=style.ACCENT, linewidth=1.0, linestyle=":")
    axis.annotate(
        "10x", xy=(10, axis.get_ylim()[1] * 0.95), xytext=(3, 0),
        textcoords="offset points", fontsize=7.5, color=style.ACCENT,
    )
    style.finish(fig, axis, "Read depth at variant sites", xlabel="Depth", ylabel="Sites")
    return _save(fig, outdir, "depth_distribution", formats)


def plot_allele_frequency(stats: VariantStats, outdir: Path, formats: list[str]) -> list[str]:
    """Allele-frequency spectrum.

    In a healthy population call set this is strongly L-shaped: most variants
    are rare.  A flat or U-shaped spectrum points at genotyping error or at
    a cohort too small for the frequency estimate to mean anything.
    """
    values = stats.allele_freq.sample()
    if len(values) < 2:
        return []

    fig, axis = plt.subplots(figsize=(5.0, 3.2))
    axis.hist(values, bins=40, range=(0, 1), color=style.PRIMARY,
              edgecolor="white", linewidth=0.3)
    style.finish(
        fig, axis, "Allele-frequency spectrum",
        xlabel="Alternate allele frequency", ylabel="Alleles",
    )
    return _save(fig, outdir, "allele_frequency", formats)


def plot_indel_lengths(stats: VariantStats, outdir: Path, formats: list[str]) -> list[str]:
    """Indel size distribution, deletions negative and insertions positive."""
    if not stats.indel_lengths:
        return []
    # Beyond ~25 bp, short-read indel calls are too sparse and too unreliable
    # to be worth plotting individually.
    window = 25
    lengths = list(range(-window, window + 1))
    lengths.remove(0)
    counts = [stats.indel_lengths.get(length, 0) for length in lengths]
    if not any(counts):
        return []

    colours = [style.ACCENT if length < 0 else style.PRIMARY for length in lengths]
    fig, axis = plt.subplots(figsize=(5.6, 3.2))
    axis.bar(lengths, counts, color=colours, width=0.85)
    axis.axvline(0, color="#999", linewidth=0.6)
    axis.annotate("deletions", xy=(0.03, 0.93), xycoords="axes fraction",
                  fontsize=7.5, color=style.ACCENT)
    axis.annotate("insertions", xy=(0.97, 0.93), xycoords="axes fraction",
                  ha="right", fontsize=7.5, color=style.PRIMARY)
    style.finish(
        fig, axis, f"Indel length distribution (+/-{window} bp)",
        xlabel="Length change (bp)", ylabel="Alleles",
    )
    return _save(fig, outdir, "indel_lengths", formats)


def plot_per_chromosome(stats: VariantStats, outdir: Path, formats: list[str]) -> list[str]:
    """Variant counts per contig, or density per Mb when lengths are known.

    Density is much the more useful view: raw counts mostly recapitulate
    chromosome length and tell you nothing you did not already know.
    """
    if not stats.per_chrom:
        return []

    items = stats.per_chrom.most_common(30)
    names = [name for name, _ in items]
    counts = [count for _, count in items]

    lengths = [stats.contig_lengths.get(name) for name in names]
    use_density = all(length for length in lengths)
    if use_density:
        values = [count / (length / 1_000_000) for count, length in zip(counts, lengths)]
        ylabel, title = "Variants per Mb", "Variant density by contig"
    else:
        values = counts
        ylabel, title = "Variants", "Variant count by contig (top 30)"

    fig, axis = plt.subplots(figsize=(max(5.0, len(names) * 0.28), 3.2))
    axis.bar(names, values, color=style.PRIMARY, width=0.7)
    axis.tick_params(axis="x", rotation=90)
    style.finish(fig, axis, title, ylabel=ylabel)
    return _save(fig, outdir, "per_chromosome", formats)


def plot_sample_metrics(stats: VariantStats, outdir: Path, formats: list[str]) -> list[str]:
    """Per-sample Ti/Tv and het/hom-alt ratio side by side.

    Drawn only for a cohort: with a single sample there is nothing to
    compare against, and the figure would say less than the number itself.
    """
    samples = [s for s in stats.samples.values() if s.called]
    if len(samples) < 2:
        return []

    names = [s.name for s in samples]
    titv = [s.ti_tv or 0.0 for s in samples]
    hethom = [s.het_hom_ratio or 0.0 for s in samples]

    fig, axes = plt.subplots(1, 2, figsize=(max(6.0, len(names) * 0.5), 3.2))
    positions = np.arange(len(names))

    for axis, values, title in (
        (axes[0], titv, "Ti/Tv by sample"),
        (axes[1], hethom, "Het / hom-alt by sample"),
    ):
        axis.bar(positions, values, color=style.PRIMARY, width=0.65)
        if len(values) > 2:
            # A cohort median line makes outlier samples obvious at a glance.
            median = float(np.median([v for v in values if v]))
            axis.axhline(median, color=style.ACCENT, linewidth=1.0, linestyle="--")
        axis.set_xticks(positions)
        axis.set_xticklabels(names, rotation=90)
        style.finish(fig, axis, title)

    fig.tight_layout()
    return _save(fig, outdir, "sample_metrics", formats)


def generate_all(stats: VariantStats, outdir: Path, formats: list[str]) -> dict[str, list[str]]:
    """Draw every applicable figure; returns {figure name: paths written}."""
    style.apply_style()
    builders = {
        "variant_types": plot_variant_types,
        "substitution_spectrum": plot_substitution_spectrum,
        "quality_distribution": plot_quality_distribution,
        "depth_distribution": plot_depth_distribution,
        "allele_frequency": plot_allele_frequency,
        "indel_lengths": plot_indel_lengths,
        "per_chromosome": plot_per_chromosome,
        "sample_metrics": plot_sample_metrics,
    }
    produced: dict[str, list[str]] = {}
    for name, builder in builders.items():
        paths = builder(stats, outdir, formats)
        if paths:
            produced[name] = paths
    return produced
