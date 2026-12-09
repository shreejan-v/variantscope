"""Write results as TSV tables, a JSON summary and a self-contained HTML report.

Three output formats, because they serve different readers: TSV for whoever
wants to re-plot the numbers, JSON for the next tool in a pipeline, and HTML
for the person who has to decide whether the call set is usable.

The HTML embeds its figures as base64 so a single file can be emailed or
attached to a thesis appendix without a directory of images travelling with it.
"""

from __future__ import annotations

import base64
import csv
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from jinja2 import Environment

from variantscope import __version__
from variantscope.interpret import Finding, overall_verdict
from variantscope.metrics import SUBSTITUTION_CLASSES, VariantStats
from variantscope.style import LEVEL_COLOURS


def _write_tsv(path: Path, header: list[str], rows: list[list[Any]]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    return str(path)


def _round(value: Any, places: int = 4) -> Any:
    return round(value, places) if isinstance(value, float) else value


def write_tables(stats: VariantStats, outdir: Path) -> dict[str, str]:
    """Write every result table; returns {table name: path}."""
    tables: dict[str, str] = {}

    summary_rows = [
        ["sites_total", stats.sites_total],
        ["sites_pass", stats.sites_pass],
        ["sites_filtered", stats.sites_filtered],
        ["sites_multiallelic", stats.sites_multiallelic],
        ["sites_with_id", stats.sites_with_id],
        ["alternate_alleles", stats.alleles_total],
        ["snv", stats.snv_count],
        ["insertion", stats.by_kind.get("INS", 0)],
        ["deletion", stats.by_kind.get("DEL", 0)],
        ["mnp", stats.by_kind.get("MNP", 0)],
        ["complex", stats.by_kind.get("COMPLEX", 0)],
        ["symbolic", stats.by_kind.get("SYMBOLIC", 0)],
        ["transitions", stats.transitions],
        ["transversions", stats.transversions],
        ["ti_tv", _round(stats.ti_tv)],
        ["snv_indel_ratio", _round(stats.snv_indel_ratio)],
        ["pass_rate", _round(stats.pass_rate)],
        ["known_fraction", _round(stats.known_fraction)],
        ["mean_qual", _round(stats.qual.mean, 2)],
        ["median_qual", _round(stats.qual.median, 2)],
        ["mean_depth", _round(stats.depth.mean, 2)],
        ["median_depth", _round(stats.depth.median, 2)],
        ["variants_per_mb", _round(stats.variants_per_mb, 2)],
        ["density_basis_bp", stats.density_basis],
        ["depth_source", stats.depth_source or ""],
    ]
    tables["summary"] = _write_tsv(outdir / "summary.tsv", ["metric", "value"], summary_rows)

    tables["per_chromosome"] = _write_tsv(
        outdir / "per_chromosome.tsv",
        ["chrom", "variants", "length_bp", "variants_per_mb"],
        [
            [
                name,
                count,
                stats.contig_lengths.get(name) or "",
                _round(count / (stats.contig_lengths[name] / 1_000_000), 3)
                if stats.contig_lengths.get(name)
                else "",
            ]
            for name, count in sorted(stats.per_chrom.items(), key=lambda kv: -kv[1])
        ],
    )

    total_subs = sum(stats.substitutions.values())
    tables["substitution_spectrum"] = _write_tsv(
        outdir / "substitution_spectrum.tsv",
        ["substitution", "count", "fraction"],
        [
            [
                label,
                stats.substitutions.get(label, 0),
                _round(stats.substitutions.get(label, 0) / total_subs) if total_subs else 0,
            ]
            for label in SUBSTITUTION_CLASSES
        ],
    )

    if stats.indel_lengths:
        tables["indel_lengths"] = _write_tsv(
            outdir / "indel_lengths.tsv",
            ["length_change_bp", "count"],
            [[length, count] for length, count in sorted(stats.indel_lengths.items())],
        )

    if stats.samples:
        sample_rows = []
        for sample in stats.samples.values():
            data = sample.to_dict()
            sample_rows.append([_round(data[key], 4) for key in data])
        tables["per_sample"] = _write_tsv(
            outdir / "per_sample.tsv",
            list(next(iter(stats.samples.values())).to_dict().keys()),
            sample_rows,
        )

    if stats.filters:
        tables["filters"] = _write_tsv(
            outdir / "filters.tsv",
            ["filter", "sites"],
            [[name, count] for name, count in stats.filters.most_common()],
        )

    return tables


def build_summary(
    stats: VariantStats,
    findings: list[Finding],
    vcf_path: str,
    assay: str,
    tables: dict[str, str],
    figures: dict[str, list[str]],
    options: dict[str, Any],
) -> dict[str, Any]:
    """Assemble the machine-readable summary.

    The envelope (tool / version / generated / input / metrics / findings)
    is shared across the toolkit, so a downstream reporting step can consume
    output from several tools without special-casing each one.
    """
    level, headline = overall_verdict(findings)
    return {
        "tool": "variantscope",
        "version": __version__,
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "input": {
            "path": str(Path(vcf_path).resolve()),
            "filename": Path(vcf_path).name,
            "assay": assay,
            "samples": list(stats.samples),
        },
        "options": options,
        "verdict": {"level": level, "message": headline},
        "metrics": {
            "sites_total": stats.sites_total,
            "sites_pass": stats.sites_pass,
            "sites_filtered": stats.sites_filtered,
            "sites_multiallelic": stats.sites_multiallelic,
            "sites_with_id": stats.sites_with_id,
            "alternate_alleles": stats.alleles_total,
            "by_kind": dict(stats.by_kind),
            "transitions": stats.transitions,
            "transversions": stats.transversions,
            "ti_tv": stats.ti_tv,
            "snv_indel_ratio": stats.snv_indel_ratio,
            "pass_rate": stats.pass_rate,
            "known_fraction": stats.known_fraction,
            "variants_per_mb": stats.variants_per_mb,
            "density_basis_bp": stats.density_basis,
            "qual": stats.qual.summary(),
            "depth": stats.depth.summary(),
            "depth_source": stats.depth_source,
            "allele_frequency": stats.allele_freq.summary(),
            "substitutions": dict(stats.substitutions),
            "per_chromosome": dict(stats.per_chrom),
            "filters": dict(stats.filters),
            "per_sample": [s.to_dict() for s in stats.samples.values()],
        },
        "findings": [f.to_dict() for f in findings],
        "tables": tables,
        "figures": figures,
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
        },
    }


def write_summary_json(summary: dict[str, Any], outdir: Path) -> str:
    path = outdir / "summary.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, default=str)
    return str(path)


_HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>VariantScope report - {{ summary.input.filename }}</title>
<style>
  :root { --ink:#1f2328; --muted:#6b7177; --rule:#e3e6e8; --bg:#ffffff; }
  * { box-sizing:border-box; }
  body { margin:0; padding:2.2rem 1.5rem 4rem; background:var(--bg); color:var(--ink);
         font:14px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; }
  .wrap { max-width:960px; margin:0 auto; }
  h1 { font-size:1.5rem; margin:0 0 .2rem; font-weight:650; letter-spacing:-.01em; }
  h2 { font-size:1.05rem; margin:2.4rem 0 .8rem; font-weight:600;
       padding-bottom:.4rem; border-bottom:1px solid var(--rule); }
  .sub { color:var(--muted); font-size:.86rem; margin-bottom:1.6rem; }
  .verdict { padding:.85rem 1.1rem; border-radius:6px; border-left:4px solid;
             background:#f7f8f9; margin:1.2rem 0 .4rem; font-weight:550; }
  .cards { display:grid; grid-template-columns:repeat(auto-fit,minmax(150px,1fr)); gap:.7rem; margin:1.2rem 0; }
  .card { border:1px solid var(--rule); border-radius:6px; padding:.75rem .9rem; }
  .card .label { font-size:.72rem; text-transform:uppercase; letter-spacing:.05em; color:var(--muted); }
  .card .value { font-size:1.3rem; font-weight:600; margin-top:.15rem; font-variant-numeric:tabular-nums; }
  table { border-collapse:collapse; width:100%; font-size:.85rem; margin:.6rem 0 1rem; }
  th,td { text-align:left; padding:.42rem .6rem; border-bottom:1px solid var(--rule); }
  th { font-weight:600; color:var(--muted); font-size:.75rem; text-transform:uppercase; letter-spacing:.04em; }
  td.num { text-align:right; font-variant-numeric:tabular-nums; }
  .finding { display:flex; gap:.8rem; padding:.6rem 0; border-bottom:1px solid var(--rule); }
  .badge { flex:0 0 auto; font-size:.68rem; font-weight:700; text-transform:uppercase;
           letter-spacing:.05em; padding:.18rem .45rem; border-radius:3px; color:#fff; height:fit-content; }
  .finding .body { flex:1; }
  .finding .metric { font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:.8rem; color:var(--muted); }
  figure { margin:1.4rem 0; }
  figure img { max-width:100%; border:1px solid var(--rule); border-radius:4px; }
  figcaption { color:var(--muted); font-size:.8rem; margin-top:.4rem; }
  footer { margin-top:3rem; padding-top:1rem; border-top:1px solid var(--rule);
           color:var(--muted); font-size:.78rem; }
  code { font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:.82em;
         background:#f2f4f5; padding:.1rem .3rem; border-radius:3px; }
</style>
</head>
<body><div class="wrap">

<h1>Variant quality report</h1>
<div class="sub">
  <code>{{ summary.input.filename }}</code> &middot;
  assay: {{ summary.input.assay }} &middot;
  {{ summary.metrics.sites_total | fmt }} sites &middot;
  generated {{ summary.generated }}
</div>

<div class="verdict" style="border-left-color:{{ verdict_colour }}">
  {{ summary.verdict.message }}
</div>

<div class="cards">
  {% for label, value in headline_cards %}
  <div class="card"><div class="label">{{ label }}</div><div class="value">{{ value }}</div></div>
  {% endfor %}
</div>

<h2>Findings</h2>
{% if summary.findings %}
  {% for f in summary.findings %}
  <div class="finding">
    <span class="badge" style="background:{{ level_colours[f.level] }}">{{ f.level }}</span>
    <div class="body">
      <div>{{ f.message }}</div>
      <div class="metric">{{ f.metric }}{% if f.expected != 'n/a' %} &middot; expected {{ f.expected }}{% endif %}</div>
    </div>
  </div>
  {% endfor %}
{% else %}
  <p>No findings were produced.</p>
{% endif %}

<h2>Variant composition</h2>
<table>
  <tr><th>Class</th><th>Alternate alleles</th><th>Share</th></tr>
  {% for kind, count, share in composition %}
  <tr><td>{{ kind }}</td><td class="num">{{ count | fmt }}</td><td class="num">{{ share }}</td></tr>
  {% endfor %}
</table>

{% if summary.metrics.per_sample %}
<h2>Per-sample metrics</h2>
<table>
  <tr><th>Sample</th><th>Called</th><th>Call rate</th><th>Het</th><th>Hom alt</th>
      <th>Het/Hom</th><th>Ti/Tv</th><th>Singletons</th><th>Mean depth</th></tr>
  {% for s in summary.metrics.per_sample %}
  <tr>
    <td>{{ s.sample }}</td>
    <td class="num">{{ s.variants_called | fmt }}</td>
    <td class="num">{{ s.call_rate | pct }}</td>
    <td class="num">{{ s.het | fmt }}</td>
    <td class="num">{{ s.hom_alt | fmt }}</td>
    <td class="num">{{ s.het_hom_alt_ratio | dec }}</td>
    <td class="num">{{ s.ti_tv | dec }}</td>
    <td class="num">{{ s.singletons | fmt }}</td>
    <td class="num">{{ s.mean_depth | dec(1) }}</td>
  </tr>
  {% endfor %}
</table>
{% endif %}

<h2>Figures</h2>
{% for name, data_uri, caption in embedded_figures %}
<figure>
  <img src="{{ data_uri }}" alt="{{ name }}">
  <figcaption>{{ caption }}</figcaption>
</figure>
{% endfor %}

<footer>
  Generated by VariantScope {{ summary.version }} on Python {{ summary.environment.python }}
  ({{ summary.environment.platform }}).<br>
  Source VCF: <code>{{ summary.input.path }}</code><br>
  Options: {{ summary.options }}<br>
  Expected ranges are rules of thumb for human germline sequencing and should
  not be applied uncritically to other organisms or assay designs.
</footer>

</div></body></html>
"""

# Short explanations shown under each figure in the report.
FIGURE_CAPTIONS = {
    "variant_types": "Counts per variant class, at the level of alternate alleles rather "
                     "than sites, so multi-allelic positions contribute once per allele.",
    "substitution_spectrum": "The six strand-folded substitution classes. Transitions are "
                             "shown darker; their share relative to transversions is the "
                             "quality signal.",
    "quality_distribution": "QUAL scores across sites, clipped at the 99th percentile so "
                            "the bulk of the distribution stays legible.",
    "depth_distribution": "Read depth at variant sites. The dotted line marks 10x, below "
                          "which heterozygous calls become unreliable.",
    "allele_frequency": "Allele-frequency spectrum. A strongly L-shaped curve, with most "
                        "variants rare, is the expected shape.",
    "indel_lengths": "Indel size distribution. Short indels dominate; a heavy tail often "
                     "indicates alignment problems in repetitive sequence.",
    "per_chromosome": "Variant density per contig where contig lengths are declared in the "
                      "header, otherwise raw counts.",
    "sample_metrics": "Per-sample Ti/Tv and het/hom-alt ratio, with the cohort median "
                      "marked, to expose outlier samples.",
}


def _data_uri(path: Path) -> str:
    encoded = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{encoded}"


def write_html(
    summary: dict[str, Any], figures: dict[str, list[str]], outdir: Path
) -> str:
    """Render the standalone HTML report."""
    metrics = summary["metrics"]

    def fmt(value: Any) -> str:
        if value is None:
            return "n/a"
        return f"{value:,}" if isinstance(value, (int, float)) else str(value)

    def dec(value: Any, places: int = 2) -> str:
        return "n/a" if value is None else f"{value:.{places}f}"

    def pct(value: Any) -> str:
        return "n/a" if value is None else f"{value:.1%}"

    # Filters must be registered on the Environment before the template is
    # compiled, because Jinja resolves filter names at compile time.
    environment = Environment(autoescape=True)
    environment.filters["fmt"] = fmt
    environment.filters["dec"] = dec
    environment.filters["pct"] = pct
    template = environment.from_string(_HTML_TEMPLATE)

    total_alleles = metrics["alternate_alleles"] or 1
    composition = [
        (kind, count, f"{count / total_alleles:.1%}")
        for kind, count in sorted(metrics["by_kind"].items(), key=lambda kv: -kv[1])
    ]

    headline_cards = [
        ("Sites", fmt(metrics["sites_total"])),
        ("SNVs", fmt(metrics["by_kind"].get("SNV", 0))),
        ("Indels", fmt(metrics["by_kind"].get("INS", 0) + metrics["by_kind"].get("DEL", 0))),
        ("Ti/Tv", dec(metrics["ti_tv"])),
        ("Pass rate", pct(metrics["pass_rate"])),
        ("Mean depth", dec(metrics["depth"]["mean"], 1)),
    ]

    embedded = []
    for name, paths in figures.items():
        png = next((Path(p) for p in paths if p.endswith(".png")), None)
        if png and png.exists():
            embedded.append((name, _data_uri(png), FIGURE_CAPTIONS.get(name, "")))

    html = template.render(
        summary=summary,
        verdict_colour=LEVEL_COLOURS.get(summary["verdict"]["level"], "#888"),
        level_colours=LEVEL_COLOURS,
        composition=composition,
        headline_cards=headline_cards,
        embedded_figures=embedded,
    )

    path = outdir / "report.html"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(html, encoding="utf-8")
    return str(path)
