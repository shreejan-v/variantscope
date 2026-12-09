"""Command-line interface for VariantScope."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from variantscope import __version__
from variantscope.interpret import ASSAY_EXPECTATIONS, evaluate, overall_verdict
from variantscope.metrics import compute_stats
from variantscope.report import build_summary, write_html, write_summary_json, write_tables
from variantscope.vcf import VcfParseError, read_vcf

# Exit codes are meaningful so the tool can sit inside a pipeline:
# a workflow can stop on EXIT_FAIL without parsing the report.
EXIT_OK = 0
EXIT_WARN = 0       # warnings are informative, not a pipeline failure
EXIT_FAIL = 1       # the call set looks unusable
EXIT_ERROR = 2      # the tool could not run

# ANSI colours, used only when stdout is a terminal.
_COLOURS = {"ok": "\033[32m", "info": "\033[36m", "warn": "\033[33m", "fail": "\033[31m"}
_RESET = "\033[0m"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="variantscope",
        description=(
            "Compute quality-control metrics for a VCF and explain what they mean. "
            "Reports Ti/Tv, the substitution spectrum, depth, allele frequency and "
            "per-sample genotype statistics, then flags values outside the range "
            "expected for the stated assay."
        ),
        epilog=(
            "Example:\n"
            "  variantscope --vcf sample.vcf.gz --out results/ --assay wgs\n\n"
            "Outputs written to --out: summary.json, summary.tsv, per-table TSVs, "
            "figures/ and report.html"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--vcf", required=True, metavar="FILE",
                        help="Input VCF, optionally gzip-compressed")
    parser.add_argument("--out", default="variantscope_results", metavar="DIR",
                        help="Output directory (default: %(default)s)")
    parser.add_argument("--assay", default="unknown", choices=sorted(ASSAY_EXPECTATIONS),
                        help="Assay type, which sets the expected metric ranges. "
                             "'unknown' reports metrics without judging them "
                             "(default: %(default)s)")
    parser.add_argument("--pass-only", action="store_true",
                        help="Analyse only records whose FILTER is PASS or '.'")
    parser.add_argument("--min-qual", type=float, default=None, metavar="FLOAT",
                        help="Skip records with QUAL below this value. Records "
                             "carrying no QUAL are kept.")
    parser.add_argument("--formats", default="png,pdf",
                        help="Comma-separated figure formats from png, pdf, svg "
                             "(default: %(default)s). png is required for the "
                             "HTML report's embedded images.")
    parser.add_argument("--no-figures", action="store_true", help="Skip figure generation")
    parser.add_argument("--no-html", action="store_true", help="Skip the HTML report")
    parser.add_argument("--quiet", action="store_true", help="Suppress console output")
    parser.add_argument("--version", action="version", version=f"variantscope {__version__}")
    return parser


def _print_console(stats, findings, outdir: Path, colour: bool) -> None:
    def paint(level: str, text: str) -> str:
        return f"{_COLOURS[level]}{text}{_RESET}" if colour else text

    print()
    print(f"  VariantScope {__version__}")
    print(f"  {'-' * 58}")
    print(f"  Sites analysed      {stats.sites_total:>12,}")
    print(f"  Alternate alleles   {stats.alleles_total:>12,}")
    print(f"  SNVs                {stats.snv_count:>12,}")
    print(f"  Indels              {stats.indel_count:>12,}")
    ratio = stats.ti_tv
    print(f"  Ti/Tv               {('%.3f' % ratio) if ratio else 'n/a':>12}")
    if stats.depth.mean is not None:
        print(f"  Mean depth          {stats.depth.mean:>11.1f}x")
    if stats.samples:
        print(f"  Samples             {len(stats.samples):>12,}")
    print()

    verdict_level, headline = overall_verdict(findings)
    print(f"  {paint(verdict_level, verdict_level.upper())}  {headline}")
    print()

    for finding in findings:
        if finding.level == "ok":
            continue
        print(f"  {paint(finding.level, '[' + finding.level + ']')} {finding.message}")
    print()
    print(f"  Results written to {outdir.resolve()}")
    print()


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    vcf_path = Path(args.vcf)
    if not vcf_path.exists():
        print(f"error: no such file: {vcf_path}", file=sys.stderr)
        return EXIT_ERROR

    formats = [f.strip().lower() for f in args.formats.split(",") if f.strip()]
    unsupported = set(formats) - {"png", "pdf", "svg"}
    if unsupported:
        print(f"error: unsupported figure format(s): {', '.join(sorted(unsupported))}",
              file=sys.stderr)
        return EXIT_ERROR
    # The HTML report embeds PNGs, so add it back if the user asked for HTML
    # without PNG rather than silently producing a report with no figures.
    if not args.no_html and not args.no_figures and "png" not in formats:
        formats.append("png")

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    try:
        header, variants = read_vcf(str(vcf_path))
        stats = compute_stats(
            header, variants, pass_only=args.pass_only, min_qual=args.min_qual
        )
    except VcfParseError as exc:
        print(f"error: could not parse {vcf_path}: {exc}", file=sys.stderr)
        return EXIT_ERROR
    except OSError as exc:
        print(f"error: could not read {vcf_path}: {exc}", file=sys.stderr)
        return EXIT_ERROR

    if stats.sites_total == 0:
        print("error: no variant records were analysed. If --pass-only or "
              "--min-qual were used, they may have removed every record.",
              file=sys.stderr)
        return EXIT_ERROR

    findings = evaluate(stats, assay=args.assay)

    figures: dict[str, list[str]] = {}
    if not args.no_figures:
        from variantscope import plots  # imported late; matplotlib is slow to load
        figures = plots.generate_all(stats, outdir / "figures", formats)

    tables = write_tables(stats, outdir)
    summary = build_summary(
        stats, findings, str(vcf_path), args.assay, tables, figures,
        options={
            "pass_only": args.pass_only,
            "min_qual": args.min_qual,
            "formats": formats,
        },
    )
    write_summary_json(summary, outdir)

    if not args.no_html:
        write_html(summary, figures, outdir)

    if not args.quiet:
        _print_console(stats, findings, outdir, colour=sys.stdout.isatty())

    level, _ = overall_verdict(findings)
    return EXIT_FAIL if level == "fail" else EXIT_OK


if __name__ == "__main__":
    raise SystemExit(main())
