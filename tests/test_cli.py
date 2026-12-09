"""End-to-end tests: run the CLI and check the artefacts it produces."""

import json

from variantscope.cli import main


def test_full_run_produces_every_artefact(example_vcf, tmp_path):
    exit_code = main([
        "--vcf", str(example_vcf),
        "--out", str(tmp_path),
        "--assay", "wgs",
        "--quiet",
    ])
    assert exit_code == 0

    for name in ("summary.json", "summary.tsv", "per_sample.tsv",
                 "per_chromosome.tsv", "substitution_spectrum.tsv", "report.html"):
        assert (tmp_path / name).exists(), f"{name} was not written"

    figures = tmp_path / "figures"
    assert (figures / "substitution_spectrum.png").exists()
    assert (figures / "variant_types.pdf").exists()


def test_summary_json_envelope(example_vcf, tmp_path):
    """The JSON envelope is the contract other tools in the suite consume."""
    main(["--vcf", str(example_vcf), "--out", str(tmp_path), "--quiet", "--no-figures"])
    summary = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))

    assert summary["tool"] == "variantscope"
    for key in ("version", "generated", "input", "metrics", "findings", "verdict"):
        assert key in summary
    assert summary["metrics"]["sites_total"] == 3000
    assert summary["input"]["samples"] == ["SAMPLE_A", "SAMPLE_B", "SAMPLE_C"]


def test_html_report_is_self_contained(example_vcf, tmp_path):
    """Figures must be embedded, so the report survives being emailed alone."""
    main(["--vcf", str(example_vcf), "--out", str(tmp_path), "--quiet"])
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    assert "data:image/png;base64," in html
    assert "<img src=\"figures/" not in html


def test_missing_file_returns_error_code(tmp_path):
    assert main(["--vcf", str(tmp_path / "nope.vcf"), "--out", str(tmp_path)]) == 2


def test_min_qual_removing_everything_is_an_error(example_vcf, tmp_path):
    """Silently reporting zero variants would be worse than failing."""
    code = main(["--vcf", str(example_vcf), "--out", str(tmp_path),
                 "--min-qual", "1e9", "--quiet"])
    assert code == 2


def test_bad_figure_format_is_rejected(example_vcf, tmp_path):
    assert main(["--vcf", str(example_vcf), "--out", str(tmp_path),
                 "--formats", "jpeg"]) == 2


def test_png_is_added_back_for_html(example_vcf, tmp_path):
    """Asking for HTML with only PDF figures must still embed images."""
    main(["--vcf", str(example_vcf), "--out", str(tmp_path),
          "--formats", "pdf", "--quiet"])
    assert (tmp_path / "figures" / "variant_types.png").exists()
    assert (tmp_path / "figures" / "variant_types.pdf").exists()
