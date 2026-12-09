"""Tests for the VCF parser."""

import pytest

from variantscope.vcf import VcfParseError, read_vcf


def test_header_is_parsed(minimal_vcf):
    header, _ = read_vcf(str(minimal_vcf))
    assert header.fileformat == "VCFv4.2"
    assert header.samples == ["S1", "S2"]
    assert header.contigs == {"chr1": 1000, "chr2": 2000}
    assert header.genome_length == 3000
    assert "DP" in header.info
    assert header.filters["LowQual"] == "Low quality"


def test_all_records_are_read(minimal_vcf):
    _, variants = read_vcf(str(minimal_vcf))
    assert len(list(variants)) == 6


def test_first_record_fields(minimal_vcf):
    _, variants = read_vcf(str(minimal_vcf))
    first = next(iter(variants))
    assert (first.chrom, first.pos, first.vid) == ("chr1", 100, "rs1")
    assert first.ref == "A" and first.alts == ["G"]
    assert first.qual == 50.0
    assert first.passed is True
    assert first.has_id is True
    assert first.is_multiallelic is False


def test_info_flag_becomes_true(minimal_vcf):
    """A key with no '=' is a Flag and must parse as True, not an empty string."""
    _, variants = read_vcf(str(minimal_vcf))
    first = next(iter(variants))
    assert first.info["DB"] is True
    assert first.info["DP"] == "30"


def test_filtered_record(minimal_vcf):
    _, variants = read_vcf(str(minimal_vcf))
    third = list(variants)[2]
    assert third.filters == ["LowQual"]
    assert third.passed is False


def test_multiallelic_record(minimal_vcf):
    _, variants = read_vcf(str(minimal_vcf))
    last = list(variants)[-1]
    assert last.alts == ["A", "G"]
    assert last.is_multiallelic is True


def test_genotypes_including_missing(minimal_vcf):
    _, variants = read_vcf(str(minimal_vcf))
    records = list(variants)
    assert list(records[0].genotypes()) == [(0, 1), (0, 0)]
    # './.' must become None rather than a tuple of zeros, which would be
    # silently counted as a homozygous-reference call.
    assert list(records[2].genotypes()) == [(0, 1), None]
    assert list(records[5].genotypes()) == [(1, 2), (0, 1)]


def test_gzip_is_detected_by_magic_number(minimal_vcf_gz):
    """Compression is detected from file content, not the filename."""
    header, variants = read_vcf(str(minimal_vcf_gz))
    assert header.samples == ["S1", "S2"]
    assert len(list(variants)) == 6


def test_missing_header_raises(tmp_path):
    path = tmp_path / "bad.vcf"
    path.write_text("chr1\t1\t.\tA\tG\t50\tPASS\t.\n", encoding="utf-8")
    with pytest.raises(VcfParseError):
        read_vcf(str(path))


def test_truncated_record_raises(tmp_path):
    path = tmp_path / "short.vcf"
    path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "chr1\t1\t.\tA\n", encoding="utf-8")
    _, variants = read_vcf(str(path))
    with pytest.raises(VcfParseError):
        list(variants)


def test_missing_qual_is_none(tmp_path):
    """QUAL of '.' must be None, not 0.0, which would look like a terrible call."""
    path = tmp_path / "noqual.vcf"
    path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "chr1\t1\t.\tA\tG\t.\t.\t.\n", encoding="utf-8")
    _, variants = read_vcf(str(path))
    assert next(iter(variants)).qual is None
