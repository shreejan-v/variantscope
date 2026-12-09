"""A small, dependency-free reader for VCF 4.x files.

Why not pysam?
--------------
pysam is the usual answer, but it ships no Windows wheels and needs a C
toolchain (htslib) to build.  VariantScope is meant to be installed with a
plain ``pip install`` on Windows, Linux and macOS alike, so the VCF text
format is parsed here directly.  VCF is a tab-delimited format with a
well-specified header, which makes this tractable; the trade-off is that we
do not support BCF (the binary form) or random access by region via a
tabix index.  Those limitations are documented in the README.

Reference: The Variant Call Format Specification, VCFv4.3/4.4.
"""

from __future__ import annotations

import gzip
import io
import re
from dataclasses import dataclass, field
from typing import Any, Iterator


# The eight fixed columns every VCF record carries, in order.
FIXED_COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]

# Matches e.g. ##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">
_STRUCTURED_LINE = re.compile(r"^##(?P<key>\w+)=<(?P<body>.*)>\s*$")

# Splits a structured header body on commas that are not inside quotes.
_UNQUOTED_COMMA = re.compile(r',(?=(?:[^"]*"[^"]*")*[^"]*$)')


class VcfParseError(ValueError):
    """Raised when a VCF file is malformed in a way we cannot recover from."""


def _open_text(path: str) -> io.TextIOBase:
    """Open a plain or gzip-compressed VCF as a text stream.

    Detection is by magic number rather than file extension, because VCFs
    are routinely handed around with the wrong suffix.
    """
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def _split_structured(body: str) -> dict[str, str]:
    """Turn ``ID=DP,Number=1,Description="Total depth"`` into a dict."""
    out: dict[str, str] = {}
    for part in _UNQUOTED_COMMA.split(body):
        if "=" not in part:
            continue
        key, _, value = part.partition("=")
        out[key.strip()] = value.strip().strip('"')
    return out


@dataclass
class VcfHeader:
    """Everything the ``##`` lines and the ``#CHROM`` line tell us."""

    fileformat: str = ""
    contigs: dict[str, int | None] = field(default_factory=dict)
    info: dict[str, dict[str, str]] = field(default_factory=dict)
    formats: dict[str, dict[str, str]] = field(default_factory=dict)
    filters: dict[str, str] = field(default_factory=dict)
    samples: list[str] = field(default_factory=list)
    raw_lines: list[str] = field(default_factory=list)

    @property
    def n_samples(self) -> int:
        return len(self.samples)

    @property
    def genome_length(self) -> int | None:
        """Summed contig length from the header, if lengths were declared.

        Used to express variant density per megabase.  Returns None when the
        header carries no ``##contig`` lines with a length, which is common
        for VCFs produced by tools that strip the header.
        """
        lengths = [v for v in self.contigs.values() if v]
        return sum(lengths) if lengths else None


@dataclass
class Variant:
    """One VCF data line, parsed into usable Python types."""

    chrom: str
    pos: int
    vid: str | None
    ref: str
    alts: list[str]
    qual: float | None
    filters: list[str]
    info: dict[str, Any]
    fmt: list[str] = field(default_factory=list)
    samples: list[dict[str, str]] = field(default_factory=list)

    @property
    def is_multiallelic(self) -> bool:
        """True when more than one alternate allele is recorded at this site."""
        return len(self.alts) > 1

    @property
    def passed(self) -> bool:
        """True when FILTER is PASS or '.' (the latter meaning 'not filtered')."""
        return (not self.filters) or self.filters in (["PASS"], ["."])

    @property
    def has_id(self) -> bool:
        """True when the ID column carries a database identifier (e.g. an rsID)."""
        return bool(self.vid) and self.vid != "."

    def genotypes(self) -> Iterator[tuple[int, ...] | None]:
        """Yield each sample's genotype as a tuple of allele indices.

        Allele index 0 is REF, 1 is the first ALT, and so on.  Yields None
        for a genotype that is missing (``./.``) or absent.  Phasing is not
        preserved, because none of the metrics VariantScope computes depend
        on it.
        """
        if "GT" not in self.fmt:
            for _ in self.samples:
                yield None
            return
        gt_index = self.fmt.index("GT")
        for sample in self.samples:
            raw = sample.get("GT", "./.")
            if raw in (".", "./.", ".|.", ""):
                yield None
                continue
            alleles: list[int] = []
            ok = True
            for token in re.split(r"[/|]", raw):
                if token == "." or token == "":
                    ok = False
                    break
                try:
                    alleles.append(int(token))
                except ValueError:
                    ok = False
                    break
            yield tuple(alleles) if ok and alleles else None
        _ = gt_index  # retained for readability; GT is looked up by name above


def _parse_info(raw: str) -> dict[str, Any]:
    """Parse the INFO column.

    Flags (keys with no ``=``) become True.  Everything else is kept as a
    string, or a list of strings when the value is comma-separated, because
    the header's declared Type is not always honoured by the producing tool
    and we would rather coerce lazily at the point of use.
    """
    info: dict[str, Any] = {}
    if raw in (".", ""):
        return info
    for entry in raw.split(";"):
        if not entry:
            continue
        if "=" not in entry:
            info[entry] = True
            continue
        key, _, value = entry.partition("=")
        info[key] = value.split(",") if "," in value else value
    return info


def parse_header(lines: list[str]) -> VcfHeader:
    """Build a VcfHeader from the collected ``##`` and ``#CHROM`` lines."""
    header = VcfHeader(raw_lines=list(lines))
    for line in lines:
        if line.startswith("##fileformat="):
            header.fileformat = line.split("=", 1)[1].strip()
            continue
        match = _STRUCTURED_LINE.match(line)
        if match:
            key = match.group("key")
            fields = _split_structured(match.group("body"))
            ident = fields.get("ID")
            if not ident:
                continue
            if key == "contig":
                length = fields.get("length")
                header.contigs[ident] = int(length) if length and length.isdigit() else None
            elif key == "INFO":
                header.info[ident] = fields
            elif key == "FORMAT":
                header.formats[ident] = fields
            elif key == "FILTER":
                header.filters[ident] = fields.get("Description", "")
            continue
        if line.startswith("#CHROM"):
            columns = line.lstrip("#").rstrip("\n").split("\t")
            if len(columns) > 9:
                header.samples = columns[9:]
    return header


def read_vcf(path: str) -> tuple[VcfHeader, Iterator[Variant]]:
    """Read a VCF and return its header plus a lazy iterator over variants.

    The iterator is lazy on purpose: whole-genome VCFs routinely exceed
    available memory, and every metric VariantScope computes is a streaming
    accumulation over records.

    Parameters
    ----------
    path:
        Path to a ``.vcf`` or ``.vcf.gz`` file.

    Returns
    -------
    (header, variants)
        The header is fully parsed before the iterator is returned, so it is
        safe to inspect sample names before consuming any records.
    """
    stream = _open_text(path)
    header_lines: list[str] = []

    while True:
        position = stream.tell() if stream.seekable() else None
        line = stream.readline()
        if not line:
            break
        if line.startswith("#"):
            header_lines.append(line)
            continue
        # First data line: hand it back and stop collecting header.
        if position is not None and stream.seekable():
            stream.seek(position)
        else:
            header_lines.append("")  # unreachable in practice; keeps types simple
        break

    if not header_lines:
        stream.close()
        raise VcfParseError(f"{path} has no header lines; is it a VCF?")

    header = parse_header(header_lines)

    def _iterate() -> Iterator[Variant]:
        try:
            for line_number, line in enumerate(stream, start=1):
                if not line.strip() or line.startswith("#"):
                    continue
                yield _parse_record(line, header, line_number)
        finally:
            stream.close()

    return header, _iterate()


def _parse_record(line: str, header: VcfHeader, line_number: int) -> Variant:
    """Parse a single tab-delimited VCF data line into a Variant."""
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 8:
        raise VcfParseError(
            f"line {line_number}: expected at least 8 tab-separated columns, found {len(fields)}"
        )

    chrom, pos_raw, vid, ref, alt_raw, qual_raw, filter_raw, info_raw = fields[:8]

    try:
        pos = int(pos_raw)
    except ValueError as exc:
        raise VcfParseError(f"line {line_number}: POS '{pos_raw}' is not an integer") from exc

    # QUAL is '.' when the caller did not assign a score.
    qual: float | None
    if qual_raw in (".", ""):
        qual = None
    else:
        try:
            qual = float(qual_raw)
        except ValueError:
            qual = None

    # ALT may be '.' for a monomorphic reference block.
    alts = [] if alt_raw in (".", "") else alt_raw.split(",")

    filters = [] if filter_raw in (".", "") else filter_raw.split(";")

    fmt: list[str] = []
    samples: list[dict[str, str]] = []
    if len(fields) > 8 and header.samples:
        fmt = fields[8].split(":")
        for column in fields[9:]:
            values = column.split(":")
            # A trailing sub-field may be omitted; zip stops at the shorter.
            samples.append(dict(zip(fmt, values)))

    return Variant(
        chrom=chrom,
        pos=pos,
        vid=None if vid in (".", "") else vid,
        ref=ref.upper(),
        alts=[a.upper() for a in alts],
        qual=qual,
        filters=filters,
        info=_parse_info(info_raw),
        fmt=fmt,
        samples=samples,
    )
