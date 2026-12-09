"""Shared test fixtures."""

import sys
from pathlib import Path

import pytest

# Allow the tests to run against the source tree without an install step.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

# A deliberately small VCF whose correct answers can be worked out by hand.
# Contents, in order:
#   1. chr1 100  A>G    transition,   rsID present, PASS
#   2. chr1 200  C>T    transition,   no ID,        PASS
#   3. chr1 300  G>T    transversion, rsID present, LowQual
#   4. chr1 400  A>AT   insertion (+1),             PASS
#   5. chr1 500  GTT>G  deletion (-2),              PASS
#   6. chr2 600  C>A,G  multi-allelic, both transversions, PASS
# So: 5 SNV alleles (2 transitions, 3 transversions -> Ti/Tv = 2/3),
#     1 insertion, 1 deletion, 6 sites, 1 multi-allelic, 3 with an ID.
MINIMAL_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=2000>
##FILTER=<ID=LowQual,Description="Low quality">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP member">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\trs1\tA\tG\t50\tPASS\tDP=30;DB\tGT:DP\t0/1:30\t0/0:28
chr1\t200\t.\tC\tT\t60\tPASS\tDP=40\tGT:DP\t1/1:40\t0/1:35
chr1\t300\trs3\tG\tT\t20\tLowQual\tDP=10\tGT:DP\t0/1:10\t./.:0
chr1\t400\t.\tA\tAT\t55\tPASS\tDP=25\tGT:DP\t0/1:25\t0/0:22
chr1\t500\t.\tGTT\tG\t45\tPASS\tDP=20\tGT:DP\t0/0:20\t0/1:18
chr2\t600\trs6\tC\tA,G\t70\tPASS\tDP=50\tGT:DP\t1/2:50\t0/1:45
"""


@pytest.fixture
def minimal_vcf(tmp_path):
    """Write the hand-checkable VCF to a temp file and return its path."""
    path = tmp_path / "minimal.vcf"
    path.write_text(MINIMAL_VCF, encoding="utf-8")
    return path


@pytest.fixture
def minimal_vcf_gz(tmp_path):
    """The same VCF, gzip-compressed, to exercise transparent decompression."""
    import gzip

    path = tmp_path / "minimal.vcf.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(MINIMAL_VCF)
    return path


@pytest.fixture
def example_vcf():
    """The synthetic example VCF shipped in data/."""
    path = Path(__file__).resolve().parents[1] / "data" / "example.vcf"
    if not path.exists():
        pytest.skip("data/example.vcf not generated")
    return path

# Three samples, so that a singleton count is defined at all.
#   chr1 100  carried only by S1   -> singleton for S1
#   chr1 200  carried only by S2   -> singleton for S2
#   chr1 300  carried by S1 and S2 -> not a singleton for anyone
COHORT_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
chr1	100	.	A	G	50	PASS	.	GT	0/1	0/0	0/0
chr1	200	.	C	T	50	PASS	.	GT	0/0	1/1	0/0
chr1	300	.	G	A	50	PASS	.	GT	0/1	0/1	0/0
"""

# FORMAT/DP for two samples, no INFO/DP anywhere.  Site depths are therefore
# 12 + 8 = 20 and 18 + 22 = 40, giving a mean site depth of 30, while each
# sample's own mean is 15.
FORMAT_DEPTH_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
chr1	100	.	A	G	50	PASS	.	GT:DP	0/1:12	0/1:8
chr1	200	.	C	T	50	PASS	.	GT:DP	0/1:18	0/1:22
"""

# A header declaring 10 kb of reference while the records cover only the
# 1 kb chr1 - the shape of any single-chromosome extract.
PARTIAL_GENOME_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=9000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	100	.	A	G	50	PASS	.	GT	0/1
chr1	200	.	C	T	50	PASS	.	GT	0/1
"""


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture
def cohort_vcf(tmp_path):
    return _write(tmp_path, "cohort.vcf", COHORT_VCF)


@pytest.fixture
def format_depth_vcf(tmp_path):
    return _write(tmp_path, "format_depth.vcf", FORMAT_DEPTH_VCF)


@pytest.fixture
def partial_genome_vcf(tmp_path):
    return _write(tmp_path, "partial.vcf", PARTIAL_GENOME_VCF)
