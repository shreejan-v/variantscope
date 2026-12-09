"""Generate the synthetic example VCF shipped with VariantScope.

This file exists so that the example data in ``data/example.vcf`` is
reproducible and obviously synthetic.  It is NOT real sequencing data and
must not be used to benchmark anything: the variants are drawn from simple
probability distributions chosen to put the summary metrics in roughly the
range a human whole-genome call set would give, so that the tool's output
can be demonstrated and tested.

Run:  python data/make_example_vcf.py > data/example.vcf
"""

from __future__ import annotations

import random
import sys

SEED = 20261209
N_VARIANTS = 3000

# Three contigs with their GRCh38 lengths, so variant density per Mb is
# computed against realistic denominators.
CONTIGS = [("chr20", 64444167), ("chr21", 46709983), ("chr22", 50818468)]

SAMPLES = ["SAMPLE_A", "SAMPLE_B", "SAMPLE_C"]

BASES = ["A", "C", "G", "T"]
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}

# Each base has exactly one possible transition but two possible
# transversions, so a multi-allelic site necessarily contributes an extra
# transversion.  P is solved so that the *observed* Ti/Tv lands near the
# 2.05 human genome-wide expectation after that dilution:
#     Ti/Tv = P / ((1 - P) + P_MULTIALLELIC)  =>  P ~ 0.686
P_TRANSITION = 0.686

P_INDEL = 0.12          # indels as a share of all variants
P_MULTIALLELIC = 0.02
P_HAS_RSID = 0.60
P_FILTERED = 0.08


def random_indel(rng: random.Random, ref_base: str) -> tuple[str, str]:
    """Build a VCF-style indel, which shares an anchor base with REF."""
    # Short indels vastly outnumber long ones; a geometric draw reproduces
    # that shape without pretending to model the real length spectrum.
    length = min(rng.geometricvariate(0.45) if hasattr(rng, "geometricvariate") else
                 int(rng.expovariate(0.45)) + 1, 20)
    inserted = "".join(rng.choice(BASES) for _ in range(length))
    if rng.random() < 0.5:
        return ref_base, ref_base + inserted          # insertion
    return ref_base + inserted, ref_base              # deletion


def main() -> None:
    rng = random.Random(SEED)
    out = sys.stdout

    out.write("##fileformat=VCFv4.2\n")
    out.write("##source=VariantScope_synthetic_example_generator\n")
    out.write("##reference=GRCh38_SYNTHETIC_NOT_REAL_DATA\n")
    for name, length in CONTIGS:
        out.write(f"##contig=<ID={name},length={length}>\n")
    out.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
    out.write('##FILTER=<ID=LowQual,Description="Low quality variant">\n')
    out.write('##FILTER=<ID=LowDepth,Description="Depth below threshold">\n')
    out.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Total read depth">\n')
    out.write('##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n')
    out.write('##INFO=<ID=AN,Number=1,Type=Integer,Description="Total alleles">\n')
    out.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n')
    out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Sample depth">\n')
    out.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n')
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +
              "\t".join(SAMPLES) + "\n")

    records = []
    for index in range(N_VARIANTS):
        chrom, length = CONTIGS[rng.randrange(len(CONTIGS))]
        pos = rng.randrange(1, length)
        ref = rng.choice(BASES)

        if rng.random() < P_INDEL:
            ref, alt = random_indel(rng, ref)
            alts = [alt]
        else:
            if rng.random() < P_TRANSITION:
                alt = TRANSITION[ref]
            else:
                alt = rng.choice([b for b in BASES if b != ref and TRANSITION[ref] != b])
            alts = [alt]
            if rng.random() < P_MULTIALLELIC:
                extra = rng.choice([b for b in BASES if b != ref and b != alt])
                alts.append(extra)

        vid = f"rs{rng.randrange(1_000_000, 99_999_999)}" if rng.random() < P_HAS_RSID else "."

        # Depth ~ negative-binomial-ish; QUAL scales with depth, as it does
        # for real callers where more reads means more evidence.
        depth = max(4, int(rng.gauss(32, 11)))
        qual = max(3.0, rng.gauss(depth * 1.7, 22))

        if rng.random() < P_FILTERED:
            filt = "LowQual" if qual < 45 else "LowDepth"
        else:
            filt = "PASS"

        genotypes = []
        allele_count = 0
        allele_number = 0
        for _ in SAMPLES:
            sample_depth = max(1, int(rng.gauss(depth, 6)))
            # Proportions chosen to give a het / hom-alt ratio near 1.65,
            # which is where human whole-genome samples actually sit.
            draw = rng.random()
            if draw < 0.45:
                gt = "0/0"
            elif draw < 0.78:
                gt = "0/1"
                allele_count += 1
            elif draw < 0.98:
                gt = "1/1"
                allele_count += 2
            else:
                gt = "./."
            if gt != "./.":
                allele_number += 2
            gq = min(99, max(3, int(rng.gauss(55, 18))))
            genotypes.append(f"{gt}:{sample_depth}:{gq}")

        freq = (allele_count / allele_number) if allele_number else 0.0
        info = f"DP={depth};AC={allele_count};AN={allele_number};AF={freq:.4f}"
        records.append(
            (chrom, pos, vid, ref, ",".join(alts), f"{qual:.1f}", filt, info,
             "GT:DP:GQ", genotypes)
        )

    # VCF requires records sorted by contig then position.
    order = {name: i for i, (name, _) in enumerate(CONTIGS)}
    records.sort(key=lambda r: (order[r[0]], r[1]))

    for chrom, pos, vid, ref, alt, qual, filt, info, fmt, genotypes in records:
        out.write("\t".join([chrom, str(pos), vid, ref, alt, qual, filt, info, fmt,
                             *genotypes]) + "\n")


if __name__ == "__main__":
    main()
