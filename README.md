# VariantScope

**Quality control and interpretation of genetic variants from VCF files.**

VariantScope reads a VCF, computes the quality-control metrics that determine
whether a variant call set can be trusted, and — the part most tools skip —
explains what those metrics mean and flags the ones that look wrong.

The GIAB NA12878 benchmark call set, 3.9 million variants, read in 79 seconds:

```
  Sites analysed         3,893,341
  Alternate alleles      3,935,734
  SNVs                   3,359,117
  Indels                   575,301
  Ti/Tv                      2.104
  Mean depth                779.4x
  Samples                        1

  OK  No quality problems detected in the checks performed.
```

Run the same file as an exome instead, and the interpretation changes:

```
  WARN  2 issues worth reviewing before downstream analysis.

  [warn] Ti/Tv is 2.10, below the 2.8-3.3 expected for WES. A depressed ratio
         usually means false positives are diluting real variants; consider
         raising the quality or depth threshold.
  [warn] 5.8 SNVs per indel is outside the expected range. A low value often
         means indels are being over-called in low-complexity or repeat
         regions, where alignment is unreliable.
```

Neither warning is a defect in the file. They are what a genome looks like
when it is judged by exome expectations, which is the point.

That is the whole idea. `2.10` is not good or bad on its own. It is healthy for
a whole genome and poor for an exome, and a tool that only prints the number
leaves the hard part to the reader.

---

## Why this exists

`bcftools stats` already computes most of these numbers, and computes them
faster. What it does not do is tell you which of them is a problem.

In practice, the question in front of anyone handed a VCF is not "what is the
transition/transversion ratio" but "is this call set good enough to use". That
requires knowing the expected range, knowing that the expected range depends on
the assay, and knowing what a deviation in each direction implies. VariantScope
encodes that knowledge alongside the arithmetic.

The metric that carries the most weight is **Ti/Tv**. There is exactly one
possible transition per base (A↔G, C↔T) and two possible transversions, so a
purely random process — which is what sequencing error looks like — gives a
ratio of 0.5. Real human variation sits near 2.0 genome-wide and near 3.0 in
coding sequence, because CpG dinucleotides deaminate to TpG and because
selection has shaped which changes survive in exons. False positives are close
to random, so they drag the ratio toward 0.5. A single number therefore tells
you roughly what fraction of your calls are noise.

---

## Validation

VariantScope was run against the [NIST Genome in a Bottle](https://www.nist.gov/programs-projects/genome-bottle)
NA12878/HG001 benchmark call set (release v4.2.1, GRCh38, chromosomes 1–22,
3,893,341 records). The counts below were then recomputed by a second,
deliberately independent implementation that shares no code with the package —
`docs/independent_count.py` — so that a mistake would have to have been made
twice, in two different ways, to reach the same wrong answer.

| Quantity | VariantScope | Independent count |
|---|---:|---:|
| Sites | 3,893,341 | 3,893,341 |
| Alternate alleles | 3,935,734 | 3,935,734 |
| SNV alleles | 3,359,117 | 3,359,117 |
| Transitions | 2,276,811 | 2,276,811 |
| Transversions | 1,082,306 | 1,082,306 |
| Ti/Tv | 2.1037 | 2.1037 |
| Multi-allelic sites | 42,393 | 42,393 |
| Heterozygous genotypes | 2,362,317 | 2,362,317 |
| Homozygous-alternate genotypes | 1,531,024 | 1,531,024 |
| het / hom-alt | 1.5430 | 1.5430 |
| Mean depth | 779.3815 | 779.3815 |

The two implementations disagree about 458 alleles, all of them repeat
expansions and contractions in microsatellites that change length *and*
sequence. VariantScope calls them complex; the one-line rule most scripts use
calls them insertions and deletions. The disagreement, and why the stricter
definition is the right one, is worked through in
[docs/validation_giab.md](docs/validation_giab.md).

The whole file is processed in **79 seconds** using **132 MiB** of memory.
Memory is dominated by two fixed-size reservoirs and the matplotlib import,
neither of which grows with the input.

### What the benchmark file exposed

Running real data changed the tool. Three findings on this file were correct
observations that earlier versions got wrong or could not make:

- **Mean depth 779.4x is flagged, not praised.** GIAB sums DP across every
  contributing platform, so it is not a coverage figure. VariantScope used to
  call it "adequate for confident heterozygous calling", which was true in the
  narrow sense and misleading in every other. Implausible depth for the
  declared assay is now an `info` finding that names the likely cause.
- **Depth is read at all.** This file carries FORMAT/DP but no INFO/DP, which
  earlier versions reported as depth being unavailable. Since the
  specification defines INFO/DP as depth combined across samples, the
  per-sample values are now summed to reconstruct it, and `summary.json`
  records which field the number came from.
- **Density is computed over the contigs present.** The header declares 195
  contigs totalling 3.1 Gb while the file covers chromosomes 1–22. Dividing by
  the header total gave 1,255.95 variants per Mb; dividing by the 2.875 Gb
  actually covered gives 1,354.20.

---

## Installation

Requires Python 3.10 or newer. No compiler, no htslib, no conda channel.
Tested on Linux, Windows and macOS against 3.10 and 3.12 in CI.

```bash
git clone https://github.com/shreejan-v/variantscope.git
cd variantscope
pip install -e .
```

Or just the dependencies, running from the source tree:

```bash
pip install -r requirements.txt
PYTHONPATH=src python -m variantscope --help
```

**Deliberately not using pysam.** pysam is the usual way to read VCFs in
Python, but it ships no Windows wheels and needs a C toolchain to build. VCF is
a tab-delimited text format with a well-specified header, so VariantScope parses
it directly and installs with a plain `pip install` on Windows, Linux and macOS
alike. The cost of that choice is listed under
[Known limitations](#known-limitations).

---

## Quick start

```bash
variantscope --vcf sample.vcf.gz --out results/ --assay wgs
```

Generate the synthetic example data and run against it, offline:

```bash
python data/make_example_vcf.py > data/example.vcf
variantscope --vcf data/example.vcf --out results/ --assay wgs
```

Or reproduce the numbers in [Validation](#validation) against real data:

```bash
curl -O https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
variantscope --vcf HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz --out results/giab --assay wgs
python docs/independent_count.py HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
```

### Options

| Flag | Default | Purpose |
|---|---|---|
| `--vcf FILE` | required | Input VCF, plain or gzip-compressed. Compression is detected by magic number, not file extension. |
| `--out DIR` | `variantscope_results` | Output directory. |
| `--assay` | `unknown` | `wgs`, `wes`, `panel` or `unknown`. Sets the expected ranges. `unknown` reports metrics without judging them. |
| `--pass-only` | off | Analyse only records whose FILTER is `PASS` or `.`. |
| `--min-qual FLOAT` | off | Skip records below this QUAL. Records with no QUAL are kept — absence of a score is not evidence of a bad call. |
| `--formats` | `png,pdf` | Any of `png`, `pdf`, `svg`. |
| `--no-figures` / `--no-html` | off | Skip figure or report generation. |
| `--quiet` | off | Suppress console output. |

Exit codes: `0` success (including warnings), `1` the call set looks unusable,
`2` the tool could not run. Warnings deliberately do not fail a pipeline.

---

## Metrics computed

| Metric | What it is | Why it matters |
|---|---|---|
| **Ti/Tv** | Transitions ÷ transversions, over SNVs | Random error gives 0.5; real variation gives 2.0 (WGS) or ~3.0 (WES). The most sensitive single indicator of false positives. |
| **Substitution spectrum** | The six strand-folded classes (C>A, C>G, C>T, T>A, T>C, T>G) | C>T dominance is expected from CpG deamination. An excess of C>A often indicates oxidative damage during library preparation. |
| **Variant composition** | SNV / insertion / deletion / MNP / complex / symbolic, per allele | Counted per alternate allele, not per site, so multi-allelic positions are not undercounted. |
| **SNV:indel ratio** | SNVs per indel | A low value suggests indels are being over-called in low-complexity or repetitive regions, where alignment is unreliable. |
| **Indel length spectrum** | Length change, deletions negative | Short indels should dominate. A heavy tail points at alignment problems. |
| **Depth (DP)** | Mean, median, quartiles, from INFO/DP or summed FORMAT/DP | Below ~10x a heterozygous site may have only one allele sampled, so heterozygotes are systematically called as homozygotes. A figure far above what the assay delivers usually means DP aggregates several callsets. |
| **QUAL** | Distribution across sites | Shows where a sensible `--min-qual` threshold would sit. |
| **Allele-frequency spectrum** | From INFO/AF, or AC/AN when AF is absent | Should be strongly L-shaped. A flat or U-shaped spectrum suggests genotyping error. |
| **Pass rate** | Fraction of sites with FILTER PASS | Heavy rejection usually points upstream, to alignment or library prep. |
| **Multi-allelic fraction** | Sites with more than one ALT | Many annotation tools silently use only the first ALT, so a high value means the VCF should be normalised first. |
| **Known fraction** | Sites carrying a database ID | For human germline data a low value is a warning sign. For a non-model organism it carries no information at all. |
| **Per sample** | Call rate, het/hom-alt, Ti/Tv, singletons, depth | Exposes the one bad sample in a cohort. Singletons need three or more samples to mean anything. |
| **Variant density** | Variants per Mb | Over the contigs that carry variants, so a single-chromosome extract is not divided by the whole reference. Needs declared contig lengths. |

### Interpretation thresholds

| Assay | Ti/Tv | Het / hom-alt | SNV:indel |
|---|---|---|---|
| WGS | 1.95 – 2.15 | 1.3 – 2.1 | 4 – 10 |
| WES | 2.80 – 3.30 | 1.0 – 2.0 | 6 – 20 |
| Panel | 2.00 – 3.50 | 0.5 – 3.0 | 3 – 30 |
| unknown | *not judged* | *not judged* | *not judged* |

These are rules of thumb from human germline sequencing — GATK's variant
filtering guidance, 1000 Genomes Phase 3 summary statistics, and Wang et al.
(2015) *Sci Rep* **5**:17875 on Ti/Tv as a quality metric. They are not
biological constants. **They are close to meaningless outside human germline
data**, which is why `unknown` is the default and withholds judgement rather
than guessing.

Two assay-independent checks always apply: a Ti/Tv below 1.0 is reported as a
failure regardless of assay, since nothing real sits that close to random; and
het/hom-alt deviations are explained differently in each direction, because a
depressed ratio suggests under-called heterozygotes while an elevated one
suggests contamination or collapsed paralogues.

---

## Output

```
results/
├── summary.json                  machine-readable, the pipeline contract
├── summary.tsv                   headline metrics
├── per_chromosome.tsv            counts and density per contig
├── per_sample.tsv                genotype statistics per sample
├── substitution_spectrum.tsv     the six classes with fractions
├── indel_lengths.tsv             length change → count
├── filters.tsv                   FILTER value → site count
├── report.html                   self-contained, figures embedded as base64
└── figures/
    ├── variant_types.{png,pdf}
    ├── substitution_spectrum.{png,pdf}
    ├── quality_distribution.{png,pdf}
    ├── depth_distribution.{png,pdf}
    ├── allele_frequency.{png,pdf}
    ├── indel_lengths.{png,pdf}
    ├── per_chromosome.{png,pdf}
    └── sample_metrics.{png,pdf}
```

`report.html` embeds its figures, so the single file can be emailed or attached
to a thesis appendix without a directory of images travelling alongside it.

`summary.json` uses a fixed envelope — `tool`, `version`, `generated`, `input`,
`options`, `verdict`, `metrics`, `findings`, `tables`, `figures`,
`environment` — so that a downstream reporting step can consume output from
several tools without special-casing each one.

---

## Design notes

**Single streaming pass.** A whole-genome VCF for one human sample is tens of
millions of records. Every metric here is accumulated in one pass, and the
parser is a generator, so memory does not scale with file size.

**Welford's algorithm** gives exact mean and variance online, with none of the
catastrophic cancellation that the naive sum-of-squares formula suffers.

**Reservoir sampling** (Vitter's Algorithm R, 200,000 values) stands in for the
full distribution where a quantile or histogram is genuinely needed, since
exact quantiles cannot be computed in one pass without unbounded memory. The
summary records `quantiles_exact: true` when the reservoir happened to hold
every observation, which is the case for most exome and panel VCFs.

**Per-allele, not per-site, classification.** A site with `REF=A ALT=G,AT`
contains both an SNV and an insertion. Counting it as one variant of one type
would misreport the call set, so classification happens per alternate allele.

**Empty figures are never drawn.** A plotting function with nothing to show
returns nothing. A blank axis in a report looks like a result.

---

## Known limitations

Stated plainly, because they determine whether this tool fits your problem:

1. **No BCF support.** Only text VCF, plain or gzip. Convert first:
   `bcftools view in.bcf -Oz -o out.vcf.gz`.
2. **No tabix random access.** There is no `--region` flag; the whole file is
   read. Subset upstream with `bcftools view -r` if you need a region.
3. **No BGZF block awareness.** `.vcf.gz` is read as ordinary gzip. This works
   for every bgzip-compressed file but forfeits indexed seeking.
4. **Thresholds are human-germline rules of thumb.** They do not transfer to
   somatic calling, to polyploids, or to non-model organisms. Use
   `--assay unknown` outside human germline work and read the numbers yourself.
5. **Ti/Tv is computed over all SNVs**, including multi-allelic sites, where a
   second ALT allele is necessarily a transversion. This slightly depresses the
   ratio relative to tools that consider only biallelic sites, and the effect
   grows with the multi-allelic fraction — 1.1% on the GIAB benchmark file,
   where it is negligible, but worth checking before comparing this tool's
   Ti/Tv against a published figure.
6. **Singleton counts need a cohort.** Below three samples none is reported,
   since every alternate allele in a one- or two-sample VCF is private by
   definition and the count would simply equal the number of variants called.
   The column is left empty rather than filled with that number.
7. **Quantiles are estimates** above 200,000 observations, which a
   whole-genome file always exceeds. `summary.json` records
   `quantiles_exact: false` when this applies. Mean, variance, minimum,
   maximum and all counts remain exact at any scale.
8. **No annotation.** VariantScope does not predict consequence, assign
   pathogenicity or query any database. It judges the call set, not the
   variants. Use VEP or SnpEff for that, then run this on the result.
9. **The example data is synthetic.** `data/example.vcf` is generated by
   `data/make_example_vcf.py` from simple probability distributions. It
   demonstrates and tests the tool offline. It is not real sequencing data and
   must not be used to benchmark anything — the figures quoted in
   [Validation](#validation) come from the GIAB benchmark call set instead.
10. **Depth may be reconstructed rather than read.** Where INFO/DP is absent,
   FORMAT/DP is summed across samples, which is what the specification says
   INFO/DP means. `summary.json` records `depth_source` so a consumer can tell
   the two apart. Neither figure is checked against an alignment: if the
   caller wrote a DP that aggregates several datasets, as GIAB does, the
   number is not coverage and VariantScope can only say that it looks
   implausible.
11. **Variant density uses declared contig lengths.** Only contigs carrying at
   least one variant count toward the denominator, so a single-chromosome
   extract is not divided by the whole reference. A contig that genuinely has
   no variants is therefore excluded too, which inflates density slightly on a
   file that covers a chromosome without calling anything on it.

---

## Testing

```bash
pip install pytest
PYTHONPATH=src python -m pytest -q
```

75 tests. The core of the suite is a six-variant VCF in `tests/conftest.py`
whose every expected value — 5 SNV alleles, 2 transitions, 3 transversions,
Ti/Tv = 2/3, one +1 insertion, one −2 deletion — can be verified by reading the
file rather than by trusting the code. Welford's algorithm is checked against
Python's `statistics` module, and reservoir sampling is checked for bounded
memory and unchanged exact statistics.

Separate fixtures cover the behaviours real data forced: a three-sample cohort
where singleton counts are defined, a VCF carrying FORMAT/DP but no INFO/DP,
and a header declaring more reference than the records cover.

---

## Roadmap

- `--region` filtering via a BED file
- Mutational-signature comparison against COSMIC SBS profiles
- Two-VCF concordance mode, for comparing callers on the same sample
- Optional BCF input where `bcftools` is on the PATH

---

## License

MIT. See [LICENSE](LICENSE).

Author: **Shreejan V** — B.Tech Biotechnology, SRM Institute of Science and
Technology.
