# Validation against the GIAB NA12878 benchmark call set

Every number VariantScope prints is arithmetic over a VCF, so the way to show
it is right is to compute the same quantities a second time, by different
means, and compare. This document records that comparison and gives the exact
commands to repeat it.

## The call set

| | |
|---|---|
| Sample | NA12878 / HG001 (CEPH 1463 pedigree) |
| Source | [NIST Genome in a Bottle](https://www.nist.gov/programs-projects/genome-bottle), release NISTv4.2.1 |
| File | `HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` |
| Size | 125,932,193 bytes |
| Reference | GRCh38, `no_alt_analysis_set` |
| Scope | Chromosomes 1–22, high-confidence regions only |

GIAB call sets are the reference standard for benchmarking variant callers.
They are consensus calls built from many sequencing technologies, which makes
them about as close to ground truth as human germline data gets — and, as
noted below, gives two of their fields unusual meanings.

Download it with:

```bash
curl -O https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
```

## The comparison

`docs/independent_count.py` is a deliberately separate implementation. It
shares no code with the package: a flat pass over the decompressed stream
splitting on tabs and counting into plain dictionaries, with its own
transition table and its own indel rule. If both agree, a mistake would have
to have been made twice, in two different ways, to the same wrong answer.

```bash
variantscope --vcf HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz --out results/giab --assay wgs
python docs/independent_count.py HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
```

| Quantity | VariantScope | Independent count | |
|---|---:|---:|---|
| Sites | 3,893,341 | 3,893,341 | match |
| Alternate alleles | 3,935,734 | 3,935,734 | match |
| SNV alleles | 3,359,117 | 3,359,117 | match |
| Insertions | 280,787 | 281,037 | see note |
| Deletions | 294,514 | 294,722 | see note |
| Transitions | 2,276,811 | 2,276,811 | match |
| Transversions | 1,082,306 | 1,082,306 | match |
| Ti/Tv | 2.1037 | 2.1037 | match |
| Multi-allelic sites | 42,393 | 42,393 | match |
| Sites with an ID | 0 | 0 | match |
| Heterozygous genotypes | 2,362,317 | 2,362,317 | match |
| Homozygous-alternate genotypes | 1,531,024 | 1,531,024 | match |
| het / hom-alt | 1.5430 | 1.5430 | match |
| Mean depth | 779.3815 | 779.3815 | match |
| Depth observations | 3,867,240 | 3,867,240 | match |

**The indel note.** The two counts differ by 250 insertions and 208
deletions, and the difference is a disagreement about definitions rather than
an error in either. Every allele was classified under both rules and the
disagreements fall into exactly five groups:

| VariantScope | Independent count | Alleles |
|---|---|---:|
| MNP | other | 418 |
| symbolic | other | 345 |
| complex | insertion | 250 |
| complex | deletion | 208 |
| complex | other | 95 |

The independent script uses the rule most ad-hoc scripts use: longer than REF
with a matching first base is an insertion. VariantScope requires the whole of
REF to be a prefix of ALT, so an allele that changes length *and* sequence is
complex rather than an indel. All 458 alleles in the two disputed rows are
repeat expansions and contractions in microsatellites, where both happen at
once:

```
chr1  5159210   TAAACACACACACAC  ->  TACACACACAC
chr1  15971491  CTA              ->  CACTATATA
chr1  26664446  AATGTGTGTGTGTGTGTGT -> AGT
chr1  30938900  TAGATAGACAGACAGACAGAC -> TAGACAGACAGAC
```

None of these is a clean insertion or deletion of a contiguous stretch, and
calling them one would put them in the indel length histogram as though a
single event of that size had occurred. VariantScope reports them separately.
Totals reconcile exactly under both rules:

```
3,359,117 SNV + 280,787 INS + 294,514 DEL + 418 MNP + 553 complex
        + 345 symbolic = 3,935,734 alternate alleles
```

This is the useful kind of disagreement. Two implementations agreeing
everywhere would have shown only that both ran; disagreeing in one place, for
a reason that resolves to a stated difference in definition, shows where the
definition matters.

## Performance

| | |
|---|---|
| Input | 125,932,193 bytes gzip, 3,893,341 records |
| Wall clock | 79.0 s |
| Peak resident memory | 131.7 MiB |

Measured on Python 3.12.10, Windows 11, single core, writing all tables,
figures and the HTML report. Memory is dominated by the two fixed-size
200,000-value reservoirs and the matplotlib import, neither of which grows
with the input, which is the point of the streaming design: the same figure
would be expected for a file ten times the size.

## What the tool reported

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

Against the WGS expectations, Ti/Tv 2.104 sits inside 1.95–2.15, het/hom-alt
1.543 inside 1.3–2.1, and SNV:indel 5.839 inside 4–10. A benchmark call set
passing its quality checks is the result one would hope for, and it is weak
evidence on its own — the informative part is the three `info` findings, all
of which are correct observations about this particular file rather than
problems with it.

### `info` — mean depth 779.4x

Flagged because no whole-genome run delivers that coverage. GIAB's DP sums
read depth across every contributing dataset and platform, so it is not a
coverage figure and the usual depth reasoning does not apply to it. The tool
cannot know that from the VCF, and says what it can: the number is
implausible for the declared assay, and here is the likely reason.

This finding exists because of this file. Before it, VariantScope would have
reported 779.4x as "adequate for confident heterozygous calling", which is
true in the narrow sense and misleading in every other.

### `info` — every record is PASS

Also correct, and also worth saying. Either filtering has not happened or the
filtered records were removed before distribution — here it is the second, but
the VCF alone cannot distinguish them, and they mean very different things
downstream.

### `info` — the ID column is empty

A benchmark call set carries no rsIDs. For a clinical VCF a known fraction of
zero would be a serious warning; here it is a property of the distribution
format. The check reports what it sees and names what would make it
informative, rather than raising an alarm it cannot justify.

## Other properties of this file worth knowing

- **QUAL carries no information.** Mean 49.87, median 50, standard deviation
  1.63, maximum 50. The quality distribution figure is a spike, correctly.
  `--min-qual` is useless on this file.
- **Depth and QUAL quantiles are reservoir estimates**, since both exceed the
  200,000-observation reservoir. `summary.json` records
  `"quantiles_exact": false` for each. Means, counts, minima and maxima are
  exact.
- **Density is computed over chromosomes 1–22**, 2,875,001,522 bp, giving
  1,354.20 variants per Mb. The header declares 195 contigs totalling about
  3.1 Gb, including alternate scaffolds and the chromosomes this file does not
  cover; dividing by that would have given 1,255.95 and understated the
  density by 7%.
- **No singleton counts are reported.** With one sample every variant is
  private by definition, so the column is left empty rather than filled with a
  number equal to the variant count.

## Environment

```json
{"python": "3.12.10", "platform": "Windows-11-10.0.26300-SP0"}
```

Recorded automatically in the `environment` block of every `summary.json`.
