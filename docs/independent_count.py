"""Independent cross-check of VariantScope's headline numbers.

Deliberately shares no code with the package: a flat awk-style pass over the
decompressed stream, counting with plain dicts. Run as:
    py independent_count.py <vcf.gz>
"""
import gzip, sys, collections

TRANSITIONS = {"AG", "GA", "CT", "TC"}
BASES = set("ACGT")

path = sys.argv[1]
sites = alleles = 0
snv = ins = dele = other = 0
ti = tv = 0
multiallelic = 0
with_id = 0
filters = collections.Counter()
chroms = collections.Counter()
gts = collections.Counter()
dp_sum = 0
dp_n = 0

with gzip.open(path, "rt") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        chrom, pos, vid, ref, alt, qual, filt = f[0], f[1], f[2], f[3], f[4], f[5], f[6]
        sites += 1
        chroms[chrom] += 1
        filters[filt] += 1
        if vid != ".":
            with_id += 1
        alts = alt.split(",")
        if len(alts) > 1:
            multiallelic += 1
        for a in alts:
            alleles += 1
            if len(ref) == 1 and len(a) == 1 and ref in BASES and a in BASES:
                snv += 1
                if ref + a in TRANSITIONS:
                    ti += 1
                else:
                    tv += 1
            elif len(a) > len(ref) and a[0] == ref[0]:
                ins += 1
            elif len(a) < len(ref) and a[0] == ref[0]:
                dele += 1
            else:
                other += 1
        # FORMAT / sample
        if len(f) > 9:
            keys = f[8].split(":")
            vals = f[9].split(":")
            d = dict(zip(keys, vals))
            gt = d.get("GT", "./.")
            norm = gt.replace("|", "/")
            parts = norm.split("/")
            if "." in parts:
                gts["missing"] += 1
            elif len(set(parts)) == 1 and parts[0] == "0":
                gts["homref"] += 1
            elif len(set(parts)) == 1:
                gts["homalt"] += 1
            else:
                gts["het"] += 1
            dp = d.get("DP")
            if dp and dp != ".":
                dp_sum += int(dp)
                dp_n += 1

print(f"sites              {sites:,}")
print(f"alt alleles        {alleles:,}")
print(f"snv alleles        {snv:,}")
print(f"insertions         {ins:,}")
print(f"deletions          {dele:,}")
print(f"other alleles      {other:,}")
print(f"transitions        {ti:,}")
print(f"transversions      {tv:,}")
print(f"ti/tv              {ti/tv:.4f}")
print(f"multiallelic sites {multiallelic:,}")
print(f"sites with ID      {with_id:,}")
print(f"het                {gts['het']:,}")
print(f"hom-alt            {gts['homalt']:,}")
print(f"hom-ref            {gts['homref']:,}")
print(f"missing            {gts['missing']:,}")
print(f"het/hom-alt        {gts['het']/gts['homalt']:.4f}")
print(f"mean DP            {dp_sum/dp_n:.4f}  (n={dp_n:,})")
print(f"PASS sites         {filters['PASS'] + filters['.']:,}")
print("top filters        " + ", ".join(f"{k}={v}" for k, v in filters.most_common(6)))
print(f"contigs seen       {len(chroms)}")
