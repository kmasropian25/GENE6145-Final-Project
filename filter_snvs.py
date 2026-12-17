#!/usr/bin/env python3
"""Filter unfiltered Mutect2 calls down to likely somatic SNVs, using FACETS
purity and allele-specific copy number. Standard library only.

Usage:
  python3 -I filter_snvs.py --vcf HN002.vcf.gz --facets HG002-T2.txt \
      --genes HG002-T2.gene_level.txt --out-prefix HN002-T2
Writes: <prefix>.filtered.vcf, <prefix>.rejected.tsv, <prefix>.summary.tsv,
        <prefix>.vaf.tsv
"""
import argparse, collections, csv, gzip, math

# Thresholds (see report for the reasoning behind each)
MIN_DEPTH, MIN_ALT_READS = 20, 5
MAX_NORMAL_ALT, MAX_NORMAL_VAF = 2, 0.02
MIN_MMQ, MIN_MBQ, MIN_MPOS, MAX_ECNT = 30, 20, 10, 2
MIN_CCF, UPPER_P = 0.20, 1e-4


def load_purity(path, run_type="purity"):
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["run_type"] == run_type:
                return float(row["purity"])
    raise SystemExit("run_type %s not found in %s" % (run_type, path))


def load_segments(path):
    """Rebuild allele-specific segments from the FACETS gene-level table."""
    segs = collections.defaultdict(set)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["tcn.em"] in ("", "NA"):
                continue
            chrom = "X" if r["chrom"] == "23" else r["chrom"]
            lcn = None if r["lcn.em"] in ("", "NA") else int(r["lcn.em"])
            segs[chrom].add((int(r["seg_start"]), int(r["seg_end"]),
                             int(r["tcn.em"]), lcn))
    return segs


def binom_upper_tail(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p), computed in log space."""
    if p >= 1:
        return 1.0
    total = 0.0
    for i in range(k, n + 1):
        total += math.exp(math.lgamma(n + 1) - math.lgamma(i + 1)
                          - math.lgamma(n - i + 1)
                          + i * math.log(p) + (n - i) * math.log1p(-p))
    return min(total, 1.0)


def evaluate(fields, purity, segs):
    """Return (list of failed filters, annotations) for one biallelic SNV."""
    info = dict(x.split("=", 1) for x in fields[7].split(";") if "=" in x)
    keys = fields[8].split(":")
    normal = dict(zip(keys, fields[9].split(":")))
    tumor = dict(zip(keys, fields[10].split(":")))
    n_ref, n_alt = map(int, normal["AD"].split(","))
    t_ref, t_alt = map(int, tumor["AD"].split(","))
    n_dp, t_dp = n_ref + n_alt, t_ref + t_alt
    vaf = t_alt / t_dp if t_dp else 0.0
    n_vaf = n_alt / n_dp if n_dp else 0.0
    sb = list(map(int, tumor["SB"].split(",")))  # ref_fwd,ref_rev,alt_fwd,alt_rev
    fail = []
    if t_dp < MIN_DEPTH or n_dp < MIN_DEPTH: fail.append("low_depth")
    if t_alt < MIN_ALT_READS: fail.append("few_alt_reads")
    if n_alt > MAX_NORMAL_ALT or n_vaf > MAX_NORMAL_VAF: fail.append("normal_evidence")
    if int(info["MMQ"].split(",")[1]) < MIN_MMQ: fail.append("low_mapq")
    if int(info["MBQ"].split(",")[1]) < MIN_MBQ: fail.append("low_baseq")
    if int(info["MPOS"].split(",")[0]) < MIN_MPOS: fail.append("read_end")
    if 0 in sb[2:]: fail.append("strand_bias")
    if 0 in (int(tumor["F1R2"].split(",")[1]), int(tumor["F2R1"].split(",")[1])):
        fail.append("orientation_bias")
    if int(info["ECNT"]) > MAX_ECNT: fail.append("clustered")

    pos = int(fields[1])
    hit = [s for s in segs.get(fields[0], ()) if s[0] <= pos <= s[1]]
    ann = {"VAF": vaf}
    if not hit:
        fail.append("no_facets_segment")
        return fail, ann
    _, _, tcn, lcn = hit[0]
    if tcn == 0:
        fail.append("homozygous_deletion")
        return fail, ann
    major = tcn - lcn if lcn is not None else tcn
    denom = purity * tcn + 2 * (1 - purity)   # average copies per cell
    one_copy = purity / denom                  # clonal VAF, 1 mutated copy
    max_vaf = purity * major / denom           # clonal VAF, all major copies
    if vaf < MIN_CCF * one_copy: fail.append("below_min_ccf")
    if binom_upper_tail(t_alt, t_dp, max_vaf) < UPPER_P:
        fail.append("vaf_above_somatic_max")
    ann.update(TCN=tcn, LCN="." if lcn is None else lcn,
               EXPVAF=one_copy, CCF=min(vaf / one_copy, 1.0))
    return fail, ann


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for a in ("--vcf", "--facets", "--genes", "--out-prefix"):
        ap.add_argument(a, required=True)
    args = ap.parse_args()
    purity, segs = load_purity(args.facets), load_segments(args.genes)

    header, records = [], []
    with gzip.open(args.vcf, "rt") as fh:
        for line in fh:
            (header if line.startswith("#") else records).append(line.rstrip("\n"))

    counts = collections.Counter(total=len(records))
    first, only = collections.Counter(), collections.defaultdict(list)
    kept, rejected, vafs, fail_sets = [], [], [], []
    for line in records:
        f = line.split("\t")
        if len(f[3]) != 1 or len(f[4]) != 1:  # indel, MNV or multi-allelic
            counts["not_biallelic_snv"] += 1
            rejected.append((f, "not_biallelic_snv"))
            fail_sets.append({"not_biallelic_snv"})
            continue
        fail, ann = evaluate(f, purity, segs)
        vafs.append((f[0], f[1], ann["VAF"], int(not fail)))
        fail_sets.append(set(fail))
        if fail:
            rejected.append((f, ";".join(fail)))
            first[fail[0]] += 1
            if len(fail) == 1:
                only[fail[0]].append(ann["VAF"])
            for name in fail:
                counts[name] += 1
        else:
            f[6] = "PASS"
            f[7] += ";FTCN=%s;FLCN=%s;EXPVAF=%.3f;CCF=%.3f" % (
                ann["TCN"], ann["LCN"], ann["EXPVAF"], ann["CCF"])
            kept.append("\t".join(f))
    counts["PASS"] = len(kept)

    # Cascade: apply the filters one after another in this order and report
    # how many calls remain before and after each one.
    order = ["not_biallelic_snv", "low_depth", "few_alt_reads", "normal_evidence",
             "low_mapq", "low_baseq", "read_end", "strand_bias",
             "orientation_bias", "clustered", "no_facets_segment",
             "homozygous_deletion", "below_min_ccf", "vaf_above_somatic_max"]
    with open(args.out_prefix + ".cascade.tsv", "w") as out:
        out.write("step\tfilter\tbefore\tremoved\tafter\\n".replace("\\n", "\n"))
        alive = list(fail_sets)
        for i, name in enumerate(order, 1):
            after = [x for x in alive if name not in x]
            out.write("%d\t%s\t%d\t%d\t%d\n" % (i, name, len(alive), len(alive) - len(after), len(after)))
            alive = after

    extra = [
        '##FILTER=<ID=PASS,Description="Passed all filters in filter_snvs.py">',
        '##INFO=<ID=FTCN,Number=1,Type=Integer,Description="FACETS total copy number">',
        '##INFO=<ID=FLCN,Number=1,Type=String,Description="FACETS minor copy number">',
        '##INFO=<ID=EXPVAF,Number=1,Type=Float,Description="Expected clonal VAF, one mutated copy">',
        '##INFO=<ID=CCF,Number=1,Type=Float,Description="Cancer cell fraction assuming one mutated copy, capped at 1">',
        "##filter_snvs=purity=%s;MIN_DEPTH=%d;MIN_ALT=%d;MAX_NALT=%d;MAX_NVAF=%s;MIN_MMQ=%d;MIN_MBQ=%d;MIN_MPOS=%d;MAX_ECNT=%d;MIN_CCF=%s;UPPER_P=%s"
        % (purity, MIN_DEPTH, MIN_ALT_READS, MAX_NORMAL_ALT, MAX_NORMAL_VAF,
           MIN_MMQ, MIN_MBQ, MIN_MPOS, MAX_ECNT, MIN_CCF, UPPER_P)]
    with open(args.out_prefix + ".filtered.vcf", "w") as out:
        out.write("\n".join(header[:-1] + extra + [header[-1]] + kept) + "\n")
    with open(args.out_prefix + ".rejected.tsv", "w") as out:
        out.write("CHROM\tPOS\tREF\tALT\tFAILED_FILTERS\n")
        for f, why in rejected:
            out.write("\t".join([f[0], f[1], f[3], f[4], why]) + "\n")
    with open(args.out_prefix + ".summary.tsv", "w") as out:
        out.write("filter\tfailed_any\tfailed_only_this\tfailed_only_this_VAF_0.275_to_0.6\n")
        for name in sorted(counts, key=lambda k: -counts[k]):
            v = only.get(name, [])
            out.write("%s\t%d\t%d\t%d\n" % (name, counts[name], len(v),
                      sum(0.275 <= x <= 0.6 for x in v)))
    with open(args.out_prefix + ".vaf.tsv", "w") as out:
        out.write("CHROM\tPOS\tVAF\tPASS\n")
        for row in vafs:
            out.write("%s\t%s\t%.4f\t%d\n" % row)
    print(dict(counts))


if __name__ == "__main__":
    main()
