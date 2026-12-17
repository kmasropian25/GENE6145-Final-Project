# SMC-HET T2: somatic SNV filtering

Removes likely false-positive SNVs from unfiltered Mutect2 calls on the SMC-HET T2 tumor/normal pair, using the Mutect2 annotations and FACETS purity and copy-number output. Mutect2 was run on chromosome 22 only, and there is no truth set, so precision and recall are not measured.

**Result:** 5,398 raw calls, 4,792 biallelic SNVs, **1,552** pass all filters (median tumor VAF 0.427; expected clonal VAF from FACETS 0.435). The full methods, thresholds and discussion are in `report.pdf`.

## Repository contents

| Path | What it is |
|---|---|
| `report.pdf` | Methods, per-filter counts, limitations, further filtering ideas |
| `Dockerfile` | GATK 4.1.7.0, R 3.6.3, HTSlib 1.10.2, snp-pileup, FACETS 0.6.1, Python 3.7 |
| `filter_snvs.py` | The SNV filter (Python 3, standard library only) |
| `make_figure.py` | Redraws `vaf_histogram.png` (needs matplotlib) |
| `results/` | Filtered VCF, rejected calls with reasons, per-filter counts, before/after cascade, VAFs |
| `original/` | The provided Mutect2 and FACETS outputs, unchanged |

## 1. Build and test the Docker image

Install Docker (https://docs.docker.com/get-docker/), then from the folder containing the `Dockerfile`:

```bash
docker build --platform linux/amd64 -t gatk-facets-smc .
docker run -it --platform linux/amd64 -v "$PWD":/data gatk-facets-smc
```

Inside the container, each of these runs by name:

```bash
gatk --version
snp-pileup --help
R -e 'library(facets)'
python --version
```

The first build compiles R from source and takes a while.

## 2. Run the filter

```bash
python3 filter_snvs.py \
  --vcf original/HN002.vcf.gz \
  --facets original/HG002-T2.txt \
  --genes original/HG002-T2.gene_level.txt \
  --out-prefix results/HN002-T2
```

The last line printed includes `'PASS': 1552`.

## 3. Filters

Only biallelic single-base substitutions are kept (606 other records are set aside). A call must pass every filter.

| Filter | Rule |
|---|---|
| low_depth | at least 20 reads in tumor and normal |
| few_alt_reads | at least 5 tumor alt reads |
| normal_evidence | at most 2 normal alt reads and normal VAF at most 0.02 |
| low_mapq | median MAPQ of alt reads at least 30 |
| low_baseq | median base quality at least 20 |
| read_end | median distance from read end at least 10 |
| strand_bias | alt reads on both strands |
| orientation_bias | alt reads in both F1R2 and F2R1 |
| clustered | at most 2 events on the haplotype |
| FACETS segment | call falls in a FACETS segment with copy number above 0 |
| below_min_ccf | cancer cell fraction at least 0.20 |
| vaf_above_somatic_max | VAF not improbably high for a somatic change (binomial p at least 1e-4) |

Expected VAF of a clonal mutation on one copy = purity / (purity x CN + 2 x (1 - purity)) = 0.87 / 2 = 0.435.

The MAPQ cutoff was changed from 40 to 30 after inspecting these data, so it should be checked on independent data.

## Code

<details>
<summary>Dockerfile</summary>

````dockerfile

FROM ubuntu:18.04

########################## DO NO EDIT ABOVE THIS LINE ###############################
#####################################################################################

MAINTAINER Kyle Masropian <kmasropian25@kgi.edu>

#####################################################################################
###### Environment settings and dependency installation - DO NO EDIT ################
#####################################################################################

ENV TERM=vt100
ARG DEBIAN_FRONTEND=noninteractive

# Install system dependencies including python, wget, x11, R, etc
RUN apt-get update && \
  apt-get -y --no-install-recommends install apt-utils build-essential dialog gfortran zlib1g-dev libbz2-dev liblzma-dev libpcre3-dev libcurl4-gnutls-dev libssl-dev libxml2-dev xorg-dev wget less openjdk-8-jre-headless python3.7 unzip

#RUN apt-get -y  --no-install-recommends install r-base                                                          ###I blocked this R installation as it was installing an older version
														 ### This older version wouldn't let me install some essential packages, namely tidyverse,		
RUN apt-get -y install texinfo texlive-latex-base texlive-fonts-recommended texlive-fonts-extra
RUN ln -sf /usr/bin/python3.7 /usr/bin/python

#####################################################################################
#################### Take home assignment starts here ###############################
#####################################################################################

# ---------------------------------------------------------------------------
# HOW TO READ THE FIXED (DO-NOT-EDIT) LINES ABOVE AND BELOW
#   FROM ubuntu:18.04       start from the official Ubuntu 18.04 image
#   MAINTAINER ...          records who maintains the image
#   ENV TERM=vt100          basic terminal type, so pagers/dialogs behave
#   ARG DEBIAN_FRONTEND=... stops apt asking questions during the build only
#   apt-get update          refresh the package index
#   apt-get install ...     compilers (build-essential, gfortran), compression
#                           and network headers, X11 headers (xorg-dev), wget,
#                           less, Java 8, Python 3.7, unzip
#   apt-get install tex...  TeX tools used when building R documentation
#   ln -sf python3.7 python makes the command "python" run Python 3.7
#   ENV Rscript="..."       an environment variable named Rscript (it does not
#                           change how the Rscript program itself behaves)
#   CMD ["/bin/bash"]       "docker run -it <image>" opens a bash shell
# ---------------------------------------------------------------------------

# Pin every version in one place so that rebuilding gives the same tools.
# GATK 4.1.7.0 is the version recorded in the provided Mutect2 VCF header, and
# it runs on the Java 8 installed above (GATK 4.4 and later need Java 17).
# GATK version to install (build-time variable, can be overridden with --build-arg)
ARG GATK_VERSION=4.1.7.0
# R is built from source because Ubuntu 18.04's packaged R is old. R 3.6.3 works
# with the PCRE library (libpcre3-dev) installed above; R 4.x needs PCRE2.
# R version to compile
ARG R_VERSION=3.6.3
# HTSlib: the C library for reading BAM files, needed by snp-pileup.
# HTSlib version to compile
ARG HTSLIB_VERSION=1.10.2
# FACETS 0.6.1 is the version recorded in the provided FACETS output.
# FACETS version to install
ARG FACETS_VERSION=0.6.1

# Extra packages: HTTPS certificates for downloads, and line editing for R.
# - "apt-get update" refreshes the package list
# - "apt-get install -y" installs without asking for confirmation
# - removing /var/lib/apt/lists afterwards keeps the image smaller
# One RUN = one image layer; "&&" chains commands so a failure stops the build
RUN apt-get update && \
    apt-get -y --no-install-recommends install ca-certificates libreadline-dev && \
    rm -rf /var/lib/apt/lists/*

# ---- GATK4 -----------------------------------------------------------------
# Download, unpack and clean up GATK in a single layer
RUN cd /tmp && \
    # download the official release archive (-q = quiet)
    wget -q https://github.com/broadinstitute/gatk/releases/download/${GATK_VERSION}/gatk-${GATK_VERSION}.zip && \
    # unpack it into /opt, the usual place for add-on software
    unzip -q gatk-${GATK_VERSION}.zip -d /opt && \
    # delete the archive to save space
    rm gatk-${GATK_VERSION}.zip
# Add GATK's folder to PATH so that typing "gatk" works from any directory.
# (ENV persists in the image and in every container started from it)
ENV PATH="/opt/gatk-${GATK_VERSION}:${PATH}"

# ---- R ---------------------------------------------------------------------
# Compile and install R in a single layer
RUN cd /tmp && \
    # download the R source code
    wget -q https://cloud.r-project.org/src/base/R-3/R-${R_VERSION}.tar.gz && \
    # unpack it and enter the source folder
    tar -xzf R-${R_VERSION}.tar.gz && cd R-${R_VERSION} && \
    # prepare the build; install under /usr/local, which is already on PATH
    ./configure --prefix=/usr/local && \
    # compile using all CPU cores, then install the "R" and "Rscript" commands
    make -j"$(nproc)" && make install && \
    # remove the source files
    cd /tmp && rm -rf R-${R_VERSION} R-${R_VERSION}.tar.gz

# ---- HTSlib and snp-pileup (FACETS' read-counting program) -----------------
# Build HTSlib, then compile snp-pileup against it
RUN cd /tmp && \
    # download and unpack HTSlib
    wget -q https://github.com/samtools/htslib/releases/download/${HTSLIB_VERSION}/htslib-${HTSLIB_VERSION}.tar.bz2 && \
    tar -xjf htslib-${HTSLIB_VERSION}.tar.bz2 && cd htslib-${HTSLIB_VERSION} && \
    # configure, compile and install it under /usr/local
    ./configure --prefix=/usr/local && make -j"$(nproc)" && make install && \
    # refresh the system's index of shared libraries so libhts is found
    ldconfig && \
    # download the FACETS source, which contains the snp-pileup C++ code
    cd /tmp && \
    wget -q -O facets.tar.gz https://github.com/mskcc/facets/archive/refs/tags/v${FACETS_VERSION}.tar.gz && \
    tar -xzf facets.tar.gz && \
    # compile snp-pileup, link it to HTSlib (-lhts), and put it on PATH
    g++ -std=c++11 -O2 facets-${FACETS_VERSION}/inst/extcode/snp-pileup.cpp -lhts -o /usr/local/bin/snp-pileup && \
    # remove the HTSlib sources (the FACETS archive is used in the next step)
    rm -rf htslib-${HTSLIB_VERSION} htslib-${HTSLIB_VERSION}.tar.bz2

# ---- FACETS R package ------------------------------------------------------
# Install the two R packages from source
RUN cd /tmp && \
    # pctGCdata holds the GC-content tables FACETS needs (no release tags, so
    # this takes the current master branch)
    wget -q -O pctGCdata.tar.gz https://github.com/mskcc/pctGCdata/archive/refs/heads/master.tar.gz && \
    tar -xzf pctGCdata.tar.gz && \
    # install pctGCdata first, because FACETS depends on it
    R CMD INSTALL pctGCdata-master && \
    # install FACETS from the source unpacked in the previous step
    R CMD INSTALL facets-${FACETS_VERSION} && \
    # remove all temporary files
    rm -rf /tmp/*

# ---- Build-time check: the build stops here if any tool is unusable --------
# This RUN fails, and therefore stops the build, if any tool is missing
RUN gatk --version && \
    # snp-pileup must run (output hidden)
    snp-pileup --help > /dev/null && \
    # FACETS must load and report its version
    Rscript -e 'library(facets); packageVersion("facets")'

# Folder where you can mount your data: docker run -v "$PWD":/data ...
# Containers start in /data
WORKDIR /data

#################### Take home assignment ends here #################################
#####################################################################################
######################### DO NO EDIT BELOW THIS LINE ################################

ENV Rscript="Rscript --vanilla"

CMD ["/bin/bash"]
````

</details>

<details>
<summary>filter_snvs.py</summary>

````python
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
````

</details>

<details>
<summary>make_figure.py</summary>

````python
import csv,sys,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=list(csv.DictReader(open('results/HN002-T2.vaf.tsv'),delimiter='\t'))
keep=[float(r['VAF']) for r in R if r['PASS']=='1']; drop=[float(r['VAF']) for r in R if r['PASS']=='0']
fig,ax=plt.subplots(figsize=(7,3.4),dpi=200)
ax.hist([keep,drop],bins=[i*.02 for i in range(38)],stacked=True,color=['#2a78d6','#c3c2b7'],
        label=[f'Passed ({len(keep):,})',f'Removed ({len(drop):,})'],rwidth=.88)
ax.axvline(.435,color='#52514e',lw=1,ls='--'); ax.text(.445,.62,'expected clonal\nVAF 0.435',transform=ax.get_xaxis_transform(),fontsize=8,color='#52514e')
ax.set_xlabel('Tumor variant allele fraction'); ax.set_ylabel('Biallelic SNV calls')
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.grid(axis='y',color='#e1e0d9',lw=.6); ax.set_axisbelow(True); ax.legend(frameon=False,fontsize=8)
fig.tight_layout(); fig.savefig('vaf_histogram.png')
````

</details>

