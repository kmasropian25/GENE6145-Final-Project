# SMC-HET T2 somatic SNV filtering

## Contents
- report.pdf        methods and discussion
- Dockerfile        GATK 4.1.7.0 + FACETS 0.6.1 (built and tested: gatk, snp-pileup, R facets, python 3.7)
- filter_snvs.py    the filter (Python 3, standard library only)
- make_figure.py    redraws vaf_histogram.png (needs matplotlib)
- results/          filtered VCF, rejected calls with reasons, per-filter counts, before/after cascade, VAFs
- original/         the provided Mutect2 and FACETS outputs, unchanged

## 1. Install Docker
macOS / Windows: install the current Docker Desktop from https://docs.docker.com/desktop/
Linux: follow https://docs.docker.com/engine/install/
Check the version with:  docker --version

## 2. Build and test the image (from this folder)
    docker build --platform linux/amd64 -t gatk-facets .
    docker run -it --platform linux/amd64 -v "$PWD":/data gatk-facets
Inside the container, each of these should work:
    gatk --version
    snp-pileup --help
    R -e 'library(facets)'
Compiling R makes the first build slow. Edit the MAINTAINER line before submitting.

## 3. Rerun the filter
    python3 -I filter_snvs.py --vcf original/HN002.vcf.gz \
      --facets original/HG002-T2.txt --genes original/HG002-T2.gene_level.txt \
      --out-prefix results/HN002-T2
