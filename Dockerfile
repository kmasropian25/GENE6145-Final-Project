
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
WORKDIR /work
COPY docker/facets usr/local/bin/facets
RUN chmod +x usr/local/bin/facets

#################### Take home assignment ends here #################################
#####################################################################################
######################### DO NO EDIT BELOW THIS LINE ################################

ENV Rscript="Rscript --vanilla"

CMD ["/bin/bash"]
