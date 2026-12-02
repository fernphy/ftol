FROM rocker/r-ver:4.4.2

ARG DEBIAN_FRONTEND=noninteractive

############################
### Install APT packages ###
############################

# gawk for taxon-tools
# gcc through libtool for treePL
# zlib1g-dev for R package XVector
# libxml2-dev for R package XML
# libudunits2-dev for R package units
# libgdal-dev for R package sf
# libzmq3-dev for R package rzmq -> clustermq
# libmagick++-dev for R package magick -> phytools
# python-dev-is-python3 for biopython -> superCRUNCH
# git-lfs for gittargets
# libarchive-dev for archive
# libharfbuzz-dev, libfribidi-dev for R package textshaping
# librdf0-dev for redland -> R package deposits
# cmake -> R package nanonext
# libpng-dev -> R package png
# libbz2-dev liblzma-devel -> R package Rhtslib -> R package gmbecker/genbankr
# libuv1-dev -> fs

# python3-biopython biopython for superCRUNCH

RUN apt-get update \
  && apt-get install -y --no-install-recommends \
    gcc \
    g++ \
    libnlopt-dev \
    libnlopt0 \
    libcolpack-dev \
    make \
    libomp-dev \
    build-essential \
    autoconf \
    autotools-dev \
    automake \
    libtool \
    zlib1g-dev \
    libxml2-dev \
    libudunits2-dev \
    libgdal-dev \
    libzmq3-dev \
    libmagick++-dev \
    mafft \
    ncbi-blast+ \
    fastp \
    time \
    parallel \
    python-dev-is-python3 \
    curl \
    fasttree \
    gawk \
    cd-hit \
    git-lfs \
    libarchive-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    librdf0-dev \
    libgit2-dev \
    cmake \
    wget \
    libglpk40 \
    libarchive13 \
    libzmq5 \
    liblzma-dev \
    libbz2-dev \
    libsecret-1-0 \
    libpng-dev \
    liblzma-dev \
    libbz2-dev \
    python3-biopython \
    libuv1-dev \
  && apt-get clean

########################
### python libraries ###
########################

# biopython for superCRUNCH

# RUN curl https://bootstrap.pypa.io/get-pip.py | python \
#   && pip install biopython

#############################
### Other custom software ###
#############################

ENV APPS_HOME=/apps
RUN mkdir $APPS_HOME
WORKDIR $APPS_HOME

### git-lfs ###
# apt-get version is too old
RUN wget curl -s https://packagecloud.io/install/repositories/github/git-lfs/script.deb.sh | bash \
  && apt-get install git-lfs

### treePL ###
# many commits have been made since last release (v1.0)
# so checkout most recent commit (2022-04-07) 551cbde1a530adad7986c530ca1f254e3ffd42c7
ENV TPL_VERSION=551cbde1a530adad7986c530ca1f254e3ffd42c7
RUN git clone https://github.com/blackrim/treePL.git \
  && cd $APPS_HOME/treePL/ \
  && git checkout $TPL_VERSION \
  && cd $APPS_HOME/treePL/deps/ \
  && tar xvzf adol-c_git_saved.tar.gz \
  && cd $APPS_HOME/treePL/deps/adol-c/ \
  && ./update_versions.sh \
  && ./configure --with-openmp-flag=-fopenmp --prefix=/usr \
  && make \
  && make install \
  && cd $APPS_HOME/treePL/src \
  && ./configure \
  && make \
  && echo '/usr/lib64' > /etc/ld.so.conf.d/lib64.conf \
  && ldconfig \
  && cp treePL /usr/local/bin

### gnparser ###

ENV APP_NAME=gnparser
ENV GNP_VERSION=1.11.6
ENV DEST=$APPS_HOME/$APP_NAME/$GNP_VERSION
RUN wget https://github.com/gnames/gnparser/releases/download/v$GNP_VERSION/gnparser-v$GNP_VERSION-linux-x86.tar.gz \
  && tar xf $APP_NAME-v$GNP_VERSION-linux-x86.tar.gz \
  && rm $APP_NAME-v$GNP_VERSION-linux-x86.tar.gz \
  && mv "$APP_NAME" /usr/local/bin/

### IQ Tree v2 ###
ENV APP_NAME=iqtree
ENV IQT_VERSION=2.2.2.7
RUN wget https://github.com/iqtree/iqtree2/releases/download/v$IQT_VERSION/iqtree-$IQT_VERSION-Linux.tar.gz \
  && tar xf $APP_NAME-$IQT_VERSION-Linux.tar.gz \
  && rm $APP_NAME-$IQT_VERSION-Linux.tar.gz \
  && mv $APP_NAME-$IQT_VERSION-Linux/bin/iqtree2 /usr/local/bin/

### trimAL ###
ENV APP_NAME=trimal
ENV TRIMAL_VERSION=492b6d9455ec2d0b19a420bcfc4eea8adc88e3ea
RUN git clone https://github.com/scapella/$APP_NAME.git && \
	cd $APP_NAME && \
  git checkout $TRIMAL_VERSION && \
  cd source && \
	make && \
	cp trimal /usr/local/bin

### pandoc ###

ENV APP_NAME=pandoc
ENV PANDOC_VERSION=3.1.6.1
RUN wget https://github.com/jgm/pandoc/releases/download/$PANDOC_VERSION/pandoc-$PANDOC_VERSION-1-amd64.deb \
  && dpkg -i pandoc-$PANDOC_VERSION-1-amd64.deb \
  && rm pandoc-$PANDOC_VERSION-1-amd64.deb

### taxon-tools ###
# needs pandoc
ENV APP_NAME=taxon-tools
ENV TAXONTOOLS_VERSION=5bc8c1f7b51ed51d22773f6b16d75ccec3ae6dec
RUN git clone https://github.com/camwebb/$APP_NAME.git && \
	cd $APP_NAME && \
  git checkout $TAXONTOOLS_VERSION && \
	make check && \
	make install

######################
### conda packages ###
######################

# install miniconda
ENV MINICONDA_VERSION py311_23.5.2-0
ENV CONDA_DIR $HOME/Miniconda3

RUN wget https://repo.anaconda.com/miniconda/Miniconda3-$MINICONDA_VERSION-Linux-x86_64.sh -O ~/miniconda.sh && \
    chmod +x ~/miniconda.sh && \
    ~/miniconda.sh -b -p $CONDA_DIR && \
    rm ~/miniconda.sh

# make non-activate conda commands available
ENV PATH=$CONDA_DIR/bin:$PATH

# make conda activate command available from /bin/bash --login shells
RUN echo ". $CONDA_DIR/etc/profile.d/conda.sh" >> ~/.profile

# make conda activate command available from /bin/bash --interative shells
RUN conda init bash

### SuperCRUNCH ###
# Needs to run in a conda env
ENV APPNAME supercrunch
ENV SC_VERSION 1.3.2
ENV ENV_PREFIX /env/$APPNAME

# - Download SuperCRUNCH (python scripts and env.yaml)
RUN wget https://github.com/dportik/SuperCRUNCH/archive/refs/tags/v$SC_VERSION.tar.gz && \
  tar -xzf v$SC_VERSION.tar.gz && \
  rm v$SC_VERSION.tar.gz

# - Create conda environment
RUN conda update --name base --channel defaults conda && \
  conda install -n base -c defaults conda-libmamba-solver && \
  conda config --set solver libmamba && \
  conda env create --prefix $ENV_PREFIX --file SuperCRUNCH-$SC_VERSION/$APPNAME-conda-env.yml && \
  conda clean --all --yes

# - Make shell script to run conda app
# this makes it so superCRUNCH scripts can be run e.g. `supercrunch Parse_Loci.py`
RUN echo '#!/bin/bash' >> /usr/local/bin/$APPNAME && \
  echo "source $CONDA_DIR/etc/profile.d/conda.sh" >> /usr/local/bin/$APPNAME && \
  echo "conda activate /env/$APPNAME" >> /usr/local/bin/$APPNAME && \
  echo "python /apps/SuperCRUNCH-$SC_VERSION/supercrunch-scripts/\"\$@\"" >> /usr/local/bin/$APPNAME && \
  chmod 755 /usr/local/bin/$APPNAME

########################
### Setup conflicted ###
########################

# Normally put calls to `conflicted::conflicts_prefer()` in project-level
# .Rprofile, but for some reason this is being ignored by {targets} when
# running steps in parallel

RUN R -q -e 'install.packages(c("rlang", "conflicted"), repos = "https://cran.r-project.org")'

COPY R/resolve_conflicts.R /resolve_conflicts.R

RUN cat /resolve_conflicts.R >> /usr/local/lib/R/etc/Rprofile.site

RUN rm /resolve_conflicts.R

####################################
### Install R packages with renv ###
####################################

# Create directory for renv project library
RUN mkdir /renv

# Modify Rprofile.site so renv uses /renv for project library
RUN echo 'Sys.setenv(RENV_PATHS_LIBRARY = "/renv")' >> /usr/local/lib/R/etc/Rprofile.site

# Initialize a 'dummy' project and restore the renv library.
# Since the library path is specified as above, the library will be restored to /renv
RUN mkdir /tmp/project

COPY ./renv.lock /tmp/project

WORKDIR /tmp/project

# Restore, but don't use cache
COPY R/renv_install.R /tmp/project/renv_install.R

RUN PATH="${PATH#$CONDA_DIR/bin:}" XML_CONFIG=/usr/bin/xml2-config \
  Rscript /tmp/project/renv_install.R && \
  rm /tmp/project/renv_install.R

# Note: this image no longer bakes in a cron job to check for new GenBank
# releases. That's now handled by host-level cron calling `docker run` on
# demand (see docs/nittalab_gb_download.md), the same pattern run.sh already
# uses for the main pipeline -- baking scheduling into the image conflated
# "what the container does" with "when it runs", which doesn't hold up
# outside a long-lived container (e.g. devcontainers, CI, image rebuilds).

### SRA plastid scan tools (sra_scan project, fernphy/ftol#44) ###
# Kept in their own env and NOT added to PATH: R/setup_sra_functions.R puts
# /env/sra/bin on the PATH of each subprocess only, so these can't shadow
# the BLAST, Python etc. the rest of the pipeline uses. Placed after the
# renv layer so adding it does not invalidate the (slow) R package layers.
RUN conda create --prefix /env/sra --yes \
    -c conda-forge -c bioconda --override-channels \
    sra-tools=3.4.1 bbmap=40.05 spades=4.3.0 && \
  conda clean --all --yes

### C-S investigation tools (_targets_cs.R, docs/cs_investigation_plan.md) ###
# miniprot: protein-to-genome alignment, to annotate CDS in unannotated
# plastomes; MACSE: codon-aware alignment. Own env, not on PATH (as above).
RUN conda create --prefix /env/cs --yes \
    -c conda-forge -c bioconda --override-channels \
    miniprot=0.18 macse=2.07 && \
  conda clean --all --yes

### Nuclear-track tools (nuclear project, _targets_nuc.R) ###
# HybPiper (+ its bwa, diamond, SPAdes, exonerate), fastp, and NCBI datasets
# (genome / TSA downloads). Versions match the 2026-12-02 prototype
# (scratch/nuc_proto/FINDINGS.md). Own env, not on PATH (as above).
RUN conda create --prefix /env/nuc --yes \
    -c conda-forge -c bioconda --override-channels \
    hybpiper=2.3.4 fastp=0.26.0 ncbi-datasets-cli=18.42.0 && \
  conda clean --all --yes

# Species-tree tools: ASTER (wASTRAL) and TreeShrink. Separate env so their
# dependencies can't conflict with HybPiper's.
RUN conda create --prefix /env/phylo --yes \
    -c conda-forge -c bioconda --override-channels \
    aster=1.25 treeshrink=1.4.0 && \
  conda clean --all --yes

### gosu — used by entrypoint.sh to drop from root to host user ###
RUN curl -fsSL https://github.com/tianon/gosu/releases/download/1.17/gosu-amd64 \
    -o /usr/local/bin/gosu \
  && chmod +x /usr/local/bin/gosu

COPY entrypoint.sh /usr/local/bin/entrypoint.sh
RUN chmod +x /usr/local/bin/entrypoint.sh

ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]

WORKDIR /home/