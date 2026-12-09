#!/usr/bin/env bash
set -e
mkdir -p data
cd data
if [ ! -d GWA_tutorial ]; then
  git clone --depth 1 https://github.com/MareesAT/GWA_tutorial.git
fi
unzip -o GWA_tutorial/1_QC_GWAS.zip -d .
