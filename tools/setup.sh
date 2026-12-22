#!/bin/sh
# The only script that may download anything: the rivals (Edlib, Sassy) into
# .rivals/ and a real genome (E. coli 536, 4.9 million letters) into data/.
# Both are fixed versions and are never committed. Safe to run again.
set -e
cd "$(dirname "$0")/.."
if [ ! -d .rivals ]; then
    python3 -m pip install -q --disable-pip-version-check --break-system-packages --root-user-action=ignore \
        --target .rivals.tmp edlib==1.3.9.post1 sassy-rs==0.3.1
    mv .rivals.tmp .rivals
fi
if [ ! -f data/ecoli.fa ]; then
    mkdir -p data build
    rm -rf build/bowtie
    git clone -q --filter=blob:none --no-checkout https://github.com/BenLangmead/bowtie build/bowtie
    git -C build/bowtie show 86c6d7797228ec808ace59f368979c3019471ec7:genomes/NC_008253.fna > data/ecoli.tmp
    rm -rf build/bowtie
    mv data/ecoli.tmp data/ecoli.fa
fi
PYTHONPATH=.rivals python3 -c "import edlib, sassy"
echo "rivals and data are ready"
