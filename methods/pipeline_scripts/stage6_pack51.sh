#!/bin/bash
# Snapshot the running installation, including the generated StringTie filter.
set -euo pipefail
umask 077
h=/srv/zavitan/ssd/Zavitan_T2T_v2_hite51
e=/srv/zavitan/ssd/Zavitan_T2T_v2_eviann51
m=$HOME/mambaforge
p=$e/production
mkdir -p "$h/assist" "$e/assist"
libs(){
    mkdir -p lib
    ldd "$@" | awk '$3~/^\/home\//{print $3}' | sort -u | while read -r f; do
        cp -L "$f" lib/
    done
}
(
    cd "$h/assist"
    mkdir -p bin
    cp -L "$m"/bin/{rmblastn,makeblastdb,blastdbcmd,blastn} "$h/bin/trf" bin/
    libs "$m"/bin/{rmblastn,makeblastdb,blastdbcmd,blastn} "$h/bin/trf"
    tar cf mask.tar.tmp bin lib -C "$h" lib.fa share/RepeatMasker
    mv mask.tar.tmp mask.tar
)
(
    cd "$e/assist"
    mkdir -p bin
    cp -L "$m"/envs/EviAnn/bin/{hisat2,hisat2-align-l,hisat2-align-s} "$HOME"/sofw/EviAnn-2.0.2/bin/{stringtie,samtools} "$m/bin/awk" bin/
    libs "$m"/envs/EviAnn/bin/hisat2-align-l "$HOME"/sofw/EviAnn-2.0.2/bin/{stringtie,samtools} "$m/bin/awk"
    cp -L /lib/x86_64-linux-gnu/libcrypto.so.1.1 lib/
    tar cf rna.tar.tmp bin lib -C "$p" run_stringtie.sh pairs
    mv rna.tar.tmp rna.tar
)
