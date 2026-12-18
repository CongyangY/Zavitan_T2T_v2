#!/bin/bash
set -eu
root=/srv/zavitan/ssd/Zavitan_T2T_v2_eviann51
cd "$root/production"
hite=/srv/zavitan/ssd/Zavitan_T2T_v2_hite51
uptime
ps -eo comm,pcpu --sort=-pcpu | head
nvidia-smi
exec 8>>launch.lock
flock 8
free=$(( $(nproc) - $(cut -d. -f1 /proc/loadavg) - 10 ))
n=$((free*2/3))
((n>112)) && n=112
((n<4)) && n=4
if [[ ! -s genome.fa.fai ]]; then "$HOME/mambaforge/bin/samtools" faidx genome.fa; fi
test "$(wc -l <genome.fa.fai)" = 14
cp ../pairs pairs.tmp
mv -f pairs.tmp pairs
if [[ ! -f helixer.done ]] && ! tmux has-session -t =zav06gpu 2>/dev/null; then
  tmux new -ds zav06gpu 'bash ../stage6_gpu.sh >>gpu.log 2>&1'
fi
if [[ ! -f "$hite/production/mask.done" ]] && ! tmux has-session -t =zav06mask 2>/dev/null; then
  tmux new -ds zav06mask "nice -n 10 bash $hite/stage6_repeat.sh $hite/production $PWD/genome.fa >>mask.log 2>&1 && touch $hite/production/mask.done"
fi
if [[ ! -f eviann.done ]] && ! tmux has-session -t =zav06rna 2>/dev/null; then
  echo "$(date) EviAnn -t $n"
  tmux new -ds zav06rna "nice -n 10 bash ../stage6_51.sh production $n >>rna.log 2>&1"
fi
