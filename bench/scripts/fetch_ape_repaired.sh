#!/bin/bash
# Fetch the chromosomes of our GenomeArk primary assembly (same names, one haplotype per chromosome) from the
# Eichler lab's frozen repaired diploid assembly, by HTTP range requests using its .fai (single-line sequences),
# then write BGZF. usage: fetch_rep.sh SPECIES REPAIRED_PREFIX PRIMARY_PREFIX
set -euo pipefail
s=$1 r=$2 q=$3
D=/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet
E=$D/truth_downloads/primates/eichler
U=https://eichlerlab.gs.washington.edu/help/glogsdon/t2t_primates/frozen_repaired_assemblies/$r.fa
out=$D/apes_cenpa/asm; mkdir -p $out/parts_$s
cut -f1 $D/assemblies/primates/$q.fasta.gz.fai | while read c; do
  read -r name len off lb lw < <(awk -v c="$c" '$1==c' $E/$r.fa.fai)
  [ "$lb" = "$len" ] || { echo "$c not single-line" >&2; exit 1; }
  p=$out/parts_$s/$c.seq
  if [ -s $p ] && [ $(stat -c %s $p) -eq $len ]; then continue; fi
  for try in 1 2 3 4 5 6 7 8; do
    have=$( [ -f $p ] && stat -c %s $p || echo 0 )
    [ $have -ge $len ] && break
    curl -sS --max-time 1800 -r $((off+have))-$((off+len-1)) $U >> $p || sleep 20
  done
  [ $(stat -c %s $p) -eq $len ] || { echo "$c: got $(stat -c %s $p) of $len" >&2; exit 1; }
  echo "$s $c $len ok"
done
{ cut -f1 $D/assemblies/primates/$q.fasta.gz.fai | while read c; do printf '>%s\n' $c; cat $out/parts_$s/$c.seq; printf '\n'; done; } \
  | mmft seq --quiet -w 80 - -o $out/$s.rep.fa.gz
mmft faidx --quiet $out/$s.rep.fa.gz
rm -r $out/parts_$s
echo "$s done"
