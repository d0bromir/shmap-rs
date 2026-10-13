#!/usr/bin/env bash
# Output-identity + wall check for scratch preallocation / SHMAP_RESERVE_MB, on a synthetic
# 4 Mb genome and 60k 150 bp reads. Usage: BASE=<old shmap> NEW=<new shmap> profiling/alloc_prealloc_check.sh
set -euo pipefail
BASE=${BASE:?}; NEW=${NEW:?}; D=$(mktemp -d); cd "$D"
python3 - <<'P'
import random
random.seed(1)
G=''.join(random.choice('ACGT') for _ in range(4_000_000))
open('ref.fa','w').write('>chr1\n'+'\n'.join(G[i:i+80] for i in range(0,len(G),80))+'\n')
c=str.maketrans('ACGT','TGCA'); o=[]
for n in range(60000):
    p=random.randrange(len(G)-150); r=''.join(random.choice('ACGT') if random.random()<0.01 else x for x in G[p:p+150])
    o.append(f'>r{n}\n{r.translate(c)[::-1] if n%2 else r}\n')
open('reads.fa','w').write(''.join(o))
P
A=(-s ref.fa -p reads.fa -k 25 -r 0.1 -t 0.4 -d 0.075 -o 0.3 -m Containment -@ 4)
strip() { sed -E 's/\tt:f:[0-9.eE+-]+//' | md5sum | cut -c1-8; }
echo "base $("$BASE" "${A[@]}" 2>/dev/null | strip)  new $("$NEW" "${A[@]}" 2>/dev/null | strip)  reserve $(SHMAP_RESERVE_MB=2048 "$NEW" "${A[@]}" 2>/dev/null | strip)"
for i in 1 2 3; do
  /usr/bin/time -f "base %e s" "$BASE" "${A[@]}" >/dev/null 2> t; tail -1 t
  /usr/bin/time -f "new %e s" "$NEW" "${A[@]}" >/dev/null 2> t; tail -1 t
  SHMAP_RESERVE_MB=2048 /usr/bin/time -f "new+reserve %e s" "$NEW" "${A[@]}" >/dev/null 2> t; tail -1 t
done
