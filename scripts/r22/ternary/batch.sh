#!/bin/bash
cd "$(dirname "$0")"
for sh in "13 1 5" "14 1 5" "15 1 5" "16 1 5" "18 1 7" "19 1 7" "24 1 10" "25 1 10" "13 2 5" "16 2 8"; do
  for D in $(python3 -c "
import sys; sys.path.insert(0,'../r21/ternary')
from members import members
P,Q,Q1,out=members(tuple(map(int,'$sh'.split())),10**6,3,amin=2000)
print(' '.join(str(d) for a,d in out))"); do
    echo "== shape $sh D $D"; python3 sb.py $D $sh
    timeout 600 python3 cfg.py $D $sh > cfg_$D.log 2>&1; grep -c split cfg_$D.log; grep "split False" cfg_$D.log | head -3
    python3 pairs.py cfg_$D.pkl 2>&1 | grep -v "^PARI" | tail -6
  done
done
echo DONE
