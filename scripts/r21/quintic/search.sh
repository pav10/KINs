#!/bin/bash
# search.sh m : try t in window (from the middle), each with timeout
m=$1; v=$(python3 -c "
a,b=0,1
for _ in range($m): a,b=b,a+b
print(a)")
lo=$(( (43*v+99)/100 )); hi=$(( 55*v/100 )); mid=$(( (lo+hi)/2 ))
for d in $(seq 0 40); do for t in $((mid+d)) $((mid-d)); do
  out=$(timeout ${2:-60} python3 cert21.py $m $t 2>/dev/null | tail -1)
  echo "t=$t $out"
  if echo "$out" | grep -q "CERTIFICATE.*True"; then exit 0; fi
done; done
