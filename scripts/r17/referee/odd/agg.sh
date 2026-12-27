for P in "[3,3]" "[1,2,2,1]" "[4,1,1,4]" "[2,1,2,2,1,2]" "[10,4,4,10]" "[5,4,5,5,4,5]"; do
 timeout 400 python3 thmA2.py "$P" $(seq 1 120) > "out_$(echo $P|tr -d '[], ')".jsonl 2>&1
done
