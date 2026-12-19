import json,glob
M={}
for fn in ('m3_400.jsonl','m3_20k.jsonl','m3_200k.jsonl'):
    for l in open(fn): r=json.loads(l); M[r['D']]=r['S_model']
R1={}
for l in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data/complete_S.jsonl")):
    r=json.loads(l)
    if r.get('s')==2: R1[r['D']]=r['S']
for fn in glob.glob('r1_*.jsonl'):
    for l in open(fn): r=json.loads(l); R1[r['D']]=r['S']
bad=[D for D in R1 if M.get(D)!=R1[D]]
from collections import Counter
print('R1-certified s=2 fields:',len(R1),'agree:',len(R1)-len(bad),'bad:',bad, Counter(R1.values()))
