import json, sys
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts", "r11", "edges"))
from s1model import S1
from edgemodel import run as run2
R1={}
for l in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data/complete_S.jsonl")):
    r=json.loads(l); R1[r['D']]=r['S']
for f in ['r1_s3.jsonl','r1_s4.jsonl']:
    for l in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r11", f)):
        r=json.loads(l); R1[r['D']]=r['S']
S2={}
for f in ['em100.jsonl','s4_scan.jsonl','s4b_scan.jsonl','s3_scan.jsonl']:
    for l in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r11", f)):
        r=json.loads(l); S2[r['D']]=(r['s'],r['S2'])
bad=0; n=0; cnt={}
for D in sorted(R1):
    if D not in S2:
        r,_=run2(D); S2[D]=(r['s'],r['S2'])
    s,s2=S2[D]
    if s not in (3,4): continue
    m=S1(D); s1=(m.run4() if s==4 else m.run3())[0]
    S=max(2,s2,s1); n+=1
    ok = S==R1[D]; bad+= not ok
    cnt[(s,s2,s1,R1[D])]=cnt.get((s,s2,s1,R1[D]),0)+1
    if not ok or s1>s2: print(D,'s',s,'S2',s2,'S1*',s1,'R1',R1[D],'OK' if ok else 'MISMATCH')
print('fields',n,'mismatches',bad)
for k in sorted(cnt): print(k,cnt[k])
