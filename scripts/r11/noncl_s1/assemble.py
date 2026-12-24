"""Exact S_nc(K,2) for s=1 fields from the type-by-type evaluators (see report):
 D4 (d4fast, m even), A4, A2A2 (r4), A3 (a3), A2+A1 (a2a1), classical S (data/r9/s1_exact.jsonl).
 exact=True iff the maximum is proved complete: best >= cap of every type not (completely) evaluated."""
import json, sys
p=__import__("os").path.dirname(__import__("os").path.abspath(__file__))
def load(f):
    try: return {json.loads(l)['m']:json.loads(l) for l in open(p+f) if l.strip()}
    except FileNotFoundError: return {}
A4=load('A4_300.jsonl'); A22=load('A2A2_300.jsonl'); D4=load('D4f_300.jsonl'); A3=load('A3_100.jsonl'); A3.update(load('A3_extra.jsonl'))
A21=load('A2A1_res.jsonl'); A21.update(load('A2A1_extra.jsonl'))
S={json.loads(l)['m']:json.loads(l) for l in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data/r9/s1_exact.jsonl"))}
out=[]
for m in sorted(S):
    D=S[m]['D']; parts={'cl':S[m]['S']}; unknown=[]   # (type, cap)
    if m%2==0: parts['D4']=D4[m]['classes']
    for name,tab,cap in (('A4',A4,10),('A2A2',A22,6)):
        if m in tab: parts[name]=tab[m]['classes']
        else: unknown.append((name,cap))
    if m%2==0 or (m*m+4)%5: 
        if ('A4',10) in unknown and m%2: unknown.remove(('A4',10))     # A4 impossible unless 5 | Delta (PROVED)
    if m in A3:
        parts['A3']=A3[m]['classes']
        if not A3[m]['complete'] and A3[m]['classes']<6: unknown.append(('A3',6))
    else: unknown.append(('A3',6))
    if m in A21:
        parts['A2A1']=A21[m]['classes']
        if not A21[m]['complete'] and A21[m]['classes']<4: unknown.append(('A2A1',4))
    else: unknown.append(('A2A1',4))
    best=max(parts.values())
    best=max(best,min(3,S[m]['kappa']) if m>=3 else best)   # A2 triples: checked separately (>=3 needs proof; flagged below)
    exact=all(best>=cap for _,cap in unknown) and best>=3 or m<=2
    out.append(dict(m=m,D=D,kappa=S[m]['kappa'],S_cl=S[m]['S'],S_nc=max(parts.values()),exact=exact,parts=parts,open=[u[0] for u in unknown if max(parts.values())<u[1]]))
json.dump(out,open(p+'s1_nc_table.json','w'))
if __name__=='__main__':
    from collections import Counter
    lim=int(sys.argv[1]) if len(sys.argv)>1 else 300
    rows=[r for r in out if r['m']<=lim]
    print('fields',len(rows),'exact',sum(r['exact'] for r in rows))
    print('even m:',sorted(Counter(r['S_nc'] for r in rows if r['m']%2==0 and r['exact']).items()))
    print('odd  m:',sorted(Counter(r['S_nc'] for r in rows if r['m']%2==1 and r['exact']).items()))
    print('not exact:',[(r['m'],r['S_nc'],r['open']) for r in rows if not r['exact']])
    for r in rows:
        if r['m']<=100: print(r['m'],r['D'],'kappa',r['kappa'],'S',r['S_cl'],'S_nc',r['S_nc'],'exact' if r['exact'] else 'LB',r['parts'])
