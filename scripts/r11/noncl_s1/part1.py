import sys, json
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from edge_nc import edges
def pstar(Q): return {1:12,2:12,3:6}.get(Q,3)
# joint table: per det-norm class n: cap on edge with Q (see report): 
def cap(Q,n):
    if Q==1: return {4:12,5:10,8:7}.get(n,6)   # n=8 (A3A1) only if 2 splits; otherwise <= 6 (A2A2, A3)
    if Q==2: return {1:12}.get(n,6)   # n=1: D4; else <=6 (A3; A3A1 needs n=2: excluded by valuation lemma)
    if Q==3: return {1:6}.get(n,4)
    return 3
def bounds(D):
    ed,s=edges(D)
    Qs=[int(abs(mu.norm())) for nu,mu,u in ed]; us=[u for _,_,u in ed]
    old=sum(min(u+1,{1:12,2:12,3:6,4:6,6:4}.get(Q,3)) for Q,u in zip(Qs,us))
    new=sum(min(u,pstar(Q)) for Q,u in zip(Qs,us))
    joint=max(sum(min(u,cap(Q,n)) for Q,u in zip(Qs,us)) for n in (1,4,5,8,9))
    return s,Qs,us,old,new,joint
if __name__=='__main__':
    worst=None
    for l in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data/r9/nc_S.jsonl")):
        r=json.loads(l); D=r['D']; s,Qs,us,old,new,joint=bounds(D)
        ok = r['S_nc']<=joint<=new<=old
        n1=Qs.count(1); n2=Qs.count(2); n3=Qs.count(3)
        print(D,'s',s,'S_nc',r['S_nc'],'old',old,'new',new,'joint',joint,'n123',n1,n2,n3,'3s+9n1+9n2+3n3',3*s+9*n1+9*n2+3*n3,'OK' if ok else 'VIOLATION', 'Q',Qs,'u',us)
