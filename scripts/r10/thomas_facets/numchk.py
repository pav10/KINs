import sys, time
sys.path.insert(0,__import__("os").environ.get("SAILS_PATH", __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "..", "sails")))
from sails.compute import compute_field
def mul(x,y,a):
    b=2*a+3; p=[0]*5
    for i in range(3):
        for j in range(3): p[i+j]+=x[i]*y[j]
    for k in (4,3):
        c=p[k]; p[k]=0; p[k-1]+=c*(a+b); p[k-2]+=-a*b*c; p[k-3]+=c
    return p[:3]
def pw(x,n,a):
    r=[1,0,0]
    for _ in range(n): r=mul(r,x,a)
    return r
for a in map(int,sys.argv[1:]):
    t=time.time(); b=2*a+3
    res=compute_field([-1,a*b,-(a+b),1],tp_only=True); O=res.orthants[0]
    u=[a*b,-(a+b),1]; uinv=[0,1,0]; A=mul([a,-1,0],[a,-1,0],a); w=mul([0,1,0],A,a)
    ainv=mul([0,1,0],[b,-1,0],a); winv=mul(u,mul(ainv,ainv,a),a)
    T1=[[1,0,0],u,A]; T2=[[1,0,0],w,A]
    def norm_orbit(V):
        # canonical: translate so that each vertex goes to 1, return set of frozensets
        out=[]
        for v0 in V:
            # find unit e with e*v0 = 1 : search u^m w^n
            pass
        return None
    # search unit eps = u^m w^n with eps*T in sails facets
    facets=[(d,{tuple(int(c) for c in v) for v in verts}) for verts,d,vol in res.facet_rows(O)]
    found=[]
    for (d,S) in facets:
        hit=None
        for m in range(-6,7):
            for n in range(-6,7):
                e=mul(pw(u if m>=0 else uinv,abs(m),a), pw(w if n>=0 else winv,abs(n),a),a)
                for nm,T in (('T1',T1),('T2',T2)):
                    if {tuple(mul(e,v,a)) for v in T}==S: hit=(nm,m,n)
        found.append((d,hit))
    print('a',a,'#facets mod U+ (sails)',len(facets),found,'iota',len(O.indecomposables),'a(a+3)=',a*(a+3),'%.1fs'%(time.time()-t),flush=True)
