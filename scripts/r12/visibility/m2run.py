import sys,json,time
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts", "r11", "edges"))
from edgemodel import run
out=sys.argv[1]
for D in map(int,sys.argv[2:]):
    t=time.time(); r,st=run(D, maximal=False)
    m2=0;mk=0;best=None;hist={}
    for k,c in st.items():
        a=sum(1 for x in k[2] if x>=2); b=sum(1 for x in k[1] if x>=2)
        hist[a]=hist.get(a,0)+c
        if a>m2: m2=a;best=dict(n=k[0],k=k[1],v=k[2],ssq=k[3])
        mk=max(mk,b)
    rec=dict(D=D,s=r['s'],S2=r['S2'],m2=m2,mk=mk,best=best,hist=hist,nlat=r['nlat'],Q=r['Q'],u=r['u'],sec=round(time.time()-t,1))
    open(out,'a').write(json.dumps(rec)+'\n')
    print(D,r['s'],'S2',r['S2'],'m2',m2,'mk',mk,hist,r['nlat'],rec['sec'],flush=True)
