import sys,json,time
sys.set_int_max_str_digits(0)
from pellsolve import solve, Fcoef
k0,w,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
shapes=[(4,4,1),(6,6,1),(8,8,1),(9,9,1),(8,2,2),(12,3,2),(16,4,2),(10,10,1)]
jobs=[(sh,1,V,[]) for sh in shapes for V in range(sh[0]+1,sh[0]+41)]
jobs+=[(sh,1,V,[x,x]) for sh in shapes[:5] for V in range(sh[0]+1,sh[0]+9) for x in range(1,7)]
f=open(out,'a')
for idx,(sh,r,V,W) in enumerate(jobs):
    if idx%w!=k0: continue
    a,b,c=sh
    L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
    h,t0,al,be,ga=Fcoef(P,a,c)
    if 4*al>10**11: continue
    try: sols=solve(P,a,c,maxsol=6,iters=10)
    except Exception as e: continue
    for k,t,j in sols:
        if len(str(t))<=40:
            f.write(json.dumps(dict(a=a,b=b,c=c,r=r,V=V,W=W,P=P,k=k,t=t,j=j))+'\n'); f.flush()
