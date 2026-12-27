import sys,json
sys.set_int_max_str_digits(0)
from pellsolve import solve
k0,w,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
shapes=[(4,4,1),(6,6,1),(8,8,1),(9,9,1),(10,10,1),(8,2,2),(12,3,2),(16,4,2),(18,2,3),(27,3,3)]
jobs=[]
for r in (1,2):
  for sh in shapes:
    a=sh[0]
    for V in range(a+1,a+13):
      for W in [[]]+[[x,x] for x in range(1,11)]:
        jobs.append((sh,r,V,W))
f=open(out,'a')
for idx,(sh,r,V,W) in enumerate(jobs):
    if idx%w!=k0: continue
    a,b,c=sh
    L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
    try:
        sols=solve(P,a,c,maxsol=4,iters=6)
    except Exception as e:
        continue
    sols=[(k,t,j) for (k,t,j) in sols if len(str(t))<=30]
    for k,t,j in sols:
        f.write(json.dumps(dict(a=a,b=b,c=c,r=r,V=V,W=W,P=P,k=k,t=t,j=j))+'\n'); f.flush()
