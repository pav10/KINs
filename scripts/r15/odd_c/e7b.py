# c>1 unimodular frame lattices (J=1): search shapes, certify classes with repo exact_sq_classes.
import sys, json, time; sys.path.insert(0,'.')
from olib import *
from math import isqrt
import cypari2; pari=cypari2.Pari()
def sqf(D): 
    return bool(pari.issquarefree(D))
out=open(sys.argv[1],'w'); RMAX=int(sys.argv[2]); RMIN=int(sys.argv[3]); found=0
for (b,c) in [(2,2),(1,4),(3,2),(2,3),(4,2),(1,6),(5,2),(2,4),(1,8),(6,2),(3,3),(2,5),(7,2),(2,6),(4,3)]:
    a=b*c*c
    Ss=[(i,isqrt(1+i*(b*c-i))) for i in range(1,b*c) if isqrt(1+i*(b*c-i))**2==1+i*(b*c-i)]
    if not Ss: continue
    for r in range(RMIN,RMAX+1):
      for U in range(a+1,a+15):
        P=[U,b]+[a,b]*r+[U]
        h,g,h2,t0=tvals_any(P)
        dU=U*U-a*U-c*c
        if (h-2*U+a)%dU: continue
        t=(h-2*U+a)//dU
        if t<=U or (t-t0)%h: continue
        D,y,n0,beta=sail(P,t)
        if t%2==0 and D%4==1: continue
        if D>10**70 or not sqf(D): continue
        i,m=Ss[0]
        X=[[c*i,c*m],[c*m,c*(b*c-i)]]
        G=frame_gram(beta,1,X)
        d=det2(G); assert d.norm()==1 and d.is_tot_pos()
        eps=beta(len(P))
        t1=time.time(); cl,pe=classes(D,G)
        rec=dict(b=b,c=c,a=a,U=U,r=r,s=2*r+4,t=t,D=str(D),X=X,det_is_eps=(d==eps),classes=len(cl),per_edge=pe,sec=round(time.time()-t1,1))
        print(rec); sys.stdout.flush(); out.write(json.dumps(rec)+"\n"); out.flush(); found+=1
print("found",found)
