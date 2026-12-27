import sys, json, time; sys.path.insert(0,'.')
from olib import *
from math import isqrt
import cypari2; pari=cypari2.Pari()
out=open(sys.argv[1],'w'); RS=[int(x) for x in sys.argv[2].split(',')]
shapes=[(b,c) for c in range(2,9) for b in range(1,9) if b*c<=16]
for r in RS:
  done=False
  for (b,c) in shapes:
    a=b*c*c
    Ss=[(i,isqrt(1+i*(b*c-i))) for i in range(1,b*c) if isqrt(1+i*(b*c-i))**2==1+i*(b*c-i)]
    if not Ss: continue
    for U in range(a+1,a+40):
        P=[U,b]+[a,b]*r+[U]
        h,g,h2,t0=tvals_any(P)
        dU=U*U-a*U-c*c
        if (h-2*U+a)%dU: continue
        t=(h-2*U+a)//dU
        if t<=U or (t-t0)%h: continue
        D,y,n0,beta=sail(P,t)
        if t%2==0 and D%4==1: continue
        if D>10**80 or not pari.issquarefree(D): continue
        for (i,m) in Ss:
            X=[[c*i,c*m],[c*m,c*(b*c-i)]]
            G=frame_gram(beta,1,X)
            cl,pe=classes(D,G)
            rec=dict(b=b,c=c,a=a,U=U,r=r,s=2*r+4,t=t,D=str(D),X=X,classes=len(cl),per_edge=pe)
            print({k:rec[k] for k in ('b','c','U','r','s','classes')},flush=True); out.write(json.dumps(rec)+"\n"); out.flush()
            if len(cl)==2*(2*r+4): done=True; break
        if done: break
    if done: break
