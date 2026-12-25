from lib import *
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
bad=0
for a in [1,2,3,4,9]:
  for U in range(a+1,a+5):
    for r in [1,2,3,4,5]:
      P=runP(U,a,a,r); h,g,h2,t0=tvals(P)
      for k in range(3):
        t=t0+k*h
        if t<3: continue
        d=run_data(P,t); y=d['y']; one=QF(y.D,1,0)
        f1 = d['det']==y*y*(U*U-a*U-1)+y*(2*U-a)+one
        f2 = d['det'].norm()==F((U*U-a*U-1)*t+2*U-a,h)**2
        if not(f1 and f2): bad+=1; print('FAIL',a,U,r,t)
        if d['det'].norm()==1:
            # exponent: det = eps^e ?
            e=0; x=d['det']; eps=d['eps']
            while not (x==one) and e<6:
                x=x/eps; e+=1
            print('unimodular',(U,a,r),'t',t,'det=eps^',e if x==one else '?')
print('bad',bad)
