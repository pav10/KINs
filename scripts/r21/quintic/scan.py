import math
phi=(math.sqrt(5)-1)/2; lam=(1+math.sqrt(5))/2
best=[]
for a10 in range(1,40):
  al=a10/20
  for k10 in range(-80,0):
    ka=k10/20
    A=al; Bq=al*phi+ka; C=1+ka*phi
    d=Bq*Bq-4*A*C
    if d<=0: continue
    r1=(-Bq-math.sqrt(d))/(2*A); r2=(-Bq+math.sqrt(d))/(2*A)
    if r1<=0.05 or r2>=lam-0.05: continue
    Ql=(lam+phi)*(al*lam+ka)+1
    gap=min(r1,r2-r1,lam-r2)
    best.append((round(gap,3),al,ka,round(r1,3),round(r2,3),round(Ql,3)))
best.sort(reverse=True)
for b in best[:15]: print(b)
