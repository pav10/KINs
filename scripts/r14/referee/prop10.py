from qa import *
def F(n):
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
bad=[]
for r in range(1,150):
    P=[2]+[1]*(2*r+1)+[2]; n=len(P); h=cont(P)
    assert h==F(2*r+6)
    t=h-3
    assert t0_of(P)==t%h
    K,(h,g,_,h2)=field_of(P,t)
    if K.n0!=F(2*r+4)-1: bad.append(('n0',r))
    Dr=K.Dy
    if Dr!=(F(2*r+6)-3)**2+4*F(2*r+4)-4: bad.append(('D',r))
    # (b)
    todd = t%2==1
    if todd != (r%3==0): bad.append(('par',r))
    if r%3: 
        if Dr%32: bad.append(('32',r))
    if r%12==3 and Dr%9: bad.append(('9',r))
    if r%12 in (0,6,9) and (Dr%2==0 or Dr%9==0): bad.append(('odd9',r))
    # (c)
    B=betas(K,P,n+3)
    for j in range(1,r+2):
        Nn=K.norm(B[2*j-1]); d=abs(r+2-2*j)
        if Nn!=F(2*j+1)*F(2*r+5-2*j)-1 or Nn!=F(r+3)**2+F(d)**2-1: bad.append(('Nal',r,j))
    if K.norm(K.add((1,0),(0,1)))!=F(2*r+5)-1: bad.append(('N1y',r))
    if K.norm(B[n])!=1: bad.append('eps')
    # exactly one mirror pair with square norm among vertices
    sq=[j for j in range(1,r+2) if is_rat_square(K.norm(B[2*j-1]))]
    exp = ([ (r+1)//2, (r+3)//2 ] if r%2 else [r//2, r//2+2])
    if sorted(sq)!=sorted([j for j in exp if 1<=j<=r+1]): bad.append(('sq',r,sq))
print("bad:",bad[:20], len(bad))
