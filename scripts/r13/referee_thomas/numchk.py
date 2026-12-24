import mpmath as mp, itertools, math
mp.mp.dps=40
def roots(a):
    b=2*a+3; r=sorted(mp.polyroots([1,-(a+b),a*b,-1],maxsteps=200,extraprec=200),key=lambda z:z.real); return [z.real for z in r]
def emb(a,r,c,m,n): return c+m*(a-r)+n*r*(r-a)
for a in range(3,41):
    b=2*a+3; r1,r2,r3=roots(a)
    assert 0<r1<mp.mpf(1)/(a*b-1) and a-mp.mpf(1)/a**2<r2<a and r3>b
    if a>=5:
        assert r2-r1>a-mp.mpf(1)/8
        # N1
        smax=(a+0.5+1.25/a)/(r2-r1); s_exact=(mp.sqrt(1+r2*(a-1))+mp.sqrt(1+r1*(a-1)))/(r2-r1)
        cmax=mp.sqrt(1+r1*(a-1))+r1*s_exact
        assert smax<1.18 and s_exact**2<1.40 and cmax**2<1.15
        # N3
        mu0=4*a-1; s3=(mp.sqrt(r1*mu0)+mp.sqrt(r2*mu0))/(r2-r1); c3=mp.sqrt(r1*mu0)+r1*s3
        assert s3<2.2 and c3**2<0.34,(a,s3,c3**2)
        # X4 thresholds
        assert r2-1/r2>a-1 and r2-2>a-3
        if a<=7: print(a,'r1,r2,r3=',mp.nstr(r1,8),mp.nstr(r2,10),mp.nstr(r3,10),' s^2<',mp.nstr(s_exact**2,5),'c^2<',mp.nstr(cmax**2,5),' N3: s<',mp.nstr(s3,5),'c^2<',mp.nstr(c3**2,5))
    else:
        s_exact=(mp.sqrt(1+r2*(a-1))+mp.sqrt(1+r1*(a-1)))/(r2-r1); cmax=mp.sqrt(1+r1*(a-1))+r1*s_exact
        mu0=4*a-1; s3=(mp.sqrt(r1*mu0)+mp.sqrt(r2*mu0))/(r2-r1); c3=mp.sqrt(r1*mu0)+r1*s3
        print(a,'(below threshold) s^2<',mp.nstr(s_exact**2,5),'c^2<',mp.nstr(cmax**2,5),' N3: s<',mp.nstr(s3,5),'c^2<',mp.nstr(c3**2,5), 'r2-1/r2-(a-1)=',mp.nstr(r2-1/r2-(a-1),5))
print('root/N1/N3 inequalities OK for 5<=a<=40')
# brute force F4 + X8 on elements of O^+ : box
def tp(a,rs,c,m,n): return all(emb(a,r,c,m,n)>0 for r in rs)
for a in (3,4,5,6,7):
    b=2*a+3; rs=roots(a); bad=0; cnt=0
    minT_cneg=None; minT_c2=None
    # elements with T=ac+m <= Tmax: need to enumerate c,m,n. Use c in [-3,6], m s.t. T<=Tmax, n range by positivity at r2,r3
    Tmax=4*a*a+6*a
    for c in range(-3,8):
        for m in range(-a*c-2, Tmax-a*c+1):
            T=a*c+m
            # n range: positivity at r3: c+m(a-r3)+n r3(r3-a)>0 -> n> ... ; at r2: theta2<0: n< (c+m phi2)/|theta2|
            th3=rs[2]*(rs[2]-a); th2=rs[1]*(rs[1]-a)
            lo=math.floor(-(c+m*(a-rs[2]))/th3)-1; hi=math.ceil((c+m*(a-rs[1]))/(-th2))+1
            for n in range(lo,hi+1):
                if tp(a,rs,c,m,n):
                    cnt+=1
                    assert T>=a
                    assert c+m>=1 and (a*b-1)*c+m>=1 and (a-1)*c+n>=1
                    if c<=-1: minT_cneg=min(T,minT_cneg or T); assert T>=2*a*a+2*a
                    if c<=-2: minT_c2=min(T,minT_c2 or T); assert T>=4*a*a+4*a-1
                    if c==0: assert n>=1 and m>=a*n or T>4*a-1, (a,c,m,n)
                    if c==0 and T<=4*a-1: assert n<=3
                    if 1<=c<=4 and m<=-1: bad+=1; print('X8 counterexample element',a,(c,m,n))
    print('a',a,'elements',cnt,'min T with c<=-1:',minT_cneg,'(claim >=',2*a*a+2*a,') c<=-2:',minT_c2,'(claim >=',4*a*a+4*a-1,') X8 bad',bad)
# X8 elementwise for larger a: (P,-j,r), 1<=j, P<=4 (any j up to 50)
for a in range(4,60):
    rs=roots(a)
    for P in range(1,5):
        for j in range(1,60):
            # r must satisfy positivity; scan r in wide range
            for r in range(-200,200):
                if tp(a,rs,P,-j,r): print('X8 fail',a,P,j,r)
print('X8 elementwise scan done')
# list check: elements with c=1 and T<=2a-1 are exactly the targets + e_{a+3}? and c=0,T<=2a-1: (0,m,1), a<=m<=2a-1
for a in (3,4,5,6,7,8):
    rs=roots(a); b=2*a+3
    S=set(); Z=set()
    for m in range(-1,a):
        for n in range(-5,3*a+10):
            if tp(a,rs,1,m,n): S.add((m,n))
    lst={(0,n) for n in range(0,a+3)}|{(m,n) for m in range(1,a) for n in range(1,a+4)}
    print('a',a,'c=1,T<=2a-1 elements minus list:',sorted(S-lst),' list minus tp:',sorted(lst-S))
