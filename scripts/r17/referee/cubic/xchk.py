# cross-check of the LLL enumeration at m=29 (k=13 indec, k=14 dec) by direct plane scan (layer z=0 only is possible),
# and (M) via PARI nfdisc for m=29
import mpmath as mp, cypari2, math
mp.mp.dps=80; pari=cypari2.Pari()
F={-1:1,0:0}
for k in range(1,200): F[k]=F[k-1]+F[k-2]
m=29; v,u=F[m],F[m-1]; n=v*(v-u)
rts=sorted(mp.re(r) for r in mp.polyroots([n,-2*n,1,n],maxsteps=500,extraprec=300))
for k in (12,13,14):
    p=[F[2*k-1]+F[2*k]*r for r in rts]
    # J cap plane = Z + Z psi ; layers: phi bound
    c=[rts[2]-rts[1],rts[0]-rts[2],rts[1]-rts[0]]; V=abs(c[0]*c[1]*c[2])
    zb=(rts[2]-rts[0])*sum(p)/(v*V); 
    cnt=0; d=rts[2]-rts[0]
    for y in range(int(-p[0]/d)-2,int(p[2]/d)+3):
        xl=max(-y*r for r in rts); xh=min(p[j]-y*rts[j] for j in range(3))
        for x in range(int(mp.floor(xl))-1,int(mp.ceil(xh))+2):
            if all(x+y*rts[j]>mp.mpf(10)**-50 and p[j]-x-y*rts[j]>mp.mpf(10)**-50 for j in range(3)): cnt+=1
    print('k',k,'layer bound |z| <',mp.nstr(zb,5),' interior plane points',cnt)
h=pari(f'y^3+({n-1})*y^2+({n})*y-({n})'); D=pari.poldisc(h)
print('nfdisc == disc h:', pari.nfdisc(h)==D)
