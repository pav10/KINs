import cypari2,math,sys
pari=cypari2.Pari()
out=[]
for D in range(100,460):
    if not pari.issquarefree(D) or D%4 in (0,1): continue
    b=pari.bnfinit(pari('y^2-%d'%D),1); R=float(b.bnf_get_reg()); h=int(b.bnf_get_no())
    e=pari.lift(b.bnf_get_fu()[0])  # a + b y
    a=pari.polcoef(e,0); c=pari.polcoef(e,1)
    if a<0: a,c=-a,-c
    if a*a-D*c*c==-1 or a+c*math.sqrt(D)<0 or a-c*math.sqrt(D)<0:
        # eta = eps^2 (or make totally positive)
        a,c=a*a+D*c*c,2*a*c
        if a<0: a,c=-a,-c
    if c<0: c=-c
    out.append((R/math.sqrt(D),D,h,round(R,2),int(a),int(c)))
out.sort()
for o in out[:6]+out[-6:]: print(o)
