import sys, itertools, m8
u2,u3=map(int,sys.argv[1:3]); w=2+u2*u3; R=(u3+2)//2+1
for d in itertools.combinations_with_replacement(range(0,u3+1),3):
  for a in range(0,R+1):
    for b in range(0,R+1):
      for c in range(-R,R+1):
        Y=[[d[0],a,b],[a,d[1],c],[b,c,d[2]]]
        M=[[(1 if i==j else 0)+u2*Y[i][j] for j in range(3)] for i in range(3)]
        A=[[(w-1 if i==j else 0)-u2*Y[i][j] for j in range(3)] for i in range(3)]
        if not(m8.posdef(M) and m8.posdef(A)): continue
        if m8.det3(M)!=1 and m8.det3(A)!=1: continue
        VM=m8.n1(M); VA=m8.n1(A)
        if min(len(VM),len(VA))<2: continue
        pts=[sorted(set(m8.qf(Y,y) for y in VM)),sorted(set(Y[i][i] for i in range(3))),sorted(set(u3+(sum(t*t for t in z)-1)//u2 for z in VA))]
        print(Y,"detM",m8.det3(M),"detA",m8.det3(A),len(VM),len(VA),pts)
