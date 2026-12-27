from loc import dedekind_maximal
for r in range(8):
    n=r+8
    print('n mod 8 =',r, '2-maximal:',dedekind_maximal([1,n-2,n,-n],2), ' 3-max (n=r+9*?):',[dedekind_maximal([1,n2-2,n2,-n2],3) for n2 in (r, r+9) if n2>0])
