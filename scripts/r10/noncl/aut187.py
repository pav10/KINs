import sys; sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl"))
import itertools
src=open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl/autcheck.py")).read().split('for A, X in')[0]
exec(src)
A=[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]
for X in ([[11, -3, 10, -12], [8, 9, -2, -26], [15, 0, -8, -9], [5, -5, 3, -12]],):
    G=auts(A,X); print(len(G), [sum(g[i][i] for i in range(4)) for g in G])
