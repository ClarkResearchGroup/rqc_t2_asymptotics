import json, mpmath as mp
from fractions import Fraction
mp.mp.dps=60
c=json.load(open('results/museries/coeffs.json'))['coeffs']
C=[mp.mpf(Fraction(c[f'c{k}']).numerator)/Fraction(c[f'c{k}']).denominator for k in range(17)]
def pade_poles(L,M,co=C):
    P,Q=mp.pade(co[:L+M+1],L,M)
    r=mp.polyroots(Q[::-1],maxsteps=500,extraprec=200)
    # residues of f at roots
    out=[]
    for z in r:
        num=mp.polyval(P[::-1],z); dq=mp.polyval([ (i)*Q[i] for i in range(len(Q))][1:][::-1],z)
        out.append((z,num/dq))
    return sorted(out,key=lambda t:abs(t[0]))
for (L,M) in [(8,8),(7,9),(9,7),(7,8),(8,7),(6,10),(10,6)]:
    print(L,M)
    for z,res in pade_poles(L,M)[:8]:
        print('   ',mp.nstr(z,8),' res',mp.nstr(res,5))
