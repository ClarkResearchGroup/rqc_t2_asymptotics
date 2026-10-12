from guess_var_lib import *
X=xser()
print([mp.nstr(x,6) for x in X])
for (L,M) in [(8,8),(7,9),(9,7),(6,10),(10,6),(7,8),(8,7)]:
    print(L,M)
    for z,res in poles(X,L,M)[:6]:
        q=1/z
        print('   x=',mp.nstr(z,7),' q=1/x=',mp.nstr(q,6),' |q|=',mp.nstr(abs(q),5),' arg(q)deg=',mp.nstr(mp.arg(q)*180/mp.pi,5),' res',mp.nstr(res,4))
