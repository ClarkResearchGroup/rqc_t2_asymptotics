import json
from fractions import Fraction as F
N=17
c=[F(v) for k,v in sorted(json.load(open('results/museries/coeffs.json'))['coeffs'].items(),key=lambda kv:int(kv[0][1:]))]
def mul(a,b,n):
    r=[F(0)]*n
    for i,x in enumerate(a):
        if x==0: continue
        for j,y in enumerate(b):
            if i+j<n: r[i+j]+=x*y
    return r
def inv(a):
    n=len(a); r=[F(0)]*n; r[0]=1/a[0]
    for k in range(1,n):
        r[k]=-sum(a[j]*r[k-j] for j in range(1,k+1))/a[0]
    return r
def sfrac(a):
    # a = a0/(1+x*h1), h1=k1/(1+x h2)...  returns k0=a0,k1,...
    out=[];h=list(a)
    while len(h)>=1:
        if h[0]==0: out.append(None);break
        out.append(h[0])
        if len(h)==1:break
        i=inv(h); t=[h[0]*v for v in i]; t[0]-=1
        h=t[1:]
    return out
def jfrac(a):
    # a=a0/(1-b0 x - c1 x^2/(1-b1 x - ...))
    out=[];h=list(a)
    while len(h)>=2:
        if h[0]==0: out.append(None);break
        a0=h[0]; i=inv(h); t=[a0*v for v in i]  # =1 - b x - x^2 g
        b=-t[1]; 
        if len(h)<3: out.append((a0,b));break
        g=[-v for v in t[2:]]
        out.append((a0 if not out else out[-1] and a0,b))
        h=g  # g = c1/(1-b1 x - ...), so next 'a0' is c1
    return out
def thiele(a):
    # f=a0+x/(g1), g1=g1_0 + x/(g2),...; returns list of [g_k(0)]
    out=[a[0]];h=list(a)
    h=h[1:] # (f-a0)/x
    while h:
        if h[0]==0: out.append(None);break
        out.append(1/h[0])  # g=1/h series; value at 0
        g=inv(h)
        # g = g0 + x*(next) ; next h = (g-g0)/x  -> need 1/(...)? g=g0+x/g2 => h2 = (g-g0)/x = 1/g2 series; so h=(g-g0)/x
        h=g[1:]
    return out
def transforms():
    one=[F(0)]*N
    T={}
    T['mu']=c
    T['1/mu']=inv(c)
    T['mu/(1-p)']=mul(c,inv([F(1),F(-1)]+[F(0)]*(N-2)),N)
    T['(1-mu)/p']=[-c[k+1] for k in range(N-1)]; T['(1-mu)/p'][0]=-c[1]  # (1-mu)/p = -(c1+c2 p+...) ; c0=1 cancels
    T['(1-mu)/p']=[-c[k+1] for k in range(N-1)]
    T['1-mu-p']=[F(0),F(0)]+[-c[k] for k in range(2,N)]
    T['(1-mu-p)/p^2']=[-c[k+2] for k in range(N-2)]
    T['(1-mu-p)/p^2 +? ']=None
    return {k:v for k,v in T.items() if v}
def show(name,L):
    print(name,[str(v) for v in L])
if __name__=='__main__':
    for nm,s in transforms().items():
        for sub,a in [('x=p',s),('x=p2 even',s[0::2]),('x=p2 odd',s[1::2])]:
            print('==',nm,sub,len(a))
            show(' S',sfrac(a)); show(' J',jfrac(a)); show(' T',thiele(a))
