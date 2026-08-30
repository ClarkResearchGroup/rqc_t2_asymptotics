"""Symbolic check of Fable sec.3's conjugacy table + the identity lam*M = 4c^2."""
import sympy as sp

q, s, x, v, w, z, lam, mu = sp.symbols('q s x v w z lambda mu', positive=True)
Q = q**2 + 1
lam_inf = sp.Rational(2,1)/Q          # 2/(q^2+1)
M       = 2*q**2/Q                    # Lambda_+
c       = q/Q
print('lam_inf =', lam_inf, '  Lambda_+ =', M, '  c =', c)
print('lam_inf*Lambda_+ - 4c^2 =', sp.simplify(lam_inf*M - 4*c**2))

# --- row 3: GW offspring gf -------------------------------------------------
f = lam_inf*s + (1-lam_inf)*s**2
print('\nf(s) =', sp.simplify(sp.expand(f)),
      '  == (2s+(q^2-1)s^2)/(q^2+1)?',
      sp.simplify(f - (2*s+(q**2-1)*s**2)/Q) == 0)
# z = (1-lam)s + lam/2 ; check  z(f(s)) = z(s)^2 + c^2
Z  = (1-lam_inf)*s + lam_inf/2
Zf = (1-lam_inf)*f + lam_inf/2
print('row3 conjugacy residual:', sp.simplify(sp.expand(Zf - (Z**2 + c**2))))
print('  s=1 |-> z =', sp.simplify(Z.subs(s,1)), ' vs Lambda_+/2 =', sp.simplify(M/2))

# --- row 2: mixed support mean map -----------------------------------------
xp = (2*x - x**2)*q**2/Q
W2  = q**2*(1-x)/Q
W2p = q**2*(1-xp)/Q
print('row2 conjugacy residual:', sp.simplify(sp.expand(W2p - (W2**2 + c**2))))

# --- row 1: same-sign mean map F(v)=(v^2+q^2)/(q^2+1) ----------------------
F  = (v**2 + q**2)/Q
W1 = v/Q
W1p= F/Q
print('row1 (ours, F=(v^2+q^2)/Q, w=v/Q) residual:', sp.simplify(sp.expand(W1p - (W1**2 + c**2))))
# Fable's stated row1: phi(x)=2cx(1-x)+r with w = c(1-2x): what r does that need?
r = sp.symbols('r')
ph = 2*c*x*(1-x) + r
Wa, Wb = c*(1-2*x), c*(1-2*ph)
sol = sp.solve(sp.Eq(sp.expand(Wb), sp.expand(Wa**2 + c**2)), r)
print("Fable row1 needs r =", sol)

# --- fixed points of w^2+c^2 ------------------------------------------------
fp = sp.solve(sp.Eq(w**2 + c**2, w), w)
print('\nfixed points:', [sp.simplify(t) for t in fp],
      ' multipliers:', [sp.simplify(2*t) for t in fp])

# --- is lam*M = 4c^2 informative? -------------------------------------------
# GENERIC quadratic g(w)=w^2+k, fixed pts w_pm, multipliers 2w_pm.
k = sp.symbols('k')
wp, wm = sp.solve(sp.Eq(w**2+k, w), w)
print('generic w^2+k: product of multipliers 4 w+ w- =', sp.simplify(4*wp*wm), '= 4k always')
