"""Symbolic check: v = q^2 (1 - h/N) is the EXACT mean-map coordinate."""
import sympy as sp

q, N, h, v = sp.symbols('q N h v', positive=True)
mu = 1/(q**2 + 1)

# E[h' | h] = (2 - 2mu) * E[# matching edges touching the support]
# E[# edges with BOTH endpoints outside] = C(N-h, 2)/(N-1)
edges_touch = N/2 - (N - h)*(N - h - 1)/(2*(N - 1))
Eh = (2 - 2*mu)*edges_touch
Eh = sp.simplify(Eh)
print('E[h\'|h] =', sp.factor(sp.simplify(Eh)))

# coordinate
hv = N*(1 - v/q**2)                      # h in terms of v
vprime = sp.simplify(q**2*(1 - Eh.subs(h, hv)/N))
vprime = sp.simplify(sp.expand(vprime))
print('F_N(v)   =', sp.simplify(vprime))

F = (v**2 + q**2)/(q**2 + 1)
diff = sp.simplify(vprime - F)
print('F_N - F  =', sp.factor(sp.simplify(diff)))
print('claim    =', sp.factor(v*(v - q**2)/((q**2 + 1)*(N - 1))))
print('EQUAL?   ', sp.simplify(diff - v*(v - q**2)/((q**2 + 1)*(N - 1))) == 0)

print()
print('fixed points of F_N:', sp.solve(sp.Eq(vprime, v), v))
d = sp.simplify(sp.diff(vprime, v))
print('F_N\'(q^2)      =', sp.simplify(d.subs(v, q**2)))
print('  m*(1+1/(2(N-1))) =',
      sp.simplify(2*q**2/(q**2+1)*(1 + 1/(2*(N-1)))))
print('F_N\'((N-1)/N)  =', sp.simplify(sp.factor(d.subs(v, (N-1)/N))))
