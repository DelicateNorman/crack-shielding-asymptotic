"""Rigorous leading coefficient. Run beside side.py with python-flint 0.9.0."""
from side import g,pi,rt,powers,expand,A
assert __debug__
lam=A(2)/3
I=(A(1)/4).gamma()*(A(3)/2).gamma()/(2*(A(7)/4).gamma())
a=(2/(3*rt*I))**lam
# Direct interval propagation on the verified relative cube.
gaps=[expand(v,1) for v in g]  # also widening fixed gap 0 is harmless
T=sum(gaps[:2])
C=gaps[6]
for j,e in enumerate(powers):
    if j!=2:
        C*=sum(gaps[min(2,j):max(2,j)])**(A(e)/4)
ampl=(3/(2*C))**lam/(pi*T)
kap=pi*(ampl*a)**2
print("I",I,"a",a,"C",C,"A",ampl)
print("K_D",kap,"K_B",kap*pi/2)
# Cross-check by cubing after cancellation of the mutual 3/2 factors.
M=gaps[6]**4
for j,e in enumerate(powers):
    if j!=2:
        M*=sum(gaps[min(2,j):max(2,j)])**e
assert (kap**3 * (4*pi**3*T**6*I**4*M)).contains(1)
assert not ((2*kap)**3 * (4*pi**3*T**6*I**4*M)).contains(1)
assert A('.03988467584879567463')<kap<A('.03988467584879567464')
assert A('.06265070231869337122')<kap*pi/2<A('.06265070231869337123')
assert abs(ampl-A('.269939377749006671258801'))<A('6e-25')
assert abs(kap-A('.0398846758487956746317365'))<A('7e-26')
print("PASS")
