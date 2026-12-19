"""PC-90397. Full-side regularization independent of the half-side integrator.
Initial values: Denis Titov, #3654, 68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93.
Python 3.12, python-flint 0.9.0. All root and guard tests on intervals.
"""
from flint import arb as A, acb as C, arb_mat, ctx
ctx.prec=190
assert __debug__
pi=A.pi()
rt=A(2).sqrt()
powers=[-2,-1,2,-3,-1,-2,1]
goals=[1,rt,rt,2*pi,rt,rt]
g=list(map(A,["1","8.516081535897627","3.917158973666764","392.4394967144879",
              "113.06757860244585","576.088620722097","16.84418021662405"]))

def quad(k,der=0,low=0,high=1,flux=False):
    # x = u^4 / (u^4+(1-u)^4). Remove both endpoint powers.
    vals=[]
    for i,power in enumerate(powers):
        L,R=(i,k) if i<=k else (k+1,i)
        vals.append((i,A(power)/4,sum(g[L:R],A(0)),g[der]*int(L<=der<R)))
    def fun(u,analytic):
        v=1-u
        U,V=u**4,v**4
        D=U+V
        P=C(g[6])
        W=C(int(k==der))
        for i,b,base,ds in vals:
            if i in (k,k+1):
                B=C(g[k])
                dB=C(g[k]*int(k==der))
            else:
                y=(U if i<k else V)*g[k]
                B=base*D+y
                dB=ds*D+y*int(k==der)
            P*=B.pow(b,analytic=analytic)
            if der:
                W+=b*dB/B
            if i==0: tD=B
        root=D.sqrt(analytic=analytic)
        if flux:
            assert k>0
            return 4*g[k]*u**(3-powers[k])*v**(3-powers[k+1])/(root*D*rt*pi*pi*tD*tD*P)
        return 4*g[k]*u**(3+powers[k])*v**(3+powers[k+1])*P/root*(W if der else 1)
    z=C.integral(fun,low,high,rel_tol=1e-42,abs_tol=1e-42)
    assert z.is_finite() and 0 in z.imag
    return z.real

for step in range(2):
    lengths=[quad(k)/goals[k] for k in range(6)]
    J=arb_mat([[quad(k,j)/goals[k] for j in range(1,6)]+[lengths[k]] for k in range(6)])
    inv=J.inv()
    err=max(abs(y-1).upper() for y in lengths)
    norm=max(sum(abs(inv[i,j]) for j in range(6)).upper() for i in range(6))
    print(step,'residual',err,'inverse norm',norm,flush=True)
    assert err<A('1e-13') and norm<24
    if step==0:
        dz=inv*arb_mat([[1-y] for y in lengths])
        g=[A(1)]+[(g[j+1]*(1+dz[j,0])).mid() for j in range(6)]
R=A('1e-25')
assert norm*(err+32*R**2)<R
print('relative cube',R)
for x in g:print('center',x)
def expand(x,p=25):
    return x*A(1,(1-R)**(-p)-1)
B=4*g[6]**2
for i,p in enumerate(powers[1:],1):
    B*=sum(g[:i])**(A(p)/4)
B=expand(B,5)
q=A(-3).exp()
tail=2*q**39/(1-q)
ref=sum(q**n/(n*(1-q**n)) for n in range(1,39,2))+A(0,tail)
D=2/pi*(B/16).log()-16/pi*ref
print('D(P)',D,'B(P)',pi/2*D,flush=True)
assert A('.0908092928')<D<A('.0908092930')
for k,f,l,m,cut in [(1,'0.5',5,'0.05','.07'),(2,'0.2',4,'0.01','.01')]:
    def coords(side,x):
        u=1/(1+((1-A(x))/A(x)).sqrt().sqrt())
        return (0,u) if side in (2,5) else (1-u,1)
    a,b=coords(k,f),coords(l,m)
    width=expand(quad(k,0,*a)/rt)
    longer=expand(quad(l,0,*b)/rt)
    left=expand(quad(k,0,*a,flux=True))
    right=expand(quad(l,flux=True))
    print(k,l,'widths',width,longer,'mass',left,right)
    assert 0<width<longer and left>A(cut)>right
    assert not (right>A(cut)>left)
print('PASS')
