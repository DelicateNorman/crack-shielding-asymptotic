"""Numerical check independent of the energy comparison and local constant.
Direct 11-prevertex SC solve with log gaps; no load norm enters this file.
"""
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import root
assert __debug__
g0=np.array([1,8.516081535897627,3.917158973666764,392.4394967144879,
             113.06757860244585,576.088620722097])
K0=16.84418021662405
b0=np.array([-2,-1,2,-3,-1,-2,1])*.25
b=np.array([-2,-1,2,-2,2,-3,-1,-2,2,-2,1])*.25
def solve(d,N):
    m=(1-d/2)*np.sqrt(2)
    h=d/np.sqrt(2)
    L=[1,m,h,h,m,2*np.pi,m,h,h,m]
    nodes,weights=roots_legendre(N)
    u=(1+nodes)/2
    v=1-u
    x,y=u**4,v**4
    den=x+y
    s,t=x/den,y/den
    ds=2*weights*u**3*v**3/den**2
    def lengths(log):
        g=np.r_[1,np.exp(log[:-1])]
        vals=[]
        for k in range(10):
            # Sum distances from the nearer endpoint. Never subtract
            # the nearly equal prevertices of a collapsing cluster.
            pp=np.ones_like(s)
            for j,bj in enumerate(b):
                dist=g[j:k].sum()+g[k]*s if j<=k else g[k+1:j].sum()+g[k]*t
                pp*=dist**bj
            vals.append(np.log((pp@ds)*g[k]/L[k])+log[-1])
        return np.array(vals)
    init=[g0[1],3*d**(2/3),3*d**(2/3),g0[2],g0[3],
          g0[4],40*d*d,40*d*d,g0[5],K0]
    z=root(lengths,np.log(init),tol=1e-12)
    residual=max(abs(lengths(z.x)))
    assert residual<1e-11
    g=np.r_[1,np.exp(z.x[:-1])]
    dz=2*(np.log(K0)-z.x[-1])+np.log(np.cumsum(g0))@b0[1:]-np.log(np.cumsum(g))@b[1:]
    return (2/np.pi)*dz/d**(4/3),residual
if __name__=='__main__':
    const=.03988467584879567463
    print('d, normalized loss, deviation/d^(4/3), side residual, quadrature shift')
    for j in [3,4,5,6,7,8,9]:
        d=2.**(-j)
        z,r=solve(d,256)
        y,s=solve(d,384)
        print(d,y,(y-const)/d**(4/3),max(r,s),abs(z-y))
        assert abs(z-y)<1e-7
    assert abs(y-const)<1e-4 and abs(y-const/2)>.01
    print("PASS")
