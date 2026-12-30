"""PC-1431. Compute the exact one-parameter family and numerically locate the best member.
See cooling.tex for the proof. Only certify.py uses rigorous intervals.
Time is in units 1/g, rates in units g. Python 3.10+, NumPy and SciPy.
"""
from dataclasses import dataclass
from math import atan2, exp, sin, cos, sqrt, isfinite
import argparse
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import expm


@dataclass(frozen=True)
class Model:
    p: float
    gamma: float
    kappa: float
    T: float

    def __post_init__(self):
        if not (0 < self.p <= .5 and 0 < self.gamma <= .1 and self.kappa >= 0 and self.T>0
                and all(map(isfinite, (self.p,self.gamma,self.kappa,self.T)))):
            raise ValueError("Need 0<p<=1/2, 0<gamma<=0.1, kappa>=0, T>0, all finite.")

    @property
    def c(self):
        return (self.gamma-self.kappa)/2

    def hit(self,rate=1):
        d=self.c/2
        if d <= -rate:
            return float("inf")
        omega=sqrt((rate-d)*(rate+d))
        return atan2(omega,d)/omega

    def exchange(self):
        return [(min(self.T,self.hit()),0.)]

    def threshold_test(self):
        # Propagate A^2, AB, B^2 and 1-J = integral(2AB), all from a single
        # exponential. Avoid cancellation of the small gain at short deadlines.
        g,k=self.gamma,self.kappa
        M=np.array([[-g,-2,0,0],[1,-(g+k)/2,-1,0],[0,2,-k,0],[0,2,0,0]])
        gain=expm(min(self.T,self.hit())*M)[3,0]
        return (1-self.p)*k-(g-k)*self.p*gain

    def critical_rate(self):
        def f(x):
            return Model(self.p,self.gamma,x,self.T).threshold_test()
        return brentq(f,0.,self.gamma*self.p,xtol=5e-324, maxiter=1024)

    def angle(self,t,rate=2):
        d=self.c/2
        omega=sqrt(rate**2-d**2)
        a=cos(omega*t)-d*sin(omega*t)/omega
        b=rate*sin(omega*t)/omega
        return atan2(b,max(0.,a))

    def family(self,u):
        """Chronological physical pulses (duration, even strength).
        H = Y_odd + strength * Y_even, using sigma_y on each ordered parity block.
        The reflected pulse has the same cost and success.
        """
        if self.kappa>=self.gamma*self.p:
            if u==0:
                return self.exchange()
            raise ValueError("Use exchange above the low-rate branch.")
        u=float(u)
        tau=self.hit(2)
        if not 0<=u<=min(tau,self.T):
            raise ValueError("switch duration out of range")
        if u==0:
            return self.exchange()
        first=self.angle(u)
        def gap(t):
            return self.angle(t)-atan2(sin(first),cos(first)*exp(-self.c*t))
        v0=tau if u==tau or gap(tau)<=0 else brentq(gap,0.,tau,xtol=5e-324, maxiter=1024)
        v=min(v0,self.T-u)
        y=self.angle(v0)
        omega=sqrt(1-(self.c/2)**2)
        tail=atan2(omega*max(0.,cos(y)),sin(y)+self.c*cos(y)/2)/omega
        w=max(0.,min(tail,self.T-u-v))
        # Backwards controls w=+2,-2,0 correspond to physical strengths -1,+1,0.
        return [(duration,strength) for duration,strength in [(w,0.),(v,1.),(u,-1.)] if duration>0]

    def matrix(self,strength):
        # Use the signed odd transverse axis of M in the proof.
        m=(self.gamma+self.kappa)/2
        a=m-self.gamma*self.p
        b=self.c-self.gamma*self.p
        w=-2*strength
        return np.array([[-m,w,0,0,0],[-w,-m,0,-self.c,0],
                         [0,0,-m,2,0],[0,-self.c,-2,-m,0],[0,a,0,b,0.]])

    def score(self,pulses):
        # Adjoint coordinates [x_e,z_e,-x_o,z_o,offset] in reverse pulse order.
        y=np.array([0.,1.,0.,1.,0.])
        for time,strength in reversed(pulses):
            y=expm(time*self.matrix(strength))@y
        return (1+(1-self.p)*y[1]-self.p*y[3]+y[4])/2

    def slope(self,u):
        """Analytic derivative of P on the low-rate branch, Section 10."""
        if u==0:
            return 0.
        pulses=self.family(u)
        z=expm(u*self.matrix(-1))@np.array([0.,1.,0.,1.,0.])
        lam=np.array([0.,1-self.p,0.,-self.p,1.])
        for duration,h in pulses[:-1]:
            lam=lam@expm(duration*self.matrix(h))
        return 2*(lam[0]*z[1]-lam[1]*z[0])

    def optimum(self,grid=96):
        """Floating-point illustration. Grid bracketing does not certify maximization."""
        if not isinstance(grid,int) or grid<2:
            raise ValueError("Need an integer grid of at least 2 intervals.")
        if self.kappa>=self.gamma*self.p or self.threshold_test()>=0:
            q=self.exchange()
            return self.score(q),q
        stop=min(self.hit(2),self.T)
        def score(u):return self.score(self.family(u))
        nodes=np.linspace(0,stop,grid+1)
        vals=np.array([score(u) for u in nodes])
        # Locate descending zero crossings. Keep the best grid point even
        # when two stationary points share a cell or rounding masks a sign.
        slopes=[self.slope(x) for x in nodes]
        roots=[]
        for i in range(grid):
            if slopes[i]>0>=slopes[i+1]:
                roots.append(brentq(self.slope,nodes[i],nodes[i+1],xtol=1e-15))
        best=max(roots+[nodes[np.argmax(vals)]],key=score)
        return score(best),self.family(best)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name,value in [('p',1/3),('gamma',.1),('kappa',.01),('T',1.)]:
        parser.add_argument('--'+name,type=float,default=value)
    parser.add_argument("--grid", type=int,default=96,help="Number of scalar grid intervals (>=2)")
    args=vars(parser.parse_args())
    grid=args.pop("grid")
    m=Model(**args)
    print("Threshold",m.critical_rate())
    print("Exchange",m.score(m.exchange()))
    v,pulses=m.optimum(grid)
    print("Numerical optimum",v)
    if m.kappa<m.gamma*m.p and m.threshold_test()<0:
        print("Grid error bound in exact arithmetic (excludes rounding)",
              7.5*(min(m.hit(2),m.T)/grid)**2)
    print("Read time",sum(t for t,s in pulses))
    print("Forward pulses (duration, even-block Y strength)",pulses)

