"""Cross-check the PC-1431 stability, switching, and propagator calculations.
Run python -B audit.py. Uses SymPy and, only for the last part, NumPy and SciPy.
"""
from fractions import Fraction as Q
import sympy as s


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def identities():
    # Unit-sphere variables in a local meridian. Differentiate independently.
    th,ph,q,D,E,m,c,r,g,k,p,w,v=s.symbols("theta phi q D E m c r g k p w v",real=True)
    a,b=s.cos(ph),s.cos(th)
    A,B=s.sin(ph),s.sin(th)
    alpha,beta=m-g*p,c-g*p
    d=m+c*a*b
    R=alpha*a+beta*b
    term=(1-p)*a-p*b
    drift_t=v+c*a*B
    drift_p=w+c*b*A
    H=R-d*q+drift_t*D+drift_p*E
    def zero(x,what):
        check(s.trigsimp(s.expand(x))==0,what)
    Dt=m*D+B*(beta-c*a*q+c*A*E)
    Et=m*E+A*(alpha-c*b*q+c*B*D)
    zero(Dt-d*D+s.diff(H,th),"theta adjoint")
    zero(Et-d*E+s.diff(H,ph),"phi adjoint")
    clock=H.subs({q:term,D:s.diff(term,th),E:s.diff(term,ph),w:0,v:0})
    zero(clock.subs({m:(g+k)/2,c:(g-k)/2}),"equilibrium wait")
    Z=b*q-B*D
    zd=s.diff(Z,th)*drift_t+b*(d*q-R)-B*Dt
    direct=d*Z-2*(B*q+b*D)-c*E*A*B**2-beta-alpha*a*b
    zero(zd.subs(v,2)-direct,"switch derivative")
    alt=-2*B*q-m*B*D-beta*B**2+(2*b+c*A*s.cos(2*th))*E
    zero((direct+b*H.subs({v:2,w:2}))-alt,"clock identity")
    zero(((d*r-R).subs({m:c+k,g:2*c+k,r:1-2*p})
          -(c*(1-2*p)*(1-a)*(1-b)+k*((1-p)*(1-a)-p*(1-b)))),"reserve")
    x,y=s.symbols("x y")
    f=r*s.cos(x)*s.cos(y)+s.sin(x)*s.sin(y)
    rho=g*r*s.cos(x)*s.cos(y)+k*s.sin(x)*s.sin(y)
    rate=g-c*(s.sin(x)**2+s.sin(y)**2)
    src=s.diff(rho,y)-s.diff(rate,y)*q
    rhs=(k+2*c*s.sin(y)**2)*s.diff(f,y)+2*c*s.sin(y)*s.cos(y)*(q-f)
    zero((src-rhs).subs(g,2*c+k),"smaller-angle source")
    # Positive physical X axes in both parity blocks.
    xe,xo,ze,zo=s.symbols("xe xo ze zo")
    xe_t,xo_t=2*ze-m*xe,2*zo-m*xo
    ze_t,zo_t=-2*xe-m*ze-c*zo+alpha,-2*xo-m*zo-c*ze+beta
    for sign,rate,initial in [(1,g,1-2*p),(-1,k,1)]:
        zero(xe_t+sign*xo_t-2*(ze+sign*zo)+m*(xe+sign*xo),"transverse split")
        zero((ze_t+sign*zo_t+2*(xe+sign*xo)-rate*(initial-ze-sign*zo))
             .subs({m:(g+k)/2,c:(g-k)/2}),"axial split")
    z,dec=s.symbols("tangent decay",positive=True)
    h=dec*z
    zero(-c*h+dec*(2*(1+z**2)+c*z)-(2*dec+2*h**2/dec),"meeting comparison")
    print("PASS exact adjoint, clock, threshold, reserve, ordered-angle and meeting identities")


def inequalities():
    # Decimal strings are exact fractions. For 0<x<1 use exp(x)<=1/(1-x).
    t=lambda x: Q(str(x))
    up=lambda x:1/(1-x)
    check(t(.8)*up(t(.06))*t(.05)*t(2.1)<t(.09),"switch bounds")
    check(t(2.05)*t(.09)+t(.05)<2,"switch sign")
    pi_hi=Q(22,7)
    check(pi_hi/4<t(.8) and pi_hi/2/t(1.95)<t(.81),"arc durations")
    check(1+t(2.05)/t(1.95)<t(2.06),"total duration")
    area=t(2.05)/2+t(2.05)**2/t(3.9)
    check(area<t(2.11),"integral of phi")
    check(t(.05)*area<t(.106),"radius difference")
    check(t(.106)*t(1.03)<t(.11),"terminal loss bound")
    check(t(.1)*t(.265)*t(2.11)*(1+t(.05)*t(2.06)*t(.8))<t(.061),"plant integral")
    check(t(2.06)**3/12<t(.86)**2 and t(.92)*8/pi_hi**2>t(.74),"helper norm")
    check(t(.37)-t(.05)*t(.86)*t(.87)>t(.33),"helper integral")
    check(t(.33)-t(.061)-t(.11)==t(.159),"strict increase of disagreement")
    # Use exp(.08) <= 1 + .08 + .08^2/(2*(1-.08/3)).
    d=t(.08)
    check(up(t(.04))<t(1.05) and d*(1+d+d**2/2/(1-d/3))<t(.087),"flow derivatives")
    check(t(.087)*t(2.025)**2+t(1.05)*t(.05)*t(2.025)<t(.47),"meeting second partial")
    check(t(.47)+2*t(.107)*t(1.1)+t(.103)*t(1.1)**2<1,"v curvature")
    check(1+t(.05)*t(2.025)*t(1.1)**2<t(1.2),"w curvature")
    check(t(2.3)*t(4.3)/2<5,"Lipschitz bound")
    check((t(2.3)**2*t(4.3)**2+t(2.3)*t(1.7))/2<60,"curvature bound")
    print("PASS rational switching and monotonicity margins, Lipschitz and curvature sums")


def physical():
    import numpy as np
    from scipy.linalg import expm
    from cooling import Model
    I=np.eye(2)
    J=np.eye(4)
    lower=np.array([[0.,1.],[0.,0.]])
    odd=np.zeros((4,4),complex)
    even=np.zeros_like(odd)
    odd[1,2],odd[2,1]=-1j,1j
    even[0,3],even[3,0]=-1j,1j
    def lindblad(A):
        B=A.T.conj()@A
        return np.kron(A.conj(),A)-(np.kron(J,B)+np.kron(B.T,J))/2
    S=lindblad(np.kron(lower,I))
    U=lindblad(np.kron(lower.T,I))
    A=lindblad(np.kron(I,lower))
    def probability(model,pulses):
        p=model.p
        state=np.diag([1-p,0,p,0]).reshape(16,order="F")
        for duration,h in pulses:
            H=odd+h*even
            L=model.gamma*((1-p)*S+p*U)+model.kappa*A-1j*(np.kron(J,H)-np.kron(H.T,J))
            state=expm(duration*L)@state
        rho=state.reshape((4,4),order="F")
        check(abs(np.trace(rho)-1)<1e-10 and np.linalg.eigvalsh(rho)[0]>-1e-10,"physical evolution")
        return (rho[0,0]+rho[1,1]).real
    error=0
    i=0
    for p in [.001,.1,1/3,.5]:
        for T in [.1,1,1.56,4]:
            k0=Model(p,.1,0,T).critical_rate()
            last=1.0000001
            for k in [0.,.4*k0,.99*k0,k0,1.01*k0,.1,1.,4.1,8.]:
                model=Model(p,.1,k,T)
                val,pulses=model.optimum(32)
                error=max(error,abs(probability(model,pulses)-val))
                check(val<=last+2e-10,"numerical damping monotonicity")
                check(sum(t for t,h in pulses)<=T+1e-12 and all(abs(h)<=1 for t,h in pulses),"resources")
                last=val
                i+=1
    check(error<1.e-10,"adjoint vs density matrix")
    print("PASS",i,"scheduled drives including threshold, long budgets, critical and strong damping")
    print("Maximum forward versus adjoint discrepancy < 1e-10")
    n=0
    for T in [.32,1,1.56,4]:
        for k in [0.,.01]:
            model=Model(1/3,.1,k,T)
            stop=min(T,model.hit(2))
            def score(u):
                return probability(model,model.family(u))
            for f in [.06,.25,.45,.78,.97]:
                u=f*stop
                eps=1e-5
                numerical=(score(u+eps)-score(u-eps))/(2*eps)
                check(abs(numerical-model.slope(u))<1e-8,"switch derivative vs physical score")
                n+=1
    m=Model(1/3,.1,.01,1)
    val,pulses=m.optimum()
    w,v,u=[t for t,h in pulses]
    check(w>0 and v>u>0 and abs(m.slope(u))<1e-12,"interior switch")
    check(.8910049648266<val<.8910049649188,"independent interval")
    print("PASS",n,"physical finite-difference checks of the scalar derivative")
    print("PASS interior switch and certified benchmark interval")


if __name__=="__main__":
    identities()
    inequalities()
    physical()

