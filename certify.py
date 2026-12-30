"""PC-1431. Exact value enclosure for p=1/3, gamma=1/10, kappa=1/100, T=g=1.
All accepted bounds are integer or rational. math.sin/cos suggest trial times only.
Python 3.10+, standard library.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import sin, cos, exp, sqrt, factorial

# Time in units 10^-25, vector entries in units 10^-32. All matrices
# below are 600 times the actual generators.
T = 10**25
Q = 10**32
ORDER = 42
def require(b,label):
    if not b:
        raise ArithmeticError(label)


def plus(v,w):
    return [(a+c,b+d) for (a,b),(c,d) in zip(v,w)]


def exp_action(M,t,v):
    """Horner evaluation of sum M^j t^j / j!, with directed rounding."""
    require(0 <= t <= T and max(sum(map(abs,row)) for row in M) <= 1800, "Taylor domain")
    if not t:
        return v
    base = [(a,b) for a,b in v]
    for j in range(ORDER,0,-1):
        den=j*600*T
        ans=[]
        for row in M:
            lo=hi=0
            for k,(a,b) in zip(row,v):
                lo += k*(a if k>=0 else b)
                hi += k*(b if k>=0 else a)
            ans.append((lo*t//den,-((-hi*t)//den)))
        v=plus(base,ans)
    norm=max(max(abs(a),abs(b)) for a,b in base)
    tail=1+norm*2*3**(ORDER+1)//factorial(ORDER+1)
    return [(a-tail,b+tail) for a,b in v]


def constant(*items):
    return [(n*Q,n*Q) for n in items]


def oscillator(rate,t,initial=None):
    return exp_action([[-30,-600*rate],[600*rate,-3]],t,
                      constant(1,0) if initial is None else initial)


def gen(w):
    return [[-33,600*w,0,0,0],[-600*w,-33,0,-27,0],
            [0,0,-33,1200,0],[0,-27,-1200,-33,0],[0,13,0,7,0]]


def prob(u,v,d):
    z=constant(0,1,0,1,0)
    for dt,rate in [(u,2),(v,-2),(d,0)]:
        z=exp_action(gen(rate),dt,z)
    l,h=z[1]
    a,b=z[3]
    c,f=z[4]
    return F(3*Q+2*l-b+3*c,6*Q),F(3*Q+2*h-a+3*f,6*Q)


def det_at(x,t):
    a,b=oscillator(0,t,x)
    c,d=oscillator(2,t)
    def prod(U,V):
        terms=[x*y for x in U for y in V]
        return min(terms),max(terms)
    l,h=prod(a,d)
    u,v=prod(b,c)
    return l-v,h-u


# The exact upper endpoint tau_2 is bracketed by U and U+10^-15.
U = 779822394435748 * (T//10**15)
PAD = T//10**15
ERR = T//10**13


def second(u):
    """Certified bracket for the actual negative-control duration v."""
    if u==0:return 0,0
    x=oscillator(2,u)
    cap=T-u
    if det_at(x,cap)[1]<0:
        return cap,cap
    # Fast proposal by scalar bisection. Neither the heuristic
    # nor the floating-point values enter the proof of the signs.
    f=u/T
    c=.045
    omega=sqrt(4-c*c/4)
    def first(t):
        return cos(omega*t)-.5*c*sin(omega*t)/omega
    lo,hi=0.,cap/T
    for _ in range(56):
        t=(lo+hi)/2
        if first(f)*sin(omega*t)*exp(-c*t) < first(t)*sin(omega*f):
            lo=t
        else:
            hi=t
    guess=round((lo+hi)*T/2)
    a=max(0,guess-ERR)
    b=min(cap,guess+ERR)
    require(a<=b and (a==0 or det_at(x,a)[1]<0), "lower meeting time")
    require(b==cap or det_at(x,b)[0]>0, "upper meeting time")
    return a,b


@lru_cache(None)
def evaluate(u):
    lo,hi=second(u)
    # Evaluate with rational v=lo. The other two segment lengths
    # change by at most hi-lo each, with cost <= 1.15 per unit time.
    a,b=prob(u,lo,T-u-lo)
    loss=F(23*(hi-lo),10*T)
    return a-loss,b+loss


def decimal(q,up=False,digits=13):
    c=10**digits
    value=-((-q*c)//1) if up else (q*c)//1
    return str(value//c)+"."+str(value%c).zfill(digits)


def main():
    require(oscillator(2,U)[0][0]>0 and oscillator(2,U+PAD)[0][1]<0,"first zero")
    exlo,exhi=prob(0,0,T)
    require(F(1,100)-F(1,30)+F(9,100)*(1-exlo)<0,"below threshold")
    best=0
    lower=exlo
    upper=evaluate(U)[1]+F(5*PAD,T)
    todo=[(0,U)]
    boxes=0
    tolerance=F(1,10**10)
    while todo:
        a,b=todo.pop()
        boxes+=1
        require(boxes<300000 and a<b,"subdivision")
        left,right=evaluate(a),evaluate(b)
        for x,(l,h) in [(a,left),(b,right)]:
            if l>lower:
                lower,best=l,x
        ub=max(left[1],right[1])+F(60,8)*F(b-a,T)**2
        if ub<=lower+tolerance:
            upper=max(upper,ub)
        else:
            mid=(a+b)//2
            todo.extend(((a,mid),(mid,b)))
    require(upper-lower<=tolerance and lower>exhi,"final gap")
    v=second(best)[0]
    witness=prob(best,v,T-best-v)
    require(witness[0]>=lower,"feasible pulse")
    print("p=1/3  gamma=1/10  kappa=1/100  T=g=1")
    print("Exchange interval",decimal(exlo),decimal(exhi,True))
    print("Optimal parity interval",decimal(lower),decimal(upper,True))
    print("Improvement interval",decimal(lower-exhi),decimal(upper-exlo,True))
    print("Number of intervals",boxes,"evaluations",evaluate.cache_info().currsize)
    print("Forward duration numerators over 10^25",T-best-v,v,best)
    print("Even strengths 0,+1,-1. Odd strength +1 throughout.")
    print("PASS. Absolute optimality error at most 1/10^10.")


if __name__=="__main__":
    main()

