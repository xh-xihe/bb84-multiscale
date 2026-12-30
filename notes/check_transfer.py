"""Spot tests of the analytic estimates, not a proof for the chosen giant m."""
from math import comb
import math
import mpmath as mp

mp.mp.dps = 145
D = 10**100
p = mp.mpf(D//2-math.isqrt(D*D//8)-1)/D
a = 1-2*p
b = mp.sqrt(1-a*a)
nu = (b/a)**4
lam = (1+nu)/(2*nu)
gamma = lam/(1-lam*nu)
r = (1-a)/(1+a)
v = 1-r*r


def transition(n, out, inp):
    # Positive convolution of the two conditional binomials.
    h = max(0, inp-out)
    g = out-inp+h
    f = (1-r)/2
    term = comb(inp,h)*comb(n-inp,g)*(f**(h+g))*((1-f)**(n-h-g))
    ratio = (f/(1-f))**2
    total = term
    while h<inp and g<n-inp:
        term *= ratio * ((inp-h)*(n-inp-g)) / ((h+1)*(g+1))
        h += 1
        g += 1
        total += term
    return mp.sqrt(n)/2 * total


def test(m, offset, x, y):
    j = int(mp.nint(m*p+offset*m**.75))
    n = m-2*j
    sm = mp.sqrt(m)
    sx, sy = a*x/b, a*y/b
    S = max(abs(sx),abs(sy))
    i,k = [int(mp.nint((m-s*sm)/2)) for s in (sx,sy)]
    if not (0<=j<i<m-j and j<k<m-j and abs(n/m-a)<=a/4 and
            mp.sqrt(mp.pi**2*mp.log(n)/(2*v))<=mp.sqrt(n)/2):
        raise ValueError('test outside estimate regime')
    # Positive sign, exact conditional log MGF.
    t = 1+2*gamma*x/(1+2*gamma*nu)
    d = b/(a*a)
    u = t*d/sm
    mgf = (m-i)*mp.log(mp.cosh(u)-a*mp.sinh(u))+i*mp.log(mp.cosh(u)+a*mp.sinh(u))
    eb = a*u+mp.mpf('1.5')*(a*b*x/sm+b*b/m)*d*d*t*t+nu*d*d*t**4/(4*m)
    Y = S/sm+mp.mpf(1)/m
    e2 = S/sm+mp.mpf(7)/(6*m)+mp.mpf(2)/3*Y**2+m*Y**4/9
    e1 = 2*(abs(mp.mpf(j)/m-p)+mp.mpf(1)/m)/a
    pref = (n+1)*mp.sqrt(mp.mpf(m)/n)/(m-j+1)
    binom = 2**m/mp.sqrt(m*comb(m,i)*comb(m,k))
    binom_star = mp.sqrt(mp.pi/2)*mp.exp((sx*sx+sy*sy)/4)
    C = 2/(v**mp.mpf('1.5')*n)+r*(S*sm+1)/(3*v*n*mp.sqrt(n))+1/(mp.sqrt(2*v)*n)
    def density(z):
        return mp.exp(-z*z/(2*v))/mp.sqrt(2*mp.pi*v)
    def one(l,h,sl,sh):
        exact = transition(n,l-j,h-j)
        shift = ((m-2*l)-r*(m-2*h))/mp.sqrt(n)
        limit = (sl-r*sh)/mp.sqrt(a)
        return exact, abs(exact-density(shift))/C, (C+abs(shift-limit)/(4*v))/density(limit)
    A, R1, E1 = one(i,k,sx,sy)
    B, R2, E2 = one(k,i,sy,sx)
    gram = 2*pref*binom*mp.sqrt(A*B)
    entry = 4*max(4*e1,2*e2,E1,E2)
    ratios = [max(0,mgf+t*x-nu*t*t/2)/eb,
              abs(pref*(1+a)/(2*mp.sqrt(a))-1)/(4*e1),
              abs(mp.log(binom/binom_star))/e2,max(R1,R2),
              abs(gram-mp.exp(-(x-y)**2/8))/entry]
    if not all(0<=r0<=1 for r0 in ratios):
        raise ValueError((m,ratios))
    return ratios


if __name__ == '__main__':
    print('Max error/bound by m: log MGF, prefactor, log binomial, local limit, Gram')
    for m in (400,1600,6400,32000):
        # Small m fail the window sufficient condition. Only the local
        # inequalities are tested there using actual bounds on n/m.
        cases = [test(m,h,x,y) for h,x,y in [(0.,1.,-1.),(.125,.5,.875),(-.125,1.5,-.25)]]
        print(m, *(mp.nstr(max(vals),6) for vals in zip(*cases)), flush=True)
