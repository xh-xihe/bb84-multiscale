"""Numerical check under a displaced-thermal single-mode interpretation of the table.

Use a Decimal Cholesky factor before conversion to NumPy. Direct binary64
factorization is unreliable with this many orders of magnitude in the weights.
"""
import sys
from pathlib import Path
from decimal import Decimal as D, localcontext
import math
import argparse

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_sectors import shifted_loss, np


def displacement(x, k, sq):
    if x == 0:
        return [[D(i==j) for j in range(k)] for i in range(k)]
    a = [[D(0)]*k for _ in range(k)]
    a[0][0] = (-x*x/2).exp()
    for j in range(1,k):
        a[0][j] = -x*a[0][j-1]/sq[j]
    for i in range(k):
        for j in range(i+1,k):
            a[i+1][j] = ((x+D(i-j)/x)*a[i][j] - sq[i]*a[i-1][j])/sq[i+1]
            a[j][i] = a[i][j] if (j-i)%2==0 else -a[i][j]
    return a


def dot(x,y):
    return sum((a*b for a,b in zip(x,y)), D(0))


def prepare(R,C,weights,logref):
    shift = D(logref).exp()
    scale = [(shift/d).sqrt() for d in weights if d>shift*D('1e-19')]
    n = len(scale)
    # L L^T = R + shift * diag(1/weights)
    L = []
    for i in range(n):
        row = []
        for j in range(i):
            row.append((R[i][j]-dot(row,L[j]))/L[j][j])
        L.append(row+[(R[i][i]+scale[i]**2-dot(row,row)).sqrt()])

    def solve(col):
        out = []
        for i in range(len(col)):
            out.append((col[i]-dot(out,L[i]))/L[i][i])
        return out

    # (L^-1 C L^-T) and (L^-1 diag(scale)) are well scaled.
    tmp = [solve(row[:n]) for row in C[:n]]
    middle = np.array([solve(row) for row in zip(*tmp)],dtype=float)
    inv = []
    for j in range(n):
        col = []
        for i in range(j,n):
            val = scale[j] if i==j else -dot(col,L[i][j:i])
            col.append(val/L[i][i])
        inv.append([D(0)]*j+col)
    _,s,vh = np.linalg.svd(np.array(inv,dtype=float),full_matrices=False)
    return s*s, vh @ middle @ vh.T


def evaluate(q,k,step):
    a = 1-2*q
    r = q/(1-q)
    scales = [D('24'),D('18'),D('12'),D('6.5')]
    u = [c*((a*a/2)*(s*s-scales[0]**2)).exp() for c,s in zip([1,4,16,64],scales)]
    amp = [((1-a*a)/(4*a)).sqrt()*s for s in scales]
    base = u[-1]/sum(u)*(1-r)
    columns = sorted([(u[i]/u[-1]*r**j,i,j) for i in range(4) for j in range(k)],reverse=True)
    weights = [w for w,i,j in columns]
    sq = [D(i).sqrt() for i in range(k)]
    def gram(sign):
        mats = [[displacement(sign*y-x,k,sq) for y in amp] for x in amp]
        return [[mats[i][h][j][l]*sign**(l%2) for w,h,l in columns] for u0,i,j in columns]
    R,C = gram(1),gram(-1)
    vals = []
    for start,stop in [(-32,-8),(-8,16),(16,40),(40,64)]:
        s2,c = prepare(R,C,weights,start)
        for z in np.arange(start,stop,step):
            xr = math.exp(z-start)
            vals.append(math.exp(z)*(shifted_loss(xr,s2,c,.5)-shifted_loss(xr,s2,c,.95)))
    de = float(base)*math.fsum(vals)*step
    y = np.arange(-8000,8001)*.005
    f = np.array([float(x/sum(u)) for x in u]) @ np.exp(
        -.5*(y[None,:]-float(a)*np.array(scales,dtype=float)[:,None])**2)/math.sqrt(2*math.pi)
    g = f[::-1]
    dt = .9*np.minimum(f,g)/(f+g)
    db = np.sum((f+g)/2*(dt*np.log(19)-(.95-dt)*np.log1p(-dt/.95)
                          -(.05+dt)*np.log1p(dt/.05)))*.005
    print(f'q={q} K={k} dB={db:.10g} dE~{de:.10g} ratio~{de/db:.10g} margin~{de-db:.10g}',flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modes',type=int,default=90)
    parser.add_argument('--digits',type=int,default=80)
    parser.add_argument('--step',type=float,default=.5)
    parser.add_argument('q',nargs='*',default=['0.136','0.13627'])
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = args.digits
        for q in args.q:
            evaluate(D(q),args.modes,args.step)
