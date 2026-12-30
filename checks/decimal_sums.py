"""100-digit estimates of the omitted mass and the receiver deficit."""
from decimal import Decimal as D, localcontext
from pathlib import Path
from math import comb
import json

ROOT = Path(__file__).resolve().parents[1]
def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def decimal_sums():
    record = json.loads((ROOT/'results/m8192.json').read_text())
    m, k = record['m'], record['K_modes']
    q, alpha = D(record['q']), D(record['alpha'])
    a = 1-2*q
    sc = [D(str(x)) for x in record['s_pos']]
    ts = [D(format(x/D(m).sqrt(),'.35g')) for x in sc]
    w = [D(format(D(str(c))*(-a*a*(sc[0]**2-x**2)/2).exp(),'.45g'))
         for x,c in zip(sc,record['kappas'])]
    total = sum(w)
    w = [u/total for u in w]
    # Weight distribution for a positive sign before the alpha mixture.
    f = [D(0)]*(m+1)
    stored = D(0)
    j0, j1 = record['j_lo'], record['j_hi']
    check(j1-j0+1 == record['sectors_summed'], 'range')
    for t,u in zip(ts,w):
        p = (1-a*t)/2
        cur = (1-p)**m*u
        for l in range(m+1):
            f[l] += cur
            cur = cur*(m-l)*p/((l+1)*(1-p))
        pt = (1-(a*a+(1-a*a)*t*t).sqrt())/2
        ratio = pt/(1-pt)
        cur = (1-pt)**(m-j0)*pt**j0*u*(1-ratio**k)/(1-ratio)
        for j in range(j0,j1+1):
            stored += cur*(comb(m,j)-comb(m,j-1))
            cur *= ratio
    check(abs(sum(f)-1)<D('1e-80'), 'normalization')
    c = alpha*(2*alpha).ln() + (1-alpha)*(2*(1-alpha)).ln()
    # Direct KL expression rather than the original difference of entropies.
    b = D(0)
    for x,y in zip(f,reversed(f)):
        z = alpha*x+(1-alpha)*y
        b += z*(2*z/(x+y)).ln()
    db, miss = c-b, 1-stored
    print(f'Decimal dB = {db:.24e}, missing trace = {miss:.24e}')
    check(abs(db/D(record['dB_nats'])-1)<D('1e-13'), 'dB')
    check(abs(miss/D(record['missing_trace'])-1)<D('1e-11'), 'missing trace')
    de = D(record['dE_lb_nats'])
    for key, val in [('margin_nats_per_block',de-db),('dE_over_dB',de/db),
                     ('rate_bits_per_pair_lb',(de-db)/(m*D(2).ln()))]:
        check(abs(val/D(record[key])-1)<D('1e-9'), key)
    print('JSON arithmetic OK')


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec=100
        decimal_sums()
