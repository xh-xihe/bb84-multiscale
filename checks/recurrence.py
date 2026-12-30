"""Compare interval propagation with high-precision direct evaluation at the endpoint."""
from math import comb
import mpmath as mp

def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def corrected_recurrence():
    """Repeat the stated example with exact integers and an independent 185-digit endpoint."""
    mp.mp.dps = 185
    iv = mp.iv
    iv.dps = 100
    theta = iv.mpf('0.11')
    c, t = iv.cos(theta), iv.sin(theta)/iv.cos(theta)
    n, k = 12000, 36
    def coefficient(N,i,j,powers):
        return sum((-1)**(j-l)*comb(N-j,i-l)*comb(j,l)*powers[i+j-2*l]
                   for l in range(min(i,j)+1))
    powers = [t**j for j in range(2*k)]
    a = [[coefficient(n,i,j,powers) for j in range(k)] for i in range(k)]
    twice_t, square = 2*t, t*t
    for _ in range(1000):
        for i in range(k-1,0,-1):
            for j in range(k):
                a[i][j] += twice_t*a[i-1][j]
                if i>1:
                    a[i][j] += square*a[i-2][j]
    n += 2000
    factor = c**n
    reference = mp.cos(mp.mpf('0.11'))**n
    powers = [mp.tan(mp.mpf('0.11'))**j for j in range(2*k)]
    widths = []
    for i in range(k):
        for j in range(k):
            got = factor*iv.sqrt(iv.mpf(comb(n,j))/comb(n,i))*a[i][j]
            expected = reference*mp.sqrt(mp.mpf(comb(n,j))/comb(n,i))*coefficient(n,i,j,powers)
            lo,hi = map(mp.mpf,got._mpi_)
            check(lo<=expected<=hi, (i,j))
            widths.append(hi-lo)
    print('Corrected recurrence:',len(widths),'reference values enclosed, max width',mp.nstr(max(widths),7))


if __name__ == '__main__':
    corrected_recurrence()
