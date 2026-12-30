"""Sample the four finite m rows. A numerical plausibility check only."""
import argparse
import math
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_sectors import sector, np


def bob(record):
    m = record['m']
    a, alpha = 1-2*float(record['q']), float(record['alpha'])
    beta = 1-alpha
    scales = np.array(record['s_pos'])
    weights = record['kappas'] * np.exp((a*a/2) * (scales**2-scales[0]**2))
    idx = np.arange(1,m+1)
    logcomb = np.r_[0, np.cumsum(np.log((m+1-idx)/idx))]
    idx = np.arange(m+1)
    f = np.zeros(m+1)
    for w,s in zip(weights/weights.sum(), scales):
        p = (1-a*s/math.sqrt(m))/2
        f += w*np.exp(logcomb + idx*np.log(p)+(m-idx)*np.log1p(-p))
    g = f[::-1]
    delta = (alpha-beta)*np.minimum(f,g)/np.where(f+g>0, f+g, 1.)
    # h(alpha-delta)-h(alpha) without cancellation near delta=0.
    excess = (delta*math.log(alpha/beta) - (alpha-delta)*np.log1p(-delta/alpha)
              - (beta+delta)*np.log1p(delta/beta))
    return np.sum((f+g)*excess)/2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--modes', type=int, default=50)
    parser.add_argument('--step', type=float, default=0.5)
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for m,q,s,kap,alpha in [
            (8192, .1344, [15.5,9.5,4.5], [1,5,25], .90),
            (16384,.1345, [15.5,9.5,4.5], [1,5,25], .90),
            (32768,.1348, [18.,12.,6.5], [1,3,12], .90),
            (65536,.1350, [18.,13.,8.5,4.5], [1,3,10,30], .92),
        ]:
            record = dict(m=m,q=q,s_pos=s,kappas=kap,alpha=alpha,K_modes=args.modes)
            db = bob(record)
            # Subsample the smooth central mass at ~0.4 sigma intervals.
            stride = round(.4*math.sqrt(m*q*(1-q)))
            js = [round(m*q)+stride*r for r in range(-26,27)]
            jobs = [(j,args.step,-29,100,record) for j in js]
            out = list(pool.map(sector,jobs))
            de = stride*math.fsum(v for j,v in out)
            even = 2*stride*math.fsum(v for j,v in out[::2])
            print(f'{m=} {stride=} dB={db:.10e} dE~{de:.10e} ratio~{de/db:.9f} '
                  f'double_stride_ratio~{even/db:.9f}', flush=True)


if __name__ == '__main__':
    main()
