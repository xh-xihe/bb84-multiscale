"""Independent numerical cross-check of the 8192 entry (NumPy, NOT interval arithmetic).

Compute the entropy drop of a Gram matrix relative to its block diagonal
part by integrating a log determinant. This avoids subtracting two O(1)
entropies to recover a deficit of order 1e-28. See docs/method.md for details.
"""
import argparse
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RECORD = json.loads((ROOT / "results/m8192.json").read_text())


def rotation(n, angle, k, rows=None):
    # Coefficient recurrence from the logarithmic derivative of
    # (1+t*z)^(n-col) * (z-t)^col. Use symmetry for the other triangle.
    rows = rows or k
    if angle == 0:
        return np.eye(rows, k)
    t = -math.tan(angle)
    mat = np.zeros((k, rows))
    mat[0, 0] = math.exp(-n * math.log1p(t*t) / 2)
    for i in range(1, rows):
        mat[0, i] = -t * math.sqrt((n - i + 1) / i) * mat[0, i-1]
    for i in range(k-1):
        cols = np.arange(i+1, rows)
        mat[i+1, i+1:] = (
            ((n - cols - i) * t - (cols-i)/t) * mat[i, i+1:]
            - math.sqrt(i*(n-i+1)) * mat[i-1, i+1:]
        ) / math.sqrt((i+1)*(n-i))
    ii, jj = np.tril_indices(k, -1)
    mat[ii, jj] = (1 - 2*((ii-jj) % 2)) * mat[jj, ii]
    return mat.T


def blocks(j, record):
    m, k = record["m"], record["K_modes"]
    n = m - 2*j
    a = 1 - 2*float(record["q"])
    scales = np.array(record["s_pos"])
    u = record["kappas"] * np.exp((a*a/2) * (scales**2 - scales[0]**2))
    t = scales / math.sqrt(m)
    b = math.sqrt(1-a*a)
    theta = np.arctan2(b*t, a)/2
    p = (1-np.hypot(a, b*t))/2
    log_multiplicity = math.log(math.comb(m,j)-math.comb(m,j-1))
    logs = log_multiplicity + np.log(u/u.sum()) + (m-j)*np.log1p(-p) + j*np.log(p)
    # Use the smallest-bias ground state as the integration scale.
    base = logs[-1]
    d = np.exp((logs[:,None] - base) + np.log(p/(1-p))[:,None] * np.arange(k)).ravel()
    R = np.empty((len(d),len(d)))
    C = np.empty_like(R)
    for i, x in enumerate(theta):
        for l in range(i, len(theta)):
            y = theta[l]
            left, right = slice(i*k,(i+1)*k), slice(l*k,(l+1)*k)
            same = rotation(n, y-x, k)
            cross = rotation(n, -x-y, k) * (1-2*(np.arange(k) % 2))
            R[left,right], R[right,left] = same, same.T
            C[left,right], C[right,left] = cross, cross.T
    order = np.argsort(-d)
    ix = np.ix_(order, order)
    features = np.hstack([rotation(n,angle,k,300) for angle in theta])[:,order]
    return math.exp(base), d[order], R[ix], C[ix], features


def prepare_qr(features, d, x0):
    # Near x = 0 the unregularized Gram matrix is ill conditioned.
    # Orthogonalize the feature columns with a positive diagonal shift.
    # Diagonalizing the bottom block allows reuse for nearby values of x.
    fac = np.sqrt(x0/d)
    aug = np.vstack([features, np.diag(fac)]) / np.hypot(1, fac)
    Q, _ = np.linalg.qr(aug)
    _, s, vh = np.linalg.svd(Q[len(features):], full_matrices=False)
    top = Q[:len(features)] @ vh.T
    cross = top[::2].T @ top[::2] - top[1::2].T @ top[1::2]
    return s*s, cross


def shifted_loss(xrel, s2, cross, alpha):
    f = 1/np.sqrt(1+(xrel/alpha-1)*s2)
    g = 1/np.sqrt(1+(xrel/(1-alpha)-1)*s2)
    middle = cross * f[:,None] * g[None,:]
    Q = middle @ middle.T
    return log_loss(Q, xrel, alpha)


def loss(x, d, R, C, alpha):
    # Equilibrate the two diagonal blocks before Schur complementation.
    n = np.searchsorted(-d, -x*1e-34)
    if n == 0:
        return 0.
    h = np.sqrt(1/(1+x/(alpha*d[:n])))
    g = h if alpha == .5 else np.sqrt(1/(1+x/((1-alpha)*d[:n])))
    middle = C[:n,:n] * h[:,None] * g[None,:]

    def scaled_solve(f, rhs):
        mat = R[:n,:n] * f[:,None] * f[None,:]
        mat.flat[::n+1] = 1.
        return np.linalg.solve(mat, rhs)

    U = scaled_solve(h, middle)
    V = U if alpha == .5 else scaled_solve(g, middle.T)
    Q = U @ V
    return log_loss(Q, x, alpha)


def log_loss(Q, x, alpha):
    n = len(Q)
    trace = np.trace(Q)
    # -log det(I-Q) = tr(Q) + tr(Q^2)/2 + ..., with nonnegative spectrum.
    if trace < 1e-5:
        return trace + 0.5*np.einsum('ij,ji->', Q, Q)
    A = -Q
    A.flat[::n+1] += 1
    sign, logdet = np.linalg.slogdet(A)
    if sign != 1:
        raise ArithmeticError((x, alpha, trace, sign))
    return -logdet


def sector(job):
    j, step, lower, upper, record = job
    base, d, R, C, features = blocks(j, record)
    alpha = float(record["alpha"])
    vals = []
    prev = None
    for z in np.arange(lower, upper, step):
        x = math.exp(z)
        if z < 10:
            start = 10 * math.floor(z/10)
            if start != prev:
                prev = start
                s2, cross = prepare_qr(features, d, math.exp(start))
            xr = math.exp(z-start)
            vals.append(x*(shifted_loss(xr,s2,cross,.5)-shifted_loss(xr,s2,cross,alpha)))
        else:
            vals.append(x*(loss(x,d,R,C,.5)-loss(x,d,R,C,alpha)))
    return j, base*step*math.fsum(vals)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--step', type=float, default=0.5)
    p.add_argument('--lower', type=float, default=-33)
    p.add_argument('--upper', type=float, default=85)
    p.add_argument('--sample', nargs='+', type=int)
    args = p.parse_args()
    js = args.sample or list(range(RECORD["j_lo"], RECORD["j_hi"]+1))
    jobs = [(j, args.step, args.lower, args.upper, RECORD) for j in js]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        result = list(pool.map(sector, jobs, chunksize=2))
    if args.sample:
        print(result)
        return
    de = math.fsum(v for j,v in result)
    db = float(RECORD["dB_nats"])
    print(json.dumps(dict(sectors=len(result), step=args.step, lower=args.lower,
          upper=args.upper, dE=de, relative_change=de/float(RECORD["dE_lb_nats"])-1,
          margin_using_saved_dB=de-db, rate_using_saved_dB=(de-db)/(RECORD["m"]*math.log(2))),
          indent=2))


if __name__ == '__main__':
    main()
