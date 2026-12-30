"""High-precision finite-block estimate at m=8192 and q=0.13440.

Sum each retained Schur sector using parity blocks and point-valued
mpmath eigensolvers. Output names match the historical run. "lb" denotes
the analytic truncation direction, without a bound on rounding errors.
"""
import argparse
import concurrent.futures
import json
import math
import time
import mpmath as mp

# Nominal protocol parameters at m = 8192, q = 1344/10000 = 84/625 = 0.13440
M_BLOCK = 8192
Q_STR = "0.13440"
S_POS = [15.5, 9.5, 4.5]
KAPPAS = [1.0, 5.0, 25.0]
ALPHA_STR = "0.90"
K_MODES = 46
DPS = 72


def build_protocol_params(dps):
    mp.mp.dps = dps
    q = mp.mpf(Q_STR)
    alpha = mp.mpf(ALPHA_STR)
    beta = 1 - alpha
    a = 1 - 2 * q
    S0 = mp.mpf(str(S_POS[0]))
    t_pos_strs = [mp.nstr(mp.mpf(str(s)) / mp.sqrt(M_BLOCK), 35) for s in S_POS]
    u_strs = [
        mp.nstr(
            mp.mpf(str(kp)) * mp.exp(-mp.mpf("0.5") * a * a * (S0 * S0 - mp.mpf(str(s)) ** 2)),
            45,
        )
        for s, kp in zip(S_POS, KAPPAS)
    ]
    return t_pos_strs, u_strs


def eval_sector_batch(args):
    j_list, t_pos_strs, u_strs, K, dps = args
    mp.mp.dps = dps
    m = M_BLOCK
    q = mp.mpf(Q_STR)
    alpha = mp.mpf(ALPHA_STR)
    beta = 1 - alpha
    a = 1 - 2 * q
    b0 = 2 * mp.sqrt(q * (1 - q))

    t_pos = [mp.mpf(x) for x in t_pos_strs]
    u_raw = [mp.mpf(x) for x in u_strs]
    u_sum = mp.fsum(u_raw)
    u_w = [x / u_sum for x in u_raw]
    M = len(t_pos)
    t_list = t_pos + [-x for x in reversed(t_pos)]
    w_list = [alpha * u for u in u_w] + [beta * u for u in reversed(u_w)]
    wb_list = [mp.mpf("0.5") * u for u in u_w] + [mp.mpf("0.5") * u for u in reversed(u_w)]
    n_b = 2 * M
    c_plus = alpha * mp.log(2 * alpha) + beta * mp.log(2 * beta)

    p_t = []
    c_t = []
    s_t = []
    for t in t_list:
        ell = mp.sqrt(a * a + (b0 * t) ** 2)
        pt = (1 - ell) / 2
        ct = mp.sqrt((ell + a) / (2 * ell))
        st = (b0 * t) / (2 * ell * ct)
        p_t.append(pt)
        c_t.append(ct)
        s_t.append(st)

    # Precompute pairwise rotation cosines/sines/tangents
    pair_cs = {}
    for ai in range(n_b):
        for bi in range(ai + 1, n_b):
            C = c_t[ai] * c_t[bi] + s_t[ai] * s_t[bi]
            S = c_t[ai] * s_t[bi] - s_t[ai] * c_t[bi]
            pair_cs[(ai, bi)] = (C, S / C)

    cut = mp.mpf(10) ** (-(dps - 10))
    tr_acc = mp.mpf(0)
    chi_acc = mp.mpf(0)

    for j in j_list:
        s_j = m - 2 * j
        K_eff = min(K, s_j + 1)
        dj = mp.mpf(math.comb(m, j)) * mp.mpf(m - 2 * j + 1) / mp.mpf(m - j + 1)

        mu = []
        for ai in range(n_b):
            pt = p_t[ai]
            cur = dj * ((1 - pt) ** (m - j)) * (pt ** j)
            ratio_t = pt / (1 - pt)
            row = []
            for _ in range(K_eff):
                row.append(cur)
                cur *= ratio_t
            mu.append(row)

        comb_s = [mp.mpf(math.comb(s_j, k)) for k in range(K_eff)]
        sq_comb = [mp.sqrt(x) for x in comb_s]

        dim = n_b * K_eff
        R_ov = mp.zeros(dim, dim)
        for ai in range(n_b):
            for i in range(K_eff):
                R_ov[ai * K_eff + i, ai * K_eff + i] = mp.mpf(1)
            for bi in range(ai + 1, n_b):
                C, tan_th = pair_cs[(ai, bi)]
                cs = C ** s_j
                tp = [tan_th ** p for p in range(2 * K_eff)]
                for k in range(K_eff):
                    ck_sq = sq_comb[k]
                    for i in range(K_eff):
                        acc = mp.mpf(0)
                        for l in range(min(i, k) + 1):
                            val = mp.mpf(math.comb(s_j - k, i - l) * math.comb(k, l)) * tp[i + k - 2 * l]
                            if (k - l) % 2 == 1:
                                acc -= val
                            else:
                                acc += val
                        v_ik = cs * (ck_sq / sq_comb[i]) * acc
                        R_ov[ai * K_eff + i, bi * K_eff + k] = v_ik
                        R_ov[bi * K_eff + k, ai * K_eff + i] = v_ik

        amp_w = [mp.sqrt(w_list[ai] * mu[ai][k]) for ai in range(n_b) for k in range(K_eff)]
        amp_wb = [mp.sqrt(wb_list[ai] * mu[ai][k]) for ai in range(n_b) for k in range(K_eff)]

        G_w = mp.zeros(dim, dim)
        for u in range(dim):
            au = amp_w[u]
            for v in range(u, dim):
                G_w[u, v] = G_w[v, u] = au * R_ov[u, v] * amp_w[v]

        hdim = M * K_eff
        G_e = mp.zeros(hdim, hdim)
        G_o = mp.zeros(hdim, hdim)
        for ai in range(M):
            for i in range(K_eff):
                up = ai * K_eff + i
                au = amp_wb[up]
                for bi in range(ai, M):
                    for k in range(K_eff):
                        vp = bi * K_eff + k
                        vn = (n_b - 1 - bi) * K_eff + k
                        av = amp_wb[vp]
                        sov = R_ov[up, vp]
                        cov = (-1 if k % 2 else 1) * R_ov[up, vn]
                        iu = ai * K_eff + i
                        iv_idx = bi * K_eff + k
                        G_e[iu, iv_idx] = G_e[iv_idx, iu] = au * av * (sov + cov)
                        G_o[iu, iv_idx] = G_o[iv_idx, iu] = au * av * (sov - cov)

        ev_w = mp.eigsy(G_w, eigvals_only=True)
        ev_e = mp.eigsy(G_e, eigvals_only=True)
        ev_o = mp.eigsy(G_o, eigvals_only=True)
        S_w = -mp.fsum(x * mp.log(x) for x in ev_w if x > cut)
        S_wb = (-mp.fsum(x * mp.log(x) for x in ev_e if x > cut)) + (-mp.fsum(x * mp.log(x) for x in ev_o if x > cut))
        tr_j = mp.fsum(x * x for x in amp_w)
        tr_acc += tr_j
        chi_acc += (S_wb - S_w)

    return mp.nstr(tr_acc, 60), mp.nstr(chi_acc, 60), len(j_list)


def bob_chi(t_pos_strs, u_strs, dps):
    mp.mp.dps = dps
    m = M_BLOCK
    q = mp.mpf(Q_STR)
    alpha = mp.mpf(ALPHA_STR)
    beta = 1 - alpha
    a = 1 - 2 * q
    t_pos = [mp.mpf(x) for x in t_pos_strs]
    u_raw = [mp.mpf(x) for x in u_strs]
    u_sum = mp.fsum(u_raw)
    u_w = [x / u_sum for x in u_raw]
    t_list = t_pos + [-x for x in reversed(t_pos)]
    w_list = [alpha * u for u in u_w] + [beta * u for u in reversed(u_w)]
    c_plus = alpha * mp.log(2 * alpha) + beta * mp.log(2 * beta)
    thetas = [(1 - a * t) / 2 for t in t_list]

    n_b = len(t_list)
    cur_p = [w_list[i] * ((1 - thetas[i]) ** m) for i in range(n_b)]
    rat = [thetas[i] / (1 - thetas[i]) for i in range(n_b)]
    f = [mp.mpf(0)] * (m + 1)
    for k in range(m + 1):
        f[k] = mp.fsum(cur_p)
        if k < m:
            mult = mp.mpf(m - k) / mp.mpf(k + 1)
            for i in range(n_b):
                cur_p[i] *= mult * rat[i]

    b_val = mp.mpf(0)
    for k in range(m + 1):
        fk = f[k]
        fm = mp.mpf("0.5") * (fk + f[m - k])
        if fm > 0:
            b_val -= fm * mp.log(fm)
        if fk > 0:
            b_val += fk * mp.log(fk)
    return b_val, c_plus - b_val, c_plus


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--sample', nargs='+', type=int, help='Print only individual sector contributions')
    args = parser.parse_args()
    if not 1 <= args.workers <= 48:
        parser.error('Choose between 1 and 48 workers.')
    t0 = time.time()
    t_pos_strs, u_strs = build_protocol_params(DPS)
    mp.mp.dps = DPS
    q = mp.mpf(Q_STR)
    a = 1 - 2 * q
    b0 = 2 * mp.sqrt(q * (1 - q))
    p_hi = float(q)
    p_lo = float((1 - mp.sqrt(a * a + (b0 * mp.mpf(t_pos_strs[0])) ** 2)) / 2)
    sig_j = math.sqrt(M_BLOCK * p_hi * (1 - p_hi))
    # Wide 14-sigma sector window so missing trace 1 - T_ret << 1e-35 << margin (~1e-29)!
    j_lo = max(0, int(math.floor(M_BLOCK * p_lo - 14.0 * sig_j)))
    j_hi = min(M_BLOCK // 2, int(math.ceil(M_BLOCK * p_hi + 14.0 * sig_j)))
    all_j = list(range(j_lo, j_hi + 1))

    if args.sample:
        if any(j not in all_j for j in args.sample):
            parser.error('Sample outside the retained window.')
        alpha = mp.mpf(ALPHA_STR)
        beta = 1-alpha
        c = alpha*mp.log(2*alpha)+beta*mp.log(2*beta)
        for j in args.sample:
            tr, chi, _ = eval_sector_batch(([j], t_pos_strs, u_strs, K_MODES, DPS))
            print(j, mp.nstr(c*mp.mpf(tr)-mp.mpf(chi),30), flush=True)
        return
    n_workers = args.workers
    batches = [all_j[i::n_workers] for i in range(n_workers)]
    jobs = [(b, t_pos_strs, u_strs, K_MODES, DPS) for b in batches if b]

    print(
        f"Running retained-sector estimate for M=3 (6-branch) at m={M_BLOCK}, q={Q_STR} "
        f"(sectors j={j_lo}..{j_hi}, total={len(all_j)} sectors, K={K_MODES}, dps={DPS}) on {len(jobs)} workers..."
    )
    with concurrent.futures.ProcessPoolExecutor(max_workers=len(jobs)) as ex:
        futs = [ex.submit(eval_sector_batch, jb) for jb in jobs]
        b_val, dB, c_plus = bob_chi(t_pos_strs, u_strs, DPS)
        res = [f.result() for f in futs]

    T_ret = mp.fsum(mp.mpf(x[0]) for x in res)
    chi_ret = mp.fsum(mp.mpf(x[1]) for x in res)
    n_done = sum(x[2] for x in res)
    if n_done != len(all_j):
        raise RuntimeError("Incomplete sector count")

    miss_trace = 1 - T_ret
    # Exact operator-monotonicity missing-trace upper bound on Holevo chi_E:
    # chi_E <= chi_ret + c_+ * (1 - T_ret)
    chi_E_ub = chi_ret + c_plus * miss_trace
    margin_nats = b_val - chi_E_ub
    rate_bits_per_pair = margin_nats / (M_BLOCK * mp.log(2))
    dE_lb = c_plus - chi_E_ub
    ratio = dE_lb / dB

    elapsed = time.time() - t0
    summary = {
        "m": M_BLOCK,
        "q": Q_STR,
        "M_scales": len(S_POS),
        "n_branches": 2 * len(S_POS),
        "s_pos": S_POS,
        "kappas": KAPPAS,
        "alpha": ALPHA_STR,
        "K_modes": K_MODES,
        "dps": DPS,
        "j_lo": j_lo,
        "j_hi": j_hi,
        "sectors_summed": n_done,
        "missing_trace": mp.nstr(miss_trace, 12),
        "dB_nats": mp.nstr(dB, 14),
        "dE_lb_nats": mp.nstr(dE_lb, 14),
        "dE_over_dB": mp.nstr(ratio, 10),
        "margin_nats_per_block": mp.nstr(margin_nats, 14),
        "rate_bits_per_pair_lb": mp.nstr(rate_bits_per_pair, 14),
        "positive": bool(margin_nats > 0),
        "elapsed_sec": round(elapsed, 2),
    }
    print(json.dumps(summary, indent=2))
    if not summary["positive"]:
        raise RuntimeError("Non-positive estimated margin")


if __name__ == "__main__":
    main()
