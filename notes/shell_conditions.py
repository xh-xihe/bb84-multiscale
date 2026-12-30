"""Scalar conditions for the finite-size shell note. Does not establish the transfer theorem."""
import math
from fractions import Fraction as Q
import mpmath as mp


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"Parameter check failed: {msg}")


def iv_lo(x):
    """Exact lower endpoint of an mpmath.iv interval as mp.mpf (mpmath 1.3 & 1.4 safe)."""
    a = x.a
    return a if isinstance(a, mp.mpf) else mp.mpf(x._mpi_[0])


def iv_hi(x):
    """Exact upper endpoint of an mpmath.iv interval as mp.mpf (mpmath 1.3 & 1.4 safe)."""
    b = x.b
    return b if isinstance(b, mp.mpf) else mp.mpf(x._mpi_[1])


def iv_point(val_mpf):
    """Wrap an mp.mpf into a rigorous mpmath.iv interval."""
    return mp.iv.mpf([val_mpf, val_mpf])


def require_lt(x_iv, y_iv, msg):
    """Strict outward-rounded interval check: sup(x_iv) < inf(y_iv)."""
    if not (iv_hi(x_iv) < iv_lo(y_iv)):
        raise RuntimeError(
            f"Interval inequality failed ({msg}): sup(lhs)={iv_hi(x_iv)}, inf(rhs)={iv_lo(y_iv)}"
        )


def iv_q(frac):
    """Exact rational Fraction -> outward-rounded mpmath.iv interval."""
    return mp.iv.mpf(frac.numerator) / mp.iv.mpf(frac.denominator)


def require_le_exp(log_lhs_iv, coeff_iv, ln_T_iv, msg):
    """
    Certify strictly: log_lhs < coeff * T, where T = exp(ln_T).
    Equivalent (when log_lhs > 0) to ln(log_lhs) < ln(coeff) + ln_T.
    """
    require(iv_lo(coeff_iv) > 0, f"{msg}: non-positive exponential coefficient")
    hi = iv_hi(log_lhs_iv)
    if hi <= 0:
        return
    lhs_ll = mp.iv.log(iv_point(hi))
    rhs_ll = mp.iv.log(coeff_iv) + ln_T_iv
    require_lt(lhs_ll, rhs_ll, msg)


def check_parameters(ell):
    """
    Check the scalar hypotheses in the proposed fixed-weight transfer argument
    in exact rational algebra + 180-digit outward-rounded mpmath.iv interval arithmetic.
    """
    mp.mp.dps = 220
    mp.iv.dps = 180

    # --- Step 0: Exact rational parameters and algebraic identities ---
    require(Q(0) < ell < Q(1, 2), "ell out of (0, 1/2)")
    a_q = 1 - 2 * ell
    require(2 * a_q * a_q > 1, "lower bound requires 2*(1-2*ell)^2 > 1")
    b2_q = 1 - a_q * a_q
    nu_q = (b2_q * b2_q) / (a_q ** 4)
    require(Q(0) < nu_q < Q(1), "nu not in (0, 1)")

    lam_q = (1 + nu_q) / (2 * nu_q)
    require(lam_q > 1 and lam_q * nu_q < 1, "lambda not in (1, 1/nu)")

    gam_q = lam_q / (1 - lam_q * nu_q)
    del_q = (lam_q * (1 - lam_q * nu_q)) / (2 * (1 + lam_q * nu_q))
    require(gam_q > 0 and del_q > 0, "gamma or delta not positive")
    require(gam_q / (1 + 2 * gam_q * nu_q) - lam_q / 2 == del_q, "delta identity failed")

    r_q = (1 - a_q) / (1 + a_q)
    v_q = 1 - r_q * r_q
    require(Q(0) < r_q < 1 and Q(0) < v_q < 1, "r or v not in (0, 1)")
    require(a_q * v_q == (1 - r_q) ** 2, "a*(1-r^2) == (1-r)^2 identity failed")
    require((1 + r_q) ** 2 * (a_q * a_q / b2_q) / (2 * a_q * v_q) == Q(1, 2) / b2_q, "T_min exponent identity failed")
    require(r_q / ((1 - r_q) ** 2) * (a_q * a_q / b2_q) == Q(1, 4), "coherent overlap identity failed")

    mu_q = 24 * lam_q + Q(2) / b2_q + 4
    require(mu_q / 4 - 6 * lam_q - Q(1, 2) / b2_q == 1, "mu slack identity failed")
    require(mu_q / 2 - 2 * lam_q > 12, "mu Bob slack too small")

    # Convert exact rationals into rigorous mpmath.iv intervals
    a = iv_q(a_q)
    b2 = iv_q(b2_q)
    b = mp.iv.sqrt(b2)
    nu = iv_q(nu_q)
    lam = iv_q(lam_q)
    gam = iv_q(gam_q)
    delta = iv_q(del_q)
    r = iv_q(r_q)
    v = iv_q(v_q)
    mu = iv_q(mu_q)
    d0 = b / (a * a)
    h = mp.iv.mpf(1) / 8

    # --- Step 1: Coherent-state half-disk floor and cutoff ln(T) ---
    # Verify interior non-vacuum bound at ih (h = 1/8): |F(ih)| >= 1/2 - sqrt(exp(h/4) - 1) > 1/4.
    require_lt(mp.iv.mpf(1) / 4, mp.iv.mpf(1) / 2 - mp.iv.sqrt(mp.iv.exp(h / 4) - 1), "half-disk interior bound")

    # Upper bound C_hi = 2 * int_0^inf f(x) dx >= C_*.
    C_hi = (1 + 4 * gam) * mp.iv.exp(nu / 2 + 1 / (4 * gam)) * mp.iv.sqrt(mp.iv.pi / delta)
    require(iv_lo(C_hi) > 1, "C_hi sanity")

    # Choose explicit integer ln_T_int >= 10 so that D_+ + D_- > 2*C_hi + 4 via Eqs. (4)-(5).
    target_exp = mp.iv.log(64 * C_hi + 144)
    J_req = 2 * (target_exp + 1 + h / mp.iv.pi) / (lam - 1)
    ln_T_int = int(mp.ceil(iv_hi(mp.iv.pi * J_req / h))) + 10
    require(ln_T_int >= 10, "ln_T_int too small")
    ln_T = mp.iv.mpf(ln_T_int)

    J_T_lb = (h / (2 * mp.iv.pi)) * (2 * ln_T + 2 * mp.iv.log(8) - 1)
    expo_lb = (lam - 1) * J_T_lb / 2 - h / mp.iv.pi
    require_lt(target_exp, expo_lb, "coherent half-disk divergence floor")

    # --- Step 2: Discretized shell grid J = 2^{K_J} and total weight Z_+ ---
    # Cond 1: ln(2) + ln_T < (lam/2)*T => J > 2*L^2*w(L), Z_+ < exp(lam*T), 1/d_1 < exp(2*lam*T).
    require_le_exp(mp.iv.log(2) + ln_T, lam / 2, ln_T, "Cond 1: grid size J and Z_+ bound")

    # --- Step 3: Quantitative finite-m conditions for m = 2^{K_m} (even, mu*T <= ln(m) < (mu+1)*T) ---
    # Cond 2: (a/b)*d_1*sqrt(m) >= 1 (ensures k(x_i) <= m/2 and m - 2*k(x_i) >= 0).
    require_le_exp(mp.iv.log(b / a), mu / 2 - 2 * lam, ln_T, "Cond 2: Bob non-negativity")

    # Cond 3: u_max = t_max*d0/sqrt(m) <= 1/2.
    require_le_exp(mp.iv.log(2 * (1 + 2 * gam) * d0) + ln_T / 2, mu / 2, ln_T, "Cond 3: Bob u_max <= 1/2")

    # Cond 4: Bob finite-m MGF excess eps_B(m) <= 1/(8*C_hi + 1) (ensures Z_+*B_m <= C_* + 1/4).
    K_B = (a * d0 * (1 + 2 * gam)
           + (mp.iv.mpf(3) / 2) * (a * b + b2) * (d0 ** 2) * ((1 + 2 * gam) ** 2)
           + (nu / 4) * (d0 ** 2) * ((1 + 2 * gam) ** 4))
    require_le_exp(mp.iv.log(8 * C_hi + 1) + mp.iv.log(K_B) + 2 * ln_T, mu / 2, ln_T, "Cond 4: Bob MGF excess")

    # Cond 5: Retained sector window J_m = {|j - m*ell| <= floor(m^{3/4})}, valid shell weights,
    #         Y_max <= 1/2, n >= (3/4)*a*m >= 16, and Fourier cutoff U <= sqrt(n)/2.
    require_le_exp(mp.iv.log(8 / a), mu / 4, ln_T, "Cond 5a: 2*eta_j <= a/4")
    require_le_exp(mp.iv.log(4 / (3 * b) + 16 / (3 * a)) + ln_T / 2, mu / 2, ln_T, "Cond 5b: valid shell weights")
    require_le_exp(mp.iv.log(2 * (a / b + 1)) + ln_T / 2, mu / 2, ln_T, "Cond 5c: Y_max <= 1/2")
    require_le_exp(mp.iv.log(2), 3 * mu / 4, ln_T, "Cond 5d: Delta_j >= (1/2)*m^{3/4}")
    require_le_exp(mp.iv.log(64 / (3 * a)), mu, ln_T, "Cond 5e: n >= 16")
    require_le_exp(
        mp.iv.log(8 * (mp.iv.pi ** 2) * (mu + 1) / (3 * a * v)) + ln_T,
        mu,
        ln_T,
        "Cond 5f: Fourier cutoff U <= sqrt(n)/2",
    )

    # Cond 6 & 7: Quantitative Schur-Gram Eq. (7) entry bound eps_entry <= 1/(576*J^2*Z_+^2)
    #             and Powers-Stormer diagonal transfer loss <= 1/(4*Z_+).
    K_1 = 16 / a
    K_2 = 2 * (a / b + mp.iv.mpf(7) / 6 + (mp.iv.mpf(2) / 3) * ((a / b + 1) ** 2) + ((a / b + 1) ** 4) / 9)
    K_T = (8 / (3 * a * (v ** (mp.iv.mpf(3) / 2)))
           + r * (a / b + 1) / (3 * v) * ((4 / (3 * a)) ** (mp.iv.mpf(3) / 2))
           + 4 / (3 * a * mp.iv.sqrt(2 * v))
           + (1 + r) / (4 * v) * (2 / (b * mp.iv.sqrt(a)) + 2 / mp.iv.sqrt(3 * a)))
    K_3 = mp.iv.sqrt(2 * mp.iv.pi * v) * K_T
    K_gram = iv_point(max(iv_hi(K_1), iv_hi(K_2), iv_hi(K_3)))
    require_le_exp(mp.iv.log(2304 * K_gram) + 2 * ln_T, mp.iv.mpf(1), ln_T, "Cond 6-7: Schur-Gram + Powers-Stormer transfer")

    # Cond 8: Chebyshev sector tail bound (1/sqrt(m))*(2*C_* + 5/2) <= 1/2.
    require_le_exp(mp.iv.log(4 * C_hi + 5), mu / 2, ln_T, "Cond 8: Chebyshev sector aggregation")

    c_hi_log10 = iv_hi(mp.iv.log(C_hi) / mp.iv.log(10))
    return {
        "ln_T_digits": len(str(ln_T_int)),
        "mu_approx": mp.nstr(iv_hi(mu), 8),
        "C_hi_log10": mp.nstr(c_hi_log10, 8),
    }


if __name__ == "__main__":
    D = 10**100
    test_point = Q(D//2-math.isqrt(D*D//8)-1,D)
    print("Test point:",test_point)
    print("Scalar conditions passed:",check_parameters(test_point))
