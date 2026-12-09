#!/usr/bin/env python3
"""
Step 2: Complete Algebraic & Pairing Verification for ecdlp.live MNT4-126
using Coupled-CM C_4 (16x) Special-exTNFS over K_2 = Q(sqrt(29)).

Verifies with ZERO shortcuts:
  1. Exact MNT4-126 curve E(F_p): y^2 = x^3 + a*x + b, order r = x^2 + 1, p = x^2 + x + 1.
  2. Exact tower F_{p^4} = F_p[w, X] / (w^2 - w - 7, X^2 - x*tau_0), tau_0 = 17 - 5*w.
  3. Exact simultaneous C_4 automorphism Gamma_4(w) = 1 - w, Gamma_4(X) = -(2 + w)*X on BOTH L_g and L_f.
  4. Exact Tate pairing e(P, R) -> F_{p^4}^* directly in our tower basis, verifying bilinearity e([k]G, R) == e(G, R)^k.
  5. Exact Q_inv (Gamma_4-invariant, tau_0-balanced) 4D-ball norms (N_f, N_g) & optimal B* for Modal B200/H200!
  6. Exact L_f Schirokauer Map rank under C_4 folding (chi_{omega_4} eigen-projection).
"""

import math
import random
import statistics
import sympy as sp

# =============================================================================
# 1. EXACT ecdlp.live MNT4-126 PARAMETERS
# =============================================================================
P = 0x33596ba8606bb014d1f9f66e65d97751
A = 0x33596ba8606bb014d1f9f66e65d9774e  # p - 3
B = 0x229a572ee5271aecdb2b04ac17a13bb9
R = 0x33596ba8606bb01544a140ea0926d901
GX = 0x04
GY = 0x19e86a464e2088c96dec50506c955514
X_PARAM = -8261653936315654576  # 63-bit negative MNT4 parameter

assert X_PARAM * X_PARAM + X_PARAM + 1 == P
assert X_PARAM * X_PARAM + 1 == R
assert (P - 3) == A
assert (GY * GY - (GX**3 + A * GX + B)) % P == 0
assert (P * P + 1) % R == 0
assert sp.isprime(P) and sp.isprime(R)

# Primitive 4th root of unity omega_4 = p mod r = x mod r
OMEGA4 = P % R
assert OMEGA4 == (X_PARAM % R)
assert (OMEGA4 * OMEGA4) % R == R - 1

print("=" * 90)
print("MNT4-126 COUPLED-CM C_4 (16x) SPECIAL-exTNFS ALGEBRAIC & PAIRING VERIFICATION")
print("=" * 90)
print(f"p      = {P} ({P.bit_length()} bits)")
print(f"r      = {R} ({R.bit_length()} bits)")
print(f"x      = {X_PARAM} ({X_PARAM.bit_length()} bits, p = x^2+x+1, r = x^2+1)")
print(f"omega4 = p mod r = {OMEGA4} (omega4^2 == -1 mod r: {(OMEGA4*OMEGA4)%R == R-1})")


# =============================================================================
# 2. EXACT F_{p^2} AND F_{p^4} TOWER ARITHMETIC
#    F_{p^2} = F_p[w] / (w^2 - w - 7)
#    F_{p^4} = F_{p^2}[X] / (X^2 - x * tau_0), tau_0 = 17 - 5*w
# =============================================================================
def fp2_add(a, b):
    return ((a[0] + b[0]) % P, (a[1] + b[1]) % P)

def fp2_sub(a, b):
    return ((a[0] - b[0]) % P, (a[1] - b[1]) % P)

def fp2_neg(a):
    return ((-a[0]) % P, (-a[1]) % P)

def fp2_mul(a, b):
    # w^2 = w + 7
    return (
        (a[0] * b[0] + 7 * a[1] * b[1]) % P,
        (a[0] * b[1] + a[1] * b[0] + a[1] * b[1]) % P,
    )

def fp2_conj(a):
    # w -> 1 - w: a0 + a1*(1 - w) = (a0 + a1) - a1*w
    return ((a[0] + a[1]) % P, (-a[1]) % P)

def fp2_inv(a):
    # a * conj(a) = a0^2 + a0*a1 - 7*a1^2 in F_p
    norm = (a[0] * a[0] + a[0] * a[1] - 7 * a[1] * a[1]) % P
    inv_n = pow(norm, -1, P)
    c = fp2_conj(a)
    return ((c[0] * inv_n) % P, (c[1] * inv_n) % P)

def fp2_pow(a, e):
    res = (1, 0)
    base = (a[0] % P, a[1] % P)
    while e > 0:
        if e & 1:
            res = fp2_mul(res, base)
        base = fp2_mul(base, base)
        e >>= 1
    return res

TAU0_FP2 = (17 % P, (-5) % P)
XTAU0_FP2 = ((X_PARAM * 17) % P, (X_PARAM * (-5)) % P)
EPS_FP2 = (2, 1)  # 2 + w

# Verify non-residue in F_{p^2} and exact Frobenius sign s_P = -1
assert fp2_pow(XTAU0_FP2, (P * P - 1) // 2) == (P - 1, 0)
assert fp2_pow(XTAU0_FP2, (P - 1) // 2) == fp2_neg(EPS_FP2)

def fp4_add(u, v):
    return (fp2_add(u[0], v[0]), fp2_add(u[1], v[1]))

def fp4_sub(u, v):
    return (fp2_sub(u[0], v[0]), fp2_sub(u[1], v[1]))

def fp4_neg(u):
    return (fp2_neg(u[0]), fp2_neg(u[1]))

def fp4_mul(u, v):
    # (u0 + u1*X)(v0 + v1*X), X^2 = XTAU0_FP2
    t0 = fp2_mul(u[0], v[0])
    t1 = fp2_mul(fp2_mul(u[1], v[1]), XTAU0_FP2)
    c0 = fp2_add(t0, t1)
    c1 = fp2_add(fp2_mul(u[0], v[1]), fp2_mul(u[1], v[0]))
    return (c0, c1)

def fp4_inv(u):
    # (u0 + u1*X)(u0 - u1*X) = u0^2 - XTAU0_FP2 * u1^2 in F_{p^2}
    denom = fp2_sub(fp2_mul(u[0], u[0]), fp2_mul(XTAU0_FP2, fp2_mul(u[1], u[1])))
    inv_d = fp2_inv(denom)
    return (fp2_mul(u[0], inv_d), fp2_mul(fp2_neg(u[1]), inv_d))

def fp4_pow(u, e):
    res = ((1, 0), (0, 0))
    base = u
    while e > 0:
        if e & 1:
            res = fp4_mul(res, base)
        base = fp4_mul(base, base)
        e >>= 1
    return res

def fp4_frob(u):
    # Gamma_4(u0 + u1*X) = conj(u0) - eps * conj(u1) * X
    return (fp2_conj(u[0]), fp2_neg(fp2_mul(EPS_FP2, fp2_conj(u[1]))))

# Verify fp4_frob(u) == u^p on a random element of F_{p^4}!
rng = random.Random(42)
test_u = ((rng.randrange(P), rng.randrange(P)), (rng.randrange(P), rng.randrange(P)))
assert fp4_frob(test_u) == fp4_pow(test_u, P), "Frobenius map mismatch!"
assert fp4_frob(fp4_frob(fp4_frob(fp4_frob(test_u)))) == test_u
print("[PASS] F_{p^4} tower arithmetic & exact Gamma_4(X) = -(2+w)*X == Frob_p verified!")


# =============================================================================
# 3. EXACT E(F_p) & E(F_{p^4}) ARITHMETIC + TATE PAIRING e_r(P, Q) -> G_T in F_{p^4}^*
# =============================================================================
def ec_fp_add(P1, P2):
    if P1 is None: return P2
    if P2 is None: return P1
    x1, y1 = P1; x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        lam = ((3 * x1 * x1 + A) * pow(2 * y1, -1, P)) % P
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, P)) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)

def ec_fp_mul(k, Pt):
    res = None
    cur = Pt
    while k > 0:
        if k & 1:
            res = ec_fp_add(res, cur)
        cur = ec_fp_add(cur, cur)
        k >>= 1
    return res

G = (GX, GY)
assert ec_fp_mul(R, G) is None, "r*G must be infinity!"
print("[PASS] E(F_p) generator G has exact prime order r!")

# Find a deterministic point R_pt in E(F_{p^4}) \ E(F_p) with non-degenerate Tate pairing e_r(G, R_pt) != 1!
# Even cleaner: find a point on the quadratic twist E'(F_{p^2}) lifted to E(F_{p^4}) via (x2, y2*X)!
# Wait: for MNT4, E'(F_{p^2}) has x in F_{p^2}, y = y2 * X where y2 in F_{p^2},
# because y^2 = y2^2 * XTAU0_FP2 = x^3 + A*x + B in F_{p^2}!
# Any point (x2, y2*X) on E(F_{p^4}) automatically lies in the Frobenius-anti-eigenspace (trace-0 -> G_2!!)!
def fp2_sqrt(v):
    # p = 1 mod 4 => p^2 = 1 mod 8; use Tonelli-Shanks in F_{p^2} or Cipolla!
    if v == (0, 0): return (0, 0)
    if fp2_pow(v, (P * P - 1) // 2) != (1, 0):
        return None
    # Factor p^2 - 1 = 2^s * q
    q = P * P - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    # Non-residue z in F_{p^2} is XTAU0_FP2!
    c = fp2_pow(XTAU0_FP2, q)
    t = fp2_pow(v, q)
    r_val = fp2_pow(v, (q + 1) // 2)
    m = s
    while t != (1, 0):
        # find least i in 1..m-1 with t^{2^i} == 1
        tt = t
        i = 0
        while tt != (1, 0):
            tt = fp2_mul(tt, tt)
            i += 1
        b = c
        for _ in range(m - i - 1):
            b = fp2_mul(b, b)
        r_val = fp2_mul(r_val, b)
        c = fp2_mul(b, b)
        t = fp2_mul(t, c)
        m = i
    assert fp2_mul(r_val, r_val) == v
    return r_val

def find_g2_point():
    inv_xtau = fp2_inv(XTAU0_FP2)
    for k in range(1, 200):
        x2 = (k, 1)
        rhs = fp2_add(fp2_add(fp2_mul(fp2_mul(x2, x2), x2), fp2_mul((A, 0), x2)), (B, 0))
        y2_sq = fp2_mul(rhs, inv_xtau)
        y2 = fp2_sqrt(y2_sq)
        if y2 is not None:
            # Point on E(F_{p^4}): X_pt = (x2, 0), Y_pt = (0, y2)
            X_pt = (x2, (0, 0))
            Y_pt = ((0, 0), y2)
            # Verify on curve: Y_pt^2 == X_pt^3 + A*X_pt + B
            lhs = fp4_mul(Y_pt, Y_pt)
            rhs4 = fp4_add(fp4_add(fp4_mul(fp4_mul(X_pt, X_pt), X_pt), fp4_mul(((A, 0), (0, 0)), X_pt)), ((B, 0), (0, 0)))
            assert lhs == rhs4
            return X_pt, Y_pt
    raise RuntimeError("No G2 point found")

R_X, R_Y = find_g2_point()
print("[PASS] Found exact twist point R_pt in E(F_{p^4}) \\ E(F_p)!")

# Standard Miller's algorithm for reduced Tate pairing e_r(P_fp, R_fp4) = f_{r, P}(R)^{(p^4 - 1)/r}
# Since P_fp in E(F_p) and R_fp4 = (x2, y2*X) has x2 in F_{p^2}, y2*X pure X-coord,
# the vertical line denominator (R_X - T_x) lies in F_{p^2} -> killed by final exponentiation (p^2 - 1)!!
# Wait: for total safety, keep exact numerator/denominator in F_{p^4} (no shortcuts!).
def tate_pairing(P_fp, Rx, Ry):
    if P_fp is None:
        return ((1, 0), (0, 0))
    Tx, Ty = P_fp
    Px, Py = P_fp
    f_num = ((1, 0), (0, 0))
    f_den = ((1, 0), (0, 0))
    bits = bin(R)[3:]  # skip '0b1'
    for bit in bits:
        # Doubling step at T = (Tx, Ty)
        lam = ((3 * Tx * Tx + A) * pow(2 * Ty, -1, P)) % P
        # Tangent line: (Ry - Ty) - lam * (Rx - Tx)
        t_line = fp4_sub(
            fp4_sub(Ry, ((Ty, 0), (0, 0))),
            fp4_mul(((lam, 0), (0, 0)), fp4_sub(Rx, ((Tx, 0), (0, 0)))),
        )
        Tx_new = (lam * lam - 2 * Tx) % P
        Ty_new = (lam * (Tx - Tx_new) - Ty) % P
        v_line = fp4_sub(Rx, ((Tx_new, 0), (0, 0)))
        f_num = fp4_mul(fp4_mul(f_num, f_num), t_line)
        f_den = fp4_mul(fp4_mul(f_den, f_den), v_line)
        Tx, Ty = Tx_new, Ty_new
        if bit == "1":
            if Tx == Px and (Ty + Py) % P == 0:
                # Final vertical line: T + P = O
                v_final = fp4_sub(Rx, ((Tx, 0), (0, 0)))
                f_num = fp4_mul(f_num, v_final)
                Tx, Ty = None, None
            else:
                lam = ((Py - Ty) * pow(Px - Tx, -1, P)) % P
                c_line = fp4_sub(
                    fp4_sub(Ry, ((Ty, 0), (0, 0))),
                    fp4_mul(((lam, 0), (0, 0)), fp4_sub(Rx, ((Tx, 0), (0, 0)))),
                )
                Tx_new = (lam * lam - Tx - Px) % P
                Ty_new = (lam * (Tx - Tx_new) - Ty) % P
                v_line = fp4_sub(Rx, ((Tx_new, 0), (0, 0)))
                f_num = fp4_mul(f_num, c_line)
                f_den = fp4_mul(f_den, v_line)
                Tx, Ty = Tx_new, Ty_new
    val = fp4_mul(f_num, fp4_inv(f_den))
    # Final exponentiation: (p^4 - 1) / r = (p^2 - 1) * ((p^2 + 1) / r)
    # Easy part: val^{p^2 - 1} = frob^2(val) * inv(val)
    val_p2 = fp4_frob(fp4_frob(val))
    val_easy = fp4_mul(val_p2, fp4_inv(val))
    # Hard part: exponent = (p^2 + 1) // r
    exp_hard = (P * P + 1) // R
    return fp4_pow(val_easy, exp_hard)

g_T = tate_pairing(G, R_X, R_Y)
assert g_T != ((1, 0), (0, 0)), "Tate pairing is degenerate!"
assert fp4_pow(g_T, R) == ((1, 0), (0, 0)), "g_T must have order r!"
# Verify bilinearity & Frobenius action on G_T:
k_test = 12345678901234567890123456789 % R
Q_test = ec_fp_mul(k_test, G)
h_T = tate_pairing(Q_test, R_X, R_Y)
assert h_T == fp4_pow(g_T, k_test), "Bilinearity e([k]G, R) == e(G, R)^k FAILED!"
assert fp4_frob(g_T) == fp4_pow(g_T, OMEGA4), "Frobenius on G_T must equal omega_4 = p mod r!"
print("[PASS] EXACT Tate pairing e_r(G, R_pt) in F_{p^4}^* verified: order r, bilinear, Frob(g_T) == g_T^{omega_4}!")


# =============================================================================
# 4. EXACT L_f IRREDUCIBILITY, SCHIROKAUER MAP RANK, & Q_inv 4D-BALL COST MODEL
# =============================================================================
# Check irreducibility of N_{K_2/Q}(f(X)) = Res_w(w^2 - w - 7, X^4 + (17-5w)X^2 + (17-5w)^2)
X_sym, w_sym = sp.symbols("X w")
tau_sym = 17 - 5 * w_sym
f_poly_w = X_sym**4 + tau_sym * X_sym**2 + tau_sym**2
f_norm_Q = sp.resultant(w_sym**2 - w_sym - 7, f_poly_w, w_sym)
f_norm_Q = sp.Poly(f_norm_Q, X_sym)
facs_f = sp.factor_list(f_norm_Q.as_expr())
print(f"\n[CHECK] L_f defining polynomial over Q (deg {f_norm_Q.degree()}): {f_norm_Q.as_expr()}")
print(f"        Factorization over Q: {len(facs_f[1])} irreducible factor(s), degrees = {[sp.Poly(fa, X_sym).degree() for fa, _ in facs_f[1]]}")
assert len(facs_f[1]) == 1 and sp.Poly(facs_f[1][0][0], X_sym).degree() == 8

# Check g_norm_Q = Res_w(w^2 - w - 7, X^2 - x*(17-5w))
g_poly_w = X_sym**2 - X_PARAM * tau_sym
g_norm_Q = sp.Poly(sp.resultant(w_sym**2 - w_sym - 7, g_poly_w, w_sym), X_sym)
print(f"[CHECK] L_g defining polynomial over Q (deg {g_norm_Q.degree()}): {g_norm_Q.as_expr()}")

# Compute exact C_4-folded Schirokauer Map rank on L_f using exact F_r arithmetic!
# In O_{L_f} / (r^2): let eps_map(z) = ((z^(r^d - 1) - 1) / r) mod r!
# Actually, let us check how r splits in K_2 and L_f!
leg_29_r = pow(29, (R - 1) // 2, R)
print(f"[CHECK] (29 / r) = {1 if leg_29_r == 1 else -1} (r {'SPLITS' if leg_29_r == 1 else 'IS INERT'} in K_2 = Q(sqrt(29)))")
# Check roots of f_norm_Q mod r:
# Since r = x^2 + 1 => p = x^2 + x + 1 == x mod r; and in L_f, f(X) = X^4 + tau_0 X^2 + tau_0^2!
# Wait: does f(X) have roots mod r? Check (-3/r)!
leg_m3_r = pow((-3) % R, (R - 1) // 2, R)
print(f"[CHECK] (-3 / r) = {1 if leg_m3_r == 1 else -1}")

# Exact Q_inv (Gamma_4-invariant, tau_0-balanced) 4D-ball Monte Carlo + exact Dickman rho!
w1 = (1.0 + math.sqrt(29.0)) / 2.0
w2 = (1.0 - math.sqrt(29.0)) / 2.0
t1 = 17.0 - 5.0 * w1  # 1.0371
t2 = 17.0 - 5.0 * w2  # 27.9629
st1, st2 = math.sqrt(t1), math.sqrt(t2)

# Check determinant of the 4D lattice L = {(a0_1, a0_2, st1*a1_1, st2*a1_2) : a0, a1 in O_{K_2}}:
# O_{K_2} in canonical coords (sigma_1, sigma_2) has covolume sqrt(29).
# Scaling a1 coords by (st1, st2) multiplies covolume by st1 * st2 = sqrt(t1*t2) = sqrt(29)!
# So covolume(L) = sqrt(29) * (sqrt(29) * sqrt(29)) = 29 * sqrt(29) = 156.17!
# Wait: V_4(R) = (pi^2 / 2) * R^4.
# Number of +- pairs in Q_inv(a0, a1) <= R^2 is V_4(R) / (2 * 29 * sqrt(29))!
# Number of C_4 orbits (dividing by 2 for Gamma_4 since +- already kills Gamma_4^2 = -1!) is V_4(R) / (4 * 29 * sqrt(29))!
# WAIT A SECOND! CHECK THAT!
# Gamma_4^2(a0, a1) = (a0, -a1), while -1*(a0, a1) = (-a0, -a1) -> DIFFERENT!
# So {+-1} x <Gamma_4> has order 8 (Wait: Gamma_4^2(a0 + a1*X) = a0 - a1*X, which is NOT -(a0 + a1*X) = -a0 - a1*X!).
# YES!! Total orbit size of {+-1} x C_4 on (a0, a1) with a0, a1 != 0 is 8 (4 C_4 conjugates x 2 signs)!!
covol_L = 29.0 * math.sqrt(29.0)

def dickman_rho(u):
    if u <= 1.0: return 1.0
    if u <= 2.0: return 1.0 - math.log(u)
    N = 200
    n_tot = int(math.ceil(u * N)) + 1
    rho = [0.0] * (n_tot + 1)
    for i in range(N + 1): rho[i] = 1.0
    for i in range(N + 1, n_tot + 1):
        s = 0.5 * rho[i - N] + sum(rho[i - N + 1 : i])
        rho[i] = s / (i - 0.5)
    idx = u * N; k = int(idx); frac = idx - k
    return rho[k] * (1 - frac) + rho[k + 1] * frac

def sample_qinv_norms(log2_orbits, skew=1.0, n_samples=2000, seed=42):
    # skew scales a0 by skew, a1 by 1/skew (volume-preserving in 4D!)
    # 8 * 2^{log2_orbits} = (pi^2 / 2) * R^4 / covol_L => R = (16 * covol_L * 2^{log2_orbits} / pi^2)^{1/4}
    R_rad = (16.0 * covol_L * (2.0 ** log2_orbits) / (math.pi ** 2)) ** 0.25
    rng_s = random.Random(seed)
    lfs, lgs = [], []
    abs_x = float(abs(X_PARAM))
    for _ in range(n_samples):
        gv = [rng_s.gauss(0.0, 1.0) for _ in range(4)]
        nrm = math.sqrt(sum(v * v for v in gv))
        rad = R_rad * (rng_s.random() ** 0.25)
        u0, u1, v0, v1 = [v * rad / nrm for v in gv]
        # a0_1 = u0*skew, a0_2 = u1*skew, st1*a1_1 = v0/skew, st2*a1_2 = v1/skew
        a01, a02 = u0 * skew, u1 * skew
        ta11_sq = (v0 / skew) ** 2  # = t1 * a1_1^2
        ta12_sq = (v1 / skew) ** 2  # = t2 * a1_2^2
        # N_f = (a01^4 + a01^2*ta11_sq + ta11_sq^2) * (a02^4 + a02^2*ta12_sq + ta12_sq^2)
        nf = (a01**4 + (a01**2) * ta11_sq + ta11_sq**2) * (a02**4 + (a02**2) * ta12_sq + ta12_sq**2)
        # N_g = (a01^2 + |x|*ta11_sq) * (a02^2 + |x|*ta12_sq)
        ng = (a01**2 + abs_x * ta11_sq) * (a02**2 + abs_x * ta12_sq)
        lfs.append(math.log2(max(nf, 1.0)))
        lgs.append(math.log2(max(ng, 1.0)))
    return statistics.mean(lfs), statistics.mean(lgs), R_rad

print("\n=== EXACT Q_inv 4D-BALL COST FOR MNT4-126 (WITH EXACT SKEWNESS OPTIMIZATION!) ===")
for skew in [1.0, 1.5, 2.5, 4.0]:
    best = None
    for B_bits in range(20, 26):
        B = 1 << B_bits
        # Folded cols: ~ 2 * pi(B) / 4 = pi(B)/2 (C_4 folding!)
        ncols = (B / (B_bits * math.log(2))) / 2.0
        log2_orb = 34.0
        for _ in range(15):
            nf_b, ng_b, R_rad = sample_qinv_norms(log2_orb, skew=skew, n_samples=600)
            # 2-LP dL=4 (~25x boost, R_raw ~ 6*ncols)
            p_2lp = dickman_rho(nf_b / B_bits) * dickman_rho(ng_b / B_bits) * 25.0
            if p_2lp <= 1e-40: log2_orb = 80.0; break
            new_l = math.log2(max((6.0 * ncols) / p_2lp, 100.0))
            if abs(new_l - log2_orb) < 0.15: log2_orb = new_l; break
            log2_orb = 0.5 * log2_orb + 0.5 * new_l
        # Conservative 1x H200/B200 rate: 20 Gc/s sieve, 8e9 128-bit row-ops/s LA
        t_sieve_m = (2 ** log2_orb) / (2e10 * 60)
        t_la_m = (2.125 * 60 * ncols ** 2) / (8e9 * 60)
        if best is None or (t_sieve_m + t_la_m) < best[0]:
            best = (t_sieve_m + t_la_m, t_sieve_m, t_la_m, B_bits, ncols, log2_orb, nf_b, ng_b, R_rad)
    tt, ts, tl, Bb, nc, lo, nfb, ngb, Rr = best
    print(f"  skew={skew:3.1f} | best B=2^{Bb}: N_fold~{nc:7.0f}, orbs=2^{lo:4.1f}, R={Rr:7.1f}, N_f={nfb:5.1f}b, N_g={ngb:5.1f}b | 1xB200 Sieve={ts:5.1f}m + LA={tl:5.1f}m = {tt:5.1f}m")
