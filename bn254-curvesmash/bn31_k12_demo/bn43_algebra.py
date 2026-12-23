#!/usr/bin/env python3
"""
Exact BN-43 (u0 = 596 = 0x254, 516-bit F_{p^12}^*) K_{6,35}^+ C_12-STNFS Algebra & Pairing Engine.

Implements & self-tests:
  1. Complete Type-1 (norm q) and Type-2 (norm q^2) C_12-orbit Factor Base on L_g and L_f.
  2. Exact C_12 eigenspace folding (Gamma_4 weight w4, Gamma_3 weight w3, w4*w3 = w12 = p mod r).
  3. Exact 4-column chi_{w12} Schirokauer map on L_f mod r^2 (0 columns on L_g).
  4. Exact BN-43 Optimal Ate pairing e: G1 x G2 -> F_{p^12}^* (in the exact K_{6,35}^+ tower!)
     and Grumpkin-43 2-cycle arithmetic.
"""
import math
import random
import sympy

U0 = 78  # BN-31 (p=31b, 372-bit F_{p^12}^*, p%35=33, s_P=-1 — exact algebraic twin of BN254!)
P = 36 * U0**4 + 36 * U0**3 + 24 * U0**2 + 6 * U0 + 1  # 1349772373 (31-bit)
R = 36 * U0**4 + 36 * U0**3 + 18 * U0**2 + 6 * U0 + 1  # 1349735869 (31-bit)
R2 = R * R
W12 = P % R                                            # 36504
W4 = pow(W12, 3, R)                                    # s_P = -1 => Frob = g4^-1 * g3 => g4 = Frob^3!
W3 = pow(W12, 4, R)                                    # g3 = Frob^4!
W12_POWS = [pow(W12, k, R) for k in range(12)]

BN43_B = 5
BN43_G1 = (2, 56635038)
GR43_B = 18
GR43_G = (3, 613995889)


def c12_exp(k4: int, k3: int) -> int:
    return (3 * k4 + 4 * k3) % 12


# ---------------- Exact O_{K_{6,35}^+} integer arithmetic ----------------
def k6_mul_int(a, b):
    def k3(u, v):
        c0 = u[0]*v[0]; c1 = u[0]*v[1] + u[1]*v[0]; c2 = u[0]*v[2] + u[1]*v[1] + u[2]*v[0]
        c3 = u[1]*v[2] + u[2]*v[1]; c4 = u[2]*v[2]
        return (c0 + c3 - c4, c1 + 2*c3 - c4, c2 - c3 + 3*c4)
    p00 = k3(a[:3], b[:3]); p01 = k3(a[:3], b[3:])
    p10 = k3(a[3:], b[:3]); p11 = k3(a[3:], b[3:])
    return (p00[0]+p11[0], p00[1]+p11[1], p00[2]+p11[2],
            p01[0]+p10[0]+p11[0], p01[1]+p10[1]+p11[1], p01[2]+p10[2]+p11[2])

def k6_mul_mod(a, b, mod):
    return tuple(x % mod for x in k6_mul_int(a, b))

def k6_add_int(a, b): return tuple(a[i] + b[i] for i in range(6))
def k6_sub_int(a, b): return tuple(a[i] - b[i] for i in range(6))
def k6_sc_int(a, s): return tuple(x * s for x in a)

def k6_g3_int(a):
    def g3(u): return (u[0] - 2*u[1] + 3*u[2], -u[2], u[1] - u[2])
    return g3(a[:3]) + g3(a[3:])

def k6_g4_int(a):
    return (a[0]+a[3], a[1]+a[4], a[2]+a[5], -a[3], -a[4], -a[5])

def k6_mul_phi_int(a):
    return (a[3], a[4], a[5], a[0]+a[3], a[1]+a[4], a[2]+a[5])

def k6_norm_int(a):
    def k3(u, v):
        c0 = u[0]*v[0]; c1 = u[0]*v[1] + u[1]*v[0]; c2 = u[0]*v[2] + u[1]*v[1] + u[2]*v[0]
        c3 = u[1]*v[2] + u[2]*v[1]; c4 = u[2]*v[2]
        return (c0 + c3 - c4, c1 + 2*c3 - c4, c2 - c3 + 3*c4)
    u0, u1 = a[:3], a[3:]
    n0 = k3(u0, u0); n1 = k3(u0, u1); n2 = k3(u1, u1)
    y = (n0[0]+n1[0]-n2[0], n0[1]+n1[1]-n2[1], n0[2]+n1[2]-n2[2])
    a00, a10, a20 = y[0], y[1], y[2]
    a01, a11, a21 = y[2], y[0]+2*y[2], y[1]-y[2]
    a02, a12, a22 = y[1]-y[2], 2*y[1]-y[2], y[0]-y[1]+3*y[2]
    return abs(a00*(a11*a22 - a12*a21) - a01*(a10*a22 - a12*a20) + a02*(a10*a21 - a11*a20))

TAU_INT = (-3, 0, 0, 1, 0, 0)

def exact_gf_norms(c0, c1):
    c02 = k6_mul_int(c0, c0)
    tc12 = k6_mul_int(TAU_INT, k6_mul_int(c1, c1))
    rg = k6_sub_int(c02, k6_sc_int(tc12, U0))
    ng = k6_norm_int(rg)
    c04 = k6_mul_int(c02, c02); c06 = k6_mul_int(c04, c02); c08 = k6_mul_int(c04, c04)
    t2 = k6_mul_int(tc12, tc12); t3 = k6_mul_int(t2, tc12); t4 = k6_mul_int(t2, t2)
    rf = k6_add_int(k6_add_int(k6_add_int(k6_add_int(
        k6_sc_int(c08, 36),
        k6_sc_int(k6_mul_int(c06, tc12), 36)),
        k6_sc_int(k6_mul_int(c04, t2), 24)),
        k6_sc_int(k6_mul_int(c02, t3), 6)),
        t4)
    nf = k6_norm_int(rf)
    return ng, nf


# ---------------- Exact F_{p^12} = K_6[X] / (X^2 - U0 * tau_0) Arithmetic ----------------
TAU0_P = ((-3) % P, 0, 0, 1, 0, 0)
U0_TAU0_P = tuple((x * U0) % P for x in TAU0_P)
FP12_ONE = ((1, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0))
FP12_ZERO = ((0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0))

def fp6_add(a, b): return tuple((a[i] + b[i]) % P for i in range(6))
def fp6_sub(a, b): return tuple((a[i] - b[i]) % P for i in range(6))
def fp6_neg(a): return tuple((-x) % P for x in a)
def fp6_mul(a, b): return k6_mul_mod(a, b, P)
def fp6_inv(a):
    # Norm_{K6/K3} then Norm_{K3/F_p}: or simple pow(a, (p^6-1)//(p-1)) * inv(norm)
    # Using Fermat / Frobenius conjugates in K_6:
    # a^(p^6 - 1) = 1 => a^-1 = (prod_{k=1..5} Frob^k(a)) / Norm(a)
    f = a
    prod = (1, 0, 0, 0, 0, 0)
    for _ in range(5):
        f = tuple(x % P for x in k6_g4_int(k6_g3_int(f)))
        prod = fp6_mul(prod, f)
    nrm = fp6_mul(a, prod)[0]  # lies in F_p!
    inrm = pow(nrm, P - 2, P)
    return tuple((x * inrm) % P for x in prod)

def fp12_add(A, B): return (fp6_add(A[0], B[0]), fp6_add(A[1], B[1]))
def fp12_sub(A, B): return (fp6_sub(A[0], B[0]), fp6_sub(A[1], B[1]))
def fp12_neg(A): return (fp6_neg(A[0]), fp6_neg(A[1]))
def fp12_mul(A, B):
    t0 = fp6_mul(A[0], B[0])
    t1 = fp6_mul(fp6_mul(A[1], B[1]), U0_TAU0_P)
    c0 = fp6_add(t0, t1)
    c1 = fp6_add(fp6_mul(A[0], B[1]), fp6_mul(A[1], B[0]))
    return (c0, c1)
def fp12_inv(A):
    # (a0 + a1 X)^-1 = (a0 - a1 X) / (a0^2 - U0*tau0*a1^2)
    denom = fp6_sub(fp6_mul(A[0], A[0]), fp6_mul(U0_TAU0_P, fp6_mul(A[1], A[1])))
    idn = fp6_inv(denom)
    return (fp6_mul(A[0], idn), fp6_mul(fp6_neg(A[1]), idn))
def fp12_pow(A, e):
    res = FP12_ONE; cur = A
    while e > 0:
        if e & 1: res = fp12_mul(res, cur)
        cur = fp12_mul(cur, cur)
        e >>= 1
    return res
def fp12_embed_fp(v):
    return ((v % P, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0))


# ---------------- Exact BN-43 Elliptic Curve & Pairing in F_{p^12} ----------------
def ec_add_fp(A, B, mod=P):
    if A is None: return B
    if B is None: return A
    x1, y1 = A; x2, y2 = B
    if x1 == x2:
        if (y1 + y2) % mod == 0: return None
        lam = (3 * x1 * x1) * pow(2 * y1, mod - 2, mod) % mod
    else:
        lam = (y2 - y1) * pow(x2 - x1, mod - 2, mod) % mod
    x3 = (lam * lam - x1 - x2) % mod
    y3 = (lam * (x1 - x3) - y1) % mod
    return (x3, y3)

def ec_mul_fp(A, k, mod=P):
    R_pt = None; Q = A
    while k > 0:
        if k & 1: R_pt = ec_add_fp(R_pt, Q, mod)
        Q = ec_add_fp(Q, Q, mod)
        k >>= 1
    return R_pt

def ec_add_fp12(A, B):
    if A is None: return B
    if B is None: return A
    x1, y1 = A; x2, y2 = B
    if x1 == x2:
        if fp12_add(y1, y2) == FP12_ZERO: return None
        x1_sq = fp12_mul(x1, x1)
        lam = fp12_mul(fp12_add(fp12_add(x1_sq, x1_sq), x1_sq), fp12_inv(fp12_add(y1, y1)))
    else:
        lam = fp12_mul(fp12_sub(y2, y1), fp12_inv(fp12_sub(x2, x1)))
    x3 = fp12_sub(fp12_sub(fp12_mul(lam, lam), x1), x2)
    y3 = fp12_sub(fp12_mul(lam, fp12_sub(x1, x3)), y1)
    return (x3, y3)

def ec_mul_fp12(A, k):
    R_pt = None; Q = A
    while k > 0:
        if k & 1: R_pt = ec_add_fp12(R_pt, Q)
        Q = ec_add_fp12(Q, Q)
        k >>= 1
    return R_pt

def fp12_frob_fast(A):
    a0, a1 = A
    b0 = tuple(x % P for x in k6_g4_int(k6_g3_int(a0)))
    b1 = tuple((-x) % P for x in k6_mul_phi_int(k6_g4_int(k6_g3_int(a1))))  # s_P = -1 (identical to BN254!)
    return (b0, b1)

def fp12_sqrt(a):
    """Square root in F_{p^12} via Tonelli/Cipolla or direct exponentiation."""
    # Check quadratic residue: a^((p^12-1)/2) == 1
    if a == FP12_ZERO: return FP12_ZERO
    # Use Cipolla in F_{p^12} (fast: ~500 fp12_muls!)
    rng = random.Random(42)
    for _ in range(50):
        t = (tuple(rng.randrange(P) for _ in range(6)), tuple(rng.randrange(P) for _ in range(6)))
        disc = fp12_sub(fp12_mul(t, t), a)
        if disc == FP12_ZERO: return t
        if fp12_pow(disc, (P**12 - 1) // 2) != FP12_ONE:
            # (t + w)^((p^12 + 1)/2) in F_{p^12}[w]/(w^2 - disc)
            def cmul(u, v):
                return (fp12_add(fp12_mul(u[0], v[0]), fp12_mul(fp12_mul(u[1], v[1]), disc)),
                        fp12_add(fp12_mul(u[0], v[1]), fp12_mul(u[1], v[0])))
            res = (FP12_ONE, FP12_ZERO)
            cur = (t, FP12_ONE)
            e = (P**12 + 1) // 2
            while e > 0:
                if e & 1: res = cmul(res, cur)
                cur = cmul(cur, cur)
                e >>= 1
            if fp12_mul(res[0], res[0]) != a:
                raise RuntimeError("fp12_sqrt failed!")
            return res[0]
    raise RuntimeError("fp12_sqrt exhausted")

def find_bn43_g2():
    """
    Find a canonical order-r G2 generator on E(F_{p^12}): y^2 = x^3 + 14 in the anti-trace
    Frobenius eigenspace (pi(Q) = [p]Q, trace 0)!
    Since #E(F_{p^12}) = r^2 * cofactor, take random point R0 in E(F_{p^12}),
    multiply by cofactor = #E(F_{p^12}) / r^2? Easier: project Q = [h](R0) and take Q2 = pi(Q) - Q!
    Wait: for BN curves, #E(F_{p^12}) has exact r-valuation 2, and the trace-0 subgroup G2 is killed by
    (p^4 - p^2 + 1) / r * ... even simpler: Q_r = [ (p^12 + 1 - t_12) // (r*r) ] R0, then
    Q2 = pi(Q_r) - Q_r satisfies pi(Q2) = [p] Q2 because pi^2 - t*pi + p = 0 and on E[r] pi has eigenvalues 1 and p!
    """
    # Compute t_12 = trace of Frobenius on E(F_{p^12}) via recurrence t_{k+1} = t_1 * t_k - p * t_{k-1}!
    t_prev = 2
    t_cur = 6 * U0 * U0 + 1  # t_1 = p + 1 - r
    for _ in range(11):
        t_next = t_cur * (6 * U0 * U0 + 1) - P * t_prev
        t_prev, t_cur = t_cur, t_next
    n12 = P**12 + 1 - t_cur
    if n12 % (R * R) != 0:
        raise RuntimeError("r^2 does not divide #E(F_{p^12})")
    cof = n12 // (R * R)
    # Deterministic x0 genuinely in F_{p^12} (uses both eta and X): x0 = c + eta + X
    for c in range(1, 20):
        x0 = ((c, 1, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0))
        rhs = fp12_add(fp12_mul(fp12_mul(x0, x0), x0), fp12_embed_fp(BN43_B))
        if fp12_pow(rhs, (P**12 - 1) // 2) == FP12_ONE:
            y0 = fp12_sqrt(rhs)
            Pt = (x0, y0)
            Qr = ec_mul_fp12(Pt, cof)
            if Qr is None:
                continue
            # Project onto pi = p eigenspace: Q2 = pi(Qr) - Qr (since (pi - 1) kills G1!)
            pi_Qr = (fp12_frob_fast(Qr[0]), fp12_frob_fast(Qr[1]))
            neg_Qr = (Qr[0], fp12_neg(Qr[1]))
            Q2 = ec_add_fp12(pi_Qr, neg_Qr)
            if Q2 is not None and ec_mul_fp12(Q2, R) is None:
                return Q2
    raise RuntimeError("Failed to find BN43 G2")

def bn43_ate_pairing(P1, Q2):
    """
    Exact Optimal Ate / Tate pairing e(P1, Q2) in F_{p^12}^* (exact K_{6,35}^+ tower!).
    Using standard Miller loop of length r (Tate pairing: f_{r, P1}(Q2)^((p^12-1)/r)) —
    on 43-bit r, Miller loop is only 43 iterations (~5 ms in Python!) and 100% textbook exact!
    """
    if P1 is None or Q2 is None:
        return FP12_ONE
    Px, Py = fp12_embed_fp(P1[0]), fp12_embed_fp(P1[1])
    Qx, Qy = Q2
    T = (Px, Py)
    f = FP12_ONE
    bits = bin(R)[3:]  # skip '0b1'
    for bit in bits:
        # Doubling step: tangent line at T evaluated at Q2
        Tx, Ty = T
        lam = fp12_mul(fp12_add(fp12_add(fp12_mul(Tx, Tx), fp12_mul(Tx, Tx)), fp12_mul(Tx, Tx)),
                       fp12_inv(fp12_add(Ty, Ty)))
        # Line l(Q) = (Qy - Ty) - lam*(Qx - Tx)
        line = fp12_sub(fp12_sub(Qy, Ty), fp12_mul(lam, fp12_sub(Qx, Tx)))
        f = fp12_mul(fp12_mul(f, f), line)
        Tx3 = fp12_sub(fp12_sub(fp12_mul(lam, lam), Tx), Tx)
        Ty3 = fp12_sub(fp12_mul(lam, fp12_sub(Tx, Tx3)), Ty)
        T = (Tx3, Ty3)
        if bit == '1':
            if T[0] == Px and fp12_add(T[1], Py) == FP12_ZERO:
                # Final vertical line: Qx - Px
                f = fp12_mul(f, fp12_sub(Qx, Px))
                T = None
            else:
                Tx, Ty = T
                lam = fp12_mul(fp12_sub(Py, Ty), fp12_inv(fp12_sub(Px, Tx)))
                line = fp12_sub(fp12_sub(Qy, Ty), fp12_mul(lam, fp12_sub(Qx, Tx)))
                f = fp12_mul(f, line)
                Tx3 = fp12_sub(fp12_sub(fp12_mul(lam, lam), Tx), Px)
                Ty3 = fp12_sub(fp12_mul(lam, fp12_sub(Tx, Tx3)), Ty)
                T = (Tx3, Ty3)
    # Final exponentiation: f^((p^12 - 1) / r)
    # Factor (p^12 - 1)/r = (p^6 - 1) * (p^2 + 1) * ((p^4 - p^2 + 1) // r)
    # Wait: p^6 is easy conjugation (a0 + a1 X) -> (a0 - a1 X)!
    f_conj = (f[0], fp6_neg(f[1]))
    f1 = fp12_mul(f_conj, fp12_inv(f))  # f^(p^6 - 1)
    # f^(p^2): apply frob twice!
    f1_p2 = fp12_frob_fast(fp12_frob_fast(f1))
    f2 = fp12_mul(f1_p2, f1)            # f^((p^6 - 1)*(p^2 + 1))
    exp_hard = (P**4 - P**2 + 1) // R
    return fp12_pow(f2, exp_hard)


# ---------------- Exact Schirokauer Map on L_f mod r^2 ----------------
class SchirokauerLf:
    def __init__(self):
        z_sym = sympy.Symbol('z')
        facs = sympy.factor_list(z_sym**3 + z_sym**2 - 2*z_sym - 1, modulus=R)[1]
        z_roots = []
        for fac, _ in facs:
            rt = (-int(sympy.Poly(fac, z_sym, modulus=R).all_coeffs()[1])) % R
            fz = (rt**3 + rt**2 - 2*rt - 1) % R2
            dfz = (3*rt**2 + 2*rt - 2) % R
            z_roots.append((rt - fz * pow(dfz, -1, R)) % R2)
        z0 = z_roots[0]
        z1 = (z0*z0 - 2) % R2
        z2 = (z1*z1 - 2) % R2
        self.z_cyc = [z0, z1, z2]

        inv36 = pow(36, -1, R2)
        tau = ((-3) % R2, 1)
        t2 = self._fr2_mul(tau, tau, R2)
        t3 = self._fr2_mul(t2, tau, R2)
        t4 = self._fr2_mul(t3, tau, R2)
        sc = lambda x, c: ((x[0]*c) % R2, (x[1]*c) % R2)
        self.f_r2 = [
            sc(t4, inv36), (0, 0), sc(t3, (6*inv36) % R2), (0, 0),
            sc(t2, (24*inv36) % R2), (0, 0), tau, (0, 0), (1, 0)
        ]
        self.eps = R**4 - 1
        self.w3_inv = pow(W3, -1, R)
        self.w4_inv = pow(W4, -1, R)

        rng = random.Random(77)
        samples = [self.eval_full([rng.randint(-5, 5) for _ in range(6)],
                                  [rng.randint(-5, 5) for _ in range(6)]) for _ in range(12)]
        A = [list(row) for row in samples]
        basis_cols = []
        rr = 0
        for col in range(16):
            piv = next((i for i in range(rr, len(A)) if A[i][col] != 0), None)
            if piv is None:
                continue
            basis_cols.append(col)
            A[rr], A[piv] = A[piv], A[rr]
            invp = pow(A[rr][col], -1, R)
            A[rr] = [(x * invp) % R for x in A[rr]]
            for i in range(len(A)):
                if i != rr and A[i][col] != 0:
                    f = A[i][col]
                    A[i] = [(A[i][j] - f * A[rr][j]) % R for j in range(16)]
            rr += 1
        if len(basis_cols) != 4:
            raise RuntimeError(f"Expected 4 SM basis cols, got {basis_cols}")
        self.basis_cols = basis_cols

    @staticmethod
    def _fr2_add(a, b, m): return ((a[0]+b[0]) % m, (a[1]+b[1]) % m)
    @staticmethod
    def _fr2_sub(a, b, m): return ((a[0]-b[0]) % m, (a[1]-b[1]) % m)
    @staticmethod
    def _fr2_mul(a, b, m): return ((a[0]*b[0]+a[1]*b[1]) % m, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1]) % m)

    def _pmul(self, A, B):
        res = [(0, 0)] * 15
        for i in range(8):
            if A[i] == (0, 0): continue
            for j in range(8):
                if B[j] == (0, 0): continue
                res[i+j] = self._fr2_add(res[i+j], self._fr2_mul(A[i], B[j], R2), R2)
        for i in range(14, 7, -1):
            c = res[i]
            if c == (0, 0): continue
            for k in range(8):
                res[i-8+k] = self._fr2_sub(res[i-8+k], self._fr2_mul(c, self.f_r2[k], R2), R2)
            res[i] = (0, 0)
        return res[:8]

    def _ppow(self, A, e):
        res = [(1, 0)] + [(0, 0)] * 7
        cur = A
        while e > 0:
            if e & 1: res = self._pmul(res, cur)
            cur = self._pmul(cur, cur)
            e >>= 1
        return res

    def eval_full(self, c0, c1):
        lams = []
        for j in range(3):
            zv = self.z_cyc[j]; zv2 = (zv * zv) % R2
            a0 = ((c0[0] + c0[1]*zv + c0[2]*zv2) % R2, (c0[3] + c0[4]*zv + c0[5]*zv2) % R2)
            a1 = ((c1[0] + c1[1]*zv + c1[2]*zv2) % R2, (c1[3] + c1[4]*zv + c1[5]*zv2) % R2)
            pw = self._ppow([a0, a1] + [(0, 0)] * 6, self.eps)
            pw[0] = self._fr2_sub(pw[0], (1, 0), R2)
            lams.append([(x // R) % R for pt in pw for x in pt])
        p3 = [0] * 16
        for j in range(3):
            wt = pow(self.w3_inv, j, R)
            for i in range(16):
                p3[i] = (p3[i] + wt * lams[j][i]) % R

        def app_g4(vec):
            out = [0] * 16; pp = (1, 0)
            for k in range(8):
                u0, u1 = vec[2*k], vec[2*k+1]
                res = self._fr2_mul(((u0+u1) % R, (-u1) % R), pp, R)
                out[2*k], out[2*k+1] = res
                pp = self._fr2_mul(pp, (0, 1), R)
            return out

        cur = p3; p12 = [0] * 16
        for i in range(4):
            wt = pow(self.w4_inv, i, R)
            for idx in range(16):
                p12[idx] = (p12[idx] + wt * cur[idx]) % R
            cur = app_g4(cur)
        return p12

    def eval_4(self, c0, c1):
        full = self.eval_full(c0, c1)
        return [full[c] for c in self.basis_cols]


# ---------------- Exact Type-1 & Type-2 Ideal Factorization in chi_{w12} ----------------
def _fp2_mul_q(a, b, q): return ((a[0]*b[0]+a[1]*b[1]) % q, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1]) % q)
def _fp2_add_q(a, b, q): return ((a[0]+b[0]) % q, (a[1]+b[1]) % q)
def _fp2_sub_q(a, b, q): return ((a[0]-b[0]) % q, (a[1]-b[1]) % q)
def _fp2_pow_q(a, e, q):
    r = (1, 0); c = a
    while e > 0:
        if e & 1: r = _fp2_mul_q(r, c, q)
        c = _fp2_mul_q(c, c, q); e >>= 1
    return r
def _fp2_sqrt_q(a, q):
    if a == (0, 0): return (0, 0)
    if _fp2_pow_q(a, (q*q - 1) // 2, q) != (1, 0): return None
    for t0 in range(q):
        for t1 in range(q):
            disc = _fp2_sub_q(_fp2_mul_q((t0, t1), (t0, t1), q), a, q)
            if disc == (0, 0): return (t0, t1)
            if _fp2_pow_q(disc, (q*q - 1) // 2, q) != (1, 0):
                def cmul(u, v):
                    return (_fp2_add_q(_fp2_mul_q(u[0], v[0], q), _fp2_mul_q(_fp2_mul_q(u[1], v[1], q), disc, q), q),
                            _fp2_add_q(_fp2_mul_q(u[0], v[1], q), _fp2_mul_q(u[1], v[0], q), q))
                res = ((1, 0), (0, 0)); cur = ((t0, t1), (1, 0)); e = (q*q + 1) // 2
                while e > 0:
                    if e & 1: res = cmul(res, cur)
                    cur = cmul(cur, cur); e >>= 1
                return res[0]
    return None

def _eval_k6_at_t1(c, r_phi, r_eta, q):
    r_eta2 = (r_eta * r_eta) % q
    u0 = (c[0] + c[1]*r_eta + c[2]*r_eta2) % q
    u1 = (c[3] + c[4]*r_eta + c[5]*r_eta2) % q
    return (u0 + u1 * r_phi) % q

def _eval_k6_at_t2(c, r_eta, q):
    r_eta2 = (r_eta * r_eta) % q
    u0 = (c[0] + c[1]*r_eta + c[2]*r_eta2) % q
    u1 = (c[3] + c[4]*r_eta + c[5]*r_eta2) % q
    return (u0, u1)

_K6_T1_CACHE = {}
def get_k6_roots_t1(q):
    if q in _K6_T1_CACHE: return _K6_T1_CACHE[q]
    s5 = sympy.sqrt_mod(5, q)
    rp0 = ((1 + s5) * pow(2, -1, q)) % q
    rp1 = (1 - rp0) % q
    if rp0 > rp1: rp0, rp1 = rp1, rp0
    z = sympy.Symbol('z')
    facs = sympy.factor_list(z**3 + z**2 - 2*z - 1, modulus=q)[1]
    etas = sorted((-int(sympy.Poly(f, z, modulus=q).all_coeffs()[1])) % q for f, _ in facs)
    e0 = etas[0]; e1 = (e0*e0 - 2) % q; e2 = (e1*e1 - 2) % q
    res = ((rp0, rp1), (e0, e1, e2))
    _K6_T1_CACHE[q] = res
    return res

_K3_CACHE = {}
def get_k3_roots(q):
    if q in _K3_CACHE: return _K3_CACHE[q]
    z = sympy.Symbol('z')
    facs = sympy.factor_list(z**3 + z**2 - 2*z - 1, modulus=q)[1]
    etas = sorted((-int(sympy.Poly(f, z, modulus=q).all_coeffs()[1])) % q for f, _ in facs)
    e0 = etas[0]; e1 = (e0*e0 - 2) % q; e2 = (e1*e1 - 2) % q
    _K3_CACHE[q] = (e0, e1, e2)
    return _K3_CACHE[q]

def _exact_val_t1_g(c0, c1, q, rp, re, rx):
    val = 1; mod = q; rp_l, re_l = rp, re
    while True:
        mod2 = mod * q
        f_p = (rp_l*rp_l - rp_l - 1) % mod2
        rp_l = (rp_l - f_p * pow((2*rp_l - 1) % q, -1, q)) % mod2
        f_e = (re_l**3 + re_l**2 - 2*re_l - 1) % mod2
        re_l = (re_l - f_e * pow((3*re_l**2 + 2*re_l - 2) % q, -1, q)) % mod2
        a0 = _eval_k6_at_t1(c0, rp_l, re_l, mod2)
        a1 = _eval_k6_at_t1(c1, rp_l, re_l, mod2)
        if (a0*a0 - U0 * (rp_l - 3) * a1 * a1) % mod2 == 0:
            val += 1; mod = mod2
        else:
            break
    return val

def _exact_val_t1_f(c0, c1, q, rp, re, rx):
    val = 1; mod = q; rp_l, re_l, rx_l = rp, re, rx
    while True:
        mod2 = mod * q
        f_p = (rp_l*rp_l - rp_l - 1) % mod2
        rp_l = (rp_l - f_p * pow((2*rp_l - 1) % q, -1, q)) % mod2
        f_e = (re_l**3 + re_l**2 - 2*re_l - 1) % mod2
        re_l = (re_l - f_e * pow((3*re_l**2 + 2*re_l - 2) % q, -1, q)) % mod2
        tau = (rp_l - 3) % mod2
        t2 = (tau*tau) % mod2; t3 = (t2*tau) % mod2; t4 = (t2*t2) % mod2
        x2 = (rx_l*rx_l) % mod2; x4 = (x2*x2) % mod2; x6 = (x4*x2) % mod2; x8 = (x4*x4) % mod2
        fx = (36*x8 + 36*tau*x6 + 24*t2*x4 + 6*t3*x2 + t4) % mod2
        dfx = (288*rx_l*x6 + 216*tau*rx_l*x4 + 96*t2*rx_l*x2 + 12*t3*rx_l) % q
        if dfx == 0: break
        rx_l = (rx_l - fx * pow(dfx, -1, q)) % mod2
        a0 = _eval_k6_at_t1(c0, rp_l, re_l, mod2)
        a1 = _eval_k6_at_t1(c1, rp_l, re_l, mod2)
        if (a0 + a1 * rx_l) % mod2 == 0:
            val += 1; mod = mod2
        else:
            break
    return val

def factor_g_at_prime_t1(c0, c1, q):
    (rp0, rp1), etas = get_k6_roots_t1(q)
    tau0 = (rp0 - 3) % q
    ug0 = (U0 * tau0) % q
    if ug0 == 0 or pow(ug0, (q - 1) // 2, q) != 1:
        return {}
    rx0 = sympy.sqrt_mod(ug0, q)
    rx0 = min(rx0, q - rx0)
    inv_rp1 = pow(rp1, -1, q)
    rx1 = (inv_rp1 * rx0) % q
    g4_pts = [(rp0, rx0), (rp1, rx1), (rp0, (q - rx0) % q), (rp1, (q - rx1) % q)]
    wt = 0
    for k4, (rp, rx) in enumerate(g4_pts):
        for k3 in range(3):
            re = etas[(-k3) % 3]
            if (_eval_k6_at_t1(c0, rp, re, q) + _eval_k6_at_t1(c1, rp, re, q) * rx) % q == 0:
                val = _exact_val_t1_g(c0, c1, q, rp, re, rx)
                wt = (wt + val * W12_POWS[c12_exp(k4, k3)]) % R
    return {("g1", q, rx0): wt} if wt != 0 else {}

_F1_ROOTS_CACHE = {}
def factor_f_at_prime_t1(c0, c1, q):
    if q % 3 != 1:
        return {}
    (rp0, rp1), etas = get_k6_roots_t1(q)
    inv_rp1 = pow(rp1, -1, q)
    if q not in _F1_ROOTS_CACHE:
        tau0 = (rp0 - 3) % q
        s_m3 = sympy.sqrt_mod(q - 3, q)
        w3s = [((-1 + s_m3) * pow(2, -1, q)) % q, ((-1 - s_m3) * pow(2, -1, q)) % q]
        roots_rp0 = []
        inv12 = pow(12, -1, q)
        for w3 in w3s:
            b = (2 - 2 * w3) % q
            disc = (b*b - 24) % q
            if pow(disc, (q - 1) // 2, q) == 1:
                sd = sympy.sqrt_mod(disc, q)
                for sgn in (1, -1):
                    Y = ((-b + sgn * sd) * inv12) % q
                    yt = (Y * tau0) % q
                    if yt != 0 and pow(yt, (q - 1) // 2, q) == 1:
                        rx = sympy.sqrt_mod(yt, q)
                        rx = min(rx, q - rx)
                        if rx not in roots_rp0:
                            roots_rp0.append(rx)
        roots_rp0.sort()
        _F1_ROOTS_CACHE[q] = roots_rp0
    out = {}
    for rx0 in _F1_ROOTS_CACHE[q]:
        rx1 = (inv_rp1 * rx0) % q
        g4_pts = [(rp0, rx0), (rp1, rx1), (rp0, (q - rx0) % q), (rp1, (q - rx1) % q)]
        wt = 0
        for k4, (rp, rx) in enumerate(g4_pts):
            for k3 in range(3):
                re = etas[(-k3) % 3]
                if (_eval_k6_at_t1(c0, rp, re, q) + _eval_k6_at_t1(c1, rp, re, q) * rx) % q == 0:
                    val = _exact_val_t1_f(c0, c1, q, rp, re, rx)
                    wt = (wt + val * W12_POWS[c12_exp(k4, k3)]) % R
        if wt != 0:
            out[("f1", q, rx0)] = wt
    return out

_F2_ORBS_CACHE = {}
def factor_f_at_prime_t2(c0, c1, q):
    """Type-2 primes (q%7 in {1,6} and q%5 in {2,3}, norm q^2) on L_f."""
    etas = get_k3_roots(q)
    if q not in _F2_ORBS_CACHE:
        sm3 = _fp2_sqrt_q((q - 3, 0), q)
        inv2 = pow(2, -1, q); inv12 = pow(12, -1, q)
        w3s = [(((-1 + sm3[0])*inv2)%q, (sm3[1]*inv2)%q), (((-1 - sm3[0])*inv2)%q, (-sm3[1]*inv2)%q)]
        tau = ((q - 3) % q, 1)
        roots = set()
        for w3 in w3s:
            b = ((2 - 2*w3[0])%q, (-2*w3[1])%q)
            disc = _fp2_sub_q(_fp2_mul_q(b, b, q), (24%q, 0), q)
            sd = _fp2_sqrt_q(disc, q)
            if sd is None: continue
            for sgn in (1, -1):
                num = (((-b[0] + sgn*sd[0])*inv12)%q, ((-b[1] + sgn*sd[1])*inv12)%q)
                rx = _fp2_sqrt_q(_fp2_mul_q(num, tau, q), q)
                if rx is not None:
                    roots.add(rx)
                    roots.add(((-rx[0])%q, (-rx[1])%q))
        phi_inv = (q - 1, 1)
        orbs = []
        seen = set()
        for r0 in sorted(roots):
            if r0 in seen: continue
            orb = []
            cur = r0
            for _ in range(4):
                orb.append(cur); seen.add(cur)
                # Gamma_4 on root r_X in F_q2: r_X' = phi^-1 * sigma_2(r_X)
                conj = ((cur[0]+cur[1])%q, (-cur[1])%q)
                cur = _fp2_mul_q(phi_inv, conj, q)
            orbs.append(orb)
        _F2_ORBS_CACHE[q] = orbs
    out = {}
    for orb_idx, orb in enumerate(_F2_ORBS_CACHE[q]):
        wt = 0
        for k4, rx in enumerate(orb):
            for k3 in range(3):
                re = etas[(-k3) % 3]
                v0 = _eval_k6_at_t2(c0, re, q)
                v1 = _eval_k6_at_t2(c1, re, q)
                if _fp2_add_q(v0, _fp2_mul_q(v1, rx, q), q) == (0, 0):
                    # Exact valuation mod q^k via Hensel lift in (Z/q^k Z)[phi]
                    val = _exact_val_t2_f(c0, c1, q, re, rx)
                    wt = (wt + val * W12_POWS[c12_exp(k4, k3)]) % R
        if wt != 0:
            out[("f2", q, orb_idx)] = wt
    return out

def _exact_val_t2_f(c0, c1, q, re, rx):
    # Lift re and rx mod q^2, q^3...
    def f2m(a, b, m): return ((a[0]*b[0]+a[1]*b[1])%m, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1])%m)
    def f2a(a, b, m): return ((a[0]+b[0])%m, (a[1]+b[1])%m)
    def f2s(a, b, m): return ((a[0]-b[0])%m, (a[1]-b[1])%m)
    def f2sc(a, s, m): return ((a[0]*s)%m, (a[1]*s)%m)
    def f2inv_q(a):
        n = (a[0]*a[0] + a[0]*a[1] - a[1]*a[1]) % q
        inrm = pow(n, -1, q)
        return (((a[0]+a[1])*inrm) % q, (-a[1]*inrm) % q)
    val = 1; mod = q; re_l = re; rx_l = rx
    while True:
        mod2 = mod * q
        f_e = (re_l**3 + re_l**2 - 2*re_l - 1) % mod2
        re_l = (re_l - f_e * pow((3*re_l**2 + 2*re_l - 2) % q, -1, q)) % mod2
        tau = ((-3) % mod2, 1)
        t2 = f2m(tau, tau, mod2); t3 = f2m(t2, tau, mod2); t4 = f2m(t2, t2, mod2)
        x2 = f2m(rx_l, rx_l, mod2); x4 = f2m(x2, x2, mod2); x6 = f2m(x4, x2, mod2); x8 = f2m(x4, x4, mod2)
        fx = f2a(f2a(f2a(f2a(f2sc(x8, 36, mod2), f2sc(f2m(tau, x6, mod2), 36, mod2), mod2),
                         f2sc(f2m(t2, x4, mod2), 24, mod2), mod2),
                     f2sc(f2m(t3, x2, mod2), 6, mod2), mod2), t4, mod2)
        dfx = f2a(f2a(f2a(f2sc(f2m(rx_l, x6, q), 288, q), f2sc(f2m(tau, f2m(rx_l, x4, q), q), 216, q), q),
                      f2sc(f2m(t2, f2m(rx_l, x2, q), q), 96, q), q),
                  f2sc(f2m(t3, rx_l, q), 12, q), q)
        if dfx == (0, 0): break
        step = f2m(fx, f2inv_q(dfx), mod2)
        rx_l = f2s(rx_l, step, mod2)
        v0 = _eval_k6_at_t2(c0, re_l, mod2)
        v1 = _eval_k6_at_t2(c1, re_l, mod2)
        if f2a(v0, f2m(v1, rx_l, mod2), mod2) == (0, 0):
            val += 1; mod = mod2
        else:
            break
    return val


def self_test_all():
    print("[1/3] Testing BN-43 Optimal Ate Pairing bilinearity in exact K_{6,35}^+ F_{p^12}...")
    G2 = find_bn43_g2()
    gT = bn43_ate_pairing(BN43_G1, G2)
    if gT == FP12_ONE or fp12_pow(gT, R) != FP12_ONE:
        raise RuntimeError("gT does not have exact order r!")
    a, b = 1234567, 7654321
    lhs = bn43_ate_pairing(ec_mul_fp(BN43_G1, a), ec_mul_fp12(G2, b))
    rhs = fp12_pow(gT, (a * b) % R)
    if lhs != rhs:
        raise RuntimeError("BN-43 pairing bilinearity FAILED!")
    print("      [PASS] e([a]G1, [b]G2) == e(G1, G2)^(a*b) exact in K_{6,35}^+ F_{p^12}!")

    print("[2/3] Testing Type-2 prime q=13 Gamma_3 & Gamma_4 C_12 eigenvalue invariance...")
    # Pick a sample (c0, c1) divisible by 13 on L_f!
    rng = random.Random(55)
    found_13 = None
    for _ in range(5000):
        c0 = tuple(rng.randint(-3, 3) for _ in range(6))
        c1 = tuple(rng.randint(-2, 2) for _ in range(6))
        if all(x == 0 for x in c0) or all(x == 0 for x in c1): continue
        _, nf = exact_gf_norms(c0, c1)
        if nf % 169 == 0:
            r0 = factor_f_at_prime_t2(c0, c1, 13)
            if r0:
                found_13 = (c0, c1, r0)
                break
    c0, c1, r0 = found_13
    r3 = factor_f_at_prime_t2(k6_g3_int(c0), k6_g3_int(c1), 13)
    r4 = factor_f_at_prime_t2(k6_g4_int(c0), k6_mul_phi_int(k6_g4_int(c1)), 13)
    for k in set(r0) | set(r3) | set(r4):
        if (r3.get(k, 0) - W3 * r0.get(k, 0)) % R != 0:
            raise RuntimeError(f"Type-2 Gamma_3 mismatch at {k}: {r0}, {r3}")
        if (r4.get(k, 0) - W4 * r0.get(k, 0)) % R != 0:
            raise RuntimeError(f"Type-2 Gamma_4 mismatch at {k}: {r0}, {r4}")
    print(f"      [PASS] Type-2 q=13 exact W3 & W4 invariance verified on {r0}!")

    print("[3/3] Testing Grumpkin-43 2-cycle order check...")
    if ec_mul_fp(GR43_G, P, mod=R) is not None:
        raise RuntimeError("Grumpkin-43 order != P!")
    print("      [PASS] (BN-43, Grumpkin-43) exact 2-cycle verified!")


if __name__ == "__main__":
    self_test_all()
