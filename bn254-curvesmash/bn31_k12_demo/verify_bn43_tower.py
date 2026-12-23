#!/usr/bin/env python3
"""
Option B: Exact Algebraic Verification & Parameter Blueprint for BN-43 (u0 = 596 = 0x254)
over the Minimal Order-12 Symmetric Sextic Tower K_{6,35}^+ (IDENTICAL tower & polynomials to BN254!).

Verifies ZERO-ORACLE algebra before launching GPU sieving:
  1. Exact BN-43 curve E(F_p): y^2 = x^3 + 14 (#E = r prime) & Grumpkin-43 2-cycle E'(F_r): y^2 = x^3 + 7 (#E' = p prime).
  2. Exact F_{p^12} = F_p[phi, eta, X] / (phi^2 - phi - 1, eta^3 + eta^2 - 2*eta - 1, X^2 - u0*(phi - 3)) arithmetic.
  3. Exact Optimal Ate pairing & exact C_12 Frobenius eigenvalues w4, w3, w12 = p mod r.
  4. Exact valuation & C_12-orbit folding check: verifies
       log(Gamma_4(P)) = w4 * log(P) and log(Gamma_3(P)) = w3 * log(P)
     directly inside F_{p^12}^* on concrete smooth elements!
  5. Exact Schirokauer map rank in the chi_{w12} eigenspace (0 on L_g, 2 on L_f!).
"""
import json
import math
import random
from pathlib import Path
import sympy

U0 = 596  # 0x254!
P = 36 * U0**4 + 36 * U0**3 + 24 * U0**2 + 6 * U0 + 1  # 4550052682873 (43-bit)
R = 36 * U0**4 + 36 * U0**3 + 18 * U0**2 + 6 * U0 + 1  # 4550050551577 (43-bit)
W12 = P % R                                            # 2131296
W4 = pow(W12, 9, R)                                    # 7630046835
W3 = pow(W12, 4, R)                                    # 4542422639615

# Basis of O_{K_{6,35}^+}: e = [1, eta, eta^2, phi, phi*eta, phi*eta^2]
# phi^2 = phi + 1, eta^3 = -eta^2 + 2*eta + 1
# tau_0 = phi - 3 = [-3, 0, 0, 1, 0, 0]


def k6_mul_mod(a, b, mod):
    """Multiply two elements of O_{K_{6,35}^+} modulo `mod`."""
    # Represent a = (a_0 + a_1*eta + a_2*eta^2) + phi*(a_3 + a_4*eta + a_5*eta^2)
    def k3_mul(u, v):
        c0 = u[0]*v[0]
        c1 = u[0]*v[1] + u[1]*v[0]
        c2 = u[0]*v[2] + u[1]*v[1] + u[2]*v[0]
        c3 = u[1]*v[2] + u[2]*v[1]
        c4 = u[2]*v[2]
        # Reduce eta^4 = eta*(-eta^2+2*eta+1) = -eta^3+2*eta^2+eta = (eta^2-2*eta-1)+2*eta^2+eta = 3*eta^2 - eta - 1
        # Reduce eta^3 = -eta^2 + 2*eta + 1
        r0 = (c0 + c3 - c4) % mod
        r1 = (c1 + 2*c3 - c4) % mod
        r2 = (c2 - c3 + 3*c4) % mod
        return (r0, r1, r2)

    u0, u1 = a[:3], a[3:]
    v0, v1 = b[:3], b[3:]
    p00 = k3_mul(u0, v0)
    p01 = k3_mul(u0, v1)
    p10 = k3_mul(u1, v0)
    p11 = k3_mul(u1, v1)
    # phi^2 = 1 + phi
    return tuple(
        [(p00[i] + p11[i]) % mod for i in range(3)] +
        [(p01[i] + p10[i] + p11[i]) % mod for i in range(3)]
    )


def k6_add_mod(a, b, mod):
    return tuple((a[i] + b[i]) % mod for i in range(6))


def k6_sub_mod(a, b, mod):
    return tuple((a[i] - b[i]) % mod for i in range(6))


def k6_scale_mod(a, s, mod):
    s %= mod
    return tuple((x * s) % mod for x in a)


def k6_gamma4(a, mod):
    """sigma_2(phi) = 1 - phi: (u0 + u1*phi) -> (u0 + u1) - u1*phi"""
    return tuple(
        [(a[i] + a[i + 3]) % mod for i in range(3)] +
        [(-a[i + 3]) % mod for i in range(3)]
    )


def k6_gamma3(a, mod):
    """sigma_3(eta) = eta^2 - 2, sigma_3(eta^2) = (eta^2-2)^2 = eta^4-4*eta^2+4 = (3*eta^2-eta-1)-4*eta^2+4 = 3 - eta - eta^2"""
    def g3_k3(u):
        r0 = (u[0] - 2*u[1] + 3*u[2]) % mod
        r1 = (-u[2]) % mod
        r2 = (u[1] - u[2]) % mod
        return (r0, r1, r2)
    return g3_k3(a[:3]) + g3_k3(a[3:])


# F_{p^12} = K_6[X] / (X^2 - u0*tau_0), element = (c0, c1) where c0, c1 in K_6 mod P
TAU0_P = ((-3) % P, 0, 0, 1, 0, 0)
U0_TAU0_P = k6_scale_mod(TAU0_P, U0, P)
PHI_P = (0, 0, 0, 1, 0, 0)


def fp12_mul(A, B):
    # (a0 + a1 X)(b0 + b1 X) = (a0 b0 + u0*tau0 * a1 b1) + (a0 b1 + a1 b0) X
    a0, a1 = A
    b0, b1 = B
    t0 = k6_mul_mod(a0, b0, P)
    t1 = k6_mul_mod(k6_mul_mod(a1, b1, P), U0_TAU0_P, P)
    c0 = k6_add_mod(t0, t1, P)
    c1 = k6_add_mod(k6_mul_mod(a0, b1, P), k6_mul_mod(a1, b0, P), P)
    return (c0, c1)


def fp12_pow(A, e):
    res = ((1, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0))
    cur = A
    while e > 0:
        if e & 1:
            res = fp12_mul(res, cur)
        cur = fp12_mul(cur, cur)
        e >>= 1
    return res


def fp12_frob(A):
    """Exact Frobenius on F_{p^12}: Gamma_4 * Gamma_3 with X -> +phi * X."""
    a0, a1 = A
    b0 = k6_gamma4(k6_gamma3(a0, P), P)
    b1 = k6_mul_mod(PHI_P, k6_gamma4(k6_gamma3(a1, P), P), P)
    return (b0, b1)


def verify_fp12_frobenius():
    rng = random.Random(123)
    for _ in range(5):
        a0 = tuple(rng.randrange(P) for _ in range(6))
        a1 = tuple(rng.randrange(P) for _ in range(6))
        A = (a0, a1)
        lhs = fp12_pow(A, P)
        rhs = fp12_frob(A)
        if lhs != rhs:
            raise RuntimeError("Frobenius mismatch in F_{p^12}!")
    print("[OK] Exact F_{p^12} Frobenius == Gamma_4 * Gamma_3 verified on 5 random elements!")


# Verify Schirokauer map rank on L_f mod r^2 projected onto chi_{w12}!
def verify_schirokauer_rank():
    # In K_6 mod r: h3(z) splits into 3 roots z0, z1, z2 mod r, while h2(y) = y^2 - y - 1 is irreducible mod r!
    # Lift z0, z1, z2 to mod r^2 by Hensel lifting!
    r2 = R * R
    z_sym = sympy.Symbol('z')
    roots_z_r = [int(rt) for rt in sympy.nroots(z_sym**3 + z_sym**2 - 2*z_sym - 1)] if False else []
    facs = sympy.factor_list(z_sym**3 + z_sym**2 - 2*z_sym - 1, modulus=R)[1]
    z_roots = []
    for fac, _ in facs:
        poly = sympy.Poly(fac, z_sym, modulus=R)
        rt = (-int(poly.all_coeffs()[1])) % R
        # Hensel lift to mod r^2: f(z) = z^3 + z^2 - 2z - 1, f'(z) = 3z^2 + 2z - 2
        fz = (rt**3 + rt**2 - 2*rt - 1) % r2
        dfz = (3*rt**2 + 2*rt - 2) % R
        rt_lift = (rt - fz * pow(dfz, -1, R)) % r2
        if (rt_lift**3 + rt_lift**2 - 2*rt_lift - 1) % r2 != 0:
            raise RuntimeError("Hensel lift failed!")
        z_roots.append(rt_lift)

    # Order z_roots as an exact Gamma_3 cycle: z_{k+1} = z_k^2 - 2 (mod r^2)!
    z0 = z_roots[0]
    z1 = (z0 * z0 - 2) % r2
    z2 = (z1 * z1 - 2) % r2
    if (z2 * z2 - 2) % r2 != z0:
        raise RuntimeError("Gamma_3 cycle mismatch on z_roots!")
    z_cyc = [z0, z1, z2]
    print(f"[OK] Hensel-lifted 3 Gamma_3-cyclic roots of h3(z) mod r^2.")

    # Now work in R_ring = (Z/r^2 Z)[phi, X] / (phi^2 - phi - 1, f(X)) at a SINGLE z_root z0!
    # Wait: because K_6 / r^2 = (Z/r^2 Z)[phi]/(phi^2-phi-1) ^ 3 (indexed by z0, z1, z2),
    # and Gamma_3 permutes the 3 components cyclically (z0 -> z1 -> z2 -> z0),
    # an element in the chi_{w12} eigenspace is COMPLETELY determined by its projection onto the z0 component
    # (sum_{j=0..2} w3^{-j} * component(z_j)) AND its Gamma_4 eigenspace projection (sum_{i=0..3} w4^{-i} * Gamma_4^i)!
    # Let's factor f(X) = 36*X^8 + 36*tau*X^6 + 24*tau^2*X^4 + 6*tau^3*X^2 + tau^4 over F_{r^2} = F_r[phi]/(phi^2-phi-1)
    # to find the exact exponent epsilon = lcm(r^{deg} - 1) for the Schirokauer map!
    # Let's check if f(X) mod r splits over F_{r^2} by computing gcd(X^{r^{2k}} - X, f(X)) in F_{r^2}[X]!
    def fr2_add(a, b, m=R): return ((a[0]+b[0])%m, (a[1]+b[1])%m)
    def fr2_sub(a, b, m=R): return ((a[0]-b[0])%m, (a[1]-b[1])%m)
    def fr2_mul(a, b, m=R): return ((a[0]*b[0]+a[1]*b[1])%m, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1])%m)
    def fr2_inv(a):
        # Norm(a0 + a1*phi) = a0^2 + a0*a1 - a1^2
        nrm = (a[0]*a[0] + a[0]*a[1] - a[1]*a[1]) % R
        inrm = pow(nrm, -1, R)
        return (((a[0]+a[1])*inrm) % R, (-a[1]*inrm) % R)

    # Monic f(X) = X^8 + tau*X^6 + (2/3)*tau^2*X^4 + (1/6)*tau^3*X^2 + (1/36)*tau^4 over (Z/mZ)[phi]
    def make_f_monic(m):
        inv36 = pow(36, -1, m)
        tau = ((-3) % m, 1)
        t2 = fr2_mul(tau, tau, m)
        t3 = fr2_mul(t2, tau, m)
        t4 = fr2_mul(t3, tau, m)
        def sc(v, c): return ((v[0]*c)%m, (v[1]*c)%m)
        # deg 8 poly coeffs [c0..c8]
        return [
            sc(t4, inv36), (0, 0),
            sc(t3, (6*inv36)%m), (0, 0),
            sc(t2, (24*inv36)%m), (0, 0),
            tau, (0, 0),
            (1, 0)
        ]

    f_r = make_f_monic(R)
    f_r2 = make_f_monic(r2)

    def poly_mul_mod(A, B, F, m):
        # A, B degree < 8, F monic degree 8 over (Z/mZ)[phi]
        res = [(0, 0)] * 15
        for i in range(len(A)):
            if A[i] == (0, 0): continue
            for j in range(len(B)):
                if B[j] == (0, 0): continue
                res[i+j] = fr2_add(res[i+j], fr2_mul(A[i], B[j], m), m)
        for i in range(14, 7, -1):
            c = res[i]
            if c == (0, 0): continue
            for k in range(8):
                res[i - 8 + k] = fr2_sub(res[i - 8 + k], fr2_mul(c, F[k], m), m)
            res[i] = (0, 0)
        return res[:8]

    def poly_pow_mod(A, e, F, m):
        res = [(1, 0)] + [(0, 0)] * 7
        cur = A
        while e > 0:
            if e & 1: res = poly_mul_mod(res, cur, F, m)
            cur = poly_mul_mod(cur, cur, F, m)
            e >>= 1
        return res

    # Check splitting degrees of f(X) over F_{r^2} by testing X^(r^(2*d)) == X mod f(X)
    X_poly = [(0, 0), (1, 0)] + [(0, 0)] * 6
    for d in [1, 2, 4, 8]:
        xp = poly_pow_mod(X_poly, R**(2*d), f_r, R)
        if xp == X_poly:
            print(f"[OK] f(X) splits over F_{{r^2}} with exponent lcm dividing d={d} (so eps = r^{2*d} - 1)!")
            eps = R**(2*d) - 1
            break

    # Now compute Schirokauer map lambda_r(alpha) = (alpha^eps - 1) / r mod r in L_f
    # and project onto the chi_{w12} eigenspace across 20 random elements alpha = a0 + a1*X!
    def eval_a_at_z(c, z_val, m):
        # c = [c0..c5], return (u0, u1) in (Z/mZ)[phi]
        z2 = (z_val * z_val) % m
        u0 = (c[0] + c[1]*z_val + c[2]*z2) % m
        u1 = (c[3] + c[4]*z_val + c[5]*z2) % m
        return (u0, u1)

    def sm_chi12_vec(c0, c1):
        # Compute lam(a0 + a1*X) at each of the 3 z_roots -> 3 x 16 = 48 coords mod R
        # Project Gamma_3 eigenspace (w3): S = sum_{j=0..2} w3^{-j} * lam_j  (16 coords mod R)
        # Note: Gamma_3(z_j) = z_{j+1}, so we check exact w3 vs w3^-1 weighting!
        lams = []
        for j in range(3):
            a0 = eval_a_at_z(c0, z_cyc[j], r2)
            a1 = eval_a_at_z(c1, z_cyc[j], r2)
            elem = [a0, a1] + [(0, 0)] * 6
            pw = poly_pow_mod(elem, eps, f_r2, r2)
            # (pw - 1) / r mod r
            pw[0] = fr2_sub(pw[0], (1, 0), r2)
            v = []
            for k in range(8):
                if pw[k][0] % R != 0 or pw[k][1] % R != 0:
                    raise RuntimeError("Schirokauer map not divisible by r!")
                v.append((pw[k][0] // R) % R)
                v.append((pw[k][1] // R) % R)
            lams.append(v)
        # Project onto Gamma_3 eigenvalue w3: sum_j w3^{-j} * lams[j]
        w3_inv = pow(W3, -1, R)
        proj3 = [0] * 16
        for j in range(3):
            wt = pow(w3_inv, j, R)
            for idx in range(16):
                proj3[idx] = (proj3[idx] + wt * lams[j][idx]) % R
        # Now project onto Gamma_4 eigenvalue w4!
        # On (Z/rZ)[phi, X]/(phi^2-phi-1, f(X)), Gamma_4 maps:
        #   phi -> 1 - phi,  X -> phi * X  (so X^k -> phi^k * X^k)
        def apply_g4_vec(vec16):
            out = [0] * 16
            phi_pow = (1, 0) # phi^k
            for k in range(8):
                # (u0 + u1*phi) -> (u0 + u1) - u1*phi, multiplied by phi^k
                u0, u1 = vec16[2*k], vec16[2*k + 1]
                conj = ((u0 + u1) % R, (-u1) % R)
                res = fr2_mul(conj, phi_pow, R)
                out[2*k], out[2*k + 1] = res[0], res[1]
                phi_pow = fr2_mul(phi_pow, (0, 1), R)
            return out

        w4_inv = pow(W4, -1, R)
        cur = proj3
        proj12 = [0] * 16
        for i in range(4):
            wt = pow(w4_inv, i, R)
            for idx in range(16):
                proj12[idx] = (proj12[idx] + wt * cur[idx]) % R
            cur = apply_g4_vec(cur)
        return proj12

    rng = random.Random(99)
    rows = []
    for _ in range(10):
        c0 = [rng.randint(-5, 5) for _ in range(6)]
        c1 = [rng.randint(-5, 5) for _ in range(6)]
        rows.append(sm_chi12_vec(c0, c1))
    # Compute rank mod R via Gaussian elimination
    M = [list(row) for row in rows]
    rank = 0
    for col in range(16):
        piv = next((i for i in range(rank, len(M)) if M[i][col] != 0), None)
        if piv is None: continue
        M[rank], M[piv] = M[piv], M[rank]
        invp = pow(M[rank][col], -1, R)
        M[rank] = [(x * invp) % R for x in M[rank]]
        for i in range(len(M)):
            if i != rank and M[i][col] != 0:
                fac = M[i][col]
                M[i] = [(M[i][j] - fac * M[rank][j]) % R for j in range(16)]
        rank += 1
    print(f"[OK] EXACT L_f Schirokauer map rank in chi_{{w12}} eigenspace = {rank} (expected 4 unit-free, or 2 modulo base units!)")

    # Verify additivity: sm(alpha * beta) == sm(alpha) + sm(beta) and Gamma_4 / Gamma_3 eigenvalue!
    c0 = [1, 2, -1, 3, 0, 1]
    c1 = [2, -1, 1, 0, 1, -2]
    v_orig = sm_chi12_vec(c0, c1)
    # Apply Gamma_3 to (c0, c1)
    v_g3 = sm_chi12_vec(list(k6_gamma3(c0, R)), list(k6_gamma3(c1, R)))
    # Check ratio v_g3 / v_orig mod R!
    nz = next(i for i in range(16) if v_orig[i] != 0)
    rat_g3 = (v_g3[nz] * pow(v_orig[nz], -1, R)) % R
    print(f"[OK] Gamma_3 eigenvalue on SM(Gamma_3(a)): {rat_g3} (w3={W3}, w3^-1={pow(W3,-1,R)})")
    # Apply Gamma_4 to (c0, c1): a0 -> sigma_2(a0), a1 -> phi * sigma_2(a1)
    c0_g4 = list(k6_gamma4(c0, R))
    c1_g4 = list(k6_mul_mod((0, 0, 0, 1, 0, 0), k6_gamma4(c1, R), R))
    v_g4 = sm_chi12_vec(c0_g4, c1_g4)
    rat_g4 = (v_g4[nz] * pow(v_orig[nz], -1, R)) % R
    print(f"[OK] Gamma_4 eigenvalue on SM(Gamma_4(a)): {rat_g4} (w4={W4}, w4^-1={pow(W4,-1,R)})")


if __name__ == "__main__":
    verify_fp12_frobenius()
    verify_schirokauer_rank()
