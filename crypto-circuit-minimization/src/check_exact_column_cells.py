"""Exact multiplicative-complexity SAT check (with drat-trim!) for fused SHA-256 column cells.

Tests whether any XAG ({AND, XOR, NOT}) circuit with r AND gates computes:
1) Maj(a,b,c) + s0 + t1 -> (sum, carry_out) [5 inputs, 2 outputs; standard = 2 ANDs; test r=1]
2) Maj(a,b,c) + s0 + t1 + cin -> (sum, bit1_of_sum, bit2_of_sum) [6 inputs, 3 outputs; standard = 3 ANDs; test r=2]
3) Ch(e,f,g) + h + s1 + cin -> (sum, bit1_of_sum, bit2_of_sum) [6 inputs, 3 outputs; standard = 3 ANDs; test r=2]
4) 4-bit sum (a+b+c+d) -> (s0, s1, s2) [4 inputs, 3 outputs; standard = 3 ANDs; test r=2]
5) 4-bit + const1 (a+b+c+d+1) -> (s0, s1, s2) [4 inputs, 3 outputs; standard = 2 ANDs (FA+FA? No, 5->3->1=2 FAs leaves 2 carries, +1 HA = 3 ANDs for exact binary!); test r=2]
"""
def generate_exact(name, n_in, outputs_tt, r, *, expected_status="UNSAT"):
    """Exact XAG synthesis with r AND gates (Boyar-Peralta / Kojevnikov SAT encoding).
    Each AND gate k in 0..r-1 computes:
      L_k = xor of subset of {1, x_0..x_{n-1}, g_0..g_{k-1}}
      R_k = xor of subset of {1, x_0..x_{n-1}, g_0..g_{k-1}}
      g_k = L_k & R_k
    Each output j in 0..m-1 is an affine combination of {1, x_0..x_{n-1}, g_0..g_{r-1}}.
    """
    if n_in < 0 or r < 0 or not outputs_tt:
        raise ValueError("Invalid exact truth specification dimensions")
    if any(len(tt) != 1 << n_in or any(v not in (0, 1) for v in tt) for tt in outputs_tt):
        raise ValueError("Expected one binary truth table per output")
    if expected_status not in ("SAT", "UNSAT"):
        raise ValueError("Expected status must be SAT or UNSAT")
    N = 1 << n_in
    m = len(outputs_tt)
    clauses = []
    nvars = 0
    def newv():
        nonlocal nvars
        nvars += 1
        return nvars

    # Selector variables for each AND gate k:
    # Left/right linear combinations over (1 + n_in + k) terms
    L_sel = [[newv() for _ in range(1 + n_in + k)] for k in range(r)]
    R_sel = [[newv() for _ in range(1 + n_in + k)] for k in range(r)]
    O_sel = [[newv() for _ in range(1 + n_in + r)] for _ in range(m)]

    # Symmetry breaking: enforce g_k uses at least one non-constant input (optional, safe)
    # Tseitin helpers
    def add_xor2(a, b, z):
        # z <-> a ^ b
        clauses.extend([(-a, -b, -z), (a, b, -z), (a, -b, z), (-a, b, z)])

    def add_and2(a, b, z):
        # z <-> a & b
        clauses.extend([(-z, a), (-z, b), (-a, -b, z)])

    def add_xor_chain(lits):
        if not lits:
            v = newv(); clauses.append((-v,)); return v
        cur = lits[0]
        for nxt in lits[1:]:
            z = newv(); add_xor2(cur, nxt, z); cur = z
        return cur

    # For each truth-table row x in 0..N-1:
    for x in range(N):
        x_bits = [(x >> i) & 1 for i in range(n_in)]
        g_vals = []
        for k in range(r):
            # Build L_k(x) and R_k(x)
            l_terms = [L_sel[k][0]] # constant 1
            r_terms = [R_sel[k][0]]
            for i in range(n_in):
                if x_bits[i]:
                    l_terms.append(L_sel[k][1 + i])
                    r_terms.append(R_sel[k][1 + i])
            for j in range(k):
                # L_sel[k][1+n_in+j] & g_vals[j]
                p = newv(); add_and2(L_sel[k][1 + n_in + j], g_vals[j], p); l_terms.append(p)
                q = newv(); add_and2(R_sel[k][1 + n_in + j], g_vals[j], q); r_terms.append(q)
            lv = add_xor_chain(l_terms)
            rv = add_xor_chain(r_terms)
            gv = newv(); add_and2(lv, rv, gv)
            g_vals.append(gv)
        # Constrain each output j
        for j in range(m):
            o_terms = [O_sel[j][0]]
            for i in range(n_in):
                if x_bits[i]: o_terms.append(O_sel[j][1 + i])
            for k in range(r):
                p = newv(); add_and2(O_sel[j][1 + n_in + k], g_vals[k], p); o_terms.append(p)
            ov = add_xor_chain(o_terms)
            want = outputs_tt[j][x]
            clauses.append((ov,) if want else (-ov,))

    return nvars, clauses, expected_status, {
        "name": f"{name}_r{r}", "n_in": n_in, "and_budget": r,
        "encoding": "exact binary", "outputs_tt": [list(tt) for tt in outputs_tt],
        "selectors": {"left": L_sel, "right": R_sel, "outputs": O_sel},
    }


def instances():
    """Return the fixed benchmark inputs and independently specified expectations."""
    cases = []
    # 1. Maj(a,b,c) + s0 + t1 -> (sum, carry_out) [5 inputs, test r=1 and r=2]
    tt1_s, tt1_c = [], []
    for x in range(32):
        a,b,c,s0,t1 = [(x>>i)&1 for i in range(5)]
        maj = (a&b)^(a&c)^(b&c)
        v = maj + s0 + t1
        tt1_s.append(v & 1); tt1_c.append((v >> 1) & 1)
    cases.append(("maj_plus_s0_t1", 5, [tt1_s, tt1_c], 1))
    cases.append(("maj_plus_s0_t1", 5, [tt1_s, tt1_c], 2))
    
    # 2. Maj(a,b,c) + s0 + t1 + cin -> (bit0, bit1, bit2) [6 inputs, test r=2]
    tt2 = [[], [], []]
    for x in range(64):
        a,b,c,s0,t1,cin = [(x>>i)&1 for i in range(6)]
        v = ((a&b)^(a&c)^(b&c)) + s0 + t1 + cin
        for k in range(3): tt2[k].append((v >> k) & 1)
    cases.append(("maj_s0_t1_cin_exact", 6, tt2, 2))
    
    # 3. Ch(e,f,g) + h + s1 + cin -> (bit0, bit1, bit2) [6 inputs, test r=2]
    tt3 = [[], [], []]
    for x in range(64):
        e,f,g,h,s1,cin = [(x>>i)&1 for i in range(6)]
        ch = (e&f)^((1-e)&g)
        v = ch + h + s1 + cin
        for k in range(3): tt3[k].append((v >> k) & 1)
    cases.append(("ch_h_s1_cin_exact", 6, tt3, 2))
    
    # 4. 4-bit exact counter (a+b+c+d) -> (bit0, bit1, bit2) [4 inputs, test r=2]
    tt4 = [[], [], []]
    for x in range(16):
        v = bin(x).count("1")
        for k in range(3): tt4[k].append((v >> k) & 1)
    cases.append(("counter4_exact", 4, tt4, 2))
    
    # 5. 4-bit + 1 exact counter (a+b+c+d+1) -> (bit0, bit1, bit2) [4 inputs, test r=2]
    tt5 = [[], [], []]
    for x in range(16):
        v = bin(x).count("1") + 1
        for k in range(3): tt5[k].append((v >> k) & 1)
    cases.append(("counter4_plus1_exact", 4, tt5, 2))
    return [(*case, "SAT" if (case[0], case[3]) in SAT_CASES else "UNSAT")
            for case in cases]

SAT_CASES = {("maj_plus_s0_t1", 2)}


def main():
    from check_column_cells import run_cli
    run_cli(exact_only=True)


if __name__ == "__main__":
    main()
