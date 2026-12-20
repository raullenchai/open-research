#!/usr/bin/env python3
"""
Maps char3-163 pairing targets g_T = e(G, G), z_T = e(Q_pub, G), and z_test = e([k_test]G, G)
from GF(3^163)[sigma, rho] into F_{3^6}[x]/(I_q27(x)) subset F_{3^12}[x]/(I_q27(x)) via iso_data_q27.json!
"""
import json
import random
import sys
sys.path.insert(0, "src")
from verify_curve_and_pairing import GF3m, Char3Curve, GF3m6, duursma_lee_pairing, int_to_f3poly

iso = json.load(open("table/iso_data_q27.json"))
live = json.load(open("char3_163_live.json"))
c = live["curve"]
ph = c["parametersHex"]
round_num = c["publicKey"]["round"]
n = int(ph["n"], 16)

F_t = GF3m(163, [(163, 1), (59, 2), (0, 1)])
I_terms = [(d, coeff) for d, coeff in enumerate(iso["I_poly"]) if coeff != 0]
F_x = GF3m(163, I_terms)

C = Char3Curve(F_t, -1, n)
G = (int_to_f3poly(int(ph["gx"], 16), 163), int_to_f3poly(int(ph["gy"], 16), 163))
Qpub = (
    int_to_f3poly(int(c["publicKey"]["xHex"], 16), 163),
    int_to_f3poly(int(c["publicKey"]["yHex"], 16), 163),
)
assert C.on_curve(G) and C.mul(n, G) is None
assert C.on_curve(Qpub) and C.mul(n, Qpub) is None

k_test = random.Random(20261220).randrange(2, n - 1)
Qtest = C.mul(k_test, G)

F6 = GF3m6(F_t, -1)
print(f"[Q27] Computing pairings for live round {round_num} (char3-163)...")
gT = duursma_lee_pairing(F_t, F6, G, G, -1)
zT = duursma_lee_pairing(F_t, F6, Qpub, G, -1)
zTest = duursma_lee_pairing(F_t, F6, Qtest, G, -1)
assert zTest == F6.pow(gT, k_test), "Pairing bilinearity check failed!"
print("[PASS] Computed g_T, z_T (live round), and z_test (verified bilinearity)!")

alpha = iso["alpha_of_t"]
alpha_pows = [F_x.one()]
for _ in range(1, 163):
    alpha_pows.append(F_x.mul(alpha_pows[-1], alpha))

a163 = F_x.mul(alpha_pows[162], alpha)
chk = F_x.add(F_x.add(a163, F_x.add(alpha_pows[59], alpha_pows[59])), F_x.one())
assert chk == F_x.zero(), "Isomorphism check failed in Python!"

prim = iso["prim_f312"]
def f312_to_trits(v):
    res = []
    for _ in range(12):
        v, r = divmod(v, 3)
        res.append(r)
    return res
def trits_to_f312(t):
    v = 0
    for c_ in reversed(t):
        v = v * 3 + (c_ % 3)
    return v
def f312_add(a, b):
    ta, tb = f312_to_trits(a), f312_to_trits(b)
    return trits_to_f312([(ta[i] + tb[i]) % 3 for i in range(12)])
def f312_mul(a, b):
    ta, tb = f312_to_trits(a), f312_to_trits(b)
    prod = [0] * 23
    for i in range(12):
        if ta[i]:
            for j in range(12):
                prod[i + j] += ta[i] * tb[j]
    for i in range(22, 11, -1):
        c_ = prod[i] % 3
        if c_:
            sh = i - 12
            for j in range(12):
                if prim[j]:
                    prod[sh + j] -= c_ * prim[j]
    return trits_to_f312([prod[i] % 3 for i in range(12)])

sigma = iso["sigma_f312"]
rho = iso["rho_f312"]
rho2 = f312_mul(rho, rho)
basis6 = [
    1,
    rho,
    rho2,
    sigma,
    f312_mul(sigma, rho),
    f312_mul(sigma, rho2),
]
assert f312_add(f312_mul(sigma, sigma), 1) == 0
assert f312_add(f312_add(f312_mul(rho2, rho), f312_mul(2, rho)), 1) == 0

def map_elem_F6_to_F312x(elem6):
    mapped6 = []
    for f_el in elem6:
        acc = F_x.zero()
        for i, ci in enumerate(f_el):
            if ci == 1:
                acc = F_x.add(acc, alpha_pows[i])
            elif ci == 2:
                acc = F_x.sub(acc, alpha_pows[i])
        mapped6.append(acc)
    out = [0] * 163
    for deg in range(163):
        val = 0
        for b_idx in range(6):
            tr = mapped6[b_idx][deg]
            if tr == 1:
                val = f312_add(val, basis6[b_idx])
            elif tr == 2:
                val = f312_add(val, f312_add(basis6[b_idx], basis6[b_idx]))
        out[deg] = val
    return out

gT_x = map_elem_F6_to_F312x(gT)
zT_x = map_elem_F6_to_F312x(zT)
zTest_x = map_elem_F6_to_F312x(zTest)

out_path = "targets_live_q27.txt"
with open(out_path, "w") as f:
    f.write(f"round {round_num}\n")
    f.write(f"xHex {c['publicKey']['xHex']}\n")
    f.write(f"yHex {c['publicKey']['yHex']}\n")
    f.write(f"k_test {hex(k_test)}\n")
    f.write("g_T " + " ".join(map(str, gT_x)) + "\n")
    f.write("z_T " + " ".join(map(str, zT_x)) + "\n")
    f.write("z_test " + " ".join(map(str, zTest_x)) + "\n")
print(f"[PASS] Saved mapped Q27 targets for live round {round_num} to {out_path}!")
