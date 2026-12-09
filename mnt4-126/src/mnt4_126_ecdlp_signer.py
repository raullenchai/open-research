#!/usr/bin/env python3
"""
Step 5 Helper: Exact ecdlp.live ECDSA-SHA256 P1363 Signer & Stateless Verifier Check for MNT4-126!
Verifies our signing format against ecdlp.live's live stateless POST /api/verify endpoint
using a synthetic test keypair (d_test, Q_test = [d_test]*G) before we ever touch the real challenge.
"""

import hashlib
import hmac
import json
import urllib.request

P = 0x33596ba8606bb014d1f9f66e65d97751
A = 0x33596ba8606bb014d1f9f66e65d9774e
B = 0x229a572ee5271aecdb2b04ac17a13bb9
N = 0x33596ba8606bb01544a140ea0926d901
GX = 0x04
GY = 0x19e86a464e2088c96dec50506c955514
COORD_BYTES = 16
SCALAR_BYTES = 16


def ec_add(P1, P2):
    if P1 is None: return P2
    if P2 is None: return P1
    x1, y1 = P1; x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % P == 0: return None
        lam = ((3 * x1 * x1 + A) * pow(2 * y1, -1, P)) % P
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, P)) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def ec_mul(k, Pt):
    res = None; cur = Pt
    while k > 0:
        if k & 1: res = ec_add(res, cur)
        cur = ec_add(cur, cur)
        k >>= 1
    return res


def encode_compressed(Pt):
    x, y = Pt
    prefix = b"\x02" if (y % 2 == 0) else b"\x03"
    return (prefix + x.to_bytes(COORD_BYTES, "big")).hex()


def bits2int_mod_n(h_bytes):
    # Standard ECDSA hash truncation: take leftmost bit_length(N) = 126 bits of SHA-256!
    qlen = N.bit_length()  # 126
    v = int.from_bytes(h_bytes, "big")
    shift = len(h_bytes) * 8 - qlen
    if shift > 0:
        v >>= shift
    return v % N


def sign_ecdsa_p1363_low_s(priv_d: int, message: bytes) -> str:
    h_bytes = hashlib.sha256(message).digest()
    z = bits2int_mod_n(h_bytes)
    # Deterministic nonce via HMAC-SHA256 (RFC 6979-like safe deterministic k)
    ctr = 0
    while True:
        ctr += 1
        k_bytes = hmac.new(
            priv_d.to_bytes(SCALAR_BYTES, "big"),
            h_bytes + ctr.to_bytes(4, "big"),
            hashlib.sha256,
        ).digest()
        k = (int.from_bytes(k_bytes[:SCALAR_BYTES], "big") % (N - 1)) + 1
        R_pt = ec_mul(k, (GX, GY))
        r_sig = R_pt[0] % N
        if r_sig == 0:
            continue
        s_sig = (pow(k, -1, N) * (z + r_sig * priv_d)) % N
        if s_sig == 0:
            continue
        if s_sig > N // 2:
            s_sig = N - s_sig
        # Verify locally before returning!
        w = pow(s_sig, -1, N)
        u1 = (z * w) % N
        u2 = (r_sig * w) % N
        Q_pt = ec_mul(priv_d, (GX, GY))
        chk = ec_add(ec_mul(u1, (GX, GY)), ec_mul(u2, Q_pt))
        assert chk is not None and (chk[0] % N) == r_sig
        return (r_sig.to_bytes(SCALAR_BYTES, "big") + s_sig.to_bytes(SCALAR_BYTES, "big")).hex()


if __name__ == "__main__":
    # Test against ecdlp.live stateless /api/verify with a synthetic test key!
    d_test = 0x123456789abcdef0123456789abcde
    Q_test = ec_mul(d_test, (GX, GY))
    pub_hex = encode_compressed(Q_test)
    round_id = 34628212
    handle = "test_verify"
    msg = f"ecdlp.live|v1|mnt4-126|{round_id}|{handle}".encode("utf-8")
    sig_hex = sign_ecdsa_p1363_low_s(d_test, msg)
    payload = json.dumps({
        "curve_id": "mnt4-126",
        "round": round_id,
        "handle": handle,
        "signature_hex": sig_hex,
        "public_key_hex": pub_hex,
    }).encode("utf-8")
    req = urllib.request.Request(
        "https://ecdlp.live/api/verify",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "curl/8.0"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=10) as resp:
        out = json.loads(resp.read().decode())
    print("ecdlp.live /api/verify response:", out)
    assert out.get("valid") is True, f"Signature verification FAILED: {out}"
    print("[PASS] 100% BIT-EXACT MNT4-126 ECDSA-SHA256 P1363 low-s signature accepted by ecdlp.live!")
