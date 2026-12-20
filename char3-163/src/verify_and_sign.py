#!/usr/bin/env python3
"""
Verifies the recovered char3-163 private key d against the live round public key Q_pub
([d]G == Q_pub on y^2 = x^3 - x - 1 over GF(3^163)), and generates + offline-verifies
the exact 66-byte ECDSA-SHA256 proof signature for ecdlp.live!
"""
import hashlib
import json
import secrets
import sys

sys.path.insert(0, "src")
from verify_curve_and_pairing import GF3m, Char3Curve, int_to_f3poly, f3poly_to_int


def main():
    handle = sys.argv[1] if len(sys.argv) >= 2 else "Raullen"
    live = json.load(open("char3_163_live.json"))
    c = live["curve"]
    ph = c["parametersHex"]
    n = int(ph["n"], 16)
    coord_bytes = c["coordBytes"]  # 33
    sig_bytes = c["sigBytes"]      # 66
    half = sig_bytes // 2          # 33

    rec = {}
    with open("recovered_key_live.txt") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) == 2:
                rec[parts[0]] = parts[1]
    round_num = int(rec["round"])
    d = int(rec["d_hex"], 16) % n
    assert round_num == c["publicKey"]["round"], f"Round mismatch: {round_num} vs {c['publicKey']['round']}"

    F = GF3m(163, [(163, 1), (59, 2), (0, 1)])
    C = Char3Curve(F, -1, n)
    G = (int_to_f3poly(int(ph["gx"], 16), 163), int_to_f3poly(int(ph["gy"], 16), 163))
    Qpub = (
        int_to_f3poly(int(c["publicKey"]["xHex"], 16), 163),
        int_to_f3poly(int(c["publicKey"]["yHex"], 16), 163),
    )

    Qcheck = C.mul(d, G)
    if Qcheck != Qpub:
        # Also check -d mod n just in case of sign convention!
        if C.mul(n - d, G) == Qpub:
            d = n - d
            Qcheck = Qpub
        else:
            print("FATAL: [d]G != Qpub!")
            sys.exit(1)

    print(f"[PASS] VERIFIED [d]G == Q_pub EXACTLY on char3-163 (round {round_num})!!")
    print(f"       Private key d = 0x{d:066x}")

    # Sign ecdlp.live|v1|char3-163|<round>|<handle> using ECDSA-SHA256 (low-s canonical!)
    # Note: n.bit_length() == 259 >= 256, so sha256_trunc == full 256-bit SHA-256 integer z!
    msg = f"ecdlp.live|v1|char3-163|{round_num}|{handle}".encode()
    z = int.from_bytes(hashlib.sha256(msg).digest(), "big")
    assert max(0, 256 - n.bit_length()) == 0

    while True:
        k = secrets.randbelow(n - 1) + 1
        R = C.mul(k, G)
        if R is None:
            continue
        r = f3poly_to_int(R[0]) % n
        if r == 0:
            continue
        s = (pow(k, -1, n) * (z + r * d)) % n
        if s == 0:
            continue
        if s > n // 2:
            s = n - s  # canonical low-s
        break

    sig_hex = r.to_bytes(half, "big").hex() + s.to_bytes(half, "big").hex()
    assert len(bytes.fromhex(sig_hex)) == sig_bytes

    # Offline ECDSA verification against Qpub!
    w = pow(s, -1, n)
    u1 = (z * w) % n
    u2 = (r * w) % n
    R_ver = C.add(C.mul(u1, G), C.mul(u2, Qpub))
    assert R_ver is not None and (f3poly_to_int(R_ver[0]) % n) == r, "Offline ECDSA verify FAILED!"

    print(f"[PASS] Offline ECDSA-SHA256 signature VERIFIED for handle='{handle}'!")
    print(f"       message      = {msg.decode()}")
    print(f"       signatureHex = {sig_hex} ({len(sig_hex)//2} bytes)")

    payload = {
        "curveId": "char3-163",
        "round": round_num,
        "handle": handle,
        "signatureHex": sig_hex,
    }
    out_json = "submission_ready.json"
    with open(out_json, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"[PASS] Saved ready-to-submit payload (NOT posted yet) to {out_json}")


if __name__ == "__main__":
    main()
