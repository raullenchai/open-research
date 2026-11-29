#!/usr/bin/env python3
"""
Exact GB/T 32907-2016 SM4 S-box verifier and algebraic transporter from AES S-box circuits.
Because SM4 S-box and AES S-box are affine-equivalent over GF(2)^8 (both use GF(2^8) inversion
with isomorphic irreducible polynomials 0x1f5 vs 0x11b and outer affine layers), ANY valid AES
S-box circuit (e.g., NIST 2026 A=28 / AD=3 A=35 / A=32 G=103) transports directly into an exact
SM4 S-box circuit with IDENTICAL #AND and AND-depth, ready for linear optimization!
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from verifier import Circuit, Gate, parse

# Official GB/T 32907-2016 (ISO/IEC 18033-3) SM4 S-box table
SM4_SBOX = [
    0xd6, 0x90, 0xe9, 0xfe, 0xcc, 0xe1, 0x3d, 0xb7, 0x16, 0xb6, 0x14, 0xc2, 0x28, 0xfb, 0x2c, 0x05,
    0x2b, 0x67, 0x9a, 0x76, 0x2a, 0xbe, 0x04, 0xc3, 0xaa, 0x44, 0x13, 0x26, 0x49, 0x86, 0x06, 0x99,
    0x9c, 0x42, 0x50, 0xf4, 0x91, 0xef, 0x98, 0x7a, 0x33, 0x54, 0x0b, 0x43, 0xed, 0xcf, 0xac, 0x62,
    0xe4, 0xb3, 0x1c, 0xa9, 0xc9, 0x08, 0xe8, 0x95, 0x80, 0xdf, 0x94, 0xfa, 0x75, 0x8f, 0x3f, 0xa6,
    0x47, 0x07, 0xa7, 0xfc, 0xf3, 0x73, 0x17, 0xba, 0x83, 0x59, 0x3c, 0x19, 0xe6, 0x85, 0x4f, 0xa8,
    0x68, 0x6b, 0x81, 0xb2, 0x71, 0x64, 0xda, 0x8b, 0xf8, 0xeb, 0x0f, 0x4b, 0x70, 0x56, 0x9d, 0x35,
    0x1e, 0x24, 0x0e, 0x5e, 0x63, 0x58, 0xd1, 0xa2, 0x25, 0x22, 0x7c, 0x3b, 0x01, 0x21, 0x78, 0x87,
    0xd4, 0x00, 0x46, 0x57, 0x9f, 0xd3, 0x27, 0x52, 0x4c, 0x36, 0x02, 0xe7, 0xa0, 0xc4, 0xc8, 0x9e,
    0xea, 0xbf, 0x8a, 0xd2, 0x40, 0xc7, 0x38, 0xb5, 0xa3, 0xf7, 0xf2, 0xce, 0xf9, 0x61, 0x15, 0xa1,
    0xe0, 0xae, 0x5d, 0xa4, 0x9b, 0x34, 0x1a, 0x55, 0xad, 0x93, 0x32, 0x30, 0xf5, 0x8c, 0xb1, 0xe3,
    0x1d, 0xf6, 0xe2, 0x2e, 0x82, 0x66, 0xca, 0x60, 0xc0, 0x29, 0x23, 0xab, 0x0d, 0x53, 0x4e, 0x6f,
    0xd5, 0xdb, 0x37, 0x45, 0xde, 0xfd, 0x8e, 0x2f, 0x03, 0xff, 0x6a, 0x72, 0x6d, 0x6c, 0x5b, 0x51,
    0x8d, 0x1b, 0xaf, 0x92, 0xbb, 0xdd, 0xbc, 0x7f, 0x11, 0xd9, 0x5c, 0x41, 0x1f, 0x10, 0x5a, 0xd8,
    0x0a, 0xc1, 0x31, 0x88, 0xa5, 0xcd, 0x7b, 0xbd, 0x2d, 0x74, 0xd0, 0x12, 0xb8, 0xe5, 0xb4, 0xb0,
    0x89, 0x69, 0x97, 0x4a, 0x0c, 0x96, 0x77, 0x7e, 0x65, 0xb9, 0xf1, 0x09, 0xc5, 0x6e, 0xc6, 0x84,
    0x18, 0xf0, 0x7d, 0xec, 0x3a, 0xdc, 0x4d, 0x20, 0x79, 0xee, 0x5f, 0x3e, 0xd7, 0xcb, 0x39, 0x48,
]

# FIPS 197 AES S-box
def gf_mul(a: int, b: int, mod: int) -> int:
    res = 0
    for _ in range(8):
        if b & 1:
            res ^= a
        hi = a & 0x80
        a = (a << 1) & 0xFF
        if hi:
            a ^= mod & 0xFF
        b >>= 1
    return res

def gf_pow(a: int, e: int, mod: int) -> int:
    res = 1
    while e:
        if e & 1:
            res = gf_mul(res, a, mod)
        a = gf_mul(a, a, mod)
        e >>= 1
    return res

def rotl8(x: int, k: int) -> int:
    return ((x << k) | (x >> (8 - k))) & 0xFF

def aes_affine(x: int) -> int:
    return x ^ rotl8(x, 1) ^ rotl8(x, 2) ^ rotl8(x, 3) ^ rotl8(x, 4) ^ 0x63

def sm4_affine(x: int) -> int:
    return x ^ rotl8(x, 1) ^ rotl8(x, 3) ^ rotl8(x, 6) ^ rotl8(x, 7) ^ 0xD3

AES_SBOX = [aes_affine(0 if x == 0 else gf_pow(x, 254, 0x11B)) for x in range(256)]

# Verify SM4_SBOX algebraic formula: A_sm4(inv_0x1f5(A_sm4(x)))
for x in range(256):
    t = sm4_affine(x)
    inv = 0 if t == 0 else gf_pow(t, 254, 0x1F5)
    assert sm4_affine(inv) == SM4_SBOX[x], f"SM4 formula mismatch at {x}"


def mat_mul_vec(rows: list[int], x: int) -> int:
    out = 0
    for i, r in enumerate(rows):
        if (r & x).bit_count() & 1:
            out |= 1 << i
    return out


def mat_inv(rows: list[int]) -> list[int]:
    aug = [(rows[i] << 8) | (1 << i) for i in range(8)]
    for col in range(8):
        piv = next(r for r in range(col, 8) if (aug[r] >> (8 + col)) & 1)
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(8):
            if r != col and ((aug[r] >> (8 + col)) & 1):
                aug[r] ^= aug[col]
    return [aug[i] & 0xFF for i in range(8)]


def find_field_isomorphisms() -> list[list[int]]:
    """Find all 8 GF(2^8) field isomorphisms phi: GF(2)[x]/(0x1f5) -> GF(2)[x]/(0x11b)."""
    # A root r of 0x1f5 in GF(2)[x]/(0x11b) defines phi(x^k) = r^k
    isos = []
    for r in range(1, 256):
        # Evaluate 0x1f5 = x^8 + x^7 + x^6 + x^5 + x^4 + x^2 + 1 at r in mod 0x11b
        val = 0
        for bit in range(9):
            if (0x1F5 >> bit) & 1:
                val ^= gf_pow(r, bit, 0x11B)
        if val == 0:
            # Columns are phi(1), phi(x), ..., phi(x^7)
            cols = [gf_pow(r, k, 0x11B) for k in range(8)]
            rows = [sum(((cols[c] >> row) & 1) << c for c in range(8)) for row in range(8)]
            # Verify isomorphism on random pairs
            for a in (3, 17, 99):
                for b in (5, 42, 201):
                    assert mat_mul_vec(rows, gf_mul(a, b, 0x1F5)) == gf_mul(
                        mat_mul_vec(rows, a), mat_mul_vec(rows, b), 0x11B
                    )
            isos.append(rows)
    return isos


def linear_rows_of_affine(fn) -> tuple[list[int], int]:
    c = fn(0)
    cols = [fn(1 << k) ^ c for k in range(8)]
    rows = [sum(((cols[k] >> i) & 1) << k for k in range(8)) for i in range(8)]
    return rows, c


def mat_mul(A: list[int], B: list[int]) -> list[int]:
    # (A*B)*x = A*(B*x)
    cols = [mat_mul_vec(A, mat_mul_vec(B, 1 << k)) for k in range(8)]
    return [sum(((cols[k] >> i) & 1) << k for k in range(8)) for i in range(8)]


def get_sm4_from_aes_affine_pair(iso_idx: int = 0):
    """
    SM4(x) = A_out( AES( A_in(x) ) )
    Specifically:
      SM4(x) = Aff_sm4( Inv_1f5( Aff_sm4(x) ) )
      AES(u) = Aff_aes( Inv_11b( u ) )
    With phi: GF_1f5 -> GF_11b, Inv_1f5(z) = phi^-1( Inv_11b( phi(z) ) )
    So u = phi( Aff_sm4(x) ) => AES(u) = Aff_aes( phi( Inv_1f5(Aff_sm4(x)) ) )
    => SM4(x) = Aff_sm4( phi^-1( Aff_aes^-1( AES(u) ) ) )!
    """
    isos = find_field_isomorphisms()
    phi = isos[iso_idx]
    phi_inv = mat_inv(phi)

    L_sm4, c_sm4 = linear_rows_of_affine(sm4_affine)
    L_aes, c_aes = linear_rows_of_affine(aes_affine)
    L_aes_inv = mat_inv(L_aes)

    # Input map: u = M_in * x ^ b_in
    M_in = mat_mul(phi, L_sm4)
    b_in = mat_mul_vec(phi, c_sm4)

    # Output map: y = Aff_sm4( phi^-1( L_aes_inv * (s ^ c_aes) ) )
    # = L_sm4 * phi^-1 * L_aes_inv * s ^ (L_sm4 * phi^-1 * L_aes_inv * c_aes ^ c_sm4)
    M_out = mat_mul(L_sm4, mat_mul(phi_inv, L_aes_inv))
    b_out = mat_mul_vec(M_out, c_aes) ^ c_sm4

    # Exhaustively verify SM4(x) == M_out * AES(M_in * x ^ b_in) ^ b_out
    for x in range(256):
        u = mat_mul_vec(M_in, x) ^ b_in
        s = AES_SBOX[u]
        y = mat_mul_vec(M_out, s) ^ b_out
        assert y == SM4_SBOX[x], f"Affine equivalence failed at {x}"
    return M_in, b_in, M_out, b_out


def verify_sm4_circuit(path: str | Path) -> dict:
    c = parse(path)
    # NIST AES S-box convention is MSB-first: U0 = bit 7, ..., U7 = bit 0
    in_vecs = [sum(((x >> (7 - i)) & 1) << x for x in range(256)) for i in range(8)]
    mask = (1 << 256) - 1
    vals = c.evaluate(in_vecs, mask)
    for i, out_name in enumerate(c.outputs):
        got = vals[out_name]
        want = sum(((SM4_SBOX[x] >> (7 - i)) & 1) << x for x in range(256))
        if got != want:
            raise ValueError(f"SM4 verification FAILED on output {out_name} (bit {7-i})")
    return {"file": str(path), "status": "PASS", "metrics": c.metrics(), "proof": "256/256 GB/T 32907 SM4 S-box (MSB-first)"}


def build_linear_xor_gates(
    rows_lsb: list[int],
    const_lsb: int,
    in_names_msb: list[str],
    out_names_msb: list[str],
    prefix: str,
) -> list[str]:
    """Emit simple valid XOR/XNOR gates mapping in_names_msb -> out_names_msb."""
    lines = []
    tmp_id = 0
    for out_idx_msb in range(8):
        bit_lsb = 7 - out_idx_msb
        row = rows_lsb[bit_lsb]
        flip = (const_lsb >> bit_lsb) & 1
        terms = [in_names_msb[7 - k] for k in range(8) if (row >> k) & 1]
        assert len(terms) >= 1
        out_name = out_names_msb[out_idx_msb]
        if len(terms) == 1:
            if flip:
                lines.append(f"NOT {out_name} {terms[0]}")
            else:
                # Double NOT passes identity wire cleanly; circuit-opt immediately eliminates it.
                tmp = f"{prefix}_{out_idx_msb}_{tmp_id}"
                tmp_id += 1
                lines.append(f"NOT {tmp} {terms[0]}")
                lines.append(f"NOT {out_name} {tmp}")
        else:
            cur = terms[0]
            for j in range(1, len(terms)):
                is_last = j == len(terms) - 1
                dst = out_name if is_last else f"{prefix}_{out_idx_msb}_{tmp_id}"
                tmp_id += 1
                op = "XNOR" if (is_last and flip) else "XOR"
                lines.append(f"{op} {dst} {cur} {terms[j]}")
                cur = dst
    return lines


def transport_aes_to_sm4(aes_circ_path: str | Path, out_path: str | Path, iso_idx: int = 0) -> dict:
    c = parse(aes_circ_path)
    M_in, b_in, M_out, b_out = get_sm4_from_aes_affine_pair(iso_idx)

    # Rename AES inputs/outputs/internals cleanly so no name collision occurs
    in_map = {name: f"ai{i}" for i, name in enumerate(c.inputs)}
    out_map = {name: f"ao{i}" for i, name in enumerate(c.outputs)}
    name_map = {}
    for g in c.gates:
        if g.out not in out_map and g.out not in in_map:
            name_map[g.out] = f"m_{g.out}"
    full_map = {**in_map, **out_map, **name_map}

    sm4_in = [f"x{i}" for i in range(8)]
    sm4_out = [f"y{i}" for i in range(8)]
    aes_in_wires = [in_map[n] for n in c.inputs]
    aes_out_wires = [out_map[n] for n in c.outputs]

    pre_lines = build_linear_xor_gates(M_in, b_in, sm4_in, aes_in_wires, "pin")
    mid_lines = []
    for g in c.gates:
        mapped_args = " ".join(full_map[a] for a in g.args)
        mid_lines.append(f"{g.op} {full_map[g.out]} {mapped_args}")
    post_lines = build_linear_xor_gates(M_out, b_out, aes_out_wires, sm4_out, "pout")

    all_lines = pre_lines + mid_lines + post_lines
    internals = []
    seen = set(sm4_in) | set(sm4_out)
    for ln in all_lines:
        dst = ln.split()[1]
        if dst not in seen:
            internals.append(dst)
            seen.add(dst)

    cname = Path(out_path).stem.replace(".circ", "")
    text = [
        "%NCFF-0.1-2026 (NIST Circuit File Format)",
        f"begin circuit {cname}",
        f"Inputs: {' '.join(sm4_in)}",
        f"Outputs: {' '.join(sm4_out)}",
        f"Internal: {' '.join(internals)}",
        "GateSyntax: GateName Output Inputs",
        "begin SLP",
        *all_lines,
        "end SLP",
        "end circuit",
        "",
    ]
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    Path(out_path).write_text("\n".join(text), encoding="utf-8")
    return verify_sm4_circuit(out_path)


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "verify":
        for p in sys.argv[2:]:
            print(json.dumps(verify_sm4_circuit(p)))
        sys.exit(0)

    out_dir = Path("reports/sm4-seeds")
    seeds = [
        ("sm4-a28-ad5", "nist-circuits/data/slp/aes/aes-sbox/aes-sbox-a28-ad5-g124-gd27-xx96-26.circ.txt"),
        ("sm4-a28-ad4", "nist-circuits/data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g131-gd31-xx103-43.circ.txt"),
        ("sm4-a32-ad7", "nist-circuits/data/slp/aes/aes-sbox/aes-sbox-a32-ad7-g103-gd32-xx71-10.circ.txt"),
        ("sm4-a35-ad3", "nist-circuits/data/slp/aes/aes-sbox/aes-sbox-a35-ad3-g139-gd27-xx104-38.circ.txt"),
    ]
    for label, src in seeds:
        best = None
        for iso_idx in range(8):
            dst = out_dir / f"{label}-iso{iso_idx}.circ.txt"
            res = transport_aes_to_sm4(src, dst, iso_idx)
            if best is None or res["metrics"]["Gates"] < best["metrics"]["Gates"]:
                best = res
        if best is not None:
            best_dst = out_dir / f"{label}-best.circ.txt"
            best_dst.write_text(Path(best["file"]).read_text(encoding="utf-8"), encoding="utf-8")
        print(f"Seed {label} (best of 8 GF isomorphisms): {best['file']} -> {best['metrics']} | {best['status']}")
