#!/usr/bin/env python3
"""HIGHT reference cipher (ISO/IEC 18033-3), Python >= 3.9.

Public bytes are in printed specification order: MK15..MK0 and X7..X0.
Internally state[i] is Xi; bit 8*i+j is bit j (LSB=0) of Xi.
The KISA C API uses the reverse byte order for both keys and blocks.

References:
  https://datatracker.ietf.org/doc/html/draft-kisa-hight-00
  https://iacr.org/archive/ches2006/04/04.pdf
  https://raw.githubusercontent.com/weidai11/cryptopp/master/hight.cpp
  https://raw.githubusercontent.com/weidai11/cryptopp/master/TestVectors/hight.txt
The latter implementation and vectors originate from KISA_HIGHT_ECB.c.
This is a research reference, not a constant-time production implementation.
"""
import random


def rol8(x, n):
    n %= 8
    return ((x << n) | (x >> (8 - n))) & 255


def F0(x):
    return rol8(x, 1) ^ rol8(x, 2) ^ rol8(x, 7)


def F1(x):
    return rol8(x, 3) ^ rol8(x, 4) ^ rol8(x, 6)


F0_TABLE = tuple(F0(x) for x in range(256))
F1_TABLE = tuple(F1(x) for x in range(256))


def generate_delta():
    """7-bit LFSR: delta[0]=0x5a; feedback s[i+3] XOR s[i]."""
    result = []
    d = 0x5a
    for _ in range(128):
        result.append(d)
        d = (d >> 1) | (((d ^ (d >> 3)) & 1) << 6)
    return tuple(result)


DELTA = generate_delta()


def key_schedule(key):
    if len(key) != 16:
        raise ValueError("HIGHT requires a 16-byte key (MK15..MK0)")
    mk = list(reversed(key))
    wk = tuple(mk[12:16] + mk[0:4])
    sk = [0] * 128
    for i in range(8):
        for j in range(8):
            sk[16*i+j] = (mk[(j-i) % 8] + DELTA[16*i+j]) & 255
            sk[16*i+j+8] = (mk[(j-i) % 8+8] + DELTA[16*i+j+8]) & 255
    return wk, tuple(sk)


def validate_rounds(rounds):
    if not isinstance(rounds, int) or not 0 <= rounds <= 32:
        raise ValueError("rounds must be in 0..32")


def whiten(state, keys, inverse=False):
    """Apply four whitening bytes to X0,X2,X4,X6 in place."""
    sign = -1 if inverse else 1
    state[0] = (state[0] + sign * keys[0]) & 255
    state[2] ^= keys[1]
    state[4] = (state[4] + sign * keys[2]) & 255
    state[6] ^= keys[3]


def round_function(state, subkeys, inverse=False):
    """Unrotated round, or its inverse; input/output ordered X0..X7."""
    x = list(state)
    sign = -1 if inverse else 1
    x[1] = (x[1] + sign * (F1_TABLE[x[0]] ^ subkeys[0])) & 255
    x[3] ^= (F0_TABLE[x[2]] + subkeys[1]) & 255
    x[5] = (x[5] + sign * (F1_TABLE[x[4]] ^ subkeys[2])) & 255
    x[7] ^= (F0_TABLE[x[6]] + subkeys[3]) & 255
    return x


class HIGHT:
    def __init__(self, key):
        self.wk, self.sk = key_schedule(key)

    def encrypt(self, block, rounds=32, final_swap=False, whitening=True):
        """Encrypt the first r rounds. Default is the standard full cipher.

        final_swap=False omits the last byte rotation. True retains it.
        whitening=True applies BOTH initial and final whitening, even at r=0;
        final whitening acts on even bytes of the returned orientation.
        """
        validate_rounds(rounds)
        if len(block) != 8:
            raise ValueError("HIGHT requires an 8-byte block (X7..X0)")
        x = list(reversed(block))
        if whitening:
            whiten(x, self.wk[:4])
        for r in range(rounds):
            x = round_function(x, self.sk[4*r:4*r+4])
            if r != rounds-1 or final_swap:
                x = x[-1:] + x[:-1]
        if whitening:
            whiten(x, self.wk[4:])
        return bytes(reversed(x))

    def decrypt(self, block, rounds=32, final_swap=False, whitening=True):
        """Exact inverse of encrypt with the same options."""
        validate_rounds(rounds)
        if len(block) != 8:
            raise ValueError("HIGHT requires an 8-byte block (X7..X0)")
        x = list(reversed(block))
        if whitening:
            whiten(x, self.wk[4:], inverse=True)
        for r in reversed(range(rounds)):
            if r != rounds-1 or final_swap:
                x = x[1:] + x[:1]
            x = round_function(x, self.sk[4*r:4*r+4], inverse=True)
        if whitening:
            whiten(x, self.wk[:4], inverse=True)
        return bytes(reversed(x))


def round_range(state, key, start=0, stop=32, inverse=False):
    """Indexed X0..X7 state, public MK15..MK0 key; no whitening.

    Execute absolute rounds [start, stop); only absolute round 31 omits
    rotation. This differs deliberately from encrypt's reduced-round API.
    """
    if not 0 <= start <= stop <= 32 or len(state) != 8:
        raise ValueError("require 8 bytes and 0 <= start <= stop <= 32")
    _, sk = key_schedule(key)
    x = list(state)
    for r in (reversed(range(start, stop)) if inverse else range(start, stop)):
        if inverse and r != 31:
            x = x[1:] + x[:1]
        x = round_function(x, sk[4*r:4*r+4], inverse)
        if not inverse and r != 31:
            x = x[-1:] + x[:-1]
    return bytes(x)


def encrypt(block, key, rounds=32, final_swap=False, whitening=True):
    return HIGHT(key).encrypt(block, rounds, final_swap, whitening)


def decrypt(block, key, rounds=32, final_swap=False, whitening=True):
    return HIGHT(key).decrypt(block, rounds, final_swap, whitening)


def self_test():
    assert DELTA[:8] == (0x5a, 0x6d, 0x36, 0x1b, 0x0d, 0x06, 0x03, 0x41)
    assert DELTA[127] == DELTA[0] and len(set(DELTA[:127])) == 127
    vectors = [
        ("00112233445566778899aabbccddeeff", "0000000000000000", "00f418aed94f03f2"),
        ("ffeeddccbbaa99887766554433221100", "0011223344556677", "23ce9f72e543e6d8"),
        # KISA reference vector, reversed from the C API byte order.
        ("8905d40a3794f3e9f17917088f4fe388", "62c57e32180d6dd7", "dde47722312ebce4"),
    ]
    for k, p, c in vectors:
        cipher = HIGHT(bytes.fromhex(k))
        actual = cipher.encrypt(bytes.fromhex(p))
        assert actual.hex() == c, (k, p, actual.hex(), c)
        assert cipher.decrypt(actual).hex() == p
    # KISA section 5.1 intermediate values pin down index/rotation order.
    kat_key = bytes.fromhex(vectors[0][0])
    kat = HIGHT(kat_key)
    assert bytes(reversed(kat.sk[:4])).hex() == "e7135b59"
    initial = [0] * 8
    whiten(initial, kat.wk[:4])
    assert bytes(reversed(initial)).hex() == "0000001100220033"
    first = round_range(initial, kat_key, 0, 1)
    assert bytes(reversed(first)).hex() == "00ce1138223f33e7"
    rng = random.Random(0x4849474854)
    count = 0
    for _ in range(1000):
        cipher = HIGHT(rng.getrandbits(128).to_bytes(16, "big"))
        p = rng.getrandbits(64).to_bytes(8, "big")
        for r in (0, 1, 5, 6, 7, 31, 32):
            for swap in (False, True):
                for whitening in (False, True):
                    c = cipher.encrypt(p, r, swap, whitening)
                    assert cipher.decrypt(c, r, swap, whitening) == p
                    assert cipher.encrypt(cipher.decrypt(p, r, swap, whitening), r, swap, whitening) == p
                    count += 1
    for _ in range(1000):
        key = rng.getrandbits(128).to_bytes(16, "big")
        p = rng.getrandbits(64).to_bytes(8, "big")
        a = rng.randrange(33)
        b = rng.randrange(a, 33)
        assert round_range(round_range(p, key, a, b), key, a, b, True) == p
    return {"round_range_checks": 1000, "vectors": len(vectors), "random_keys_plaintexts": 1000,
            "roundtrip_configurations": count, "status": "passed"}


if __name__ == "__main__":
    import json
    print(json.dumps(self_test(), indent=2))
