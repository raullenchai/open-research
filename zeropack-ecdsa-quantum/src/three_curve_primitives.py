"""Gate emitters for three prime fields, including controlled modular addition."""
from functools import lru_cache
import dense_qrom_and_p256_wrapper as word
from dense_qrom_and_p256_wrapper import require
MASK = (1 << 64) - 1
CURVES = {'secp256k1': (256, 2**256-2**32-977),
          'P256': (256, 2**256-2**224+2**192+2**96-1),
          'Curve25519': (255, 2**255-19)}
ALPHABET = {'X', 'CX', 'CCX', 'H', 'Z', 'M_X', 'CZ_if', 'Reset'}
def int_bits(v, w):
    return [v >> i & 1 for i in range(w)]

def _cb_x(b, q, spec_bit, ctrl=None):
    """X/CX on q gated by a cbspec bit.  A compile-time int folds at
    build time (0 -> skip); a per-shot classical Bit rides as a when=
    condition -- the X stays Clifford-class (CX), the CX promotes to a
    full Toffoli (CCX).
    """
    if isinstance(spec_bit, int):
        if spec_bit == 0:
            return
        if ctrl is None:
            b.x(q)
        else:
            b.cx(ctrl, q)
    elif ctrl is None:
        b.x(q, when=spec_bit)
    else:
        b.cx(ctrl, q, when=spec_bit)

def _ccx_cond_const(b, c1, c2, target, s0, s1, ctrl=None):
    """target ^= (c1^b0)&(c2^b1) with b0/b1 cbspec bits, optionally gated so
    the constant is zero when ctrl=0 (the controlled Gidney carry trick).
    """
    _cb_x(b, c1, s0, ctrl)
    _cb_x(b, c2, s1, ctrl)
    b.ccx(c1, c2, target)
    _cb_x(b, c2, s1, ctrl)
    _cb_x(b, c1, s0, ctrl)

def _xor_carries(b, a, cb, out, cin, ctrl=None, include_top=False):
    """out[i] ^= carry_{i+1} of (a + ctrl*C); a = complemented final sum."""
    n = len(a)
    hi = n if include_top else n - 1
    if hi <= 0:
        return
    for i in range(hi - 1, 0, -1):
        _ccx_cond_const(b, a[i], out[i - 1], out[i], cb[i], 0, ctrl=ctrl)
    for i in range(hi):
        _cb_x(b, out[i], cb[i], ctrl)
    _ccx_cond_const(b, cin, a[0], out[0], cb[0], cb[0], ctrl=ctrl)
    for i in range(1, hi):
        _ccx_cond_const(b, a[i], out[i - 1], out[i], cb[i], cb[i], ctrl=ctrl)

def _gidney_pos(b, a_i, cb_i, dirty_i, cur, spare, anc, ctrl, mid=None):
    """One position of the borrowed-dirty Gidney ladder (the shared core
    of gidney_add_const and gidney_cmp_ge): dress anc with the constant
    bit, fold the incoming carry (cur) into anc / a_i, AND the pair into
    spare (the outgoing carry), write the dirty target, run the caller's
    mid section (top-bit out write / operand restore), then unfold the
    carry from anc and undress.
    """
    _cb_x(b, anc, cb_i, ctrl)
    b.cx(cur, anc)
    b.cx(cur, a_i)
    b.ccx(a_i, anc, spare)
    b.cx(cur, spare)
    b.cx(spare, dirty_i)
    if mid is not None:
        mid()
    b.cx(cur, anc)
    _cb_x(b, anc, cb_i, ctrl)

def gidney_add_const(b, target, cb, dirty, clean3, ctrl=None):
    """target += C mod 2^n (C as cbspec list), n-1 borrowed dirty qubits,
    3 clean.  Measurement-based (HMR + conditioned-Z phase repair).
    local: gadgets.arith.add takes a qubit operand — a constant costs an
    n-bit clean scratch (n-1 Toffoli, n-1 transient ANDs, +n width);
    this pays 3n-4 Toffoli to borrow dirty data wires at zero fresh
    allocs (the width frontier's trade).
    """
    n = len(target)
    a = list(target)
    if n == 0:
        return
    if n == 1:
        _cb_x(b, a[0], cb[0], ctrl)
        return
    require(len(dirty) >= n - 1 and len(clean3) >= 3, 'source invariant')
    cy, nxt, anc = (clean3[0], clean3[1], clean3[2])
    cur, spare = (cy, nxt)
    mbits = []
    for i in range(n - 1):
        _gidney_pos(b, a[i], cb[i], dirty[i], cur, spare, anc, ctrl)
        _cb_x(b, a[i], cb[i], ctrl)
        if i > 0:
            mbits.append(b.hmr(cur))
        cur, spare = (spare, cur)
    _cb_x(b, a[n - 1], cb[n - 1], ctrl)
    b.cx(cur, a[n - 1])
    mbits.append(b.hmr(cur))
    for i in range(n - 1):
        b.z(dirty[i], cond=mbits[i])
    for q in a:
        b.x(q)
    _xor_carries(b, a, cb, dirty, clean3[0], ctrl=ctrl)
    for q in a:
        b.x(q)
    for i in range(n - 1):
        b.z(dirty[i], cond=mbits[i])

def gidney_cmp_ge(b, target, k_cb, out, dirty, clean3, ctrl=None):
    """out ^= ctrl & [target >= k]; k_cb = cbspec of (2^n - k) mod 2^n.
    Needs n dirty and 3 clean.  Self-inverse.  k must be in (0, 2^n).
    local: gadgets.arith has no comparator (add(cout=) leaves the sum
    in its target); this restores everything at 3n-1 Toffoli on the
    same borrowed-dirty profile.
    """
    n = len(target)
    a = list(target)
    require(len(dirty) >= n and len(clean3) >= 3, 'source invariant')
    cy, nxt, anc = (clean3[0], clean3[1], clean3[2])
    cur, spare = (cy, nxt)
    mbits = []
    for i in range(n):

        def mid(i=i, cur=cur, spare=spare):
            if i == n - 1:
                if ctrl is None:
                    b.cx(spare, out)
                else:
                    b.ccx(ctrl, spare, out)
            b.cx(cur, a[i])
        _gidney_pos(b, a[i], k_cb[i], dirty[i], cur, spare, anc, ctrl, mid=mid)
        if i > 0:
            mbits.append(b.hmr(cur))
        cur, spare = (spare, cur)
    mbits.append(b.hmr(cur))
    for i in range(n):
        b.z(dirty[i], cond=mbits[i])
    _xor_carries(b, a, k_cb, dirty, clean3[0], ctrl=ctrl, include_top=True)
    for i in range(n):
        b.z(dirty[i], cond=mbits[i])

def ctrl_qq_add_flag(b, ctrl, addend, acc, carry, flag, inv=False):
    """acc += ctrl*addend mod 2^n, flag ^= ctrl*carry_out (paper App. A
    specialized controlled ripple; 3n+1 Toffoli).  inv emits the exact
    inverse (controlled subtract, flag toggled by the same carry).
    local: gadgets.arith.add has no controlled form; the [CDKM] maj
    cell itself is the shared gadget.
    """
    bb, a = (list(addend), list(acc))
    n = len(a)
    if n == 0:
        return
    if not inv:
        for i in range(n):
            maj(b, a[i], bb[i], carry)
        b.ccx(ctrl, carry, flag)
        for i in range(n - 1, -1, -1):
            b.ccx(a[i], bb[i], carry)
            b.cx(carry, a[i])
            b.ccx(ctrl, bb[i], a[i])
            b.cx(carry, bb[i])
    else:
        for i in range(n):
            b.cx(carry, bb[i])
            b.ccx(ctrl, bb[i], a[i])
            b.cx(carry, a[i])
            b.ccx(a[i], bb[i], carry)
        b.ccx(ctrl, carry, flag)
        for i in range(n - 1, -1, -1):
            maj_inv(b, a[i], bb[i], carry)

def cuccaro_lt_flag(b, left, right, flag, carry, ctrl=None):
    """flag ^= (ctrl &) [left < right]: high-bit-only Cuccaro comparator
    (2n+O(1) Toffoli); everything else restored.  Self-inverse.
    local: gadgets.arith.add(cout=) computes the carry but leaves the
    sum in its target; this restores both operands (2n+1 Toffoli
    controlled, 2n plain) on the shared maj/maj_inv cells.
    """
    lf, rt = (list(left), list(right))
    n = len(lf)
    require(len(rt) == n and n >= 1, 'source invariant')
    if n == 1:
        b.x(lf[0])
        if ctrl is None:
            b.ccx(lf[0], rt[0], flag)
        else:
            b.ccx(lf[0], rt[0], carry)
            b.ccx(ctrl, carry, flag)
            b.ccx(lf[0], rt[0], carry)
        b.x(lf[0])
        return
    for q in rt:
        b.x(q)
    b.x(carry)
    for c, y, a in [(carry, rt[0], lf[0])] + [(lf[i - 1], rt[i], lf[i]) for i in range(1, n)]:
        maj(b, c, y, a)
    b.x(lf[n - 1])
    if ctrl is None:
        b.cx(lf[n - 1], flag)
    else:
        b.ccx(ctrl, lf[n - 1], flag)
    b.x(lf[n - 1])
    for c, y, a in reversed([(carry, rt[0], lf[0])] + [(lf[i - 1], rt[i], lf[i]) for i in range(1, n)]):
        maj_inv(b, c, y, a)
    b.x(carry)
    for q in rt:
        b.x(q)

def ctrl_mod_add(b, ctrl, addend, target, p, n, ma, inv=False):
    """target <- target + ctrl*addend mod p (paper App. A, 11n+O(1) Toffoli).
    ma: dict(carry, flag); the addend register doubles as the comparator /
    dirty workspace.  inv gives the exact inverse.
    """
    carry, flag = (ma['carry'], ma['flag'])
    k_cb_p = int_bits(((1 << n) - p) % (1 << n), n)
    dirty = list(addend)

    def fwd_parts():
        ctrl_qq_add_flag(b, ctrl, addend, target, carry, flag)
        gidney_cmp_ge(b, target, k_cb_p, flag, dirty, ma['clean3'])
        gidney_add_const(b, target, k_cb_p, dirty[:n - 1], ma['clean3'], ctrl=flag)
        cuccaro_lt_flag(b, target, addend, flag, carry, ctrl=ctrl)

    def inv_parts():
        cuccaro_lt_flag(b, target, addend, flag, carry, ctrl=ctrl)
        gidney_add_const(b, target, int_bits(p, n), dirty[:n - 1], ma['clean3'], ctrl=flag)
        gidney_cmp_ge(b, target, k_cb_p, flag, dirty, ma['clean3'])
        ctrl_qq_add_flag(b, ctrl, addend, target, carry, flag, inv=True)
    inv_parts() if inv else fwd_parts()

def maj(b, c, bq, a2):
    """[CDKM] MAJ step: ``a2 <- MAJ(c, bq, a2)`` (the ripple carry), with
    ``c <- c^a2`` and ``bq <- bq^a2`` left in one's-complement form for the
    matching :func:`uma`. 1 executed Toffoli, no ancilla.
    """
    b.cx(a2, bq)
    b.cx(a2, c)
    b.ccx(c, bq, a2)

def maj_inv(b, c, bq, a2):
    """Exact adjoint of :func:`maj` (each gate is self-inverse; reversed
    order). 1 executed Toffoli.
    """
    b.ccx(c, bq, a2)
    b.cx(a2, c)
    b.cx(a2, bq)

class Emitter(word.Emitter):
    """Lower conditioned single-Z to CZ_if with a prepared constant-one rail."""
    def finish(self, used):
        one = used
        if any(g[0] == 'Z_if' for g in self.gates):
            self.gates = [('X', one)] + [
                ('CZ_if', g[1], one, g[2]) if g[0] == 'Z_if' else g
                for g in self.gates] + [('X', one)]
            used += 1
        require(all(g[0] in ALPHABET for g in self.gates), 'gate alphabet')
        self.wires = used
        return self

    def x(self, q):
        self.emit('X', q)

    def cx(self, a, b):
        self.emit('CX', a, b)

    def ccx(self, a, b, c):
        self.emit('CCX', a, b, c)

    def hmr(self, q):
        return self.mx(q)

    def z(self, q, cond):
        self.emit('Z_if', q, cond)


def trailing(x):
    require(x > 0, 'positive trailing-zero input')
    return (x & -x).bit_length()-1


def constant_adder(n, constant, variant='clean', controls=1):
    require(n >= 4 and controls in (1, 2), 'adder dimensions')
    e = Emitter()
    target = list(range(controls, controls+n))
    clean = list(range(controls+n, controls+n+(3 if variant == 'clean' else 2)))
    dirty = list(range(clean[-1]+1, clean[-1]+n-1)) if variant == 'dirty' else []
    end = max(target+clean+dirty)+1
    control = 0
    if controls == 2:
        control = end
        end += 1
        e.ccx(0, 1, control)
    offset = [word.singleton(control) if constant >> i & 1 else frozenset() for i in range(n)]
    if variant == 'clean':
        word.three_add(e, target, offset, clean)
    else:
        word.dirty_add(e, target, offset, clean, dirty)
    # With enable=0 this adder has identically zero net measured phase.
    # Gate paired spectator phase repairs by enable, avoiding a constant rail.
    e.gates = [('CZ_if', g[1], control, g[2])
               if g[0] == 'Z_if' and g[1] != control else g for g in e.gates]
    if controls == 2:
        m = e.mx(control)
        e.emit('CZ_if', 0, 1, m)
    e.finish(end)
    clean = [q for q in range(controls+n, e.wires) if q not in dirty]
    return e, target, clean, dirty


def fold(curve, variant='clean', reverse=False):
    n, p = CURVES[curve]
    c = (p+1)//2
    z = trailing(c)
    constant = (-c if reverse else c) >> z
    return constant_adder(n-z, constant % (1 << (n-z)), variant)


@lru_cache(None)
def and_plan(r, k):
    """CCX-minimal recursive clean conjunction in this explicit pebbling family."""
    if r <= 1:
        return 0, 0
    if r <= k+2:
        return r-1, 0
    if k == 0:
        return 10**9, 0
    return min((2*and_plan(h, k-1)[0]-1+and_plan(r-h+1, k-1)[0], h)
               for h in range(2, r))


def conjunction(e, controls, out, pool, erase=False):
    """Compute AND into zero, or erase a known AND by actual X measurement."""
    r = len(controls)
    require(r >= 2, 'conjunction arity')
    _, split = and_plan(r, len(pool))
    if split:
        a = pool[0]
        conjunction(e, controls[:split], a, pool[1:])
        conjunction(e, [a]+controls[split:], out, pool[1:], erase)
        conjunction(e, controls[:split], a, pool[1:], True)
        return
    chain = controls[:1]+pool[:r-2]+[out]
    for i in range(r-2):
        e.ccx(chain[i], controls[i+1], chain[i+1])
    if erase:
        e.emit('CZ_if', chain[-2], controls[-1], e.mx(out))
    else:
        e.ccx(chain[-2], controls[-1], out)
    for i in reversed(range(r-2)):
        e.emit('CZ_if', chain[i], controls[i+1], e.mx(chain[i+1]))


@lru_cache(None)
def decrement_plan(n, k):
    if n <= k+1:
        return n, 0
    if k < 1:
        return 10**9, 0
    return min((and_plan(a+1, k-1)[0]+decrement_plan(n-a, k-1)[0]
                +decrement_plan(a, k-1)[0], a) for a in range(1, n))


def decrement(e, bits, cin, cout, pool, clear_out=False):
    """Subtract cin; XOR the outgoing borrow into cout, optionally clearing it.

    A checkpoint is computed before the upper region changes. The descending
    pass recomputes its final carry directly into the checkpoint (zero extra
    CCX), then erases intra-block carries by M_X with their unchanged parents.
    """
    n = len(bits)
    _, split = decrement_plan(n, len(pool))
    if split:
        c = pool[0]
        low, high = bits[:split], bits[split:]
        for q in low:
            e.x(q)
        conjunction(e, [cin]+low, c, pool[1:])
        for q in low:
            e.x(q)
        decrement(e, high, c, cout, pool[1:], clear_out)
        decrement(e, low, cin, c, pool[1:], True)
        return
    require(n-1 <= len(pool), 'decrement scratch')
    chain = [cin]+pool[:n-1]
    for i in range(n-1):
        e.x(bits[i])
        e.ccx(chain[i], bits[i], chain[i+1])
        e.x(bits[i])
    e.x(bits[-1])
    e.ccx(chain[-1], bits[-1], cout)
    e.x(bits[-1])
    for i in reversed(range(n)):
        e.cx(chain[i], bits[i])
        if i:
            e.x(bits[i-1])
            e.emit('CZ_if', chain[i-1], bits[i-1], e.mx(chain[i]))
            e.x(bits[i-1])


def sub9(n=255, reverse=False):
    require(n >= 6, 'sub9 width')
    e = Emitter()
    target = list(range(1, n+1))
    # Nineteen work rails plus low borrow; the zero top data rail makes 21.
    borrow = n+1
    pool = list(range(n+2, n+21))
    if reverse:
        for q in target:
            e.x(q)
    offset = [word.singleton(0) if 23 >> i & 1 else frozenset() for i in range(5)]
    start = len(e.gates)
    word.clean_add(e, target[:4]+[borrow], offset, pool[:3])
    low_gates = e.gates[start:]
    e.gates[start:] = [('X', pool[3])] + [
        ('CZ_if', g[1], pool[3], g[2]) if g[0] == 'Z_if' else g
        for g in low_gates] + [('X', pool[3])]
    decrement(e, target[4:-1], borrow, target[-1], pool)
    e.cx(0, target[-1])
    # On the final low nibble, borrow = l AND (r3 OR (r0 AND r1 AND r2)).
    a, b, c = pool[:3]
    e.ccx(target[0], target[1], a)
    e.ccx(a, target[2], b)
    e.ccx(0, b, c)
    e.cx(c, borrow)
    e.ccx(0, target[3], borrow)
    e.ccx(c, target[3], borrow)
    e.emit('CZ_if', 0, b, e.mx(c))
    e.emit('CZ_if', a, target[2], e.mx(b))
    e.emit('CZ_if', target[0], target[1], e.mx(a))
    if reverse:
        for q in target:
            e.x(q)
    e.finish(n+21)
    return e, target, list(range(n+1, e.wires)), []


def qq(n, p, reverse=False):
    e = Emitter()
    target = list(range(n))
    addend = list(range(2*n, 3*n))
    ctrl, carry, flag = 3*n, 3*n+1, 3*n+2
    ctrl_mod_add(e, ctrl, addend, target, p, n,
                      {'carry': carry, 'flag': flag, 'clean3': list(range(3*n+3, 3*n+6))}, inv=reverse)
    e.finish(3*n+6)
    return e, target, addend, ctrl


def receipt(e):
    return dict(e.summary(), wires=e.wires, measurements=e.measurements)

