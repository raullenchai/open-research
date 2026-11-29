#!/usr/bin/env python3
"""Exact NCFF SLP to Bristol Fashion with polarity propagation.

NOT is a polarity bit; XOR/XNOR propagate it; only AND inputs materialize
cached inversions. EMP BristolFormat has no EQW, so output copies use INV.
Use --naive to reproduce the original XOR+INV lowering and two output layers.
"""
import argparse
import gzip
from pathlib import Path
from verifier import parse_text


def export(source, destination, naive=False):
    source, destination = Path(source), Path(destination)
    text = gzip.open(source, 'rt').read() if source.suffix == '.gz' else source.read_text()
    c = parse_text(text)
    wires = {x: (i, False) for i, x in enumerate(c.inputs)}
    gates = []
    next_wire = len(wires)
    inv_cache = {}

    def emit(op, args):
        nonlocal next_wire
        out = next_wire
        next_wire += 1
        gates.append(f'{len(args)} 1 ' + ' '.join(map(str, [*args, out])) + f' {op}')
        return out

    def invert(base):
        if base not in inv_cache:
            inv_cache[base] = emit('INV', [base])
        return inv_cache[base]

    for g in c.gates:
        for a in g.args:
            if a not in wires and a in ('0', '1'):
                if '0' not in wires:
                    if not c.inputs:
                        raise ValueError('Bristol constants require at least one input wire')
                    wires['0'] = (emit('XOR', [0, 0]), False)
                if a == '1':
                    base = wires['0'][0]
                    wires['1'] = (emit('INV', [base]), False) if naive else (base, True)
        args = [wires[a] for a in g.args]
        if naive:
            w = emit({'NOT': 'INV', 'XNOR': 'XOR'}.get(g.op, g.op), [b for b, _ in args])
            if g.op == 'XNOR':
                w = emit('INV', [w])
            wires[g.out] = (w, False)
        elif g.op == 'NOT':
            base, neg = args[0]
            wires[g.out] = (base, not neg)
        elif g.op in ('XOR', 'XNOR'):
            (a, na), (b, nb) = args
            wires[g.out] = (emit('XOR', [a, b]), na ^ nb ^ (g.op == 'XNOR'))
        elif g.op == 'AND':
            wires[g.out] = (emit('AND', [invert(b) if n else b for b, n in args]), False)
        else:
            raise ValueError(f'unsupported gate: {g.op}')

    outputs = [wires[o] for o in c.outputs]
    already_final = outputs == [(w, False) for w in range(next_wire-len(outputs), next_wire)]
    if naive:
        inverted = [emit('INV', [b]) for b, _ in outputs]
        for w in inverted:
            emit('INV', [w])
    elif not already_final:
        # Prepare complements BEFORE the contiguous final range. A negated
        # output needs one INV; a positive output needs at most two (cached).
        # Final output placement may duplicate an internal inversion: aliases
        # still need distinct output slots in EMP's implicit output interface.
        inverted = [b if n else invert(b) for b, n in outputs]
        for w in inverted:
            emit('INV', [w])
    assert sum(g.op == 'AND' for g in c.gates) == sum(g.endswith(' AND') for g in gates)
    destination.write_text(f'{len(gates)} {next_wire}\n1 {len(c.inputs)}\n1 {len(c.outputs)}\n\n' + '\n'.join(gates) + '\n')
    return c


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source')
    p.add_argument('destination')
    p.add_argument('--naive', action='store_true', help='reproduce XOR+INV lowering')
    a = p.parse_args()
    export(a.source, a.destination, naive=a.naive)
