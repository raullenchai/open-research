#!/usr/bin/env python3
"""Print all gate tallies, party medians and matched percentage deltas."""
import json
from pathlib import Path
r=json.loads((Path(__file__).resolve().parents[3]/'reports/zk_gc_benchmark.json').read_text())
print('| Circuit | Gates | AND | XOR | INV | Naive gates |')
print('|---|---:|---:|---:|---:|---:|')
for c in r['circuits']:
    print(f"| {c['name']} | {c['num_gate']:,} | {c['counts']['AND']:,} | {c['counts']['XOR']:,} | {c['counts']['INV']:,} | {c.get('naive',{}).get('num_gate','—')} |")
print('\nTimes are median wall milliseconds; bytes are median application bytes sent. P1/P2 = prover/verifier for ZK, garbler/evaluator for GC.\n')
print('| Protocol | Circuit | N | P1 ms | P2 ms | P1 bytes | P2 bytes |')
print('|---|---|---:|---:|---:|---:|---:|')
for row in r['summaries']:
    a,b=row['parties']
    print(f"| {row['protocol']} | {row['circuit']} | {row['N']} | {a['wall_ms']['median']:.2f} | {b['wall_ms']['median']:.2f} | {a['bytes_sent']['median']:,} | {b['bytes_sent']['median']:,} |")
print('\nDeltas = 100 × (v4 / baseline − 1); negative is reduction.\n')
print('| Protocol | Comparison | N | P1 time % | P2 time % | P1 bytes % | P2 bytes % |')
print('|---|---|---:|---:|---:|---:|---:|')
for d in r['deltas']:
    a,b=d['parties']
    print(f"| {d['protocol']} | {d['circuit']} / {d['baseline']} | {d['N']} | {a['wall_ms']:+.2f} | {b['wall_ms']:+.2f} | {a['bytes_sent']:+.2f} | {b['bytes_sent']:+.2f} |")
