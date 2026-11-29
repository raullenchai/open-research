import json, re, subprocess, time
from pathlib import Path

ROOT = Path.home() / "abc-bench"
RESYN2 = "balance; rewrite; refactor; balance; rewrite; rewrite -z; balance; refactor -z; rewrite -z; balance"

def parse_print_gates(stdout: str):
    counts = {}
    for line in stdout.splitlines():
        m = re.match(r"^\s*(AND|XOR|XNOR|NOT|BUF|ZERO|ONE)\s+Fanin\s*=\s*\d+\s+Instance\s*=\s*(\d+)", line)
        if m:
            counts[m.group(1)] = int(m.group(2))
    aig = re.findall(r"and\s*=\s*(\d+)\s+lev\s*=\s*(\d+)", stdout)
    return dict(
        and_gates=counts.get("AND", 0),
        xor_gates=counts.get("XOR", 0),
        xnor_gates=counts.get("XNOR", 0),
        not_gates=counts.get("NOT", 0),
        total_gates=sum(counts.get(k, 0) for k in ("AND", "XOR", "XNOR", "NOT")),
        aig_initial=dict(nodes=int(aig[0][0]), lev=int(aig[0][1])) if len(aig)>0 else None,
        aig_after_resyn2_dc2_resyn2=dict(nodes=int(aig[-1][0]), lev=int(aig[-1][1])) if len(aig)>1 else None,
    )

targets = [
    ("nist_fixed512", "sha256-input512.slp", 22385, 115882),
    ("v3_fixed512_a21899", "sha256-input512-ripple-adaptive-v3-fused-last-e-no-dickson-a21899-ad1604-g111790-gd5099-xx89374-23133.slp.gz", 21899, 111790),
    ("nist_var768", "sha256-iv256+input512.slp", 22632, 118287),
    ("v3_var768_a22270", "sha256-iv256+input512-ripple-adaptive-v3-fused-last-no-dickson-a22270-ad1607-g114782-gd5177-xx92019-22730.slp.gz", 22270, 114782),
]

results = []
for name, fname, orig_and, orig_tot in targets:
    blif = ROOT / f"{name}.blif"
    row = dict(name=name, file=fname, orig_and=orig_and, orig_total=orig_tot)
    for tag, genlib in [("abc_resyn2_dc2_unit", ROOT / "xag_unit.genlib"), ("abc_resyn2_dc2_mc", ROOT / "xag_mc.genlib")]:
        t0 = time.monotonic()
        cmd = f"read_genlib {genlib}; read_blif {blif}; strash; print_stats; {RESYN2}; dc2; {RESYN2}; print_stats; map -a; print_gates"
        p = subprocess.run(["yosys-abc", "-c", cmd], capture_output=True, text=True, check=True)
        res = parse_print_gates(p.stdout)
        res["seconds"] = round(time.monotonic() - t0, 2)
        row[tag] = res
        print(f"{name} {tag}: AND={res['and_gates']} XOR={res['xor_gates']} XNOR={res['xnor_gates']} NOT={res['not_gates']} TOT={res['total_gates']} AIG={res['aig_after_resyn2_dc2_resyn2']} ({res['seconds']}s)", flush=True)
    results.append(row)

(ROOT / "abc_benchmark_results.json").write_text(json.dumps(results, indent=2) + "\n")
print("DONE_ABC_FINAL", flush=True)
