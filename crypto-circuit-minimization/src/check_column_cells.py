"""v7 fail-closed column-cell benchmark (8 carry-save + 6 exact instances).

Use --cnf-only --out-dir DIR to regenerate all 14 CNFs without external tools.
Use --write-report on the solver host to verify and record the complete suite.

Instead of fixing binary (bit1, bit2), allow ANY two output bits (c1, c2) satisfying:
  - if floor(v/2) == 0: c1 = 0 AND c2 = 0
  - if floor(v/2) == 1: c1 ^ c2 = 1   (either (1,0) or (0,1) — FREE choice per input row!)
  - if floor(v/2) == 2: c1 = 1 AND c2 = 1
"""
import os
import subprocess
import time
from pathlib import Path

KISSAT = os.environ.get("KISSAT", "kissat")
DRAT = os.environ.get("DRAT_TRIM", "drat-trim")
OUT = Path(__file__).resolve().parents[1] / "reports/sat-cells"

def generate_redundant_cs(name, n_in, sum_vals, r, *, expected_status="UNSAT"):
    if n_in < 0 or r < 0 or len(sum_vals) != 1 << n_in:
        raise ValueError("Invalid dimensions for carry-save truth specification")
    if any(type(v) is not int or not 0 <= v <= 5 for v in sum_vals):
        raise ValueError("Carry-save sums must be integers in [0, 5]")
    if expected_status not in ("SAT", "UNSAT"):
        raise ValueError("Expected status must be SAT or UNSAT")
    N = 1 << n_in
    clauses = []
    nvars = 0
    def newv():
        nonlocal nvars
        nvars += 1
        return nvars

    L_sel = [[newv() for _ in range(1 + n_in + k)] for k in range(r)]
    R_sel = [[newv() for _ in range(1 + n_in + k)] for k in range(r)]
    # 3 outputs: s0 (exact v&1), c1, c2 (redundant carry-save: c1 + c2 == v >> 1)
    O_sel = [[newv() for _ in range(1 + n_in + r)] for _ in range(3)]

    def add_xor2(a, b, z):
        clauses.extend([(-a, -b, -z), (a, b, -z), (a, -b, z), (-a, b, z)])
    def add_and2(a, b, z):
        clauses.extend([(-z, a), (-z, b), (-a, -b, z)])
    def add_xor_chain(lits):
        if not lits:
            v = newv(); clauses.append((-v,)); return v
        cur = lits[0]
        for nxt in lits[1:]:
            z = newv(); add_xor2(cur, nxt, z); cur = z
        return cur

    for x in range(N):
        x_bits = [(x >> i) & 1 for i in range(n_in)]
        g_vals = []
        for k in range(r):
            l_terms = [L_sel[k][0]]
            r_terms = [R_sel[k][0]]
            for i in range(n_in):
                if x_bits[i]:
                    l_terms.append(L_sel[k][1 + i])
                    r_terms.append(R_sel[k][1 + i])
            for j in range(k):
                p = newv(); add_and2(L_sel[k][1 + n_in + j], g_vals[j], p); l_terms.append(p)
                q = newv(); add_and2(R_sel[k][1 + n_in + j], g_vals[j], q); r_terms.append(q)
            lv = add_xor_chain(l_terms)
            rv = add_xor_chain(r_terms)
            gv = newv(); add_and2(lv, rv, gv)
            g_vals.append(gv)

        outs = []
        for j in range(3):
            o_terms = [O_sel[j][0]]
            for i in range(n_in):
                if x_bits[i]: o_terms.append(O_sel[j][1 + i])
            for k in range(r):
                p = newv(); add_and2(O_sel[j][1 + n_in + k], g_vals[k], p); o_terms.append(p)
            outs.append(add_xor_chain(o_terms))

        s0, c1, c2 = outs
        v = sum_vals[x]
        clauses.append((s0,) if (v & 1) else (-s0,))
        carry = v >> 1
        assert carry in (0, 1, 2), f"carry={carry} out of range for 2-bit CS"
        if carry == 0:
            clauses.append((-c1,)); clauses.append((-c2,))
        elif carry == 2:
            clauses.append((c1,)); clauses.append((c2,))
        else:
            # c1 != c2  <=>  (c1 | c2) & (-c1 | -c2)
            clauses.append((c1, c2)); clauses.append((-c1, -c2))

    return nvars, clauses, expected_status, {
        "name": f"{name}_r{r}", "n_in": n_in, "and_budget": r,
        "encoding": "redundant carry-save", "sum_vals": list(sum_vals),
        "selectors": {"left": L_sel, "right": R_sel, "outputs": O_sel},
    }


def instances():
    """Return the fixed benchmark inputs and independently specified expectations."""
    cases = []
    # 0. Sanity positive control: 4-bit counter with redundant CS (FA+HA) MUST be SAT at r=2, UNSAT at r=1!
    cases.append(("ctrl_4bit_cs", 4, [bin(x).count("1") for x in range(16)], 1))
    cases.append(("ctrl_4bit_cs", 4, [bin(x).count("1") for x in range(16)], 2))
    
    # 1. Maj(a,b,c) + s0 + t1 + cin with redundant 2-bit carry-save (standard = 3 ANDs; test r=2!)
    v_maj = [(( (x&1)&((x>>1)&1) ^ (x&1)&((x>>2)&1) ^ ((x>>1)&1)&((x>>2)&1) ) + ((x>>3)&1) + ((x>>4)&1) + ((x>>5)&1)) for x in range(64)]
    cases.append(("maj_s0_t1_cin_cs", 6, v_maj, 2))
    
    # 2. Ch(e,f,g) + h + s1 + cin with redundant 2-bit carry-save (standard = 3 ANDs; test r=2!)
    v_ch = [(( ((x&1)&((x>>1)&1)) ^ ((1-(x&1))&((x>>2)&1)) ) + ((x>>3)&1) + ((x>>4)&1) + ((x>>5)&1)) for x in range(64)]
    cases.append(("ch_h_s1_cin_cs", 6, v_ch, 2))
    
    # 3. 4 vars + const 1 (a+b+c+d+1) with redundant 2-bit carry-save (max 5 -> carry in {0,1,2}! standard = 2 FAs = 2 ANDs; test r=1 and r=2!)
    v_4p1 = [bin(x).count("1") + 1 for x in range(16)]
    cases.append(("4var_plus1_cs", 4, v_4p1, 1))
    cases.append(("4var_plus1_cs", 4, v_4p1, 2))
    
    # 4. Maj(a,b,c) + s0 + t1 + const1 (5 inputs, max 4 -> carry in {0,1,2}! standard = 1 Maj + 2 FAs? No, Maj+s0+t1+1 = 4 bits -> 1 Maj + 1 FA + 1 HA = 3 ANDs! Test r=2!)
    v_maj_p1 = [(( (x&1)&((x>>1)&1) ^ (x&1)&((x>>2)&1) ^ ((x>>1)&1)&((x>>2)&1) ) + ((x>>3)&1) + ((x>>4)&1) + 1) for x in range(32)]
    cases.append(("maj_s0_t1_plus1_cs", 5, v_maj_p1, 2))
    
    # 5. Ch(e,f,g) + h + s1 + const1 (5 inputs, max 4 -> carry in {0,1,2}! standard = 3 ANDs! Test r=2!)
    v_ch_p1 = [(( ((x&1)&((x>>1)&1)) ^ ((1-(x&1))&((x>>2)&1)) ) + ((x>>3)&1) + ((x>>4)&1) + 1) for x in range(32)]
    cases.append(("ch_h_s1_plus1_cs", 5, v_ch_p1, 2))
    return [(*case, "SAT" if (case[0], case[3]) in SAT_CASES else "UNSAT")
            for case in cases]

SAT_CASES = {
    ("ctrl_4bit_cs", 2),
    ("4var_plus1_cs", 2),
    ("maj_s0_t1_plus1_cs", 2),
    ("ch_h_s1_plus1_cs", 2),
}


def require(condition, message):
    """Fail closed even when Python is run with -O."""
    if not condition:
        raise RuntimeError(message)


def dimacs_bytes(nvars, clauses):
    """Canonical DIMACS, matching the archived clause and variable ordering."""
    return (f"p cnf {nvars} {len(clauses)}\n" + "".join(
        " ".join(map(str, clause)) + " 0\n" for clause in clauses
    )).encode("ascii")


def all_instances(exact_only=False):
    """Yield pure generator results; importing this module never runs a tool."""
    from check_exact_column_cells import generate_exact, instances as exact_instances
    groups = [] if exact_only else [(generate_redundant_cs, instances())]
    groups.append((generate_exact, exact_instances()))
    for generator, cases in groups:
        for name, n_in, truth, r, expected in cases:
            yield generator(name, n_in, truth, r, expected_status=expected)


def decode_witness(stdout, nvars, clauses, spec):
    """Decode selectors into primitive XOR/AND gates and check every input row.

    Signal names x0,... are inputs (x0 is the least significant row bit);
    0 and 1 are constants. Gate list order is topological.
    """
    model = {}
    terminated = False
    for line in stdout.splitlines():
        words = line.split()
        if not words or words[0] != "v":
            continue
        for word in words[1:]:
            lit = int(word)
            if lit == 0:
                terminated = True
                continue
            require(not terminated, "Model literals after terminating zero")
            var = abs(lit)
            require(1 <= var <= nvars, "Model variable out of range")
            require(var not in model or model[var] == (lit > 0), "Contradictory model")
            model[var] = lit > 0
    require(terminated, "Missing or unterminated Kissat model")
    require(all(any(model.get(abs(lit)) == (lit > 0) for lit in clause)
                for clause in clauses), "Model does not satisfy every CNF clause")
    selectors = spec["selectors"]
    require(all(v in model for rows in selectors.values() for row in rows for v in row),
            "Model omits affine selectors")
    gates = []
    inputs = [f"x{i}" for i in range(spec["n_in"])]
    basis = ["1", *inputs]

    def affine(row, signals):
        require(len(row) == len(signals), "Selector basis mismatch")
        terms = [signal for var, signal in zip(row, signals) if model[var]]
        if not terms:
            return "0"
        result = terms[0]
        for term in terms[1:]:
            output = f"t{len(gates)}"
            gates.append({"output": output, "op": "XOR", "inputs": [result, term]})
            result = output
        return result

    for k in range(spec["and_budget"]):
        left = affine(selectors["left"][k], basis)
        right = affine(selectors["right"][k], basis)
        output = f"g{k}"
        gates.append({"output": output, "op": "AND", "inputs": [left, right]})
        basis.append(output)
    outputs = [affine(row, basis) for row in selectors["outputs"]]
    table = []
    for x in range(1 << spec["n_in"]):
        values = {"0": 0, "1": 1, **{name: (x >> i) & 1 for i, name in enumerate(inputs)}}
        for gate in gates:
            a, b = (values[s] for s in gate["inputs"])
            values[gate["output"]] = a & b if gate["op"] == "AND" else a ^ b
        actual = [values[s] for s in outputs]
        if spec["encoding"] == "exact binary":
            ok = actual == [tt[x] for tt in spec["outputs_tt"]]
        else:
            ok = actual[0] + 2 * (actual[1] + actual[2]) == spec["sum_vals"][x]
        require(ok, f"Decoded witness mismatch at input {x}: {actual}")
        table.append(actual)
    return {"inputs": inputs, "constants": {"0": 0, "1": 1},
            "gates": gates, "outputs": outputs, "and_count": spec["and_budget"],
            "truth_table": table, "rows_verified": len(table), "truth_table_verified": True}


def artifact(path):
    import hashlib
    raw = path.read_bytes()
    root = Path(__file__).resolve().parents[1]
    try:
        label = str(path.resolve().relative_to(root))
    except ValueError:
        label = str(path.resolve())
    return {"artifact": label, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}


def run_instance(generated, out, kissat, drat, solver_timeout, drat_timeout):
    nvars, clauses, expected, spec = generated
    require(expected in ("SAT", "UNSAT"), "Invalid expected status")
    name = spec["name"]
    cnf_path, drat_path = out / f"{name}.cnf", out / f"{name}.drat"
    cnf_path.write_bytes(dimacs_bytes(nvars, clauses))
    # Never allow a stale proof to validate a new run. SAT runs request no proof.
    drat_path.unlink(missing_ok=True)
    command = [kissat, str(cnf_path)]
    if expected == "UNSAT":
        command.append(str(drat_path))
    t0 = time.monotonic()
    try:
        process = subprocess.run(command, capture_output=True, text=True, timeout=solver_timeout)
    finally:
        if expected == "SAT":
            drat_path.unlink(missing_ok=True)
    solver_sec = time.monotonic() - t0
    status = {10: "SAT", 20: "UNSAT"}.get(process.returncode)
    if status == "SAT":
        drat_path.unlink(missing_ok=True)
    require(status == expected,
            f"{name}: expected {expected}, got {status} (exit {process.returncode})\n{process.stderr}")
    status_lines = [line.strip() for line in process.stdout.splitlines() if line.startswith("s ")]
    require(status_lines == ["s SATISFIABLE" if status == "SAT" else "s UNSATISFIABLE"],
            f"{name}: missing or inconsistent solver status")
    record = {"name": name, "and_budget": spec["and_budget"], "n_in": spec["n_in"],
              "encoding": spec["encoding"], "expected_status": expected, "status": status,
              "cnf": artifact(cnf_path), "cnf_header": f"p cnf {nvars} {len(clauses)}",
              "truth_spec": spec, "solver_sec": solver_sec,
              "solver_stdout": process.stdout, "solver_stderr": process.stderr,
              "solver_returncode": process.returncode, "drat_verified": False,
              "drat_trim_sec": None, "drat_trim_stdout": None}
    if status == "UNSAT":
        require(drat_path.is_file(), f"{name}: solver produced no proof")
        t0 = time.monotonic()
        checked = subprocess.run([drat, str(cnf_path), str(drat_path)],
                                 capture_output=True, text=True, timeout=drat_timeout)
        record.update(drat_trim_sec=time.monotonic() - t0,
                      drat_trim_stdout=checked.stdout, drat_trim_stderr=checked.stderr,
                      drat_trim_returncode=checked.returncode)
        verified = checked.returncode == 0 and "s VERIFIED" in (
            checked.stdout + "\n" + checked.stderr).splitlines()
        require(status == "UNSAT" and verified, f"{name}: DRAT verification failed\n{checked.stdout}\n{checked.stderr}")
        record.update(drat_verified=True, drat=artifact(drat_path))
    else:
        record["witness"] = decode_witness(process.stdout, nvars, clauses, spec)
        record["witness_verified"] = True
    print(f"{name}: {status}; solver_sec={solver_sec:.6f}; "
          f"drat_trim_sec={record['drat_trim_sec']}", flush=True)
    return record


def provenance(kissat, drat):
    import platform
    version = subprocess.run([kissat, "--version"], capture_output=True, text=True,
                             check=True, timeout=10).stdout.strip()
    require(bool(version), "Kissat returned an empty version")
    cpu = platform.processor()
    if platform.system() == "Darwin":
        cpu = subprocess.run(["/usr/sbin/sysctl", "-n", "machdep.cpu.brand_string"],
                             capture_output=True, text=True, check=True, timeout=10).stdout.strip()
    elif Path("/proc/cpuinfo").is_file():
        cpu = next((line.split(":", 1)[1].strip()
                    for line in Path("/proc/cpuinfo").read_text().splitlines()
                    if line.startswith("model name")), cpu)
    return {"kissat_version": version, "kissat_sha256": artifact(Path(kissat))["sha256"],
            "drat_trim_sha256": artifact(Path(drat))["sha256"],
            "host_cpu": cpu or platform.machine(), "os_version": platform.platform(),
            "python_version": platform.python_version()}


def run_cli(exact_only=False):
    import argparse
    import json
    import shutil
    import tempfile
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cnf-only", action="store_true", help="Write deterministic CNFs without invoking tools")
    parser.add_argument("--out-dir", type=Path, default=OUT, help="CNF/proof directory (use a temporary directory for comparison)")
    if not exact_only:
        parser.add_argument("--write-report", nargs="?", type=Path,
                            const=root / "reports/column_cell_lower_bounds.json",
                            help="Run and verify all 14 instances, then atomically write the report")
    parser.add_argument("--solver-timeout", type=float, default=180)
    parser.add_argument("--drat-timeout", type=float, default=60)
    args = parser.parse_args()
    report_path = getattr(args, "write_report", None)
    if args.cnf_only and report_path:
        parser.error("--cnf-only and --write-report are mutually exclusive")
    generated = list(all_instances(exact_only))
    require(len(generated) == (6 if exact_only else 14), "Incomplete benchmark suite")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.cnf_only:
        for nvars, clauses, expected, spec in generated:
            (args.out_dir / f"{spec['name']}.cnf").write_bytes(dimacs_bytes(nvars, clauses))
        print(f"Wrote {len(generated)} CNFs to {args.out_dir}; no solver invoked.")
        return
    kissat, drat = shutil.which(KISSAT), shutil.which(DRAT)
    require(kissat is not None and drat is not None, "KISSAT and DRAT_TRIM must resolve to executables")
    metadata = provenance(kissat, drat)
    results = [run_instance(case, args.out_dir, kissat, drat, args.solver_timeout, args.drat_timeout)
               for case in generated]
    if report_path:
        report = {"schema": 2, "version": "v7", **metadata,
                  "scope": "Per-column XAG multiplicative complexity only; no global multi-round lower bound.",
                  "encoding_completeness": "Each AND operand is an arbitrary affine combination of inputs and earlier AND outputs; outputs are arbitrary affine combinations. Carry-save outputs satisfy v = s0 + 2*(c1+c2), allowing either carry encoding independently for each input row.",
                  "verification_provenance": "Fresh solver runs; UNSAT proofs checked by drat-trim and SAT witnesses decoded and exhaustively verified.",
                  "lower_bounds": {"maj_s0_t1_cin_cs": 3, "ch_h_s1_cin_cs": 3, "maj_plus_s0_t1": 2},
                  "results": results}
        report_path.parent.mkdir(parents=True, exist_ok=True)
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(mode="w", dir=report_path.parent,
                                             prefix=report_path.name + ".", delete=False) as stream:
                temporary = Path(stream.name)
                json.dump(report, stream, indent=2)
                stream.write("\n")
            temporary.replace(report_path)
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
        print(f"Wrote verified report: {report_path}")


if __name__ == "__main__":
    run_cli()
