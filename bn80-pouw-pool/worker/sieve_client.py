#!/usr/bin/env python3
"""
Zero-dependency (Python 3 stdlib only) distributed work-unit client for the Open BN-STNFS PoUW pool.
CADO-NFS `wuclient.py` analogue: lease special-q index ranges, run the CUDA siever, submit relations.

    python3 worker/sieve_client.py --pool http://HOST:18780 --handle YOUR_HANDLE --device 0
    python3 worker/sieve_client.py --pool http://HOST:18780 --handle YOUR_HANDLE --once

Loop:
  1. query the GPU model (nvidia-smi, fallback "Unknown GPU")
  2. POST /api/lease      -> {lease_id, curve_id, q_start, q_end, sieve_defaults, ...}
  3. run  worker/bn_12d_sieve --curve C --q-start A --q-end B --shells N --device D --out-rels FILE
     (+ the lease's smoothness bounds so the relations match the pool's verifier exactly)
  4. while it runs: POST /api/heartbeat periodically (keeps the lease alive, reports Gcand/s)
  5. locally pre-verify the JSONL relations with ../verifier/verify_share.py (if importable)
  6. POST /api/submit {relations: [...], complete_lease: true}

Self-test helper (used by `make -C worker host-test`):
    python3 worker/sieve_client.py --crosscheck-norms FILE
compares the C++ CRT norms / coprimality dump (bn_12d_sieve_host_test --dump-vectors) with verify_share.py.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import re
import signal
import socket
import subprocess
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.request
import uuid
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DEFAULT_BIN = HERE / "bn_12d_sieve"
CURVE_FILES = {"bn80": "bn80_k635.json", "bn96": "bn96_k613.json", "bn128": "bn128_k613.json"}
SUBMIT_BATCH = 1000  # pool accepts <= 5000 relations / 8 MiB per request


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ----------------------------------------------------------------------------------------------
# HTTP helpers (urllib only)
# ----------------------------------------------------------------------------------------------
class PoolError(RuntimeError):
    def __init__(self, msg: str = "", status: int = 0):
        super().__init__(msg)
        self.status = status  # HTTP status code (0 = transport-level error)


def http_post(base: str, path: str, obj: Dict[str, Any], timeout: float = 120.0) -> Dict[str, Any]:
    url = base.rstrip("/") + path
    data = json.dumps(obj, separators=(",", ":")).encode("utf-8")
    req = urllib.request.Request(url, data=data, method="POST", headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        body = ""
        try:
            body = e.read().decode("utf-8", "replace")
        except Exception:
            pass
        raise PoolError(f"HTTP {e.code} from {path}: {body[:300]}", status=e.code) from e
    except (urllib.error.URLError, socket.timeout, ConnectionError, json.JSONDecodeError) as e:
        raise PoolError(f"{path}: {e}") from e


def http_post_retry(base: str, path: str, obj: Dict[str, Any], tries: int = 4, timeout: float = 120.0) -> Dict[str, Any]:
    delay = 2.0
    last: Optional[Exception] = None
    for attempt in range(tries):
        try:
            return http_post(base, path, obj, timeout=timeout)
        except PoolError as e:
            last = e
            if e.status in (400, 404, 409) or "HTTP 400" in str(e) or "HTTP 404" in str(e):  # client error: retrying will not help
                break
            log(f"  {path} failed ({e}); retry {attempt + 1}/{tries} in {delay:.0f}s")
            time.sleep(delay)
            delay = min(delay * 2, 30.0)
    raise PoolError(str(last))


# ----------------------------------------------------------------------------------------------
# GPU / worker identity
# ----------------------------------------------------------------------------------------------
def detect_gpu_model(device: int) -> str:
    try:
        out = subprocess.run(
            ["nvidia-smi", "--query-gpu=name", "--format=csv,noheader", "-i", str(device)],
            capture_output=True, text=True, timeout=15,
        )
        if out.returncode == 0:
            name = out.stdout.strip().splitlines()[0].strip() if out.stdout.strip() else ""
            if name:
                return name
    except (OSError, subprocess.SubprocessError, IndexError):
        pass
    return "Unknown GPU"


def make_worker_id(handle: str, device: int) -> str:
    host = re.sub(r"[^A-Za-z0-9]", "", socket.gethostname())[:16] or "host"
    return f"{handle}-{host}-gpu{device}-{uuid.uuid4().hex[:6]}"[:64]


# ----------------------------------------------------------------------------------------------
# Local verification (best effort; the pool re-verifies everything anyway)
# ----------------------------------------------------------------------------------------------
def load_verifier_module():
    path = ROOT / "verifier" / "verify_share.py"
    if not path.exists():
        return None
    spec = importlib.util.spec_from_file_location("verify_share", str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["verify_share"] = mod
    spec.loader.exec_module(mod)  # type: ignore[union-attr]
    return mod


def make_local_verifier(curve_id: str, sieve_defaults: Dict[str, Any]):
    try:
        mod = load_verifier_module()
        if mod is None:
            return None
        cfg_path = ROOT / "curves" / CURVE_FILES[curve_id]
        cfg = mod.load_curve_config(str(cfg_path))
        if sieve_defaults:  # honour exactly the bounds the pool will verify against
            cfg = dict(cfg)
            cfg["sieve_defaults"] = dict(sieve_defaults)
        return mod.BNRelationVerifier(cfg)
    except Exception as e:  # noqa: BLE001
        log(f"  local verifier unavailable ({e}); relying on pool-side verification")
        return None


def read_relations(path: Path) -> List[Dict[str, Any]]:
    rels: List[Dict[str, Any]] = []
    if not path.exists():
        return rels
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                obj = json.loads(line)
                if len(obj["a0"]) == 6 and len(obj["a1"]) == 6:
                    rels.append({"a0": [int(x) for x in obj["a0"]], "a1": [int(x) for x in obj["a1"]], "q": int(obj.get("q", 1))})
            except (ValueError, KeyError, TypeError):
                continue
    return rels


def local_verify(ver, rels: List[Dict[str, Any]]) -> Tuple[List[Dict[str, Any]], int, int]:
    good, seen = [], set()
    bad = dup = 0
    for r in rels:
        res = ver.verify_relation(r["a0"], r["a1"], q_hint=r["q"])
        if not res.ok:
            bad += 1
            continue
        if res.canonical_key in seen:
            dup += 1
            continue
        seen.add(res.canonical_key)
        good.append(r)
    return good, bad, dup


# ----------------------------------------------------------------------------------------------
# Sieve subprocess with live progress parsing
# ----------------------------------------------------------------------------------------------
class SieveRun:
    def __init__(self, cmd: List[str]):
        self.cmd = cmd
        self.proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
        self.lock = threading.Lock()
        self.rate = 0.0
        self.cands = 0
        self.result: Dict[str, Any] = {}
        self.tail: List[str] = []
        self.t0 = time.time()
        self.thread = threading.Thread(target=self._pump, daemon=True)
        self.thread.start()

    def _pump(self) -> None:
        assert self.proc.stdout is not None
        for line in self.proc.stdout:
            line = line.rstrip("\n")
            with self.lock:
                self.tail.append(line)
                if len(self.tail) > 40:
                    self.tail.pop(0)
                if line.startswith("PROGRESS ") or line.startswith("RESULT "):
                    try:
                        obj = json.loads(line.split(" ", 1)[1])
                        self.rate = float(obj.get("rate_gcand_s", self.rate))
                        self.cands = int(obj.get("candidates_scanned", self.cands))
                        if line.startswith("RESULT "):
                            self.result = obj
                    except (ValueError, IndexError):
                        pass
            if not (line.startswith("PROGRESS ") or line.startswith("RESULT ")):
                print("    | " + line, flush=True)

    def snapshot(self) -> Tuple[float, int]:
        with self.lock:
            return self.rate, self.cands

    def stop(self) -> None:
        if self.proc.poll() is None:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                self.proc.kill()


def build_cmd(binary: Path, lease: Dict[str, Any], args: argparse.Namespace, out_path: Path) -> List[str]:
    sd = lease.get("sieve_defaults") or {}
    shells = args.shells if args.shells > 0 else int(sd.get("shells_per_sq", 4))
    cmd = [
        str(binary),
        "--curve", str(lease["curve_id"]),
        "--q-start", str(int(lease["q_start"])),
        "--q-end", str(int(lease["q_end"])),
        "--shells", str(shells),
        "--device", str(args.device),
        "--out-rels", str(out_path),
    ]
    for key, flag in (("log2_Bg", "--log2-bg"), ("log2_Bf", "--log2-bf"), ("log2_Lg", "--log2-lg"), ("log2_Lf", "--log2-lf"),
                      ("skew", "--skew"), ("max_lp", "--max-lp")):
        if key in sd:
            cmd += [flag, repr(float(sd[key])) if key != "max_lp" else str(int(sd[key]))]
    if args.threads > 0:
        cmd += ["--threads", str(args.threads)]
    cmd += list(args.extra)
    return cmd


def process_lease(args: argparse.Namespace, base: str, worker_id: str, gpu_model: str) -> Optional[bool]:
    """True = submitted, False = failed (back off), None = lease went stale (skipped; fetch a fresh lease immediately)."""
    lease = http_post_retry(base, "/api/lease", {
        "handle": args.handle, "worker_id": worker_id, "gpu_model": gpu_model, "gpu_count": 1,
        **({"q_count": args.q_count} if args.q_count > 0 else {}),
    })
    lease_id = lease["lease_id"]
    curve_id = str(lease["curve_id"])
    if curve_id not in CURVE_FILES:
        raise PoolError(f"pool serves unsupported curve {curve_id!r}")
    log(f"lease {lease_id}: curve={curve_id} special-q idx [{lease['q_start']}, {lease['q_end']}) ttl={lease.get('ttl_sec')}s")

    out_path = Path(args.workdir) / f"rels_{curve_id}_{lease_id}.jsonl"
    cmd = build_cmd(Path(args.bin), lease, args, out_path)
    log("run: " + " ".join(cmd))
    run = SieveRun(cmd)
    last_hb = time.time() - args.heartbeat_sec + 5.0  # first heartbeat after ~5 s
    try:
        while run.proc.poll() is None:
            time.sleep(1.0)
            if time.time() - last_hb >= args.heartbeat_sec:
                rate, cands = run.snapshot()
                try:
                    http_post(base, "/api/heartbeat", {"lease_id": lease_id, "worker_id": worker_id,
                                                       "rate_gcand_s": rate, "candidates_scanned": cands}, timeout=30)
                except PoolError as e:
                    if e.status in (404, 409):   # unknown lease / lease_expired: the pool has re-issued or dropped it
                        log(f"  heartbeat rejected ({e}); lease {lease_id} is stale: terminating siever, NOT submitting")
                        run.stop()
                        run.thread.join(timeout=5)
                        if not args.keep_files:
                            try:
                                out_path.unlink()
                            except OSError:
                                pass
                        return None
                    log(f"  heartbeat failed: {e}")
                last_hb = time.time()
    except KeyboardInterrupt:
        log("interrupted: stopping siever (lease will expire and be re-issued)")
        run.stop()
        raise
    run.thread.join(timeout=5)
    rc = run.proc.returncode
    rate, cands = run.snapshot()
    if rc != 0:
        log(f"siever exited with code {rc}; NOT submitting (lease {lease_id} will expire and be reclaimed)")
        for line in run.tail[-8:]:
            log("    | " + line)
        return False

    rels = read_relations(out_path)
    log(f"siever done in {time.time() - run.t0:.1f}s: {len(rels)} relations, {cands} cells scanned, {rate:.3f} Gcand/s")
    if rels and not args.no_local_verify:
        ver = make_local_verifier(curve_id, lease.get("sieve_defaults") or {})
        if ver is not None:
            t0 = time.time()
            good, bad, dup = local_verify(ver, rels)
            log(f"local verification: {len(good)} valid unique, {bad} invalid, {dup} C12-duplicates ({time.time() - t0:.1f}s)")
            rels = good
    # submit in batches; complete the lease with the last one
    accepted = duplicates = rejected = 0
    batches = [rels[i:i + SUBMIT_BATCH] for i in range(0, len(rels), SUBMIT_BATCH)] or [[]]
    for bi, batch in enumerate(batches):
        last = bi == len(batches) - 1
        res = http_post_retry(base, "/api/submit", {
            "handle": args.handle, "lease_id": lease_id, "relations": batch, "complete_lease": last,
            "candidates_scanned": cands if last else 0,  # pool adds this per submit: count it exactly once (final batch)
            "worker_id": worker_id, "rate_gcand_s": rate,
        }, timeout=600)
        accepted += int(res.get("accepted", 0)); duplicates += int(res.get("duplicates", 0)); rejected += int(res.get("rejected", 0))
        if res.get("rejected"):
            log(f"  pool rejected {res['rejected']} (samples: {res.get('rejection_samples')})")
    log(f"submitted lease {lease_id}: accepted={accepted} duplicates={duplicates} rejected={rejected} completed=True")
    if not args.keep_files:
        try:
            out_path.unlink()
        except OSError:
            pass
    return True


# ----------------------------------------------------------------------------------------------
# --crosscheck-norms: C++ host-test dump  vs  verify_share.py
# ----------------------------------------------------------------------------------------------
def crosscheck_norms(path: str) -> int:
    from math import gcd

    mod = load_verifier_module()
    if mod is None:
        print("crosscheck: verifier/verify_share.py not found", file=sys.stderr)
        return 2
    vers = {cid: mod.BNRelationVerifier(mod.load_curve_config(str(ROOT / "curves" / fn))) for cid, fn in CURVE_FILES.items()}
    n_norm = n_norm_bad = n_cop = n_cop_bad = n_cop_cons = 0
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.split()
            if len(parts) < 5 or parts[0] not in ("NORM", "COP"):
                continue
            kind, cid = parts[0], parts[1]
            a0 = tuple(int(x) for x in parts[2].split(","))
            a1 = tuple(int(x) for x in parts[3].split(","))
            ver = vers[cid]
            if kind == "NORM":
                ng, nf = ver.eval_norms(a0, a1)
                n_norm += 1
                if str(ng) != parts[4] or str(nf) != parts[5]:
                    n_norm_bad += 1
                    print(f"NORM MISMATCH {cid} a0={a0} a1={a1}")
            else:
                cpp_ok = parts[4] == "1"
                g_int = 0
                for x in a0 + a1:
                    g_int = gcd(g_int, abs(x))
                na0, na1 = abs(ver._norm(a0)), abs(ver._norm(a1))
                if all(x == 0 for x in a0) or all(x == 0 for x in a1) or g_int != 1 or na0 == 0 or na1 == 0:
                    ref_ok = False
                else:
                    g = gcd(na0, na1)
                    ref_ok = True if g == 1 else bool(ver._are_coprime_ok(a0, a1, g))
                n_cop += 1
                if cpp_ok and not ref_ok:
                    n_cop_bad += 1  # accepting a pair the verifier rejects would be a real bug
                    print(f"COPRIME MISMATCH (C++ accepts, verifier rejects) {cid} a0={a0} a1={a1}")
                elif ref_ok and not cpp_ok:
                    n_cop_cons += 1  # C++ conservative reject: allowed (loses a relation, never invalid)
    print(f"crosscheck-norms: N_g/N_f bit-exact {n_norm - n_norm_bad}/{n_norm} | "
          f"coprimality agrees {n_cop - n_cop_bad - n_cop_cons}/{n_cop} (conservative C++ rejects: {n_cop_cons}, unsafe accepts: {n_cop_bad})")
    return 0 if (n_norm_bad == 0 and n_cop_bad == 0 and n_norm > 0) else 1


# ----------------------------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description="Open BN-STNFS pool work-unit client (GPU siever front-end)")
    ap.add_argument("--pool", default="http://127.0.0.1:18780", help="pool base URL, e.g. http://HOST:18780")
    ap.add_argument("--handle", default="", help="contributor handle ([A-Za-z0-9_]{1,15})")
    ap.add_argument("--device", type=int, default=0, help="CUDA device id")
    ap.add_argument("--once", action="store_true", help="process a single lease and exit")
    ap.add_argument("--bin", default=str(DEFAULT_BIN), help="path to bn_12d_sieve")
    ap.add_argument("--shells", type=int, default=0, help="shells per special-q (0 = lease's shells_per_sq)")
    ap.add_argument("--q-count", type=int, default=0, help="request this many special-q per lease (0 = pool default)")
    ap.add_argument("--threads", type=int, default=0, help="CPU cofactoring threads (0 = siever default)")
    ap.add_argument("--workdir", default=tempfile.gettempdir(), help="directory for relation files")
    ap.add_argument("--heartbeat-sec", type=float, default=30.0)
    ap.add_argument("--no-local-verify", action="store_true", help="skip local verify_share.py pre-verification")
    ap.add_argument("--keep-files", action="store_true", help="keep relation JSONL files")
    ap.add_argument("--crosscheck-norms", metavar="FILE", help="compare a host-test dump with verify_share.py and exit")
    ap.add_argument("extra", nargs="*", help="extra flags forwarded to bn_12d_sieve (after --)")
    args = ap.parse_args()

    if args.crosscheck_norms:
        return crosscheck_norms(args.crosscheck_norms)
    if not re.fullmatch(r"[A-Za-z0-9_]{1,15}", args.handle or ""):
        ap.error("--handle is required and must match [A-Za-z0-9_]{1,15}")
    if not Path(args.bin).exists():
        ap.error(f"siever binary not found: {args.bin}  (build it with `make -C worker cuda`)")

    gpu_model = detect_gpu_model(args.device)
    worker_id = make_worker_id(args.handle, args.device)
    log(f"worker {worker_id} | GPU: {gpu_model} | pool: {args.pool}")

    def _sigterm(_s, _f):  # behave like Ctrl-C under process managers
        raise KeyboardInterrupt

    signal.signal(signal.SIGTERM, _sigterm)

    fails = 0
    try:
        while True:
            try:
                ok = process_lease(args, args.pool, worker_id, gpu_model)
                if ok is None:                      # stale lease: skip it and request a fresh one right away
                    fails = 0
                    if args.once:
                        return 1
                    continue
                fails = 0 if ok else fails + 1
            except PoolError as e:
                fails += 1
                log(f"pool error: {e}")
            if args.once:
                return 0 if fails == 0 else 1
            if fails:
                wait = min(120.0, 5.0 * (2 ** min(fails, 5)))
                log(f"backing off {wait:.0f}s")
                time.sleep(wait)
    except KeyboardInterrupt:
        log("bye")
        return 130


if __name__ == "__main__":
    sys.exit(main())
