#!/usr/bin/env python3
"""
Open BN-STNFS Community PoUW Mining Pool Coordinator (Zero-Dependency Python 3).

Features:
  - Multi-curve support via JSON config (Season 0: BN-80, Season 1: BN-96, Season 2: BN-128)
  - Lease-based special-q work distribution with TTL & automatic dead-worker reclaim
  - Zero-trust cryptographic PoUW share verification (exact integer norms + C_12 dedup)
  - Verifiable per-contributor leaderboard + exact ecdlp.live multi-contributor credit export
    (handle <= 15 chars, client_meta <= 120 chars, SHA-256 binding <= 256 chars)
  - Direct JSONL relation export compatible with ../bn80-filtering-poc/build/bn80_stnfs --rels-in
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import socket
import sqlite3
import sys
import threading
import time
import uuid
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
from urllib.parse import parse_qs, urlparse

ROOT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT_DIR / "verifier"))
from verify_share import BNRelationVerifier, load_curve_config  # noqa: E402

HANDLE_RE = re.compile(r"^[A-Za-z0-9_]{1,15}$")
MAX_BODY_BYTES = 8 * 1024 * 1024  # 8 MiB max submit batch


INT_MAX_SAFE = 1 << 62            # largest integer we ever hand to SQLite
RATE_MAX = 1e12                   # clamp for reported GCand/s
REQUEST_TIMEOUT_SEC = 15.0        # per-connection socket timeout (slow-loris guard)
VERIFY_BATCH_BUDGET_SEC = 90.0    # wall-clock cap for verifying one /api/submit batch


class LeaseExpired(Exception):
    """Raised when a heartbeat targets a lease that is no longer active (HTTP 409 lease_expired)."""


def _req_int(v: Any, name: str, lo: int = 0, hi: int = INT_MAX_SAFE, default: Optional[int] = 0) -> Optional[int]:
    """Strict integer field: None -> default; bool / float / str / out-of-range -> ValueError."""
    if v is None:
        return default
    if type(v) is not int:
        raise ValueError(f"{name} must be an integer")
    if v < lo or v > hi:
        raise ValueError(f"{name} out of range [{lo}, {hi}]")
    return v


def _req_rate(v: Any, name: str = "rate_gcand_s") -> float:
    """Finite non-negative number (int or float, never bool/str/NaN/Inf), clamped to [0, RATE_MAX]."""
    if v is None:
        return 0.0
    if type(v) not in (int, float):
        raise ValueError(f"{name} must be a number")
    try:
        f = float(v)
    except OverflowError:
        raise ValueError(f"{name} out of range") from None
    if not math.isfinite(f):
        raise ValueError(f"{name} must be finite")
    return min(max(f, 0.0), RATE_MAX)


def _req_str(v: Any, name: str, default: str = "") -> str:
    if v is None:
        return default
    if type(v) is not str:
        raise ValueError(f"{name} must be a string")
    return v


def sanitize_ascii(s: str, max_len: int = 80) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9 ._/+()\-:,;@]", "", str(s or "")).strip()
    return cleaned[:max_len]


class PoolState:
    def __init__(self, db_path: str, curve_cfg: Dict[str, Any], lease_ttl: int = 1800, pool_handle: str = "OpenSTNFS_Pool"):
        if not HANDLE_RE.match(pool_handle):
            raise ValueError(f"pool_handle must match ^[A-Za-z0-9_]{{1,15}}$: {pool_handle}")
        self.db_path = db_path
        self.curve_cfg = curve_cfg
        self.curve_id = curve_cfg["curve_id"]
        self.lease_ttl = int(lease_ttl)
        self.pool_handle = pool_handle
        self.verifier = BNRelationVerifier(curve_cfg)
        self.lock = threading.RLock()
        self.started_at = time.time()

        os.makedirs(os.path.dirname(os.path.abspath(db_path)), exist_ok=True)
        self.conn = sqlite3.connect(db_path, check_same_thread=False)
        self.conn.row_factory = sqlite3.Row
        self.conn.execute("PRAGMA journal_mode=WAL;")
        self.conn.execute("PRAGMA synchronous=NORMAL;")
        self._init_schema()

    def _init_schema(self) -> None:
        with self.lock:
            self.conn.executescript(
                """
                CREATE TABLE IF NOT EXISTS meta (
                    k TEXT PRIMARY KEY,
                    v TEXT NOT NULL
                );

                CREATE TABLE IF NOT EXISTS leases (
                    lease_id TEXT PRIMARY KEY,
                    curve_id TEXT NOT NULL,
                    q_start INTEGER NOT NULL,
                    q_end INTEGER NOT NULL,
                    handle TEXT NOT NULL,
                    worker_id TEXT NOT NULL,
                    gpu_model TEXT NOT NULL,
                    status TEXT NOT NULL,           -- active | completed | expired | reassigned
                    leased_at REAL NOT NULL,
                    expires_at REAL NOT NULL,
                    completed_at REAL,
                    candidates_scanned INTEGER DEFAULT 0,
                    accepted_rels INTEGER DEFAULT 0
                );
                CREATE INDEX IF NOT EXISTS idx_leases_curve_status ON leases(curve_id, status, expires_at);

                CREATE TABLE IF NOT EXISTS workers (
                    worker_id TEXT PRIMARY KEY,
                    curve_id TEXT NOT NULL,
                    handle TEXT NOT NULL,
                    gpu_model TEXT NOT NULL,
                    gpu_count INTEGER DEFAULT 1,
                    rate_gcand_s REAL DEFAULT 0.0,
                    last_seen REAL NOT NULL
                );

                CREATE TABLE IF NOT EXISTS contributors (
                    curve_id TEXT NOT NULL,
                    handle TEXT NOT NULL,
                    accepted_rels INTEGER DEFAULT 0,
                    duplicate_rels INTEGER DEFAULT 0,
                    rejected_rels INTEGER DEFAULT 0,
                    leases_completed INTEGER DEFAULT 0,
                    candidates_scanned INTEGER DEFAULT 0,
                    first_seen REAL NOT NULL,
                    last_seen REAL NOT NULL,
                    PRIMARY KEY (curve_id, handle)
                );

                CREATE TABLE IF NOT EXISTS relations (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    curve_id TEXT NOT NULL,
                    canonical_key TEXT NOT NULL,
                    a0_json TEXT NOT NULL,
                    a1_json TEXT NOT NULL,
                    q_hint INTEGER NOT NULL,
                    ng_bits INTEGER NOT NULL,
                    nf_bits INTEGER NOT NULL,
                    handle TEXT NOT NULL,
                    lease_id TEXT,
                    created_at REAL NOT NULL,
                    UNIQUE(curve_id, canonical_key)
                );
                CREATE INDEX IF NOT EXISTS idx_rels_curve ON relations(curve_id, id);
                """
            )
            cur = self.conn.execute("SELECT v FROM meta WHERE k = ?", (f"next_q_idx:{self.curve_id}",))
            if cur.fetchone() is None:
                self.conn.execute(
                    "INSERT INTO meta(k, v) VALUES (?, ?)",
                    (f"next_q_idx:{self.curve_id}", "0"),
                )
            self.conn.commit()

    def _ensure_contributor(self, handle: str, now: float) -> None:
        self.conn.execute(
            """
            INSERT INTO contributors(curve_id, handle, first_seen, last_seen)
            VALUES (?, ?, ?, ?)
            ON CONFLICT(curve_id, handle) DO UPDATE SET last_seen = excluded.last_seen
            """,
            (self.curve_id, handle, now, now),
        )

    def _reclaim_expired_leases(self, now: float) -> int:
        cur = self.conn.execute(
            """
            UPDATE leases SET status = 'expired'
            WHERE curve_id = ? AND status = 'active' AND expires_at < ?
            """,
            (self.curve_id, now),
        )
        return cur.rowcount

    def issue_lease(self, handle: str, worker_id: str, gpu_model: str, gpu_count: int = 1, q_count: Optional[int] = None) -> Dict[str, Any]:
        if not isinstance(handle, str) or not HANDLE_RE.match(handle):
            raise ValueError("handle must be 1..15 characters matching [A-Za-z0-9_]")
        worker_id = sanitize_ascii(_req_str(worker_id, "worker_id"), 64) or f"{handle}-{uuid.uuid4().hex[:8]}"
        gpu_model = sanitize_ascii(_req_str(gpu_model, "gpu_model", "Unknown GPU"), 64) or "Unknown GPU"
        gpu_count = max(1, min(64, _req_int(gpu_count, "gpu_count", 0, INT_MAX_SAFE, 1)))

        sd = self.curve_cfg["sieve_defaults"]
        default_q = int(sd.get("lease_q_count", 200))
        req_q = max(1, min(2000, _req_int(q_count, "q_count", 0, INT_MAX_SAFE, None) or default_q))
        now = time.time()

        with self.lock:
            self._reclaim_expired_leases(now)
            self._ensure_contributor(handle, now)
            self.conn.execute(
                """
                INSERT INTO workers(worker_id, curve_id, handle, gpu_model, gpu_count, last_seen)
                VALUES (?, ?, ?, ?, ?, ?)
                ON CONFLICT(worker_id) DO UPDATE SET
                  handle=excluded.handle, gpu_model=excluded.gpu_model,
                  gpu_count=excluded.gpu_count, last_seen=excluded.last_seen
                """,
                (worker_id, self.curve_id, handle, gpu_model, gpu_count, now),
            )

            # First try to reassign an expired lease so no special-q holes accumulate.
            # The old lease row is KEPT (status -> 'reassigned') so relations.lease_id is never orphaned.
            row = self.conn.execute(
                """
                SELECT lease_id, q_start, q_end FROM leases
                WHERE curve_id = ? AND status = 'expired'
                ORDER BY q_start ASC LIMIT 1
                """,
                (self.curve_id,),
            ).fetchone()

            if row is not None:
                q_start, q_end = int(row["q_start"]), int(row["q_end"])
                self.conn.execute("UPDATE leases SET status = 'reassigned' WHERE lease_id = ?", (row["lease_id"],))
            else:
                meta_key = f"next_q_idx:{self.curve_id}"
                q_start = int(self.conn.execute("SELECT v FROM meta WHERE k = ?", (meta_key,)).fetchone()["v"])
                q_end = q_start + req_q
                self.conn.execute("UPDATE meta SET v = ? WHERE k = ?", (str(q_end), meta_key))

            lease_id = uuid.uuid4().hex[:16]
            expires_at = now + self.lease_ttl
            self.conn.execute(
                """
                INSERT INTO leases(
                    lease_id, curve_id, q_start, q_end, handle, worker_id, gpu_model,
                    status, leased_at, expires_at
                ) VALUES (?, ?, ?, ?, ?, ?, ?, 'active', ?, ?)
                """,
                (lease_id, self.curve_id, q_start, q_end, handle, worker_id, gpu_model, now, expires_at),
            )
            self.conn.commit()

        return {
            "lease_id": lease_id,
            "curve_id": self.curve_id,
            "u": self.curve_cfg["u"],
            "base_field": self.curve_cfg["base_field"],
            "q_start": q_start,
            "q_end": q_end,
            "sieve_defaults": sd,
            "expires_at": expires_at,
            "ttl_sec": self.lease_ttl,
        }

    def heartbeat(self, lease_id: str, worker_id: str, rate_gcand_s: float = 0.0, candidates_scanned: int = 0) -> Dict[str, Any]:
        lease_id = _req_str(lease_id, "lease_id")
        worker_id = _req_str(worker_id, "worker_id")
        rate = _req_rate(rate_gcand_s)
        cand = _req_int(candidates_scanned, "candidates_scanned")
        now = time.time()
        with self.lock:
            row = self.conn.execute(
                "SELECT lease_id, status, expires_at FROM leases WHERE lease_id = ? AND curve_id = ?",
                (lease_id, self.curve_id),
            ).fetchone()
            if row is None:
                raise KeyError("unknown lease_id")
            if row["status"] != "active" or float(row["expires_at"]) < now:
                if row["status"] == "active":  # TTL ran out before this heartbeat: persist the expiry
                    self.conn.execute("UPDATE leases SET status = 'expired' WHERE lease_id = ?", (lease_id,))
                self.conn.commit()
                raise LeaseExpired("lease_expired")
            new_exp = now + self.lease_ttl
            self.conn.execute(
                "UPDATE leases SET expires_at = ?, candidates_scanned = MAX(candidates_scanned, ?) WHERE lease_id = ?",
                (new_exp, cand, lease_id),
            )
            if worker_id:
                self.conn.execute(
                    "UPDATE workers SET rate_gcand_s = ?, last_seen = ? WHERE worker_id = ?",
                    (rate, now, sanitize_ascii(worker_id, 64)),
                )
            self.conn.commit()
        return {"ok": True, "lease_id": lease_id, "expires_at": new_exp}

    def submit_shares(
        self,
        handle: str,
        lease_id: Optional[str],
        relations: List[Dict[str, Any]],
        complete_lease: bool = False,
        candidates_scanned: int = 0,
        worker_id: str = "",
        rate_gcand_s: float = 0.0,
    ) -> Dict[str, Any]:
        if not isinstance(handle, str) or not HANDLE_RE.match(handle):
            raise ValueError("handle must be 1..15 characters matching [A-Za-z0-9_]")
        if not isinstance(relations, list):
            raise ValueError("relations must be a JSON list")
        if len(relations) > 5000:
            raise ValueError("batch too large (max 5000 relations per request)")
        if lease_id is not None and type(lease_id) is not str:
            raise ValueError("lease_id must be a string or null")
        if type(complete_lease) is not bool:
            raise ValueError("complete_lease must be a boolean")
        worker_id = _req_str(worker_id, "worker_id")
        rate = _req_rate(rate_gcand_s)
        cand_delta = _req_int(candidates_scanned, "candidates_scanned")

        # Verify cryptographically OUTSIDE the DB write lock so concurrent readers stay fast!
        verified_batch: List[Tuple[str, List[int], List[int], int, int, int]] = []
        rejected = 0
        rejection_samples: List[str] = []
        t_deadline = time.time() + VERIFY_BATCH_BUDGET_SEC

        def reject(reason: str) -> None:
            nonlocal rejected
            rejected += 1
            if len(rejection_samples) < 5:
                rejection_samples.append(reason)

        for rel in relations:
            if not isinstance(rel, dict) or "a0" not in rel or "a1" not in rel:
                reject("malformed_entry")
                continue
            if time.time() > t_deadline:
                reject("batch_verify_budget_exceeded")
                continue
            try:
                # q / hints are passed through RAW: the verifier type-checks them (no int() coercion here)
                res = self.verifier.verify_relation(
                    rel["a0"], rel["a1"], q_hint=rel.get("q", 1), extra_hints=rel.get("hints")
                )
            except Exception:  # noqa: BLE001 - a forged entry must never take the request down
                reject("verifier_error")
                continue
            if res.ok:
                verified_batch.append(
                    (res.canonical_key, [int(x) for x in rel["a0"]], [int(x) for x in rel["a1"]],
                     int(rel.get("q", 1)), res.ng_bits, res.nf_bits)
                )
            else:
                reject(res.reason)

        now = time.time()
        accepted = 0
        duplicates = 0

        with self.lock:
            self._ensure_contributor(handle, now)

            # Resolve the lease. Real verified work is ALWAYS credited, whatever the lease state; but the
            # lease row is only mutated (renewed / completed) while it is genuinely 'active'.
            lease_row = None
            if lease_id:
                lease_row = self.conn.execute(
                    "SELECT status, handle FROM leases WHERE lease_id = ? AND curve_id = ?",
                    (lease_id, self.curve_id),
                ).fetchone()
                if lease_row is not None and lease_row["handle"] != handle:
                    lease_row = None
            rel_lease_id = lease_id if lease_row is not None else None  # never store a dangling/foreign lease_id

            for ckey, a0, a1, q_hint, ng_b, nf_b in verified_batch:
                try:
                    self.conn.execute(
                        """
                        INSERT INTO relations(
                            curve_id, canonical_key, a0_json, a1_json, q_hint,
                            ng_bits, nf_bits, handle, lease_id, created_at
                        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                        """,
                        (
                            self.curve_id,
                            ckey,
                            json.dumps(a0, separators=(",", ":")),
                            json.dumps(a1, separators=(",", ":")),
                            q_hint,
                            ng_b,
                            nf_b,
                            handle,
                            rel_lease_id,
                            now,
                        ),
                    )
                    accepted += 1
                except sqlite3.IntegrityError:
                    duplicates += 1

            lease_done_inc = 0
            if lease_row is not None:
                if lease_row["status"] == "active":
                    if complete_lease:
                        lease_done_inc = 1
                        self.conn.execute(
                            """
                            UPDATE leases
                            SET status = 'completed', completed_at = ?,
                                candidates_scanned = MAX(candidates_scanned, ?),
                                accepted_rels = accepted_rels + ?
                            WHERE lease_id = ? AND status = 'active'
                            """,
                            (now, cand_delta, accepted, lease_id),
                        )
                    else:
                        self.conn.execute(
                            """
                            UPDATE leases
                            SET expires_at = ?,
                                candidates_scanned = MAX(candidates_scanned, ?),
                                accepted_rels = accepted_rels + ?
                            WHERE lease_id = ? AND status = 'active'
                            """,
                            (now + self.lease_ttl, cand_delta, accepted, lease_id),
                        )
                else:
                    # expired / reassigned / completed: keep status & expiry untouched, only credit the counters
                    self.conn.execute(
                        """
                        UPDATE leases
                        SET candidates_scanned = MAX(candidates_scanned, ?),
                            accepted_rels = accepted_rels + ?
                        WHERE lease_id = ?
                        """,
                        (cand_delta, accepted, lease_id),
                    )

            self.conn.execute(
                """
                UPDATE contributors
                SET accepted_rels = accepted_rels + ?,
                    duplicate_rels = duplicate_rels + ?,
                    rejected_rels = rejected_rels + ?,
                    leases_completed = leases_completed + ?,
                    candidates_scanned = MIN(candidates_scanned + ?, ?),
                    last_seen = ?
                WHERE curve_id = ? AND handle = ?
                """,
                (accepted, duplicates, rejected, lease_done_inc, cand_delta, INT_MAX_SAFE, now, self.curve_id, handle),
            )
            if worker_id:
                self.conn.execute(
                    "UPDATE workers SET rate_gcand_s = ?, last_seen = ? WHERE worker_id = ?",
                    (rate, now, sanitize_ascii(worker_id, 64)),
                )
            self.conn.commit()

        return {
            "ok": True,
            "curve_id": self.curve_id,
            "handle": handle,
            "accepted": accepted,
            "duplicates": duplicates,
            "rejected": rejected,
            "rejection_samples": rejection_samples,
            "lease_completed": bool(lease_done_inc),
        }

    def get_leaderboard(self, limit: Optional[int] = 100) -> List[Dict[str, Any]]:
        """limit=None returns ALL contributors; otherwise clamped to 1..10000."""
        sql_limit = -1 if limit is None else max(1, min(10000, int(limit)))
        with self.lock:
            total_row = self.conn.execute(
                "SELECT COALESCE(SUM(accepted_rels), 0) FROM contributors WHERE curve_id = ?", (self.curve_id,)
            ).fetchone()
            rows = self.conn.execute(
                """
                SELECT handle, accepted_rels, duplicate_rels, rejected_rels,
                       leases_completed, candidates_scanned, first_seen, last_seen
                FROM contributors
                WHERE curve_id = ?
                ORDER BY accepted_rels DESC, candidates_scanned DESC, first_seen ASC
                LIMIT ?
                """,
                (self.curve_id, sql_limit),
            ).fetchall()
        total = int(total_row[0]) or 1
        out = []
        for idx, r in enumerate(rows, 1):
            acc = int(r["accepted_rels"])
            out.append(
                {
                    "rank": idx,
                    "handle": r["handle"],
                    "accepted_rels": acc,
                    "share_pct": round(100.0 * acc / total, 2) if acc > 0 else 0.0,
                    "duplicate_rels": int(r["duplicate_rels"]),
                    "rejected_rels": int(r["rejected_rels"]),
                    "leases_completed": int(r["leases_completed"]),
                    "candidates_scanned": int(r["candidates_scanned"]),
                    "last_seen": float(r["last_seen"]),
                }
            )
        return out

    def get_ecdlp_credit(self) -> Dict[str, Any]:
        """
        Build an exact ecdlp.live-compliant multi-contributor attribution payload:
          - handle:       1..15 chars [A-Za-z0-9_]
          - client_meta:  <= 120 chars printable ASCII [A-Za-z0-9 ._/+()\\-:,;@]
                          (displayed directly under the proof row on ecdlp.live!)
          - binding:      64-char SHA-256 hex (<= 256 chars [A-Za-z0-9_-]) committing
                          cryptographically to the complete contributor manifest JSON.
        """
        lb = self.get_leaderboard(limit=None)  # ALL contributors (no row cap)
        active = [x for x in lb if x["accepted_rels"] > 0]
        manifest = {
            "schema": "open-stnfs-pouw-credit/v1",
            "curve_id": self.curve_id,
            "pool_handle": self.pool_handle,
            "total_unique_relations": sum(x["accepted_rels"] for x in active),
            "contributor_count": len(active),
            "contributors": [
                {
                    "rank": x["rank"],
                    "handle": x["handle"],
                    "accepted_rels": x["accepted_rels"],
                    "share_pct": x["share_pct"],
                }
                for x in active
            ],
        }
        canonical_manifest = json.dumps(manifest, sort_keys=True, separators=(",", ":"))
        binding_hex = hashlib.sha256(canonical_manifest.encode("utf-8")).hexdigest()

        # Pack as many top contributor handles into the 120-char ecdlp.live client_meta display slot as fit
        prefix = f"{self.pool_handle}: "
        names: List[str] = []
        for idx, x in enumerate(active):
            rem_cnt = len(active) - (idx + 1)
            suffix = f" (+{rem_cnt} more)" if rem_cnt > 0 else ""
            candidate = prefix + ", ".join(names + [x["handle"]]) + suffix
            if len(candidate) <= 120:
                names.append(x["handle"])
            else:
                break
        if not active:
            client_meta = f"{self.pool_handle} (0 shares yet)"
        else:
            rem_cnt = len(active) - len(names)
            suffix = f" (+{rem_cnt} more)" if rem_cnt > 0 else ""
            client_meta = (prefix + ", ".join(names) + suffix)[:120]

        return {
            "ecdlp_live_fields": {
                "handle": self.pool_handle,
                "client_meta": client_meta,
                "binding": binding_hex,
            },
            "constraints_verified": {
                "handle_len": len(self.pool_handle),
                "handle_max": 15,
                "client_meta_len": len(client_meta),
                "client_meta_max": 120,
                "binding_len": len(binding_hex),
                "binding_max": 256,
            },
            "manifest": manifest,
        }

    def get_status(self) -> Dict[str, Any]:
        now = time.time()
        with self.lock:
            self._reclaim_expired_leases(now)
            self.conn.commit()
            rel_cnt = int(
                self.conn.execute("SELECT COUNT(*) FROM relations WHERE curve_id = ?", (self.curve_id,)).fetchone()[0]
            )
            lease_rows = self.conn.execute(
                "SELECT status, COUNT(*) AS cnt FROM leases WHERE curve_id = ? GROUP BY status",
                (self.curve_id,),
            ).fetchall()
            lease_stats = {r["status"]: int(r["cnt"]) for r in lease_rows}
            active_workers = self.conn.execute(
                """
                SELECT worker_id, handle, gpu_model, gpu_count, rate_gcand_s, last_seen
                FROM workers
                WHERE curve_id = ? AND last_seen >= ?
                ORDER BY rate_gcand_s DESC, last_seen DESC
                """,
                (self.curve_id, now - 300.0),
            ).fetchall()
            next_q = int(
                self.conn.execute("SELECT v FROM meta WHERE k = ?", (f"next_q_idx:{self.curve_id}",)).fetchone()["v"]
            )

        target = int(self.curve_cfg["sieve_defaults"]["target_unique_rels"])
        workers_list = [
            {
                "worker_id": w["worker_id"],
                "handle": w["handle"],
                "gpu_model": w["gpu_model"],
                "gpu_count": int(w["gpu_count"]),
                "rate_gcand_s": round(float(w["rate_gcand_s"]), 3),
                "age_sec": round(max(0.0, now - float(w["last_seen"])), 1),
            }
            for w in active_workers
        ]
        total_rate = round(sum(w["rate_gcand_s"] for w in workers_list), 3)
        total_gpus = sum(w["gpu_count"] for w in workers_list)
        return {
            "pool_handle": self.pool_handle,
            "curve": {
                "curve_id": self.curve_id,
                "display_name": self.curve_cfg["display_name"],
                "season": self.curve_cfg["season"],
                "u": self.curve_cfg["u"],
                "base_field": self.curve_cfg["base_field"],
                "poly_mode": self.curve_cfg["poly_mode"],
                "ecdlp_live_url": self.curve_cfg.get("ecdlp_live_url"),
            },
            "progress": {
                "unique_relations": rel_cnt,
                "target_unique_rels": target,
                "pct": round(100.0 * rel_cnt / max(1, target), 3),
                "next_q_idx": next_q,
            },
            "fleet": {
                "active_workers": len(workers_list),
                "active_gpus": total_gpus,
                "aggregate_gcand_s": total_rate,
                "workers": workers_list,
            },
            "leases": {
                "active": lease_stats.get("active", 0),
                "completed": lease_stats.get("completed", 0),
                "expired_reclaimable": lease_stats.get("expired", 0),
                "reassigned": lease_stats.get("reassigned", 0),
            },
            "uptime_sec": round(now - self.started_at, 1),
        }

    def iter_export_jsonl(self) -> List[str]:
        with self.lock:
            rows = self.conn.execute(
                "SELECT a0_json, a1_json, q_hint FROM relations WHERE curve_id = ? ORDER BY id ASC",
                (self.curve_id,),
            ).fetchall()
        return [
            f'{{"a0":{r["a0_json"]},"a1":{r["a1_json"]},"q":{int(r["q_hint"])}}}\n'
            for r in rows
        ]


def make_handler(state: PoolState, dashboard_html: bytes):
    def _reject_json_constant(name: str) -> Any:
        raise ValueError(f"invalid JSON constant {name}")  # NaN / Infinity / -Infinity

    class PoolHTTPHandler(BaseHTTPRequestHandler):
        def setup(self) -> None:
            # Per-connection socket timeout: stalled / slow-loris clients cannot pin a worker thread
            self.request.settimeout(REQUEST_TIMEOUT_SEC)
            super().setup()

        def log_message(self, fmt: str, *args: Any) -> None:
            sys.stderr.write(f"[pool] {self.address_string()} - {fmt % args}\n")

        def _send_json(self, code: int, obj: Any) -> None:
            body = json.dumps(obj, indent=2).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Access-Control-Allow-Origin", "*")
            self.end_headers()
            self.wfile.write(body)

        def _read_json(self) -> Dict[str, Any]:
            try:
                length = int(self.headers.get("Content-Length", "0"))
            except (TypeError, ValueError):
                raise ValueError("invalid Content-Length") from None
            if length < 0 or length > MAX_BODY_BYTES:
                raise ValueError(f"Content-Length out of range (max {MAX_BODY_BYTES} bytes)")
            raw = self.rfile.read(length) if length > 0 else b"{}"
            if len(raw) != length and length > 0:
                raise ValueError("truncated request body")
            obj = json.loads(raw.decode("utf-8"), parse_constant=_reject_json_constant)
            if not isinstance(obj, dict):
                raise ValueError("request body must be a JSON object")
            return obj

        def do_OPTIONS(self) -> None:
            self.send_response(HTTPStatus.NO_CONTENT)
            self.send_header("Access-Control-Allow-Origin", "*")
            self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
            self.send_header("Access-Control-Allow-Headers", "Content-Type")
            self.end_headers()

        @staticmethod
        def _parse_limit(qs: Dict[str, List[str]], default: int = 100) -> int:
            try:
                limit = int(qs.get("limit", [str(default)])[0])
            except (TypeError, ValueError, IndexError):
                limit = default
            return max(1, min(10000, limit))

        def do_GET(self) -> None:
            try:
                parsed = urlparse(self.path)
                path = parsed.path
                qs = parse_qs(parsed.query)
                if path in ("/", "/index.html"):
                    self.send_response(HTTPStatus.OK)
                    self.send_header("Content-Type", "text/html; charset=utf-8")
                    self.send_header("Content-Length", str(len(dashboard_html)))
                    self.end_headers()
                    self.wfile.write(dashboard_html)
                elif path == "/api/status":
                    self._send_json(HTTPStatus.OK, state.get_status())
                elif path == "/api/leaderboard":
                    self._send_json(
                        HTTPStatus.OK,
                        {"curve_id": state.curve_id, "leaderboard": state.get_leaderboard(self._parse_limit(qs))},
                    )
                elif path == "/api/ecdlp-credit":
                    self._send_json(HTTPStatus.OK, state.get_ecdlp_credit())
                elif path == "/api/export-jsonl":
                    lines = state.iter_export_jsonl()
                    payload = "".join(lines).encode("utf-8")
                    self.send_response(HTTPStatus.OK)
                    self.send_header("Content-Type", "application/x-ndjson; charset=utf-8")
                    self.send_header("Content-Disposition", f'attachment; filename="{state.curve_id}_relations.jsonl"')
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload)
                else:
                    self._send_json(HTTPStatus.NOT_FOUND, {"error": "not_found"})
            except (socket.timeout, ConnectionError):
                self.close_connection = True
            except Exception as e:  # noqa: BLE001
                self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": f"internal_error: {e}"})

        def do_POST(self) -> None:
            path = urlparse(self.path).path
            try:
                body = self._read_json()
                if path == "/api/lease":
                    res = state.issue_lease(
                        handle=_req_str(body.get("handle"), "handle"),
                        worker_id=_req_str(body.get("worker_id"), "worker_id"),
                        gpu_model=_req_str(body.get("gpu_model"), "gpu_model", "Unknown GPU"),
                        gpu_count=_req_int(body.get("gpu_count"), "gpu_count", 0, INT_MAX_SAFE, 1),
                        q_count=_req_int(body.get("q_count"), "q_count", 0, INT_MAX_SAFE, None),
                    )
                    self._send_json(HTTPStatus.OK, res)
                elif path == "/api/heartbeat":
                    res = state.heartbeat(
                        lease_id=_req_str(body.get("lease_id"), "lease_id"),
                        worker_id=_req_str(body.get("worker_id"), "worker_id"),
                        rate_gcand_s=_req_rate(body.get("rate_gcand_s")),
                        candidates_scanned=_req_int(body.get("candidates_scanned"), "candidates_scanned"),
                    )
                    self._send_json(HTTPStatus.OK, res)
                elif path == "/api/submit":
                    cl = body.get("complete_lease", False)
                    if type(cl) is not bool:
                        raise ValueError("complete_lease must be a boolean")
                    res = state.submit_shares(
                        handle=_req_str(body.get("handle"), "handle"),
                        lease_id=body.get("lease_id"),
                        relations=body.get("relations", []),
                        complete_lease=cl,
                        candidates_scanned=_req_int(body.get("candidates_scanned"), "candidates_scanned"),
                        worker_id=_req_str(body.get("worker_id"), "worker_id"),
                        rate_gcand_s=_req_rate(body.get("rate_gcand_s")),
                    )
                    self._send_json(HTTPStatus.OK, res)
                else:
                    self._send_json(HTTPStatus.NOT_FOUND, {"error": "not_found"})
            except (socket.timeout, ConnectionError):
                self.close_connection = True
            except LeaseExpired:
                self._send_json(HTTPStatus.CONFLICT, {"error": "lease_expired"})
            except KeyError as e:
                self._send_json(HTTPStatus.NOT_FOUND, {"error": str(e)})
            except (ValueError, TypeError, OverflowError) as e:
                self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(e)})
            except Exception as e:  # noqa: BLE001
                self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": f"internal_error: {e}"})

    return PoolHTTPHandler


def main() -> None:
    parser = argparse.ArgumentParser(description="Open BN-STNFS Community PoUW Mining Pool Server")
    parser.add_argument("--curve", default=str(ROOT_DIR / "curves" / "bn80_k635.json"), help="Curve config JSON")
    parser.add_argument("--db", default=str(ROOT_DIR / "data" / "pool_state.db"), help="SQLite DB path")
    parser.add_argument("--host", default="0.0.0.0", help="Bind host")
    parser.add_argument("--port", type=int, default=18780, help="Bind port")
    parser.add_argument("--lease-ttl", type=int, default=1800, help="Lease TTL in seconds")
    parser.add_argument("--pool-handle", default="OpenSTNFS_Pool", help="ecdlp.live pool handle (1..15 [A-Za-z0-9_])")
    args = parser.parse_args()

    cfg = load_curve_config(args.curve)
    state = PoolState(args.db, cfg, lease_ttl=args.lease_ttl, pool_handle=args.pool_handle)
    dash_path = Path(__file__).resolve().parent / "dashboard.html"
    dash_html = dash_path.read_bytes() if dash_path.exists() else b"<h1>Open BN-STNFS PoUW Pool</h1>"

    srv = ThreadingHTTPServer((args.host, args.port), make_handler(state, dash_html))
    print(f"[pool] Open BN-STNFS PoUW Pool listening on http://{args.host}:{args.port}")
    print(f"[pool] Active target: {cfg['display_name']} (u={cfg['u']}, field={cfg['base_field']})")
    print(f"[pool] SQLite state : {args.db}")
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\n[pool] Shutting down cleanly.")
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
