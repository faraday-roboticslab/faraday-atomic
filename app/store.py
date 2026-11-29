"""SQLite persistence. Every query is scoped by project_id: projects are isolated from one another."""
from __future__ import annotations

import hashlib
import json
import secrets
import sqlite3
import threading
import time
import uuid

from .config import DATA_DIR, LIMITS

_lock = threading.RLock()
_conn = None

SCHEMA = """
CREATE TABLE IF NOT EXISTS projects(id TEXT PRIMARY KEY, name TEXT, key_hash TEXT UNIQUE, created REAL,
  cpu_limit_s REAL, cpu_used_s REAL DEFAULT 0, settings TEXT DEFAULT '{}', creator TEXT);
CREATE TABLE IF NOT EXISTS batches(id TEXT PRIMARY KEY, project_id TEXT, question TEXT, plan TEXT,
  source TEXT, is_example INTEGER DEFAULT 0, created REAL);
CREATE TABLE IF NOT EXISTS molecules(id TEXT PRIMARY KEY, batch_id TEXT, project_id TEXT, idx INTEGER,
  name TEXT, fmt TEXT, original TEXT, info TEXT, input_status TEXT, block_reason TEXT);
CREATE TABLE IF NOT EXISTS protocols(id TEXT PRIMARY KEY, project_id TEXT, name TEXT, version INTEGER,
  config TEXT, parent_id TEXT, created REAL);
CREATE TABLE IF NOT EXISTS runs(id TEXT PRIMARY KEY, project_id TEXT, molecule_id TEXT, protocol_id TEXT,
  parent_run_id TEXT, kind TEXT, status TEXT, reason TEXT, attempts TEXT DEFAULT '[]', seed INTEGER,
  created REAL, started REAL, finished REAL, cpu_s REAL DEFAULT 0, error TEXT, cancel_requested INTEGER DEFAULT 0,
  progress TEXT, summary TEXT);
CREATE TABLE IF NOT EXISTS shares(token TEXT PRIMARY KEY, project_id TEXT, batch_id TEXT, created REAL, revoked INTEGER DEFAULT 0, prompt TEXT);
CREATE INDEX IF NOT EXISTS runs_status ON runs(status);
CREATE INDEX IF NOT EXISTS mol_batch ON molecules(batch_id);
"""


def init(path=None):
    global _conn
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    path = path or (DATA_DIR / "atomic.db")
    with _lock:
        _conn = sqlite3.connect(str(path), check_same_thread=False, isolation_level=None)
        _conn.row_factory = sqlite3.Row
        _conn.execute("PRAGMA journal_mode=WAL")
        _conn.executescript(SCHEMA)


def q(sql, args=(), one=False):
    with _lock:
        cur = _conn.execute(sql, args)
        rows = cur.fetchall()
    rows = [dict(r) for r in rows]
    return (rows[0] if rows else None) if one else rows


def x(sql, args=()):
    with _lock:
        _conn.execute(sql, args)


def new_id(prefix):
    return f"{prefix}_{uuid.uuid4().hex[:10]}"


def hash_key(k):
    return hashlib.sha256(k.encode()).hexdigest()


# ------------------------------------------------------------------ projects
def create_project(name, creator="anon"):
    key = "atk_" + secrets.token_urlsafe(24)
    pid = new_id("prj")
    x("INSERT INTO projects(id,name,key_hash,created,cpu_limit_s,creator) VALUES(?,?,?,?,?,?)",
      (pid, name or "Private project", hash_key(key), time.time(), LIMITS["project_cpu_budget_s"], creator))
    return {"id": pid, "name": name, "key": key}


def count_recent_projects(creator, since):
    return q("SELECT COUNT(*) c FROM projects WHERE creator=? AND created>?", (creator, since), one=True)["c"]


def project_by_key(key):
    if not key:
        return None
    return q("SELECT * FROM projects WHERE key_hash=?", (hash_key(key),), one=True)


def add_cpu(pid, seconds):
    x("UPDATE projects SET cpu_used_s=cpu_used_s+? WHERE id=?", (seconds, pid))


def project(pid):
    return q("SELECT * FROM projects WHERE id=?", (pid,), one=True)


# ------------------------------------------------------------------ protocols
def create_protocol(pid, name, config, parent_id=None):
    version = 1
    if parent_id:
        par = q("SELECT * FROM protocols WHERE id=? AND project_id=?", (parent_id, pid), one=True)
        if par:
            name = par["name"]
            version = q("SELECT MAX(version) m FROM protocols WHERE project_id=? AND name=?", (pid, name),
                        one=True)["m"] + 1
    else:
        mx = q("SELECT MAX(version) m FROM protocols WHERE project_id=? AND name=?", (pid, name), one=True)["m"]
        version = (mx or 0) + 1
    prid = new_id("pro")
    x("INSERT INTO protocols VALUES(?,?,?,?,?,?,?)",
      (prid, pid, name, version, json.dumps(config, sort_keys=True), parent_id, time.time()))
    return get_protocol(pid, prid)


def get_protocol(pid, prid):
    r = q("SELECT * FROM protocols WHERE id=? AND project_id=?", (prid, pid), one=True)
    if r:
        r["config"] = json.loads(r["config"])
    return r


def find_protocol_by_config(pid, config):
    s = json.dumps(config, sort_keys=True)
    r = q("SELECT id FROM protocols WHERE project_id=? AND config=? ORDER BY created DESC", (pid, s), one=True)
    return get_protocol(pid, r["id"]) if r else None


def list_protocols(pid):
    rows = q("SELECT * FROM protocols WHERE project_id=? ORDER BY name, version", (pid,))
    for r in rows:
        r["config"] = json.loads(r["config"])
    return rows


# ------------------------------------------------------------------ batches / molecules / runs
def create_batch(pid, question, plan, source, is_example):
    bid = new_id("bat")
    x("INSERT INTO batches VALUES(?,?,?,?,?,?,?)",
      (bid, pid, question, json.dumps(plan), source, int(is_example), time.time()))
    return bid


def get_batch(pid, bid):
    r = q("SELECT * FROM batches WHERE id=? AND project_id=?", (bid, pid), one=True)
    if r:
        r["plan"] = json.loads(r["plan"])
    return r


def list_batches(pid):
    rows = q("SELECT * FROM batches WHERE project_id=? ORDER BY created DESC", (pid,))
    for r in rows:
        r["plan"] = json.loads(r["plan"])
    return rows


def add_molecule(pid, bid, idx, entry):
    mid = new_id("mol")
    x("INSERT INTO molecules VALUES(?,?,?,?,?,?,?,?,?,?)",
      (mid, bid, pid, idx, entry.name, entry.fmt, entry.original, json.dumps(entry.public()),
       entry.status, next((i["message"] for i in entry.issues if i["level"] == "error"), None)))
    return mid


def get_molecule(pid, mid):
    r = q("SELECT * FROM molecules WHERE id=? AND project_id=?", (mid, pid), one=True)
    if r:
        r["info"] = json.loads(r["info"])
    return r


def batch_molecules(pid, bid):
    rows = q("SELECT * FROM molecules WHERE batch_id=? AND project_id=? ORDER BY idx", (bid, pid))
    for r in rows:
        r["info"] = json.loads(r["info"])
    return rows


def create_run(pid, mid, prid, kind="conformers", parent=None, status="pending", reason=None, seed=None):
    rid = new_id("run")
    x("INSERT INTO runs(id,project_id,molecule_id,protocol_id,parent_run_id,kind,status,reason,seed,created) "
      "VALUES(?,?,?,?,?,?,?,?,?,?)", (rid, pid, mid, prid, parent, kind, status, reason, seed, time.time()))
    return rid


def get_run(pid, rid):
    r = q("SELECT * FROM runs WHERE id=? AND project_id=?", (rid, pid), one=True)
    return _decode_run(r)


def _decode_run(r):
    if r:
        for k in ("attempts", "error", "progress", "summary"):
            r[k] = json.loads(r[k]) if r.get(k) else ([] if k == "attempts" else None)
    return r


def molecule_runs(pid, mid):
    return [_decode_run(r) for r in q("SELECT * FROM runs WHERE molecule_id=? AND project_id=? ORDER BY created",
                                      (mid, pid))]


def batch_runs(pid, bid):
    rows = q("SELECT r.* FROM runs r JOIN molecules m ON r.molecule_id=m.id WHERE m.batch_id=? AND r.project_id=? "
             "ORDER BY r.created", (bid, pid))
    return [_decode_run(r) for r in rows]


def update_run(rid, **kw):
    for k in ("attempts", "error", "progress", "summary"):
        if k in kw and not isinstance(kw[k], str) and kw[k] is not None:
            kw[k] = json.dumps(kw[k])
    cols = ", ".join(f"{k}=?" for k in kw)
    x(f"UPDATE runs SET {cols} WHERE id=?", (*kw.values(), rid))


def runs_with_status(status):
    return [_decode_run(r) for r in q("SELECT * FROM runs WHERE status=? ORDER BY created", (status,))]


def count_active(pid):
    return q("SELECT COUNT(*) c FROM runs WHERE project_id=? AND status='running'", (pid,), one=True)["c"]


def create_share(pid, bid, prompt=None):
    tok = "shr_" + secrets.token_urlsafe(16)
    x("INSERT INTO shares VALUES(?,?,?,?,0,?)", (tok, pid, bid, time.time(), (prompt or "")[:600]))
    return tok


def get_share(tok):
    return q("SELECT * FROM shares WHERE token=? AND revoked=0", (tok,), one=True)


def revoke_shares(pid, bid):
    x("UPDATE shares SET revoked=1 WHERE project_id=? AND batch_id=?", (pid, bid))
