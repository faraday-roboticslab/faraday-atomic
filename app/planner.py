"""Question -> workflow. Deterministic by default; Claude optionally interprets intent.

The LLM only ever chooses from a closed list of workflows and bounded parameters; the server validates
its answer. It has no shell and no file access, and never receives structures unless explicitly enabled.
All numbers shown to users come from the xTB engine: LLM explanations containing any number that is not in
the engine output are discarded.
"""
from __future__ import annotations

import json
import re

import httpx

from .config import DEFAULT_PROTOCOL, LIMITS, LLM, METHODS

WORKFLOWS = {"conformer_search"}
DEFAULT_QUESTION = "What shapes can this molecule take, and which are the most stable?"

_SUPPORTED = re.compile(r"conform|shape|form\b|forms\b|formes?|stable|stabilit|isomer|rotamer|geometr|"
                        r"low[- ]energy|lowest|minim|optimi[sz]|3d|structure|rotat|fold|flexib", re.I)
_VIB = re.compile(r"vibrat|frequenc|\bir\b|infrared|spectr|fr[eé]quence|infrarouge|spectre", re.I)
# Settings the user chooses explicitly in the interface or in the API call. They are passed through to the protocol as
# given (and then validated by main.validate_protocol): the planner must never silently drop a chosen engine or solvent.
EXPLICIT_PARAMS = tuple(k for k in DEFAULT_PROTOCOL if k != "workflow")
# The three settings the planner itself may decide. They are validated below, never copied through blindly.
PLANNER_PARAMS = ("method", "max_conformers", "vibrations")

_OUT = [
    (re.compile(r"\bpka\b|acidity|basicity|protonat", re.I),
     "pKa and protonation states need a different workflow that is not available yet."),
    (re.compile(r"dock|binding|affinity|protein|ligand|receptor", re.I),
     "Docking and binding affinity are out of scope for this release."),
    (re.compile(r"reaction|barrier|transition state|\bts\b|mechanism|kinetic|catalys", re.I),
     "Reaction paths and transition states are out of scope for this release."),
    (re.compile(r"solub|solvation|logp|logd|permeab|toxic|admet|boiling|melting", re.I),
     "Solvation and bulk properties are out of scope (calculations here are gas phase)."),
    (re.compile(r"\bnmr\b|\buv\b|absorption|excited|fluoresc|homo.*lumo.*excit", re.I),
     "NMR and excited-state spectra are not available yet."),
    (re.compile(r"molecular dynamics|\bmd\b|crystal|periodic|polymer", re.I),
     "Dynamics, crystals and polymers are out of scope for this release."),
]


def _scope_message(extra=None):
    base = ("Atomic currently answers one kind of question: which shapes (conformers) a molecule can take and "
            "which are the most stable among those found. Try: “" + DEFAULT_QUESTION + "”")
    return (extra + " " if extra else "") + base


def plan_deterministic(question: str | None, options: dict | None = None) -> dict:
    options = options or {}
    q = (question or "").strip()
    params = {"vibrations": bool(options.get("vibrations", False))}
    for k in EXPLICIT_PARAMS:
        if options.get(k) is not None:
            params[k] = options[k]
    if not q:
        return _ok(params, "deterministic", "Default workflow: conformer search.")
    for rx, msg in _OUT:
        if rx.search(q) and not _SUPPORTED.search(q):
            return {"supported": False, "workflow": None, "params": {}, "interpreter": "deterministic",
                    "message": _scope_message(msg)}
    if _VIB.search(q):
        params["vibrations"] = True
    if _SUPPORTED.search(q) or _VIB.search(q):
        return _ok(params, "deterministic", "Conformer search" + (" with vibrations of the most stable form"
                                                                 if params["vibrations"] else "") + ".")
    return {"supported": False, "workflow": None, "params": {}, "interpreter": "deterministic",
            "message": _scope_message("I could not map this question to a supported workflow.")}


def _ok(params, interp, msg):
    return {"supported": True, "workflow": "conformer_search", "params": validate_params(params),
            "interpreter": interp, "message": msg}


def validate_params(p: dict) -> dict:
    """Keeps the settings the planner itself may decide (method, count, vibrations) plus everything the user chose
    explicitly. Anything kept here is still checked by main.validate_protocol, which rejects bad values with a 422:
    a chosen engine or solvent is never dropped on the way, because that would run something else than was asked.
    """
    out = {k: p[k] for k in EXPLICIT_PARAMS if k in p and p[k] is not None and k not in PLANNER_PARAMS}
    if p.get("method") in METHODS:  # a method the planner (or Claude) proposes is checked against the closed list
        out["method"] = p["method"]
    mc = p.get("max_conformers")
    if isinstance(mc, int) and not isinstance(mc, bool):
        out["max_conformers"] = max(1, min(mc, LIMITS["max_conformers"]))
    if p.get("vibrations") is True:
        out["vibrations"] = True
    return out


# --------------------------------------------------------------------------- optional Claude
def _llm_call(system: str, user: str, client=None, max_tokens=400):
    if not LLM["api_key"] and client is None:
        return None
    headers = {"x-api-key": LLM["api_key"] or "test", "anthropic-version": "2023-06-01",
               "content-type": "application/json"}
    body = {"model": LLM["model"], "max_tokens": max_tokens, "system": system,
            "messages": [{"role": "user", "content": user}]}
    try:
        if client is not None:
            return client(body)
        r = httpx.post(LLM["url"], headers=headers, json=body, timeout=20)
        r.raise_for_status()
        return "".join(b.get("text", "") for b in r.json().get("content", []))
    except Exception:
        return None


def plan(question, options=None, client=None) -> dict:
    """Deterministic plan, refined by Claude when configured (validated against the closed list)."""
    base = plan_deterministic(question, options)
    if not question or (not LLM["api_key"] and client is None):
        return base
    system = ("You route chemistry questions. Reply with ONE JSON object only: "
              '{"workflow": "conformer_search" | "unsupported", "max_conformers": int|null, '
              '"vibrations": bool, "method": "GFN2-xTB"|"GFN1-xTB"|null, "reason": string}. '
              "conformer_search = find shapes/conformers and rank their stability. Everything else is unsupported. "
              "Never output numbers about molecules.")
    txt = _llm_call(system, question[:500], client)
    if not txt:
        return base
    m = re.search(r"\{.*\}", txt, re.S)
    try:
        d = json.loads(m.group(0))
    except Exception:
        return base
    if d.get("workflow") not in WORKFLOWS:
        if d.get("workflow") == "unsupported" and not base["supported"]:
            return {**base, "interpreter": "claude"}
        return base
    params = validate_params({"method": d.get("method"), "max_conformers": d.get("max_conformers"),
                              "vibrations": bool(d.get("vibrations"))})
    chosen = {k: v for k, v in (options or {}).items() if k in EXPLICIT_PARAMS and v is not None}
    merged = {**chosen, **params}  # Claude may refine method/count, never the engine or solvent the user picked
    return _ok(merged, "claude", "Interpreted by Claude, validated server-side.")


_NUM = re.compile(r"[-+]?\d+(?:\.\d+)?")


def explain_with_llm(result_summary: dict, client=None) -> str | None:
    """Ask Claude to explain structured engine output. Rejects text containing foreign numbers.

    `result_summary` must contain only anonymised engine numbers (no names, SMILES or coordinates)."""
    if not LLM["api_key"] and client is None:
        return None
    system = ("You explain computational chemistry results to a student in 2-3 short sentences. Use ONLY the numbers "
              "in the JSON, copied exactly. Say 'most stable form found', never 'global minimum'. No markdown.")
    txt = _llm_call(system, json.dumps(result_summary), client, max_tokens=300)
    if not txt:
        return None
    allowed = {f"{float(n):g}" for n in _NUM.findall(json.dumps(result_summary))}
    for n in _NUM.findall(txt):
        if f"{float(n):g}" not in allowed:
            return None
    return txt.strip()
