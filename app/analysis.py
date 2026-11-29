"""On-demand analyses of a finished conformer-search result. Every number comes from tblite calls
(or from closed-form statistical thermodynamics on tblite frequencies). Nothing is estimated by a model.

- thermo_gibbs : quasi-RRHO free energies (Grimme) at 298.15 K, ranking of the forms by G
- charges      : GFN atomic charges for every form
- reactivity   : vertical IP/EA, Parr indices, condensed Fukui functions from charges
- rotatable    : rotatable bonds found from the geometry
- torsion_scan : relaxed dihedral scan with constrained xTB optimisation
- inputs_zip   : input files for ORCA / Gaussian / Psi4 / xtb (generated only, never executed)
"""
from __future__ import annotations

import io
import math
import time
import zipfile

import numpy as np
from ase import Atoms
from ase.constraints import FixInternals
from ase.optimize import LBFGS
from rdkit import Chem

from . import engine
from .engine import BOHR, ATOMIC_MASS, XTBCalc, _tb
from .config import LIMITS

H_J, KB_J, C_CM, AMU, EH_J, ANG = 6.62607015e-34, 1.380649e-23, 2.99792458e10, 1.66053906660e-27, 4.3597447222071e-18, 1e-10
KB_EH = KB_J / EH_J
EH_KCAL = 627.5094740631
T0 = 298.15
MAX_ATOMS = LIMITS["analysis_max_atoms"]  # xTB-based analyses; the slow ones also carry a wall-time budget


class AnalysisError(Exception):
    def __init__(self, code, msg):
        super().__init__(msg)
        self.code, self.msg = code, msg


def _numbers(symbols):
    pt = Chem.GetPeriodicTable()
    return np.array([pt.GetAtomicNumber(s) for s in symbols])


def _ctx(res, ent):
    proto = res["protocol"]
    return proto["method"], proto.get("solvent"), int(ent["charge"]), int(ent["mult"]) - 1


def _check_size(res):
    if len(res["symbols"]) > MAX_ATOMS:
        raise AnalysisError("too_large", f"This analysis is limited to {MAX_ATOMS} atoms.")


# ------------------------------------------------------------------ thermochemistry
def _inertia_thetas(symbols, coords):
    m = np.array([ATOMIC_MASS[int(z)] for z in _numbers(symbols)])
    x = np.asarray(coords, float)
    x = x - np.average(x, axis=0, weights=m)
    I = np.zeros((3, 3))
    for mi, r in zip(m, x):
        I += mi * (np.dot(r, r) * np.eye(3) - np.outer(r, r))
    ev = np.sort(np.linalg.eigvalsh(I)) * AMU * ANG ** 2  # kg m^2
    return ev, m.sum() * AMU


def _quasi_rrho(freqs_cm1, symbols, coords, mult, T=T0):
    kT = KB_J * T
    zpe = vib_e = 0.0
    s_vib = 0.0  # J/K
    B_av = 1e-44
    for nu in freqs_cm1:
        e = H_J * C_CM * nu  # J
        x = e / kT
        zpe += 0.5 * e
        vib_e += e / math.expm1(x)
        s_rrho = KB_J * (x / math.expm1(x) - math.log1p(-math.exp(-x)))
        mu = H_J / (8 * math.pi ** 2 * C_CM * nu)
        mu_p = mu * B_av / (mu + B_av)
        s_fr = KB_J * (0.5 + math.log(math.sqrt(8 * math.pi ** 3 * mu_p * kT / H_J ** 2)))
        w = 1.0 / (1.0 + (100.0 / nu) ** 4)
        s_vib += w * s_rrho + (1 - w) * s_fr
    I, M = _inertia_thetas(symbols, coords)
    q_t = (2 * math.pi * M * kT / H_J ** 2) ** 1.5 * kT / 101325.0
    s_trans = KB_J * (math.log(q_t) + 2.5)
    if I[0] < 1e-47:  # linear
        theta = H_J ** 2 / (8 * math.pi ** 2 * I[2] * KB_J)
        s_rot = KB_J * (math.log(T / theta) + 1.0)
        e_rot = kT
    else:
        th = [H_J ** 2 / (8 * math.pi ** 2 * i * KB_J) for i in I]
        s_rot = KB_J * (math.log(math.sqrt(math.pi) * T ** 1.5 / math.sqrt(th[0] * th[1] * th[2])) + 1.5)
        e_rot = 1.5 * kT
    s_el = KB_J * math.log(mult)
    S = s_vib + s_trans + s_rot + s_el
    thermal = zpe + vib_e + 1.5 * kT + e_rot + kT  # ZPE + Evib + Etrans + Erot + pV
    return {"zpe_eh": zpe / EH_J, "thermal_eh": thermal / EH_J, "ts_eh": T * S / EH_J, "s_cal_mol_k": S * 6.02214076e23 / 4.184}


def thermo_gibbs(res, ent, top_n=8, wall_s=None):
    _check_size(res)
    method, solvent, charge, uhf = _ctx(res, ent)
    symbols = res["symbols"]
    confs = res["conformers"][: max(2, min(top_n, LIMITS.get("dft_max_conformers", 10)))]
    wall_s = wall_s or LIMITS["analysis_wall_seconds"]
    t0 = time.time()
    rows, skipped = [], []
    for c in confs:
        # Frequencies cost about 6N single points per form, so on a large molecule the budget can run out. Atomic then
        # returns the forms it really computed and names the ones it skipped, instead of failing or inventing them.
        if time.time() - t0 > wall_s:
            skipped = [x["id"] for x in confs[len(rows):]]
            break
        vib = engine.harmonic_analysis(symbols, c["coords_A"], method, charge, uhf, solvent=solvent)
        f = [x for x in vib["frequencies_cm1"] if x > 0]
        n_imag = int(vib["n_imaginary"])
        th = _quasi_rrho(f, symbols, c["coords_A"], uhf + 1)
        g = c["energy_eh"] + th["thermal_eh"] - th["ts_eh"]
        rows.append({"id": c["id"], "xtb_rank": c["rank"], "e_eh": c["energy_eh"], "n_imaginary": n_imag,
                     "zpe_kcal_mol": th["zpe_eh"] * EH_KCAL, "h_eh": c["energy_eh"] + th["thermal_eh"],
                     "ts_kcal_mol": th["ts_eh"] * EH_KCAL, "g_eh": g, "s_cal_mol_k": th["s_cal_mol_k"]})
    if len(rows) < 2:
        raise AnalysisError("timeout", f"Only {len(rows)} form(s) could be computed within {wall_s} s on a molecule "
                                       f"of {len(symbols)} atoms. Ask for fewer forms, or raise ATOMIC_ANALYSIS_WALL_S.")
    ok = [r for r in rows if r["n_imaginary"] == 0]
    if not ok:
        raise AnalysisError("no_minimum", "Every form has an imaginary mode: none is a true minimum.")
    gmin = min(r["g_eh"] for r in ok)
    w = [math.exp(-(r["g_eh"] - gmin) * EH_KCAL / (KB_EH * T0 * EH_KCAL)) for r in ok]
    Z = sum(w)
    for r in rows:
        r["rel_g_kcal_mol"] = (r["g_eh"] - gmin) * EH_KCAL if r["n_imaginary"] == 0 else None
        r["rel_e_kcal_mol"] = (r["e_eh"] - min(x["e_eh"] for x in rows)) * EH_KCAL
        r["population_G_298K"] = None
    for r, wi in zip(ok, w):
        r["population_G_298K"] = wi / Z
    order = sorted(ok, key=lambda r: r["g_eh"])
    for k, r in enumerate(order):
        r["g_rank"] = k
        r["rank_change"] = r["xtb_rank"] - k
    best_e, best_g = rows[0]["id"], order[0]["id"]
    return {"kind": "thermo", "temperature_K": T0, "pressure_atm": 1.0, "method": method, "solvent": solvent,
            "model": "quasi-RRHO (Grimme, 100 cm-1 interpolation), ideal gas, symmetry number 1",
            "forms": rows, "same_best_form": best_e == best_g, "best_g_id": best_g,
            "skipped_forms": skipped, "wall_s": round(time.time() - t0, 1), "n_atoms": len(symbols),
            "forms_with_imaginary": [r["id"] for r in rows if r["n_imaginary"]],
            "notes": ["Free energies from finite-difference xTB frequencies, standard state 1 atm ideal gas.",
                      "Rotational symmetry numbers are not applied: this shifts all forms alike unless their symmetry differs.",
                      "Solvated runs use the implicit solvent for energies and frequencies; solvation free-energy standard-state shifts are not added."]
            + ([f"Time budget reached: {len(skipped)} form(s) were not computed and are listed in skipped_forms."] if skipped else [])}


# ------------------------------------------------------------------ charges, reactivity
def _sp(symbols, coords, method, charge, uhf, solvent):
    r = _tb(method, _numbers(symbols), np.asarray(coords, float) / BOHR, charge, uhf, solvent).singlepoint()
    return float(r.get("energy")), np.asarray(r.get("charges"), float)


def charges(res, ent):
    method, solvent, charge, uhf = _ctx(res, ent)
    out = []
    for c in res["conformers"][:10]:
        e, q = _sp(res["symbols"], c["coords_A"], method, charge, uhf, solvent)
        out.append({"id": c["id"], "charges": [round(float(x), 4) for x in q], "sum": round(float(q.sum()), 4)})
    return {"kind": "charges", "method": method, "solvent": solvent, "symbols": res["symbols"], "forms": out,
            "notes": ["Atomic charges are GFN-xTB (Mulliken-type, self-consistent). They depend on the method and are not observables."]}


def reactivity(res, ent, conf=0):
    """Vertical IP by DFT delta-SCF (PySCF, PBE0/def2-SVP) when available, condensed Fukui sites from GFN charges.

    GFN2-xTB delta-SCF ionisation potentials are not used: on water they are off by several eV.
    """
    from . import dft
    method, solvent, charge, uhf = _ctx(res, ent)
    if uhf != 0:
        raise AnalysisError("open_shell", "Reactivity indices are implemented for closed-shell molecules.")
    if conf >= len(res["conformers"]):
        raise AnalysisError("not_found", "Conformer not found.")
    sym, xyz = res["symbols"], res["conformers"][conf]["coords_A"]
    try:
        e0, q0 = _sp(sym, xyz, method, charge, 0, solvent)
        _, qc = _sp(sym, xyz, method, charge + 1, 1, solvent)
        _, qa = _sp(sym, xyz, method, charge - 1, 1, solvent)
    except Exception as ex:
        raise AnalysisError("scf_failed", f"xTB could not converge an ion: {ex}")
    f_plus, f_minus = q0 - qa, qc - q0  # condensed Fukui: f+ = q(N)-q(N+1), f- = q(N-1)-q(N)
    atoms = [{"i": i, "el": sym[i], "q": round(float(q0[i]), 4), "f_plus": round(float(f_plus[i]), 4),
              "f_minus": round(float(f_minus[i]), 4)} for i in range(len(sym))]
    heavy = [a for a in atoms if a["el"] != "H"]
    ip = None
    ip_method = None
    ip_note = "PySCF is not installed: no ionisation potential is given."
    if dft.pyscf_version() and len(sym) <= LIMITS["dft_max_atoms"]:
        try:
            n0 = dft.pyscf_energy(sym, xyz, charge, 0, "PBE0", "def2-SVP", None)["energy_eh"]
            n1 = dft.pyscf_energy(sym, xyz, charge + 1, 1, "PBE0", "def2-SVP", None)["energy_eh"]
            ip, ip_method, ip_note = (n1 - n0) * 27.211386245988, "PBE0/def2-SVP delta-SCF, vertical (gas phase, no solvent)", None
        except Exception as ex:
            ip_note = f"DFT ionisation potential failed: {ex}"
    elif dft.pyscf_version():
        ip_note = f"More than {LIMITS['dft_max_atoms']} atoms: no DFT ionisation potential."
    return {"kind": "reactivity", "conformer_id": res["conformers"][conf]["id"], "method": method, "solvent": solvent,
            "vertical_ip_eV": ip, "ip_method": ip_method, "ip_note": ip_note, "atoms": atoms,
            "nucleophilic_attack_sites": [a["i"] for a in sorted(heavy, key=lambda a: -a["f_plus"])[:3]],
            "electrophilic_attack_sites": [a["i"] for a in sorted(heavy, key=lambda a: -a["f_minus"])[:3]],
            "notes": ["Fukui functions come from GFN2-xTB charges of the neutral, cation and anion at the neutral geometry: they rank sites, they are qualitative.",
                      "Electron affinity is not given: no reliable value is available from xTB or from a small basis without diffuse functions."]}


# ------------------------------------------------------------------ torsion scan
def _graph(symbols, coords):
    pt = Chem.GetPeriodicTable()
    x = np.asarray(coords, float)
    n = len(symbols)
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(x[i] - x[j]) < 1.25 * (pt.GetRcovalent(symbols[i]) + pt.GetRcovalent(symbols[j])):
                adj[i].append(j)
                adj[j].append(i)
    return adj


def _side(adj, start, block):
    seen, stack = {start}, [start]
    while stack:
        a = stack.pop()
        for b in adj[a]:
            if b != block and b not in seen:
                seen.add(b)
                stack.append(b)
    return seen


def _in_ring(adj, j, k):
    """True when atoms j and k stay connected after removing the j-k bond."""
    seen, stack = {j}, [j]
    while stack:
        a = stack.pop()
        for b in adj[a]:
            if (a == j and b == k) or b in seen:
                continue
            if b == k:
                return True
            seen.add(b)
            stack.append(b)
    return False


def rotatable(res, conf=0):
    sym, xyz = res["symbols"], np.asarray(res["conformers"][conf]["coords_A"], float)
    adj = _graph(sym, xyz)
    out = []
    for j in range(len(sym)):
        for k in adj[j]:
            if k <= j or len(adj[j]) < 2 or len(adj[k]) < 2:
                continue
            if _in_ring(adj, j, k):  # in a ring: not rotatable
                continue
            d = np.linalg.norm(xyz[j] - xyz[k])
            if d < {"CC": 1.45, "CN": 1.40, "CO": 1.38}.get("".join(sorted([sym[j], sym[k]])), 1.0):
                if sym[j] + sym[k] in ("CC", "CN", "NC", "CO", "OC"):
                    continue  # shorter than a single bond: partial double bond (amide, alkene)
            pick = lambda a, other: sorted([n for n in adj[a] if n != other], key=lambda n: (sym[n] == "H", -ATOMIC_MASS[int(_numbers([sym[n]])[0])]))[0]
            i, l = pick(j, k), pick(k, j)
            out.append({"i": i, "j": j, "k": k, "l": l, "label": f"{sym[i]}{i + 1}-{sym[j]}{j + 1}-{sym[k]}{k + 1}-{sym[l]}{l + 1}",
                        "dihedral_deg": float(Atoms(numbers=_numbers(sym), positions=xyz).get_dihedral(i, j, k, l))})
    return out


def torsion_scan(res, ent, conf, i, j, k, l, step=15.0, wall_s=150):
    _check_size(res)
    method, solvent, charge, uhf = _ctx(res, ent)
    sym = res["symbols"]
    n = len(sym)
    if not all(0 <= a < n for a in (i, j, k, l)) or len({i, j, k, l}) != 4:
        raise AnalysisError("bad_atoms", "Pick four distinct atoms of the molecule.")
    if not 5 <= step <= 60 or 360 % int(step):
        raise AnalysisError("bad_step", "Step must be 5 to 60 degrees and divide 360.")
    xyz = np.asarray(res["conformers"][conf]["coords_A"], float)
    adj = _graph(sym, xyz)
    if _in_ring(adj, j, k):
        raise AnalysisError("ring", "This bond is in a ring: a rigid scan is not meaningful.")
    mask = [a in _side(adj, k, j) for a in range(n)]
    at = Atoms(numbers=_numbers(sym), positions=xyz.copy())
    calc = XTBCalc(method=method, charge=charge, uhf=uhf, solvent=solvent)
    at.calc = calc
    a0 = at.get_dihedral(i, j, k, l)
    e_start = at.get_potential_energy() / 27.211386245988
    pts, t0 = [], time.time()
    for s in range(int(360 / step)):
        if time.time() - t0 > wall_s:
            raise AnalysisError("timeout", f"Stopped after {wall_s} s: use a larger step.")
        target = a0 + s * step
        at.set_constraint()
        at.set_dihedral(angle=target, a1=i, a2=j, a3=k, a4=l, mask=mask)
        at.set_constraint(FixInternals(dihedrals_deg=[[at.get_dihedral(i, j, k, l), [i, j, k, l]]], epsilon=1e-6))
        try:
            LBFGS(at, logfile=None, maxstep=0.15).run(fmax=0.03, steps=300)
        except Exception as ex:
            raise AnalysisError("scan_failed", f"Constrained optimisation failed at {target:.0f} deg: {ex}")
        pts.append({"angle_deg": round(float(target), 2), "e_eh": float(at.get_potential_energy() / 27.211386245988),
                    "coords_A": np.round(at.get_positions(), 5).tolist()})
    emin = min(p["e_eh"] for p in pts)
    for p in pts:
        p["rel_kcal_mol"] = (p["e_eh"] - emin) * EH_KCAL
    barrier = max(p["rel_kcal_mol"] for p in pts)
    return {"kind": "torsion_scan", "conformer_id": res["conformers"][conf]["id"], "atoms": [i, j, k, l],
            "method": method, "solvent": solvent, "step_deg": step, "points": pts, "barrier_kcal_mol": barrier,
            "start_angle_deg": float(a0), "start_above_scan_min_kcal_mol": (e_start - emin) * EH_KCAL,
            "notes": ["Relaxed scan: the chosen dihedral is constrained, every other coordinate relaxes at each point.",
                      "The barrier is the highest scan point above the lowest one, not a transition-state search.",
                      "A start_above_scan_min above 0.1 kcal/mol means the scan found a lower form than the starting one."]}


# ------------------------------------------------------------------ orbital surfaces (DFT)
def orbital(res, ent, conf=0, which="homo", n=28):
    """HOMO or LUMO of a closed-shell form from PBE0/def2-SVP (PySCF) at the xTB geometry, as a volumetric grid."""
    import base64, os, tempfile
    from . import dft
    if not dft.pyscf_version():
        raise AnalysisError("engine_unavailable", "PySCF is not installed: orbital surfaces need it.")
    method, solvent, charge, uhf = _ctx(res, ent)
    if uhf != 0:
        raise AnalysisError("open_shell", "Orbital surfaces are implemented for closed-shell molecules.")
    if len(res["symbols"]) > LIMITS["dft_max_atoms"]:
        raise AnalysisError("too_large", f"Orbital surfaces are limited to {LIMITS['dft_max_atoms']} atoms.")
    if which not in ("homo", "lumo") or conf >= len(res["conformers"]):
        raise AnalysisError("bad_request", "Pick homo or lumo and an existing form.")
    from pyscf import dft as pdft, gto, lib
    from pyscf.tools import cubegen
    lib.num_threads(1)
    sym, xyz = res["symbols"], res["conformers"][conf]["coords_A"]
    mol = gto.M(atom=[(a, tuple(map(float, c))) for a, c in zip(sym, xyz)], basis="def2-SVP", charge=charge, spin=0, unit="Angstrom", verbose=0)
    mf = pdft.RKS(mol).density_fit()
    mf.xc, mf.conv_tol, mf.max_cycle = "PBE0", 1e-8, 150
    mf.kernel()
    if not mf.converged:
        raise AnalysisError("scf_failed", "SCF did not converge.")
    nocc = int(mol.nelectron // 2)
    idx = nocc - 1 if which == "homo" else nocc
    with tempfile.TemporaryDirectory() as td:
        f = os.path.join(td, "o.cube")
        cubegen.orbital(mol, f, mf.mo_coeff[:, idx], nx=n, ny=n, nz=n, margin=4.0)
        L = open(f).read().splitlines()
    na = int(L[2].split()[0])
    org = [float(x) for x in L[2].split()[1:4]]
    nn = [int(L[3 + k].split()[0]) for k in range(3)]
    stp = [float(L[3 + k].split()[1 + k]) for k in range(3)]
    vals = np.array([float(v) for line in L[6 + na:] for v in line.split()], dtype=np.float32)
    return {"kind": "orbital", "which": which, "conformer_id": res["conformers"][conf]["id"], "index": idx,
            "energy_ev": float(mf.mo_energy[idx] * 27.211386245988), "n": nn, "origin_bohr": org, "step_bohr": stp,
            "values_b64": base64.b64encode(vals.tobytes()).decode(), "method": "PBE0/def2-SVP at the xTB geometry (gas phase)",
            "notes": ["Orbitals come from a PBE0/def2-SVP calculation at the xTB geometry, not from xTB. Their energies differ from the xTB orbital energies shown in the table."]}


# ------------------------------------------------------------------ input files for other programs
_FUNC_GAUSS = {"PBE0": "PBE1PBE", "B3LYP": "B3LYP", "PBE": "PBEPBE", "TPSS": "TPSSTPSS"}
_BASIS_GAUSS = {"def2-SVP": "def2SVP", "def2-TZVP": "def2TZVP", "6-31G*": "6-31G(d)", "cc-pVDZ": "cc-pVDZ"}


def _geom(symbols, xyz):
    return "\n".join(f"{s:<2} {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f}" for s, x in zip(symbols, xyz))


def input_text(program, symbols, xyz, charge, mult, name, task="sp", fn="PBE0", basis="def2-SVP", disp=True):
    g = _geom(symbols, xyz)
    kw = {"sp": "", "opt": " Opt", "freq": " Freq"}[task]
    if program == "orca":
        k = {"sp": "", "opt": " Opt", "freq": " Freq"}[task]
        return f"! {fn}{' D3BJ' if disp else ''} {basis}{k} TightSCF\n%pal nprocs 4 end\n* xyz {charge} {mult}\n{g}\n*\n"
    if program == "gaussian":
        d = " EmpiricalDispersion=GD3BJ" if disp else ""
        return (f"%nprocshared=4\n%mem=4GB\n%chk={name}.chk\n#p {_FUNC_GAUSS[fn]}/{_BASIS_GAUSS[basis]}{d}{kw.lower() and ' ' + kw.strip().lower()}\n\n"
                f"{name}\n\n{charge} {mult}\n{g}\n\n")
    if program == "psi4":
        meth = fn.lower() + ("-d3bj" if disp else "")
        call = {"sp": f"energy('{meth}')", "opt": f"optimize('{meth}')", "freq": f"frequencies('{meth}')"}[task]
        return f"molecule {name} {{\n{charge} {mult}\n{g}\n}}\n\nset basis {basis.lower()}\nset reference {'rks' if mult == 1 else 'uks'}\n{call}\n"
    if program == "xtb":
        return f"{len(symbols)}\n{name}\n" + g + "\n"
    raise AnalysisError("bad_program", "Program must be orca, gaussian, psi4 or xtb.")


def inputs_zip(res, ent, mol_name, program, task="sp", fn="PBE0", basis="def2-SVP", disp=True, top_n=10):
    if program not in ("orca", "gaussian", "psi4", "xtb"):
        raise AnalysisError("bad_program", "Program must be orca, gaussian, psi4 or xtb.")
    if task not in ("sp", "opt", "freq"):
        raise AnalysisError("bad_task", "Task must be sp, opt or freq.")
    if fn not in _FUNC_GAUSS or basis not in _BASIS_GAUSS:
        raise AnalysisError("bad_method", "Unsupported functional or basis set.")
    ext = {"orca": "inp", "gaussian": "gjf", "psi4": "dat", "xtb": "xyz"}[program]
    safe = "".join(ch if ch.isalnum() else "_" for ch in mol_name)[:40] or "mol"
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for c in res["conformers"][:top_n]:
            nm = f"{safe}_form{c['rank'] + 1}"
            z.writestr(f"{nm}.{ext}", input_text(program, res["symbols"], c["coords_A"], int(ent["charge"]), int(ent["mult"]), nm, task, fn, basis, disp))
        z.writestr("README.txt",
                   f"Inputs generated by Faraday Atomic for {program}. They have NOT been run.\n"
                   f"Geometries are the {res['protocol']['method']} structures of {mol_name}, ordered by xTB energy.\n"
                   f"Task={task}; functional={fn}; basis={basis}; D3(BJ)={'yes' if disp else 'no'}.\n"
                   "Check the keywords against your program version and your licence before running.\n"
                   "Atomic never runs Gaussian or ORCA by itself on this path.\n")
    return buf.getvalue()
