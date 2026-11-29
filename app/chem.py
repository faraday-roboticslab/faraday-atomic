"""Structure import, validation and conformer candidate generation (RDKit).

Nothing here executes imported content: inputs are parsed as data only.
Energies are never produced here; they come exclusively from the xTB engine.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds, rdMolDescriptors
from rdkit.Chem import rdMolAlign

from .config import ALLOWED_ELEMENTS, LIMITS

RDLogger.DisableLog("rdApp.*")

PT = Chem.GetPeriodicTable()


@dataclass
class Entry:
    name: str
    fmt: str
    original: str
    status: str = "ok"  # ok | blocked | invalid
    issues: list = field(default_factory=list)
    mol: object = None  # RDKit Mol with explicit H (never persisted)
    charge: int = 0
    mult: int = 1
    bond_source: str = "provided"  # provided | inferred
    canon_smiles: str | None = None
    formula: str | None = None
    natoms: int = 0
    n_rot: int = 0
    has_input_geometry: bool = False
    stereo_unspecified: int = 0

    def issue(self, level, code, message):
        self.issues.append({"level": level, "code": code, "message": message})

    def block(self, code, message):
        self.status = "blocked"
        self.issue("error", code, message)

    def invalid(self, code, message):
        self.status = "invalid"
        self.issue("error", code, message)

    def public(self):
        return {
            "name": self.name, "format": self.fmt, "status": self.status,
            "issues": self.issues, "charge": self.charge, "multiplicity": self.mult,
            "bond_source": self.bond_source, "canonical_smiles": self.canon_smiles,
            "formula": self.formula, "n_atoms": self.natoms, "n_rotatable_bonds": self.n_rot,
            "has_input_geometry": self.has_input_geometry,
        }


# --------------------------------------------------------------------- splitting
def detect_format(text: str, hint: str | None = None) -> str:
    if hint and hint.lower() in {"smiles", "sdf", "mol", "xyz"}:
        return hint.lower()
    t = text.strip()
    if "$$$$" in t or "V2000" in t or "V3000" in t:
        return "sdf"
    first = t.splitlines()[0].strip() if t else ""
    if re.fullmatch(r"\d+", first):
        return "xyz"
    return "smiles"


def split_records(text: str, fmt: str):
    """Yield (name_hint, record_text) preserving the original text of each record."""
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    if fmt in ("sdf", "mol"):
        parts = text.split("$$$$")
        recs = []
        for i, r in enumerate(parts):
            if i > 0 and r.startswith("\n"):
                r = r[1:]  # the newline that ends the "$$$$" line (a blank title line must be preserved)
            if r.strip():
                recs.append(r)
        for i, r in enumerate(recs):
            title = r.splitlines()[0].strip() if r.splitlines() else ""
            yield (title or f"mol_{i + 1}"), r
    elif fmt == "xyz":
        lines = text.split("\n")
        i, k = 0, 0
        while i < len(lines):
            if not lines[i].strip():
                i += 1
                continue
            try:
                n = int(lines[i].strip())
            except ValueError:
                yield f"xyz_{k + 1}", "\n".join(lines[i:])  # malformed, reported later
                return
            block = lines[i: i + n + 2]
            k += 1
            yield f"xyz_{k}", "\n".join(block) + "\n"
            i += n + 2
    else:
        k = 0
        for ln in text.split("\n"):
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            parts = re.split(r"[\s,;\t]+", s, maxsplit=1)
            if parts[0].lower() == "smiles" and len(parts) > 1 and k == 0:
                continue  # header line
            k += 1
            name = parts[1].strip() if len(parts) > 1 else f"smiles_{k}"
            yield name, parts[0]


# --------------------------------------------------------------------- parsing
def parse_text(text: str, hint: str | None = None, default_name: str | None = None):
    """Parse a text blob into a list of validated Entry objects (never raises)."""
    text = text or ""
    fmt = detect_format(text, hint)
    entries = []
    for name, rec in split_records(text, fmt):
        e = Entry(name=name, fmt=fmt, original=rec)
        try:
            if fmt == "smiles":
                _from_smiles(e)
            elif fmt in ("sdf", "mol"):
                _from_molblock(e)
            else:
                _from_xyz(e)
            if e.status == "ok":
                _validate_common(e)
        except Exception as ex:  # parsing must never take the batch down
            e.invalid("parse_error", f"Could not read this structure: {ex}")
        entries.append(e)
    if not entries:
        e = Entry(name=default_name or "empty", fmt=fmt, original=text)
        e.invalid("empty_input", "No structure found in the input.")
        entries.append(e)
    return entries


def _from_smiles(e: Entry):
    m = Chem.MolFromSmiles(e.original)
    if m is None:
        e.invalid("invalid_smiles", "Invalid SMILES (could not be parsed or sanitized).")
        return
    e.bond_source = "provided"
    e.mol = Chem.AddHs(m)
    info = Chem.FindPotentialStereo(m)
    n_unspec = sum(1 for s in info if s.specified == Chem.StereoSpecified.Unspecified)
    e.stereo_unspecified = n_unspec
    if n_unspec:
        e.issue("warning", "stereo_unspecified",
                f"{n_unspec} stereo element(s) are not specified in the SMILES. Only the stereoisomer "
                "of the first generated geometry is computed; the others are not enumerated.")


def _from_molblock(e: Entry):
    m = Chem.MolFromMolBlock(e.original, sanitize=True, removeHs=False)
    if m is None:
        e.invalid("invalid_molfile", "Invalid MOL/SDF record (could not be parsed or sanitized).")
        return
    e.bond_source = "provided"
    nconf = m.GetNumConformers()
    is3d = False
    if nconf:
        pos = m.GetConformer().GetPositions()
        is3d = bool(np.ptp(pos[:, 2]) > 1e-3)
    if is3d:
        Chem.AssignStereochemistryFrom3D(m)
        e.has_input_geometry = True
    else:
        if nconf:
            e.issue("info", "coords_2d", "2D coordinates found; a 3D geometry will be generated.")
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        info = Chem.FindPotentialStereo(m)
        n_unspec = sum(1 for s in info if s.specified == Chem.StereoSpecified.Unspecified)
        e.stereo_unspecified = n_unspec
        if n_unspec:
            e.issue("warning", "stereo_unspecified",
                    f"{n_unspec} stereo element(s) are not specified. Only one stereoisomer is computed.")
    e.mol = Chem.AddHs(m, addCoords=is3d)
    if not is3d:
        e.mol.RemoveAllConformers()


_KEY = re.compile(r"(?i)\b(charge|chrg|q|mult|multiplicity|spin|uhf)\s*[=:]\s*([+-]?\d+)")


def _from_xyz(e: Entry):
    lines = e.original.strip("\n").split("\n")
    try:
        n = int(lines[0].strip())
    except Exception:
        e.invalid("invalid_xyz", "XYZ record must start with the atom count.")
        return
    if len(lines) < n + 2:
        e.invalid("invalid_xyz", f"XYZ declares {n} atoms but fewer coordinate lines were found.")
        return
    comment = lines[1]
    given_charge = given_mult = None
    for k, v in _KEY.findall(comment):
        k, v = k.lower(), int(v)
        if k in ("charge", "chrg", "q"):
            given_charge = v
        elif k in ("mult", "multiplicity", "spin"):
            given_mult = v
        elif k == "uhf":
            given_mult = v + 1
    title = re.sub(_KEY, "", comment).strip(" ,;")
    if title:
        e.name = title
    block = f"{n}\n{comment}\n" + "\n".join(lines[2: n + 2]) + "\n"
    m = Chem.MolFromXYZBlock(block)
    if m is None:
        e.invalid("invalid_xyz", "Could not read the XYZ coordinates (element symbols or numbers).")
        return
    syms = {a.GetSymbol() for a in m.GetAtoms()}
    bad = sorted(syms - ALLOWED_ELEMENTS)
    if bad:
        e.block("unsupported_element", f"Unsupported element(s) {', '.join(bad)} in this release "
                f"(supported: {', '.join(sorted(ALLOWED_ELEMENTS))}).")
        e.natoms = m.GetNumAtoms()
        return
    charge = given_charge if given_charge is not None else 0
    n_elec = sum(a.GetAtomicNum() for a in m.GetAtoms()) - charge
    if given_charge is None and given_mult is None:
        if n_elec % 2:
            e.block("spin_ambiguous",
                    "XYZ has an odd number of electrons and no charge/multiplicity. Add e.g. "
                    "'charge=0 mult=2' (or the right charge) to the comment line.")
            e.natoms = m.GetNumAtoms()
            return
        e.issue("warning", "charge_spin_assumed",
                "XYZ files carry no charge or spin: neutral closed-shell singlet assumed. "
                "Add 'charge=… mult=…' to the comment line to override.")
    e.charge = charge
    e.mult = given_mult if given_mult is not None else (1 if n_elec % 2 == 0 else 2)
    e.has_input_geometry = True
    try:
        rdDetermineBonds.DetermineBonds(m, charge=charge)
    except Exception:
        e.block("bond_inference_failed",
                "Bonds could not be inferred from the coordinates for this charge. Provide the structure as "
                "SMILES/MOL, or check the charge in the comment line.")
        e.natoms = m.GetNumAtoms()
        return
    e.bond_source = "inferred"
    e.issue("info", "bonds_inferred", "Bonds and bond orders were inferred from the 3D coordinates "
            "(not provided in the file).")
    Chem.AssignStereochemistryFrom3D(m)
    e.mol = m


def _validate_common(e: Entry):
    m = e.mol
    frags = Chem.GetMolFrags(m)
    e.natoms = m.GetNumAtoms()
    try:
        e.formula = rdMolDescriptors.CalcMolFormula(m)
    except Exception:
        e.formula = None
    heavy = Chem.RemoveHs(m)
    e.canon_smiles = Chem.MolToSmiles(heavy)
    e.n_rot = rdMolDescriptors.CalcNumRotatableBonds(heavy)
    if len(frags) > 1:
        e.block("multiple_components",
                f"{len(frags)} separate components (salt or mixture). Submit one species per entry.")
        return
    bad = sorted({a.GetSymbol() for a in m.GetAtoms()} - ALLOWED_ELEMENTS)
    if bad:
        e.block("unsupported_element", f"Unsupported element(s) {', '.join(bad)} in this release "
                f"(supported: {', '.join(sorted(ALLOWED_ELEMENTS))}).")
        return
    if e.natoms > LIMITS["max_atoms"]:
        e.block("too_large", f"{e.natoms} atoms exceeds the project limit of {LIMITS['max_atoms']}.")
        return
    if e.fmt != "xyz":
        e.charge = Chem.GetFormalCharge(m)
        n_rad = sum(a.GetNumRadicalElectrons() for a in m.GetAtoms())
        e.mult = n_rad + 1
        if e.charge:
            e.issue("info", "charge_from_structure",
                    f"Total charge {e.charge:+d} taken from the formal charges of the structure.")
        if n_rad:
            e.issue("warning", "spin_assumed",
                    f"{n_rad} unpaired electron(s) found: multiplicity {e.mult} assumed (lowest spin state).")
    n_elec = sum(a.GetAtomicNum() for a in m.GetAtoms()) - e.charge
    if (n_elec - (e.mult - 1)) % 2 != 0:
        e.block("charge_spin_inconsistent",
                f"Charge {e.charge:+d} and multiplicity {e.mult} are inconsistent with the electron count.")
        return
    if e.mult > 1:
        e.issue("warning", "open_shell", "Open-shell species: results use unrestricted GFN-xTB.")


# --------------------------------------------------------------------- candidates
def stereo_key(mol, conf_id: int) -> str:
    return Chem.MolToSmiles(Chem.RemoveHs(_with_stereo(mol, mol.GetConformer(conf_id).GetPositions())))


def _single(mol, coords):
    c = Chem.Mol(mol)
    c.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, p in enumerate(coords):
        conf.SetAtomPosition(i, [float(p[0]), float(p[1]), float(p[2])])
    c.AddConformer(conf, assignId=True)
    return c


def reference_bonds(mol):
    return {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()}


def geometry_bonds(symbols, coords, scale=1.25):
    """Connectivity from distances (covalent radii), used only to detect rearrangements."""
    r = np.array([PT.GetRcovalent(PT.GetAtomicNumber(s)) for s in symbols])
    xyz = np.asarray(coords)
    d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    lim = (r[:, None] + r[None, :]) * scale
    out = set()
    n = len(symbols)
    for i in range(n):
        for j in range(i + 1, n):
            if d[i, j] < lim[i, j]:
                out.add((i, j))
    return out


def generate_candidates(entry: Entry, max_conformers: int, seed: int):
    """Return (mol, [coords...], info). Candidate 0 is the input geometry when one exists."""
    mol = Chem.Mol(entry.mol)
    cands, info = [], {"embed_attempts": 0, "stereo_filtered": 0, "stereo_reference": None}
    n_req = max_conformers if entry.n_rot > 0 else min(max_conformers, 5)
    info["requested"] = n_req
    if entry.has_input_geometry and entry.mol.GetNumConformers():
        cands.append(("input", entry.mol.GetConformer().GetPositions().copy()))
    emb = Chem.Mol(mol)
    emb.RemoveAllConformers()
    cids = []
    for use_random in (False, True):
        p = AllChem.ETKDGv3()
        p.randomSeed = int(seed)
        p.pruneRmsThresh = 0.1
        p.numThreads = 1
        p.useRandomCoords = use_random
        info["embed_attempts"] += 1
        cids = list(AllChem.EmbedMultipleConfs(emb, n_req, p))
        if cids:
            break
    for cid in cids:
        cands.append((f"etkdg_{cid}", emb.GetConformer(cid).GetPositions().copy()))
    if not cands:
        raise RuntimeError("embed_failed")
    # keep a single stereoisomer (reference = input geometry, else first embedded geometry)
    keys = []
    for label, xyz in cands:
        keys.append(Chem.MolToSmiles(Chem.RemoveHs(_with_stereo(entry.mol, xyz))))
    ref = keys[0]
    info["stereo_reference"] = ref
    keep = []
    for (label, xyz), k in zip(cands, keys):
        if k == ref:
            keep.append((label, xyz))
        else:
            info["stereo_filtered"] += 1
    return mol, keep, info


def _with_stereo(mol, xyz):
    c = _single(mol, xyz)
    Chem.AssignStereochemistryFrom3D(c)
    return c


def heavy_rmsd(mol, xa, xb):
    """Symmetry-aware heavy-atom RMSD (no Hs) between two coordinate sets of the same molecule."""
    a = Chem.RemoveHs(_single(mol, xa))
    b = Chem.RemoveHs(_single(mol, xb))
    return float(rdMolAlign.GetBestRMS(a, b))


def kabsch_align(ref, mob, mask):
    """Rigid alignment of `mob` onto `ref` using atoms in mask (atom order identical)."""
    ref = np.asarray(ref, float)
    mob = np.asarray(mob, float)
    P = mob[mask]
    Q = ref[mask]
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    out = (mob - pc) @ R.T + qc
    rmsd = float(np.sqrt(np.mean(np.sum((out[mask] - Q) ** 2, axis=1))))
    return out, rmsd
