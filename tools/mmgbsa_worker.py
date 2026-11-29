#!/usr/bin/env python
"""MM-GBSA rescoring of a docking pose. Runs under .engines/fep/bin/python.

Binding energy = E(complex) - E(protein) - E(ligand), each one a molecular-mechanics energy plus a
generalised-Born implicit solvation term, averaged over a short MD snapshot series taken from the complex
(the single-trajectory protocol, which cancels the internal energies of the two partners).

MM-GBSA is an endpoint method: it has no entropy term and no explicit water, so its absolute numbers are not
binding free energies. It ranks poses and congeneric ligands better than a docking score and far more cheaply
than free energy perturbation. Usage: mmgbsa_worker.py <input.json> <output.json> [progress.json]
"""
import io
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

NAGL_MODEL = "openff-gnn-am1bcc-0.1.0-rc.3.pt"


def strip_hydrogens(pdb_text: str) -> str:
    """Drops every hydrogen from the receptor so PDBFixer can add them back with names the force field knows.

    A receptor prepared for docking carries hydrogens named by that tool (HC, HD, ...), which no Amber template
    matches. Rebuilding them is the standard fix and it changes no heavy atom.
    """
    out = []
    for ln in pdb_text.splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            element = ln[76:78].strip().upper()
            name = ln[12:16].strip()
            if element == "H" or (not element and (name.startswith("H") or (name[:1].isdigit() and "H" in name))):
                continue
        out.append(ln)
    return "\n".join(out) + "\n"


def progress(path, **kw):
    if path:
        Path(path).write_text(json.dumps(kw))


def prepare(receptor_pdb, ligand_sdf, ff_name="openff-2.2.0"):
    from openff.toolkit import Molecule
    from openff.toolkit.utils.nagl_wrapper import NAGLToolkitWrapper
    from openmmforcefields.generators import SMIRNOFFTemplateGenerator
    from pdbfixer import PDBFixer
    mol = Molecule.from_file(io.BytesIO(ligand_sdf.encode()), file_format="sdf", allow_undefined_stereo=True)
    if isinstance(mol, list):
        mol = mol[0]
    NAGLToolkitWrapper().assign_partial_charges(mol, partial_charge_method=NAGL_MODEL)
    fixer = PDBFixer(pdbfile=io.StringIO(strip_hydrogens(receptor_pdb)))
    fixer.findMissingResidues(); fixer.missingResidues = {}
    fixer.findNonstandardResidues(); fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingAtoms(); fixer.addMissingAtoms(); fixer.addMissingHydrogens(7.4)
    ff = app.ForceField("amber14-all.xml", "implicit/obc2.xml")
    ff.registerTemplateGenerator(SMIRNOFFTemplateGenerator(molecules=mol, forcefield=ff_name).generator)
    return ff, fixer, mol


CUTOFF_NM = float(os.environ.get("ATOMIC_MMGBSA_CUTOFF_NM", 1.6))


def _system(ff, topology):
    """Implicit solvent with a cutoff. Without one every energy is an all-pairs sum: measured here, 1.8 s per
    energy on a 4500-atom complex, which makes minimisation take over an hour. A 16 A cutoff is the usual
    compromise for generalised-Born work and the same cutoff is used for all three systems, so it cancels."""
    return ff.createSystem(topology, nonbondedMethod=app.CutoffNonPeriodic,
                           nonbondedCutoff=CUTOFF_NM * unit.nanometer, constraints=app.HBonds,
                           soluteDielectric=1.0, solventDielectric=78.5)


def make_sim(ff, topology, platform_name="CPU", threads=2):
    """Builds one Simulation and keeps it. Rebuilding a System for every energy is what made this slow: the
    force field has to be reapplied each time, and for a protein that costs far more than the energy itself."""
    system = _system(ff, topology)
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    plat = mm.Platform.getPlatformByName(platform_name)
    props = {"Threads": str(threads)} if platform_name == "CPU" else {}
    return app.Simulation(topology, system, integ, plat, props)


def energy_of(sim, positions, minimise_steps=0, tolerance_kcal=5.0):
    sim.context.setPositions(positions)
    if minimise_steps:
        # A docked pose dropped into a re-protonated protein starts with hard clashes, so the first minimisation
        # is the expensive step. A loose tolerance is enough here: MM-GBSA only needs the clashes gone.
        sim.minimizeEnergy(tolerance=tolerance_kcal * unit.kilocalories_per_mole / unit.nanometer,
                           maxIterations=minimise_steps)
    st = sim.context.getState(getEnergy=True, getPositions=True)
    return st.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole), st.getPositions()


def run(job, prog=None):
    t0 = time.time()
    progress(prog, stage="preparing", msg="protein and ligand force field")
    ff, fixer, mol = prepare(job["receptor_pdb"], job["ligand_sdf"], job.get("small_molecule_ff", "openff-2.2.0"))
    lig_top = mol.to_topology().to_openmm()
    lig_pos = mol.conformers[0].to_openmm()

    modeller = app.Modeller(fixer.topology, fixer.positions)
    n_prot = modeller.topology.getNumAtoms()
    modeller.add(lig_top, lig_pos)
    n_total = modeller.topology.getNumAtoms()

    plat, thr = job.get("platform", "CPU"), job.get("threads", 2)
    prot_top = app.Modeller(fixer.topology, fixer.positions).topology
    progress(prog, stage="building", msg=f"three systems: complex {n_total}, protein {n_prot} atoms")
    sim = make_sim(ff, modeller.topology, plat, thr)
    sim_p = make_sim(ff, prot_top, plat, thr)
    sim_l = make_sim(ff, lig_top, plat, thr)
    progress(prog, stage="minimising", msg=f"complex, {n_total} atoms")
    e_cpx, pos = energy_of(sim, modeller.positions, job.get("min_steps", 100))

    frames = [pos]
    n_frames = int(job.get("n_frames", 1))
    if n_frames > 1:
        sim.context.setVelocitiesToTemperature(300 * unit.kelvin)
        for i in range(n_frames - 1):
            sim.step(int(job.get("steps_between_frames", 500)))
            frames.append(sim.context.getState(getPositions=True).getPositions())
            progress(prog, stage="sampling", msg=f"frame {i + 2}/{n_frames}", elapsed_s=round(time.time() - t0, 1))

    rows = []
    for k, fr in enumerate(frames):
        arr = fr.value_in_unit(unit.nanometer)
        e_c, _ = energy_of(sim, fr)
        e_p, _ = energy_of(sim_p, [mm.Vec3(*arr[i]) * unit.nanometer for i in range(n_prot)])
        e_l, _ = energy_of(sim_l, [mm.Vec3(*arr[i]) * unit.nanometer for i in range(n_prot, n_total)])
        rows.append({"frame": k + 1, "complex": e_c, "protein": e_p, "ligand": e_l, "binding": e_c - e_p - e_l})
    vals = np.array([r["binding"] for r in rows])
    return {"kind": "mmgbsa", "binding_energy_kcal_mol": round(float(vals.mean()), 2),
            "std_dev_kcal_mol": round(float(vals.std(ddof=1)) if len(vals) > 1 else 0.0, 2),
            "n_frames": len(rows), "frames": [{k: round(v, 2) if isinstance(v, float) else v for k, v in r.items()}
                                              for r in rows],
            "n_atoms": {"complex": n_total, "protein": n_prot, "ligand": n_total - n_prot},
            "method": f"MM-GBSA (OBC2, {CUTOFF_NM * 10:.0f} A cutoff), amber14 protein, openff-2.2.0 ligand, AM1-BCC charges via NAGL",
            "wall_s": round(time.time() - t0, 1),
            "notes": ["Single-trajectory MM-GBSA: the protein and ligand energies come from the complex frames, so "
                      "their internal strain cancels.",
                      "No entropy term and no explicit water: this is an interaction energy, not a binding free "
                      "energy. Absolute values are typically far too negative; use it to rank, not to predict Kd.",
                      "One minimised frame is a rescoring; several frames give the spread you see as the standard "
                      "deviation, which is a sampling error, not an accuracy."]}


if __name__ == "__main__":
    inp, outp = sys.argv[1], sys.argv[2]
    prog = sys.argv[3] if len(sys.argv) > 3 else None
    try:
        Path(outp).write_text(json.dumps(run(json.loads(Path(inp).read_text()), prog)))
    except Exception as ex:
        Path(outp).with_suffix(".err").write_text(json.dumps({"code": "failed",
                                                              "msg": f"{type(ex).__name__}: {str(ex)[:400]}"}))
        raise
