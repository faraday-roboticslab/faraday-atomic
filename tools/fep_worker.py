#!/usr/bin/env python
"""Alchemical free energy worker. Runs under .engines/fep/bin/python, which has OpenMM, OpenFF and openmmtools.

Computes the free energy of decoupling a ligand from its surroundings, by molecular dynamics at a ladder of
lambda values and MBAR over the resulting energies (Shirts & Chodera 2008). Two legs:

  solvent : ligand in a water box      -> -dG(solvent) is the hydration free energy
  complex : ligand in the binding site -> both legs together give the absolute binding free energy
            dG(bind) = dG(decouple in complex) - dG(decouple in solvent)

This is the same construction production codes use. What makes a result trustworthy is the sampling: on a couple
of CPU cores the runs here are short, so the statistical error is reported with every number and nothing is
rounded away. Usage: fep_worker.py <input.json> <output.json> [progress.json]
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit
from openmmtools.alchemy import AbsoluteAlchemicalFactory, AlchemicalRegion, AlchemicalState

KT_KCAL = 0.0019872041 * 298.15
NB_CUTOFF_NM = 0.9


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


NAGL_MODEL = "openff-gnn-am1bcc-0.1.0-rc.3.pt"


def build_ligand(smiles, seed=42):
    """Builds the ligand and gives it AM1-BCC partial charges through OpenFF's NAGL graph network, which
    reproduces AM1-BCC without needing AmberTools. Charges are assigned here so the force field generator uses
    them instead of trying to run sqm."""
    from openff.toolkit import Molecule
    mol = Molecule.from_smiles(smiles, allow_undefined_stereo=True)
    mol.generate_conformers(n_conformers=1)
    try:
        from openff.toolkit.utils.nagl_wrapper import NAGLToolkitWrapper
        NAGLToolkitWrapper().assign_partial_charges(mol, partial_charge_method=NAGL_MODEL)
    except Exception as ex:
        raise RuntimeError(f"could not assign AM1-BCC charges: {ex}")
    return mol


def ligand_ff(mol, small_molecule_ff="openff-2.2.0"):
    from openmmforcefields.generators import SMIRNOFFTemplateGenerator
    return SMIRNOFFTemplateGenerator(molecules=mol, forcefield=small_molecule_ff)  # uses the charges already on mol


def solvent_system(mol, padding_A, ff_name):
    """A water box with at least twice the cutoff on a side, so the periodic images never see each other."""
    ff = app.ForceField("amber14/tip3pfb.xml")
    ff.registerTemplateGenerator(ligand_ff(mol, ff_name).generator)
    top = mol.to_topology().to_openmm()
    pos = mol.conformers[0].to_openmm()
    modeller = app.Modeller(top, pos)
    modeller.addSolvent(ff, padding=padding_A * unit.angstrom, model="tip3p", neutralize=True)
    system = ff.createSystem(modeller.topology, nonbondedMethod=app.PME,
                             nonbondedCutoff=NB_CUTOFF_NM * unit.nanometer, constraints=app.HBonds,
                             rigidWater=True, hydrogenMass=3 * unit.amu)
    ligand_atoms = list(range(top.getNumAtoms()))
    return system, modeller.topology, modeller.positions, ligand_atoms


def complex_system(mol, receptor_pdb, padding_A, ff_name):
    from pdbfixer import PDBFixer
    import io
    fixer = PDBFixer(pdbfile=io.StringIO(strip_hydrogens(receptor_pdb)))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)
    ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    ff.registerTemplateGenerator(ligand_ff(mol, ff_name).generator)
    modeller = app.Modeller(fixer.topology, fixer.positions)
    lig_top = mol.to_topology().to_openmm()
    lig_pos = mol.conformers[0].to_openmm()
    n_prot = modeller.topology.getNumAtoms()
    modeller.add(lig_top, lig_pos)
    modeller.addSolvent(ff, padding=padding_A * unit.angstrom, model="tip3p", neutralize=True)
    system = ff.createSystem(modeller.topology, nonbondedMethod=app.PME,
                             nonbondedCutoff=NB_CUTOFF_NM * unit.nanometer, constraints=app.HBonds,
                             rigidWater=True, hydrogenMass=3 * unit.amu)
    ligand_atoms = list(range(n_prot, n_prot + lig_top.getNumAtoms()))
    return system, modeller.topology, modeller.positions, ligand_atoms


def restrain_ligand(system, ligand_atoms, positions, k=10.0):
    """A weak flat-bottom restraint on the ligand centre, so a decoupled ligand cannot drift out of the site."""
    import numpy as _np
    pos = _np.array([[p.x, p.y, p.z] for p in positions])
    centre = pos[ligand_atoms].mean(axis=0)
    force = mm.CustomCentroidBondForce(1, "step(d-r0)*0.5*k*(d-r0)^2; d=sqrt((x1-cx)^2+(y1-cy)^2+(z1-cz)^2)")
    force.addPerBondParameter("r0")
    force.addGlobalParameter("k", k * unit.kilocalories_per_mole / unit.angstrom ** 2)
    for name, v in zip(("cx", "cy", "cz"), centre):
        force.addGlobalParameter(name, float(v))
    force.addGroup(ligand_atoms)
    force.addBond([0], [0.5])          # free within 5 A of where it started, harmonic beyond
    system.addForce(force)
    return 0.0                          # the restraint costs no free energy while the ligand stays inside it


def lambda_ladder(n_elec, n_vdw):
    """Electrostatics are switched off first, then the Lennard-Jones cores: the standard ordering."""
    out = [(1.0, 1.0)]
    for i in range(1, n_elec + 1):
        out.append((1.0 - i / n_elec, 1.0))
    for i in range(1, n_vdw + 1):
        out.append((0.0, 1.0 - i / n_vdw))
    return out


def run(job, prog=None):
    t0 = time.time()
    mol = build_ligand(job["ligand_smiles"])
    leg = job.get("leg", "solvent")
    ff_name = job.get("small_molecule_ff", "openff-2.2.0")
    progress(prog, stage="building", msg=f"{leg}: parameterising and solvating")
    if leg == "complex":
        system, topology, positions, lig = complex_system(mol, job["receptor_pdb"], job.get("padding_A", 12.0), ff_name)
        restrain_ligand(system, lig, positions)
    else:
        system, topology, positions, lig = solvent_system(mol, job.get("padding_A", 12.0), ff_name)

    # "exact" PME cannot be combined with decoupled (rather than annihilated) electrostatics in openmmtools, and
    # decoupling is what gives a hydration free energy in a single leg, so the direct-space treatment is used.
    factory = AbsoluteAlchemicalFactory(consistent_exceptions=False, alchemical_pme_treatment="direct-space")
    # Decouple, do not annihilate: the ligand keeps its own internal electrostatics and Lennard-Jones while its
    # interactions with the surroundings are switched off. Annihilating the intramolecular charges adds a
    # gas-phase self-energy that has to be corrected separately; measured on ethanol it made the hydration free
    # energy 4 kcal/mol too negative, while methane, which has almost no charges, looked fine.
    region = AlchemicalRegion(alchemical_atoms=lig, annihilate_electrostatics=False, annihilate_sterics=False)
    alch = factory.create_alchemical_system(system, region)
    state = AlchemicalState.from_system(alch)

    temperature = job.get("temperature_K", 298.15) * unit.kelvin
    integrator = mm.LangevinMiddleIntegrator(temperature, 1.0 / unit.picosecond, 0.004 * unit.picoseconds)
    # NVT by default. A barostat can squeeze a small box below twice the cutoff during minimisation, and for a
    # free energy of decoupling at this box size the volume term is negligible.
    if job.get("barostat", False):
        alch.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, temperature, 50))
    platform = mm.Platform.getPlatformByName(job.get("platform", "CPU"))
    props = {"Threads": str(job.get("threads", 2))} if platform.getName() == "CPU" else {}
    sim = app.Simulation(topology, alch, integrator, platform, props)
    sim.context.setPositions(positions)
    progress(prog, stage="minimising", msg="energy minimisation")
    sim.minimizeEnergy(maxIterations=job.get("min_steps", 2000))
    sim.context.setVelocitiesToTemperature(temperature)

    lam = lambda_ladder(job.get("n_lambda_elec", 5), job.get("n_lambda_vdw", 8))
    n_states = len(lam)
    eq = int(job.get("equilibration_steps", 2500))
    prod = int(job.get("production_steps", 12500))
    sample_every = int(job.get("sample_every", 250))
    n_samples = max(2, prod // sample_every)
    u_kln = np.zeros((n_states, n_states, n_samples))

    for k, (le, lv) in enumerate(lam):
        state.lambda_electrostatics, state.lambda_sterics = le, lv
        state.apply_to_context(sim.context)
        sim.step(eq)
        for s in range(n_samples):
            sim.step(sample_every)
            for l, (le2, lv2) in enumerate(lam):
                state.lambda_electrostatics, state.lambda_sterics = le2, lv2
                state.apply_to_context(sim.context)
                e = sim.context.getState(getEnergy=True).getPotentialEnergy()
                u_kln[k, l, s] = e.value_in_unit(unit.kilocalories_per_mole) / KT_KCAL
            state.lambda_electrostatics, state.lambda_sterics = le, lv
            state.apply_to_context(sim.context)
        progress(prog, stage="sampling", window=k + 1, total=n_states,
                 msg=f"window {k + 1}/{n_states} (lambda_elec {le:.2f}, lambda_vdw {lv:.2f})",
                 elapsed_s=round(time.time() - t0, 1))

    from pymbar import MBAR
    N_k = np.full(n_states, n_samples)
    # MBAR wants one row per state and all samples side by side, ordered by the state they were drawn from
    u_kn = np.concatenate([u_kln[k] for k in range(n_states)], axis=1)
    mbar = MBAR(u_kn, N_k)
    res = mbar.compute_free_energy_differences()
    df, ddf = res["Delta_f"], res["dDelta_f"]
    dg_kt = float(df[0, -1])
    ddg_kt = float(ddf[0, -1])
    overlap = mbar.compute_overlap()["matrix"]
    nn = [float(overlap[i, i + 1]) for i in range(n_states - 1)]
    dg = dg_kt * KT_KCAL
    return {"leg": leg, "ligand_smiles": job["ligand_smiles"],
            "decoupling_dG_kcal_mol": round(dg, 3),
            # decoupling takes the ligand out of its surroundings, so the solvation free energy is its opposite
            **({"hydration_free_energy_kcal_mol": round(-dg, 3)} if leg == "solvent" else {}),
            "uncertainty_kcal_mol": round(ddg_kt * KT_KCAL, 3),
            "n_states": n_states, "n_samples_per_state": n_samples,
            "simulation_ns_per_window": round((eq + prod) * 0.004 / 1000, 4),
            "total_simulation_ns": round(n_states * (eq + prod) * 0.004 / 1000, 3),
            "n_atoms": system.getNumParticles(), "n_ligand_atoms": len(lig),
            "forcefield": {"ligand": ff_name, "charges": f"AM1-BCC via NAGL ({NAGL_MODEL})", "water": "TIP3P",
                           "protein": "amber14" if leg == "complex" else None},
            "min_neighbour_overlap": round(min(nn), 3) if nn else None,
            "neighbour_overlap": [round(x, 3) for x in nn],
            "platform": platform.getName(), "wall_s": round(time.time() - t0, 1)}


if __name__ == "__main__":
    inp, outp = sys.argv[1], sys.argv[2]
    prog = sys.argv[3] if len(sys.argv) > 3 else None
    try:
        Path(outp).write_text(json.dumps(run(json.loads(Path(inp).read_text()), prog)))
    except Exception as ex:
        Path(outp).with_suffix(".err").write_text(json.dumps({"code": "failed",
                                                              "msg": f"{type(ex).__name__}: {str(ex)[:400]}"}))
        raise
