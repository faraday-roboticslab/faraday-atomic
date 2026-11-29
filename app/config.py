"""Central configuration and project limits (all overridable by environment)."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = Path(os.environ.get("ATOMIC_DATA_DIR", ROOT / "data"))
WEB_DIR = ROOT / "web"


def _i(name, default):
    return int(os.environ.get(name, default))


LIMITS = {
    # input limits
    "max_upload_bytes": _i("ATOMIC_MAX_UPLOAD_BYTES", 1_000_000),
    "max_molecules_per_batch": _i("ATOMIC_MAX_MOLS", 50),
    "max_atoms": _i("ATOMIC_MAX_ATOMS", 150),
    "max_conformers": _i("ATOMIC_MAX_CONFORMERS", 50),
    # execution limits (per run, enforced by the isolated worker process)
    "run_wall_seconds": _i("ATOMIC_RUN_WALL_S", 300),
    "run_cpu_seconds": _i("ATOMIC_RUN_CPU_S", 600),
    "run_memory_mb": _i("ATOMIC_RUN_MEM_MB", 3072),
    "run_output_mb": _i("ATOMIC_RUN_OUT_MB", 20),
    # concurrency
    "project_concurrency": _i("ATOMIC_PROJECT_CONCURRENCY", 2),
    "global_workers": _i("ATOMIC_WORKERS", max(1, min(2, os.cpu_count() or 1))),
    # budgets
    "project_cpu_budget_s": _i("ATOMIC_PROJECT_CPU_S", 3600),
    "max_attempts": _i("ATOMIC_MAX_ATTEMPTS", 3),
    # xTB-based analyses (charges, Fukui, free energy, torsion scans). Measured on this build: one GFN2 single point
    # is about 0.1-0.3 s at 100 atoms, so these stay usable; the slow ones also have their own wall-time budget below.
    "analysis_max_atoms": _i("ATOMIC_ANALYSIS_MAX_ATOMS", 100),
    "analysis_wall_seconds": _i("ATOMIC_ANALYSIS_WALL_S", 900),
    # DFT with the bundled PySCF: measured at about 75 s for a single point on caffeine (24 atoms, 246 basis
    # functions) on one core, and it grows steeply. These are deliberately lower than the xTB limits.
    "dft_max_atoms": _i("ATOMIC_DFT_MAX_ATOMS", 40),
    # DFT geometry optimisation needs roughly 3 energies+gradients per step and 5-30 steps.
    "dft_opt_max_atoms_pyscf": _i("ATOMIC_DFT_OPT_MAX_ATOMS", 20),
    # ORCA and Gaussian are the user's own installs on their own hardware and are far faster than PySCF here,
    # so Atomic lets them go much further and relies on the wall-time limit instead.
    "dft_opt_max_atoms_external": _i("ATOMIC_DFT_OPT_MAX_ATOMS_EXT", 120),
    "dft_opt_wall_seconds": _i("ATOMIC_DFT_OPT_WALL_S", 3600),
    "dft_max_conformers": _i("ATOMIC_DFT_MAX_CONFORMERS", 10),
    "dft_run_wall_seconds": _i("ATOMIC_DFT_WALL_SECONDS", 1200),
    "crest_run_wall_seconds": _i("ATOMIC_CREST_WALL_SECONDS", 900),  # first try + 2 bounded retries
    "max_projects_per_hour": _i("ATOMIC_MAX_PROJECTS_PER_HOUR", 60),
}

# GFN2-xTB is parameterised for Z = 1 to 86. Atomic allows the main-group set it was validated on here plus the
# transition metals GFN2 covers, because catalysis and coordination chemistry are where xTB is most useful.
MAIN_GROUP_ELEMENTS = {"H", "Li", "Be", "B", "C", "N", "O", "F", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
                       "K", "Ca", "Ga", "Ge", "As", "Se", "Br", "Rb", "Sr", "In", "Sn", "Sb", "Te", "I",
                       "Cs", "Ba", "Tl", "Pb", "Bi"}
TRANSITION_METALS = {"Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
                     "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
                     "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg"}
ALLOWED_ELEMENTS = MAIN_GROUP_ELEMENTS | TRANSITION_METALS
METHODS = ["GFN2-xTB", "GFN1-xTB"]
SEARCH_ENGINES = ["builtin", "crest"]  # builtin = RDKit ETKDG candidates relaxed with xTB; crest = CREST metadynamics (iMTD-GC)
SOLVENTS = ["water", "methanol", "ethanol", "acetonitrile", "dmso", "thf", "chcl3", "toluene", "hexane",
            "acetone", "dmf", "ch2cl2", "benzene", "diethylether"]  # ALPB implicit solvation (tblite)
WORKFLOWS = ["conformer_search", "dft_refine"]
DFT_ENGINES = ["pyscf", "psi4", "orca", "gaussian"]
DFT_FUNCTIONALS = ["PBE0", "B3LYP", "PBE", "TPSS"]
DFT_BASIS = ["def2-SVP", "def2-TZVP", "6-31G*", "cc-pVDZ"]
DFT_DISPERSION = [None, "d3bj"]

DEFAULT_PROTOCOL = {
    "workflow": "conformer_search",
    "method": "GFN2-xTB",
    "solvent": None,  # None = gas phase, or an ALPB solvent name from SOLVENTS
    "search_engine": "builtin",
    "dft_engine": None, "dft_functional": None, "dft_basis": None, "dft_dispersion": None, "dft_top_n": None,
    "max_conformers": 20,
    "embed_seed": 20240601,
    "opt_fmax_eV_per_A": 0.01,
    "opt_max_steps": 400,
    "dedupe_rmsd_A": 0.15,
    "dedupe_energy_kcal_mol": 0.10,
    "energy_window_kcal_mol": 10.0,
    "vibrations": False,
}

LLM = {
    "api_key": os.environ.get("ANTHROPIC_API_KEY"),
    "model": os.environ.get("ATOMIC_LLM_MODEL", "claude-sonnet-5-5"),
    "url": os.environ.get("ATOMIC_LLM_URL", "https://api.anthropic.com/v1/messages"),
    # structures of private projects are never sent unless explicitly enabled
    "send_structures": os.environ.get("ATOMIC_LLM_SEND_STRUCTURES", "0") == "1",
}

HARTREE_TO_KCAL = 627.5094740631
HARTREE_TO_KJ = 2625.4996394799
HARTREE_TO_EV = 27.211386245988
