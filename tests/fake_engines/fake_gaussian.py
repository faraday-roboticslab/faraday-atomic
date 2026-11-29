#!/usr/bin/env python3
"""A stand-in for the Gaussian executable (g16), used by the test suite only.

Same purpose as fake_orca.py: it checks that Atomic writes a correct .gjf, launches the program with the right
arguments, and reads the .log back. It does NOT check Atomic against the real Gaussian, which is commercial software
Atomic never ships and cannot test here.
"""
import sys
from pathlib import Path

Z = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Br": 35, "I": 53}
gjf = Path(sys.argv[1]).read_text()
log = Path(sys.argv[2]) if len(sys.argv) > 2 else None
lines = [l for l in gjf.splitlines()]
route = next(l for l in lines if l.startswith("#"))
opt = " Opt" in route
i = lines.index(route)
rest = [l for l in lines[i + 1:] if l.strip()]
atoms = []
for l in rest[2:]:
    f = l.split()
    if len(f) == 4 and f[0] in Z:
        atoms.append((f[0], [float(f[1]), float(f[2]), float(f[3])]))

out = [" Entering Gaussian System, Link 0=g16", " Gaussian 16:  ES64L-G16RevC.01 3-Jul-2019", f" {route}", ""]
e = -268.5 - 0.002 * len(atoms)
for step in range(3 if opt else 1):
    if opt:
        atoms = [(s, [c[0] + 0.003, c[1], c[2]]) for s, c in atoms]
    out += ["                         Standard orientation:                         ",
            " ---------------------------------------------------------------------",
            " Center     Atomic      Atomic             Coordinates (Angstroms)",
            " Number     Number       Type             X           Y           Z",
            " ---------------------------------------------------------------------"]
    for k, (s, c) in enumerate(atoms, 1):
        out.append(f" {k:6d} {Z[s]:10d} {0:11d} {c[0]:15.6f} {c[1]:11.6f} {c[2]:11.6f}")
    out += [" ---------------------------------------------------------------------", ""]
    e -= 0.0015 * (2 - step if opt else 0)
    out += [f" SCF Done:  E(RPBE1PBE) =  {e:.9f}     A.U. after   11 cycles", ""]
if opt:
    out += ["    -- Stationary point found.", "", "    Optimization completed.", ""]
out += [" Normal termination of Gaussian 16 at Sat Nov 29 03:00:00 2026."]
text = "\n".join(out) + "\n"
if log:
    log.write_text(text)
else:
    sys.stdout.write(text)
