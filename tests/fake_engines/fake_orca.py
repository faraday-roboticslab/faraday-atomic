#!/usr/bin/env python3
"""A stand-in for the ORCA executable, used by the test suite only.

It reads the input file Atomic wrote, moves the atoms slightly when an optimisation was asked for, and prints output
in ORCA's own layout. This checks that Atomic writes a correct input, launches the program, and reads its output back.
It does NOT check Atomic against the real ORCA: that needs the user's own licensed install.
"""
import sys
from pathlib import Path

inp = Path(sys.argv[1]).read_text()
lines = inp.splitlines()
kw = next(l for l in lines if l.startswith("!"))
opt = " Opt" in kw
start = lines.index(next(l for l in lines if l.startswith("* xyz"))) + 1
atoms = []
for l in lines[start:]:
    if l.strip() == "*":
        break
    f = l.split()
    atoms.append((f[0], [float(f[1]), float(f[2]), float(f[3])]))

print(f"""
                                 *****************
                                 * O   R   C   A *
                                 *****************

                       Program Version 6.0.1  -   RELEASE   -
""")
print(f"INPUT FILE\n{inp}\n")
e = -269.0 - 0.001 * len(atoms)
cycles = 3 if opt else 1
for i in range(cycles):
    if opt:
        atoms = [(s, [c[0] + 0.004, c[1], c[2]]) for s, c in atoms]
        print(f"\n*************   GEOMETRY OPTIMIZATION CYCLE {i + 1}   *************\n")
    e -= 0.002 * (cycles - i - 1)
    print("---------------------------------\nCARTESIAN COORDINATES (ANGSTROEM)\n---------------------------------")
    for s, c in atoms:
        print(f"  {s:<2} {c[0]:14.8f} {c[1]:14.8f} {c[2]:14.8f}")
    print()
    print(f"\n-------------------------   --------------------\nFINAL SINGLE POINT ENERGY      {e:.9f}\n")
if opt:
    print("""
                                *** THE OPTIMIZATION HAS CONVERGED ***
""")
print("                             ****ORCA TERMINATED NORMALLY****")
