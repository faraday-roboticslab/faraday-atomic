# Précision mesurée du moteur xTB

Mesures faites avec `tblite` (GFN2-xTB), optimisation LBFGS (fmax 0,001 eV/Å), contre des géométries d'équilibre
expérimentales (NIST CCCBDB, Herzberg). Reproductible : `pytest tests/test_reference_benchmark.py`.

| Molécule | Grandeur | Expérience | Atomic (GFN2-xTB) | Écart |
|---|---|---|---|---|
| H2O | r(O-H) Å | 0,957 | 0,959 | +0,002 |
| H2O | angle HOH ° | 104,52 | 107,23 | +2,71 |
| CH4 | r(C-H) Å | 1,087 | 1,082 | -0,005 |
| NH3 | r(N-H) Å | 1,012 | 1,013 | +0,001 |
| NH3 | angle HNH ° | 106,7 | 107,6 | +0,95 |
| CO2 | r(C=O) Å | 1,162 | 1,144 | -0,018 |
| C2H4 | r(C=C) Å | 1,339 | 1,316 | -0,023 |
| C2H4 | r(C-H) Å | 1,085 | 1,078 | -0,007 |
| C2H2 | r(C≡C) Å | 1,203 | 1,194 | -0,009 |
| C2H6 | r(C-C) Å | 1,535 | 1,521 | -0,014 |
| H2CO | r(C=O) Å | 1,203 | 1,192 | -0,011 |
| HCN | r(C≡N) Å | 1,153 | 1,138 | -0,015 |
| C6H6 | r(C-C) Å | 1,397 | 1,385 | -0,012 |

Erreur absolue moyenne sur les longueurs de liaison : **0,011 Å** (max 0,023 Å). Angles : max 2,7°.

Fréquences harmoniques de l'eau (non mises à l'échelle) : 1539 / 3643 / 3651 cm-1 contre 1648 / 3832 / 3943 cm-1
d'expérience, soit 5 à 7 % trop bas, ce qui est typique de GFN2-xTB sans facteur d'échelle.

## Ce que ces chiffres ne couvrent pas
- Petites molécules organiques en phase gazeuse uniquement. Pas de métaux de transition, pas de grands systèmes,
  pas de solvant, pas d'énergies relatives de conformères ni de barrières. Voir `docs/COMPATIBILITY.md`.
- Les rotations internes et les modes très mous restent sensibles à la méthode semi-empirique.
