# Matrice de compatibilité scientifique

Distingue ce qui est **accepté** par l'application de ce qui est **mesuré**. Une ligne « non mesuré » signifie que le
calcul s'exécute, mais qu'aucune précision n'est publiée.

| Domaine | Méthode | Éléments acceptés | Statut de validation |
|---|---|---|---|
| Géométrie, énergie, orbitales | GFN2-xTB / GFN1-xTB (tblite) | Z = 1 à 86 (liste dans `app/config.py`) | Mesuré : H, C, N, O (voir `docs/BENCHMARK.md`). Non mesuré : S, P, halogènes, métaux. |
| Complexes de métaux de transition | GFN2-xTB | 29 métaux de transition | Test de bon fonctionnement et de gap HOMO-LUMO plausible (ferrocène, Ni(CO)4). Aucune erreur publiée. |
| Fréquences IR | Hessienne numérique de gradients xTB, translations et rotations projetées | idem | Mesuré sur H2O (5 à 7 % trop bas). Non mises à l'échelle. |
| Énergie DFT | PySCF (PBE0, B3LYP, PBE, TPSS ; def2-SVP, def2-TZVP, 6-31G*, cc-pVDZ), ORCA, Psi4, Gaussian (installations de l'utilisateur) | Z <= 36 sans ECP, au-delà ECP def2 | Énergie ponctuelle **sur géométrie xTB** (« DFT//xTB »), jamais réoptimisée par défaut. Test sur l'eau (PBE0/def2-SVP). |
| Solvant | ALPB (tblite) | 14 solvants | Non mesuré quantitativement. |
| pKa, docking, FEP, MM-GBSA, ADME-Tox | modules dédiés | variable | Fonctions avancées : voir leurs propres notes. Aucune validation scientifique générale revendiquée. |
| Mode démo en ligne | résultats précalculés | molécules d'exemple | Rejeu, aucun calcul. Bandeau permanent dans l'interface. |
