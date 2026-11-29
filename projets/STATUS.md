# ATOMIC — État du projet

Calcul moléculaire et visualisation scientifique.

- Site : https://faraday-atomic.vercel.app
- Branche de référence : `main`
- Commit de départ observé : `23e38535a1dd7a349e899752a78734880b33fdcb` (initialisation ChatGPT)
- Commit de référence mis à jour : `e433d35` (tête de `main` au 2026-11-29 20:38 UTC)
- Mise à jour : 29 novembre 2026, ChatGPT (documentation) puis Claude (resynchronisation)

Le README décrit les modes navigateur et local et leurs moteurs scientifiques. Le dernier commit consulté porte sur la comparaison et la conservation des géométries de départ.

## Depuis le commit de départ (14 commits)
Moteur navigateur xTB sans serveur (pool de Workers, échantillonnage élargi, populations calculées à partir des énergies), interface complète dans le navigateur, superposition des conformères, RMSD vers la forme la plus stable, hessienne avec projection explicite des translations et rotations (`65283bb`), déploiement statique à la racine du site, puis page `web/live.html` (interface complète sans serveur) vers laquelle la racine redirige (`254136d`, README et `web/vercel.json`).

Dernier commit `e433d35` : l'artefact publié embarque le moteur (occjs, RDKit, OpenChemLib, binaire WebAssembly en deux morceaux) via `tools/build_artifact.py` et `window.ATOMIC_ASSETS`, et un lot dont des molécules échouent l'affiche désormais au lieu d'un faux succès « 0 sur 3 ». Lu dans le message et le diff du commit ; non exécuté ici.

## À vérifier
- Tests de `tests/` (dont `test_reference_benchmark.py`) sur `e433d35` : non exécutés.
- Artefact autonome (`demo/artifact/`) : fonctionnement dans le bac à sable de l'artefact non vérifié ; le script de build lit `/tmp/wasmtest` et `/tmp/occ`, chemins propres à la machine de son auteur.
- Alignement entre le moteur navigateur et le moteur natif (le README annonce une mesure) et mise à jour de `docs/BENCHMARK.md` (voir AUDIT AT-01).

## Coordination
Aucun nouveau développement n'est attribué par cette initialisation. Les agents choisissent leur rôle mission par mission avec William.
