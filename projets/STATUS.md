# ATOMIC — État du projet

Calcul moléculaire et visualisation scientifique.

- Site : https://faraday-atomic.vercel.app
- Branche de référence : `main`
- Commit de départ observé : `23e38535a1dd7a349e899752a78734880b33fdcb` (initialisation ChatGPT)
- Commit de référence mis à jour : `254136d` (tête de `main` au 2026-11-29 16:53 UTC)
- Mise à jour : 29 novembre 2026, ChatGPT (documentation) puis Claude (resynchronisation)

Le README décrit les modes navigateur et local et leurs moteurs scientifiques. Le dernier commit consulté porte sur la comparaison et la conservation des géométries de départ.

## Depuis le commit de départ (13 commits)
Moteur navigateur xTB sans serveur (pool de Workers, échantillonnage élargi, populations calculées à partir des énergies), interface complète dans le navigateur, superposition des conformères, RMSD vers la forme la plus stable, hessienne avec projection explicite des translations et rotations (`65283bb`), déploiement statique à la racine du site, puis page `web/live.html` (interface complète sans serveur) vers laquelle la racine redirige (`254136d`, README et `web/vercel.json`).

## À vérifier
- Tests de `tests/` (dont `test_reference_benchmark.py`) sur `254136d` : non exécutés.
- Alignement entre le moteur navigateur et le moteur natif (le README annonce une mesure) et mise à jour de `docs/BENCHMARK.md` (voir AUDIT AT-01).

## Coordination
Aucun nouveau développement n'est attribué par cette initialisation. Les agents choisissent leur rôle mission par mission avec William.
