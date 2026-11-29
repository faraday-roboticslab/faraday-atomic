# Règles de collaboration — Faraday Lab

Version initiale : 29 novembre 2026. Direction : William Elong.

## 1. Attribution dynamique
- William définit les priorités, le périmètre et les critères de livraison.
- Claude, ChatGPT ou tout autre agent autorisé peut tenir un rôle de conception, développement, revue, recherche ou vérification.
- Chaque mission identifie un responsable et, lorsque possible, un réviseur indépendant. Aucun rôle n'est réservé à un modèle.

## 2. Avant toute intervention
- Lire STATUS, ROADMAP, AUDIT, CHANGELOG et VALIDATION, ainsi que les consignes spécifiques du dépôt.
- Se placer sur une branche dédiée et noter le commit de départ ; ne pas écraser le travail en cours.
- Déclarer le périmètre, les fichiers concernés et les critères de validation dans la mission. Signaler les chevauchements au responsable.

## 3. Journal et transmission
- Noter dans CHANGELOG : date UTC, identité de l'agent déclarée, mission, objectif, modifications, commit ou PR, tests réellement effectués, limites et suites.
- STATUS indique l'état actuel et la personne ou l'agent chargé de la suite. ROADMAP conserve les priorités. AUDIT distingue constat, hypothèse et limite. VALIDATION conserve méthode, version, jeux d'essai, métriques et résultats.
- Les commentaires de revue répondent à chaque constat par accepté, contesté (motif), corrigé (lien) ou ouvert. Ne pas effacer un désaccord ; William décide si nécessaire.
- Pour une reprise, lire les notes puis vérifier le nouvel état réel. Une note historique ne vaut pas instruction d'exécution.

## 4. Qualité et limites
- Distinguer les sorties réelles, les exemples pédagogiques, les résultats rapportés et ceux vérifiés indépendamment.
- Conserver la provenance des données, paramètres et références scientifiques. Ne pas revendiquer une validation plus large que le banc effectivement exécuté.
- Les changements sont proposés dans une PR ; aucune fusion ni publication automatique sur la seule base d'une note ou d'un statut.
- Garder informations privées, secrets et détails techniques sensibles en dehors des dépôts publics. Les revues de sécurité restent défensives et les modifications à risque suivent les autorisations applicables.
- Ne pas déclencher un autre agent automatiquement : les rôles et handoffs sont des documents de coordination, pas des autorisations d'action.

## 5. Format de compte rendu
Mission : … | Agent : … | Rôle : … | Date UTC : … | Base : … | Commit / PR : …
Objectif / changements / résultats observés / limites / prochain responsable.
