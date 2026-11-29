/* EN <-> FR for the interface. English is the source language; French is applied to the DOM text.
   Engine answers come in both languages from the server (answer.fr). */
"use strict";
(function () {
  const X = {
    // header
    "Import structure": "Importer une structure", "Try an example ▾": "Essayer un exemple ▾", "Try an example": "Essayer un exemple",
    "Try a batch": "Essayer un lot", "Ask": "Demander", "History": "Historique", "Tour": "Visite guidée",
    "Ask: What shapes can this molecule take, and which are the most stable?": "Demandez : quelles formes cette molécule peut-elle prendre, et lesquelles sont les plus stables ?",
    "Drop a molecule.": "Déposez une molécule.", "Ask a question.": "Posez une question.", "Explore the answer in 3D.": "Explorez la réponse en 3D.",
    "SMILES, SDF, MOL or XYZ, one molecule or a whole batch. Drag a file anywhere.": "SMILES, SDF, MOL ou XYZ, une molécule ou un lot entier. Glissez un fichier n'importe où.",
    "Example input · computed live with xTB": "Exemple d'entrée · calculé en direct avec xTB",
    "Propane-1,3-diol (flexible, intramolecular H-bond)": "Propane-1,3-diol (flexible, liaison H intramoléculaire)",
    "Batch of 6 inputs (includes an invalid SMILES and a salt)": "Lot de 6 entrées (dont un SMILES invalide et un sel)",
    "Drop the file to import": "Déposez le fichier pour l'importer",
    // tools
    "single point on the xTB geometry (not re-optimised)": "point simple sur la géométrie xTB (non ré-optimisée)",
    "Show HOMO": "Afficher HOMO", "Show LUMO": "Afficher LUMO", "Hide": "Masquer",
    "The energies above come from xTB. Orbital surfaces are computed on request with DFT (PBE0/def2-SVP) at this xTB geometry.": "Les énergies ci-dessus viennent d'xTB. Les surfaces d'orbitales sont calculées à la demande en DFT (PBE0/def2-SVP) sur cette géométrie xTB.",
    "Search engine": "Moteur de recherche", "Built-in (RDKit + xTB)": "Intégré (RDKit + xTB)", "Solvent": "Solvant", "Gas phase": "Phase gazeuse", "Open": "Ouvrir",
    "Style": "Style", "Measure": "Mesurer", "Superpose": "Superposer", "Reset": "Réinitialiser",
    "Show or hide hydrogens": "Afficher ou masquer les hydrogènes", "Ball and stick / sticks": "Boules et bâtons / bâtons",
    "Click 2, 3 or 4 atoms to measure distance, angle, dihedral": "Cliquez 2, 3 ou 4 atomes pour mesurer distance, angle, dièdre",
    "Superpose the ticked forms (⊕ in the list)": "Superposer les formes cochées (⊕ dans la liste)", "Optional 2D drawing": "Dessin 2D facultatif", "Reset the view": "Réinitialiser la vue",
    "Add to superposition": "Ajouter à la superposition",
    "Measure: click 2 atoms (distance), 3 (angle) or 4 (dihedral)": "Mesure : cliquez 2 atomes (distance), 3 (angle) ou 4 (dièdre)",
    // table
    "Cancel queued": "Annuler la file", "Resume blocked": "Reprendre les bloqués", "Filter by name": "Filtrer par nom", "Molecule": "Molécule", "Status": "Statut",
    "Forms": "Formes", "Next form above best": "Forme suivante au-dessus de la meilleure", "Notes": "Remarques", "Cancel": "Annuler", "Resume": "Reprendre",
    "waiting": "en attente", "running": "en cours", "done": "terminé", "blocked": "bloqué", "cancelled": "annulé",
    "All": "Tous", "Waiting": "En attente", "Running": "En cours", "Done": "Terminés", "Blocked": "Bloqués",
    // side
    "Your answer appears here.": "Votre réponse apparaît ici.",
    "Import a structure, or try an example. Atomic picks a protocol, runs xTB and shows what it found.": "Importez une structure ou essayez un exemple. Atomic choisit un protocole, lance xTB et montre ce qu'il a trouvé.",
    "Example input": "Exemple d'entrée", "computed live": "calculé en direct", "Demo data": "Données de démo", "precomputed with GFN2-xTB": "précalculées avec GFN2-xTB", "read-only": "lecture seule",
    "Energy of each form": "Énergie de chaque forme", "Forms found, most stable first": "Formes trouvées, la plus stable d'abord", "Most stable form found": "Forme la plus stable trouvée",
    "form # (most stable first) · ΔE in kcal/mol": "forme n° (la plus stable d'abord) · ΔE en kcal/mol", "form # (most stable first) · ΔE in kJ/mol": "forme n° (la plus stable d'abord) · ΔE en kJ/mol",
    "Details": "Détails", "Vibrations": "Vibrations", "Orbitals": "Orbitales", "Spectrum": "Spectre", "Method & files": "Méthode et fichiers", "Export ▾": "Exporter ▾", "Share": "Partager",
    "Computing…": "Calcul en cours…", "Queued": "En file", "Cancelled": "Annulé", "This input could not be computed": "Cette entrée n'a pas pu être calculée", "Working…": "Travail en cours…",
    "Outside what Atomic can answer yet.": "Hors du périmètre actuel d'Atomic.", "Exercise": "Exercice",
    "Select a molecule in the table to open it.": "Sélectionnez une molécule dans le tableau pour l'ouvrir.",
    "Total energy (xTB)": "Énergie totale (xTB)", "Relative energy": "Énergie relative", "Convergence": "Convergence", "Heavy-atom RMSD to #1": "RMSD atomes lourds vs n°1", "Dipole": "Dipôle", "Boltzmann weight, 298 K": "Poids de Boltzmann, 298 K",
    "Total energies are never compared between different molecules.": "Les énergies totales de molécules différentes ne sont jamais comparées.",
    "HOMO": "HOMO", "LUMO": "LUMO", "HOMO–LUMO gap": "Écart HOMO–LUMO",
    "Orbital energies come from the xTB calculation. Orbital surfaces on the structure are not available in this release, so that view stays off.": "Les énergies d'orbitales viennent du calcul xTB. Les surfaces d'orbitales sur la structure ne sont pas disponibles dans cette version : cette vue reste désactivée.",
    "Harmonic frequencies of form #1 (unscaled). Click a mode to animate it on the structure.": "Fréquences harmoniques de la forme n°1 (non corrigées). Cliquez un mode pour l'animer sur la structure.",
    "Stop animation": "Arrêter l'animation",
    "Computed IR-like spectrum of form #1: harmonic xTB frequencies, relative intensities from dipole derivatives, 25 cm⁻¹ Gaussian broadening, wavenumber in cm⁻¹. Not scaled; not for quantitative comparison with experiment.": "Spectre de type IR calculé pour la forme n°1 : fréquences harmoniques xTB, intensités relatives issues des dérivées du dipôle, élargissement gaussien de 25 cm⁻¹, nombre d'onde en cm⁻¹. Non corrigé ; ne convient pas à une comparaison quantitative avec l'expérience.",
    // drawer
    "Method": "Méthode", "Files": "Fichiers", "Edit & replay": "Modifier et rejouer", "Close": "Fermer", "Units": "Unités", "Engine versions": "Versions du moteur", "Attempts": "Tentatives", "Counts": "Comptages",
    "Raw inputs and outputs of this exact run.": "Entrées et sorties brutes de ce calcul précis.", "Download reproducible bundle (.zip)": "Télécharger le dossier reproductible (.zip)", "download": "télécharger", "input": "entrée", "output": "sortie",
    "Changing the method or parameters creates a new, separate result linked to this one. The original result is never overwritten. Limits of the project apply.": "Changer la méthode ou les paramètres crée un nouveau résultat distinct, lié à celui-ci. Le résultat d'origine n'est jamais écrasé. Les limites du projet s'appliquent.",
    "Max conformers": "Conformères max", "Embedding seed": "Graine de génération", "Opt. force threshold (eV/Å)": "Seuil de force d'optim. (eV/Å)", "Max optimizer steps": "Pas d'optimisation max", "Duplicate RMSD (Å)": "RMSD des doublons (Å)", "Duplicate ΔE (kcal/mol)": "ΔE des doublons (kcal/mol)", "Vibrations of best form": "Vibrations de la meilleure forme",
    "off": "désactivé", "on": "activé", "Replay on this molecule": "Rejouer sur cette molécule", "Replay on the whole batch": "Rejouer sur tout le lot",
    "Every result for this molecule, newest last. Pick two finished results to compare them.": "Tous les résultats de cette molécule, le plus récent en dernier. Choisissez deux résultats terminés pour les comparer.",
    "Protocol": "Protocole", "Created": "Créé", "Linked to": "Lié à", "Compare selected": "Comparer la sélection", "Protocol differences": "Différences de protocole", "identical": "identiques",
    "Forms matched by geometry (heavy-atom RMSD ≤ 0.3 Å)": "Formes appariées par géométrie (RMSD atomes lourds ≤ 0,3 Å)",
    "Gas phase, electronic energies only (no thermal or entropy corrections).": "Phase gaz, énergies électroniques seulement (pas de corrections thermiques ni d'entropie).",
    "Populations are Boltzmann weights at 298.15 K over the unique converged forms found.": "Les populations sont des poids de Boltzmann à 298,15 K sur les formes uniques convergées trouvées.",
    "Relative energies are only meaningful between forms of the same molecule.": "Les énergies relatives n'ont de sens qu'entre formes de la même molécule.",
    "Compared by relative energies within each run; total energies of different methods are not comparable. ΔE in kcal/mol.": "Comparaison par énergies relatives au sein de chaque calcul ; les énergies totales de méthodes différentes ne sont pas comparables. ΔE en kcal/mol.",
    // import modal
    "Use this structure": "Utiliser cette structure", "Paste a structure or choose a file.": "Collez une structure ou choisissez un fichier.",
    "SMILES (one per line, optional name after a space), SDF, MOL or XYZ. One molecule or a batch. Originals are kept as imported; files are parsed as data and never executed.": "SMILES (un par ligne, nom facultatif après un espace), SDF, MOL ou XYZ. Une molécule ou un lot. Les originaux sont conservés tels quels ; les fichiers sont lus comme des données et jamais exécutés.",
    "Also compute vibrations of the most stable form (adds time)": "Calculer aussi les vibrations de la forme la plus stable (plus long)", "Protocol: automatic": "Protocole : automatique",
    "Invalid SMILES (could not be parsed or sanitized).": "SMILES invalide (lecture ou validation impossible).",
    "Cancelled by user (can be resumed).": "Annulé par l'utilisateur (peut être repris).",
    "Batches in this private project": "Lots de ce projet privé", "Nothing yet.": "Rien pour l'instant.",
    "Exports are available to the project owner.": "Les exports sont réservés au propriétaire du projet.",
    "Batch CSV": "Lot en CSV", "Batch JSON": "Lot en JSON", "Batch reproducible folder (.zip)": "Dossier reproductible du lot (.zip)", "Selected form (XYZ)": "Forme sélectionnée (XYZ)", "Selected form (SDF)": "Forme sélectionnée (SDF)", "This molecule, reproducible (.zip)": "Cette molécule, reproductible (.zip)",
    // tour
    "New here?": "Nouveau ici ?", "Not now": "Pas maintenant", "Start the tour": "Lancer la visite", "Skip tour": "Passer la visite", "Next": "Suivant", "Run it for me": "Lancer pour moi", "Done": "Terminé",
    "A 90-second tour: run a real example, pick two forms, superpose them and read the energy gap.": "Une visite de 90 secondes : lancer un exemple, choisir deux formes, les superposer et lire l'écart d'énergie.",
    "1 · Load an example": "1 · Charger un exemple", "Click “Try an example”, then the flexible molecule. Atomic runs a real xTB search in a few seconds.": "Cliquez sur « Essayer un exemple », puis sur la molécule flexible. Atomic lance une vraie recherche xTB en quelques secondes.",
    "2 · Choose two forms": "2 · Choisir deux formes", "Each row is a shape the molecule can take. Click form #1, then press ⊕ on another form to add it.": "Chaque ligne est une forme possible de la molécule. Cliquez la forme n°1, puis ⊕ sur une autre forme pour l'ajouter.",
    "3 · Superpose them": "3 · Les superposer", "Press Superpose: the forms are aligned on the heavy atoms so you can see how they differ.": "Appuyez sur Superposer : les formes sont alignées sur les atomes lourds pour voir en quoi elles diffèrent.",
    "4 · Read the energy gap": "4 · Lire l'écart d'énergie", "The gap between your two forms is shown here, with units. Lower energy means more stable among the forms found.": "L'écart entre vos deux formes s'affiche ici, avec ses unités. Énergie plus basse = plus stable parmi les formes trouvées.",
    "You're set 🎉": "C'est parti 🎉", "You can replay this tour from the “Tour” button at any time.": "Vous pouvez rejouer cette visite à tout moment avec le bouton « Visite guidée ».",
    "Shared read-only view": "Vue partagée en lecture seule",
    "Demo mode: this page replays results precomputed with xTB. Live import and calculation need the server (./start.sh).": "Mode démo : cette page rejoue des résultats précalculés avec xTB. L'import et le calcul en direct demandent le serveur (./start.sh).",
  };
  const R = [
    [/^CREST \(metadynamics\)( · not installed)?$/, (m, x) => "CREST (métadynamique)" + (x ? " · non installé" : "")],
    [/^🔒 Private · (\d+)\/(\d+) s compute$/, "🔒 Privé · $1/$2 s de calcul"],
    [/^Found (\d+) distinct forms of (.+)\. The most stable form found is #1\.$/, "$1 formes distinctes trouvées pour $2. La forme la plus stable trouvée est la n°1."],
    [/^(\d+)% at 298 K(.*)$/, (m, a, b) => `${a} % à 298 K${b.replace("duplicate", "doublon").replace(/ merged/, " fusionné")}`],
    [/^\+(.+) kcal\/mol$/, "+$1 kcal/mol"], [/^Form #(\d+) · (.+?)( · \+(\d+) superposed)?$/, (m, n, me, x, k) => `Forme n°${n} · ${me}${k ? ` · +${k} superposée(s)` : ""}`],
    [/^Selected #(\d+): the most stable form found$/, "Sélection n°$1 : la forme la plus stable trouvée"], [/^Selected #(\d+): (.+) above the most stable form found$/, "Sélection n°$1 : $2 au-dessus de la forme la plus stable trouvée"],
    [/^Gap between #(\d+) and #(\d+): (.+)$/, "Écart entre n°$1 et n°$2 : $3"], [/^Vibration (\d+) cm⁻¹ \(form #1\)$/, "Vibration $1 cm⁻¹ (forme n°1)"],
    [/^(All|Waiting|Running|Done|Blocked) (\d+)$/, (m, a, n) => `${({ All: "Tous", Waiting: "En attente", Running: "En cours", Done: "Terminés", Blocked: "Bloqués" })[a]} ${n}`], [/^(\d+) running · (\d+) waiting · (\d+) done$/, "$1 en cours · $2 en attente · $3 terminées"],
    [/^(\d+) structures? ready ✕$/, "$1 structure(s) prête(s) ✕"], [/^(\d+) rel\. int\.$/, "$1 int. rel."], [/^(\d+)% rel\. int\.$/, "$1 % int. rel."],
    [/^converged · (\d+) steps · max force (.+)$/, "convergé · $1 pas · force max $2"], [/^not converged · (\d+) steps · max force (.+)$/, "non convergé · $1 pas · force max $2"],
    [/^(\d+) separate components \(salt or mixture\)\. Submit one species per entry\.$/, "$1 composants séparés (sel ou mélange). Soumettez une seule espèce par entrée."],
    [/^(\d+) duplicates? merged$/, "$1 doublon(s) fusionné(s)"], [/^Replay (.+) v(\d+) \((.+), (\d+) conformers\)$/, "Rejouer $1 v$2 ($3, $4 conformères)"],
    [/^(\d+) molecules?$/, "$1 molécule(s)"], [/^Conformer search$/, "Recherche de conformères"], [/^Conformer search v(\d+)$/, "Recherche de conformères v$1"],
  ];
  const SKIP = new Set(["SCRIPT", "STYLE", "PRE", "CODE", "TEXTAREA", "INPUT"]);
  const ATTRS = ["placeholder", "title", "aria-label"];
  function tr(str) {
    const k = str.trim(); if (!k) return str;
    if (X[k] !== undefined) return str.replace(k, X[k]);
    for (const [re, rep] of R) if (re.test(k)) return str.replace(k, k.replace(re, rep));
    return str;
  }
  let busy = false;
  function walk(root) {
    const w = document.createTreeWalker(root, NodeFilter.SHOW_TEXT, { acceptNode: n => (n.parentElement && !SKIP.has(n.parentElement.tagName)) ? NodeFilter.FILTER_ACCEPT : NodeFilter.FILTER_REJECT });
    const nodes = []; while (w.nextNode()) nodes.push(w.currentNode);
    nodes.forEach(n => {
      const orig = n.__en !== undefined && n.__tr === n.nodeValue ? n.__en : n.nodeValue;
      if (S.lang === "fr") { const t = tr(orig); if (t !== orig) { n.__en = orig; n.__tr = t; n.nodeValue = t; } else { n.__en = undefined; } }
      else if (n.__en !== undefined && n.__tr === n.nodeValue) { n.nodeValue = n.__en; n.__en = undefined; }
    });
    const els = root.nodeType === 1 ? [root, ...root.querySelectorAll("*")] : [...root.querySelectorAll("*")];
    els.forEach(el => ATTRS.forEach(a => {
      if (!el.hasAttribute(a)) return;
      const key = "data-en-" + a, cur = el.getAttribute(a);
      const orig = el.hasAttribute(key) && el.__trA && el.__trA[a] === cur ? el.getAttribute(key) : cur;
      if (S.lang === "fr") { const t = tr(orig); if (t !== orig) { el.setAttribute(key, orig); el.setAttribute(a, t); (el.__trA = el.__trA || {})[a] = t; } }
      else if (el.hasAttribute(key) && el.__trA && el.__trA[a] === cur) { el.setAttribute(a, el.getAttribute(key)); el.removeAttribute(key); }
    }));
  }
  function apply() { if (busy) return; busy = true; try { walk(document.body); document.documentElement.lang = S.lang; } finally { busy = false; } }
  let raf = 0;
  new MutationObserver(() => { if (busy) return; cancelAnimationFrame(raf); raf = requestAnimationFrame(apply); }).observe(document.body, { childList: true, subtree: true, characterData: true });
  function setLang(l) {
    S.lang = l; LS.set("atomic.lang", l);
    const b = document.getElementById("btn-lang"); if (b) b.textContent = l === "fr" ? "EN" : "FR";
    if (typeof renderAll === "function" && S.batch) { try { renderAll(); } catch (e) { } }
    if (S.run && S.run.result) { try { drawViewer(true); } catch (e) { } }
    apply();
  }
  window.__atomicI18n = { setLang, apply };
  window.addEventListener("DOMContentLoaded", () => {
    const b = document.getElementById("btn-lang");
    if (b) b.onclick = () => setLang(S.lang === "fr" ? "en" : "fr");
    setLang(S.lang);
  });
})();
