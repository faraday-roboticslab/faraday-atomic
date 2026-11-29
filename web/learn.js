/* Learning layer: Learn centre, interface tour, contextual help, workflow strip, richer History.
   Pure UI: reads the same state and API as app.js, never changes a calculation. Bilingual (EN/FR). */
(function () {
  const T = (en, fr) => (S.lang === "fr" ? fr : en);
  const B = (o) => (S.lang === "fr" ? o.fr : o.en);

  /* ---------------------------------------------------------------- content */
  const GLOSSARY = [
    { en: ["Conformer", "The same molecule in a different 3D shape, obtained by rotating around single bonds. Atomic searches many shapes and keeps the distinct ones."],
      fr: ["Conformère", "La même molécule dans une autre forme 3D, obtenue en tournant autour de liaisons simples. Atomic explore beaucoup de formes et garde les distinctes."] },
    { en: ["Relative energy (ΔE)", "Energy of a form minus the energy of the most stable form found for the same molecule. 0 means the reference form. Energies of different molecules are never compared."],
      fr: ["Énergie relative (ΔE)", "Énergie d'une forme moins celle de la forme la plus stable trouvée pour la même molécule. 0 désigne la forme de référence. Les énergies de molécules différentes ne sont jamais comparées."] },
    { en: ["kcal/mol and kJ/mol", "Two units for the same thing: 1 kcal/mol = 4.184 kJ/mol. Chemists often read gaps under about 1 kcal/mol as 'practically as likely'. Switch units in the chart card."],
      fr: ["kcal/mol et kJ/mol", "Deux unités pour la même grandeur : 1 kcal/mol = 4,184 kJ/mol. En chimie, un écart sous environ 1 kcal/mol se lit comme « presque aussi probable ». Changez d'unité dans la carte du graphique."] },
    { en: ["Boltzmann weight", "Share of molecules expected in each form at 298.15 K if only these forms exist and only electronic energies count. Lower energy gives a larger share."],
      fr: ["Poids de Boltzmann", "Part des molécules attendue dans chaque forme à 298,15 K si seules ces formes existent et si seules les énergies électroniques comptent. Énergie plus basse, part plus grande."] },
    { en: ["GFN2-xTB", "A fast semi-empirical quantum method (tight-binding) for molecules. Much faster than DFT, less exact. Gas phase by default. GFN1-xTB is the older sibling, available as a second protocol."],
      fr: ["GFN2-xTB", "Méthode quantique semi-empirique rapide (liaisons fortes) pour les molécules. Bien plus rapide que la DFT, moins exacte. Phase gazeuse par défaut. GFN1-xTB est sa devancière, proposée comme second protocole."] },
    { en: ["Geometry optimisation", "Moving atoms downhill in energy until forces are tiny (here fmax 0.01 eV/Å). Each shape is relaxed before its energy is reported."],
      fr: ["Optimisation de géométrie", "On déplace les atomes vers le bas en énergie jusqu'à ce que les forces soient minuscules (ici fmax 0,01 eV/Å). Chaque forme est relaxée avant que son énergie soit donnée."] },
    { en: ["Duplicate removal", "Two shapes are merged when their heavy atoms overlap within 0.15 Å (RMSD, symmetry-aware) and their energies differ by less than 0.1 kcal/mol."],
      fr: ["Fusion des doublons", "Deux formes sont fusionnées si leurs atomes lourds se superposent à 0,15 Å près (RMSD, symétrie prise en compte) et si leurs énergies diffèrent de moins de 0,1 kcal/mol."] },
    { en: ["'Most stable form found'", "Never 'global minimum'. The search is finite, so another method or a longer search may reveal other forms."],
      fr: ["« Forme la plus stable trouvée »", "Jamais « minimum global ». La recherche est finie : une autre méthode ou une recherche plus longue peut révéler d'autres formes."] },
    { en: ["Vibrations and IR-like spectrum", "Computed from a finite-difference Hessian. Frequencies are real xTB results; intensities are relative and qualitative, so read the peak positions first."],
      fr: ["Vibrations et spectre type IR", "Calculés par un Hessien en différences finies. Les fréquences sont de vrais résultats xTB ; les intensités sont relatives et qualitatives, lisez d'abord la position des pics."] },
    { en: ["Charge and multiplicity", "Total charge and spin state. Ions need them: add charge=1 or mult=2 in an XYZ comment line, or use a charged SMILES."],
      fr: ["Charge et multiplicité", "Charge totale et état de spin. Les ions en ont besoin : ajoutez charge=1 ou mult=2 dans la ligne de commentaire d'un XYZ, ou utilisez un SMILES chargé."] },
  ];

  GLOSSARY.push(
    { en: ["DFT//xTB", "Fast xTB finds and relaxes the shapes, then DFT (a more accurate and much slower method) re-computes each energy at those fixed geometries. Atomic then shows whether the ranking of the forms changes. The geometries themselves stay as xTB left them; to move the atoms at the DFT level use the DFT optimisation below."],
      fr: ["DFT//xTB", "xTB, rapide, trouve et relaxe les formes, puis la DFT (plus précise et bien plus lente) recalcule chaque énergie sur ces géométries figées. Atomic montre alors si le classement des formes change. Les géométries restent celles d'xTB ; pour bouger les atomes au niveau DFT, utilisez l'optimisation DFT ci-dessous."] },
    { en: ["DFT geometry optimisation", "A real DFT relaxation: every atom moves until the DFT forces vanish, so the geometry itself becomes DFT quality. Much slower than a single point, which is why Atomic limits it to small molecules. The panel shows how much energy the relaxation gained and how far the atoms moved from the xTB geometry."],
      fr: ["Optimisation de géométrie DFT", "Une vraie relaxation DFT : chaque atome bouge jusqu'à annuler les forces DFT, donc la géométrie elle-même devient de qualité DFT. Bien plus lente qu'un point simple, d'où la limite aux petites molécules. Le panneau montre l'énergie gagnée par la relaxation et la distance parcourue depuis la géométrie xTB."] },
    { en: ["ANI-2x (machine-learned potential)", "A neural network trained on wB97X/6-31G(d) calculations. It gives energies and forces about as fast as xTB but closer to DFT, for H, C, N, O, F, S, Cl. Being an ensemble of eight networks, it also reports how much they disagree: a wide spread means the molecule is outside its training data, so trust that number less."],
      fr: ["ANI-2x (potentiel par apprentissage)", "Un réseau de neurones entraîné sur des calculs wB97X/6-31G(d). Il donne énergies et forces presque aussi vite qu'xTB mais plus près de la DFT, pour H, C, N, O, F, S, Cl. Étant un ensemble de huit réseaux, il indique aussi leur désaccord : une large dispersion signifie que la molécule sort de ses données d'entraînement, donc fiez-vous moins à ce chiffre."] },
    { en: ["pKa", "How readily the molecule gives up a proton (acid) or takes one on (base), in water. Atomic computes the energy cost with xTB in implicit water, then converts it into a pKa with a line fitted on reference molecules whose pKa is known. The error printed next to each value is the real error of that fit, measured by leaving each reference out in turn."],
      fr: ["pKa", "La facilité avec laquelle la molécule cède un proton (acide) ou en capte un (base), dans l'eau. Atomic calcule le coût énergétique avec xTB en eau implicite, puis le convertit en pKa par une droite ajustée sur des molécules de référence au pKa connu. L'erreur imprimée à côté de chaque valeur est l'erreur réelle de cet ajustement, mesurée en retirant chaque référence à tour de rôle."] },
    { en: ["Docking (AutoDock Vina)", "Places the molecule inside a pocket of a protein and scores the poses found. The score ranks poses, it is not a binding free energy. The bundled example is a kinase whose real ligand position is known, so the distance (RMSD) to that real pose is shown: under 2 Angstrom is the usual success criterion."],
      fr: ["Docking (AutoDock Vina)", "Place la molécule dans une poche d'une protéine et note les poses trouvées. Le score classe les poses, ce n'est pas une énergie libre de liaison. L'exemple intégré est une kinase dont la position réelle du ligand est connue : la distance (RMSD) à cette vraie pose est donc affichée, et moins de 2 angströms est le critère de réussite habituel."] },
    { en: ["CREST", "Grimme group's conformer search driver for xTB (metadynamics plus genetic crossing). Deeper than the built-in search on flexible molecules. Optional: it must be installed on the server; Atomic never fakes it."],
      fr: ["CREST", "Le pilote de recherche de conformères du groupe Grimme pour xTB (métadynamique et croisement génétique). Plus profond que la recherche intégrée sur les molécules souples. Optionnel : il doit être installé sur le serveur ; Atomic ne le simule jamais."] },
    { en: ["Implicit solvent (ALPB)", "A continuum model of a solvent such as water. It changes energies and can reorder the forms. Chosen in Edit & replay; every solvent run is a new versioned result."],
      fr: ["Solvant implicite (ALPB)", "Un modèle continu d'un solvant comme l'eau. Il change les énergies et peut réordonner les formes. Se choisit dans Éditer et rejouer ; chaque calcul en solvant est un nouveau résultat versionné."] },
    { en: ["ORCA and Gaussian", "ORCA is licensed software you install yourself (set ORCA_PATH); Atomic then drives it. Gaussian is not integrated (commercial licence). PySCF, an open-source DFT code, is built in."],
      fr: ["ORCA et Gaussian", "ORCA est un logiciel sous licence que vous installez vous-même (variable ORCA_PATH) ; Atomic le pilote ensuite. Gaussian n'est pas intégré (licence commerciale). PySCF, un code DFT libre, est intégré."] });

  GLOSSARY.push(
    { en: ["Free energy (G)", "Energy plus zero-point motion, heat and entropy at 298 K. Flexible forms can swap places when you rank by G instead of by energy. Computed from xTB frequencies (quasi-RRHO)."],
      fr: ["Énergie libre (G)", "L'énergie plus le mouvement de point zéro, la chaleur et l'entropie à 298 K. Les formes souples peuvent changer de place quand on classe par G plutôt que par énergie. Calculée à partir des fréquences xTB (quasi-RRHO)."] },
    { en: ["Torsion scan", "Turns one bond step by step and relaxes the rest. The curve shows the barrier between forms."],
      fr: ["Scan de torsion", "Fait tourner une liaison pas à pas et relaxe le reste. La courbe montre la barrière entre formes."] },
    { en: ["Fukui sites", "Where the molecule gives or takes electrons most easily, from the change of atomic charges. Qualitative."],
      fr: ["Sites de Fukui", "Où la molécule donne ou prend le plus facilement des électrons, d'après la variation des charges atomiques. Qualitatif."] },
    { en: ["Engines panel", "Shows which engines are connected (xTB, CREST, PySCF and geomeTRIC, ANI-2x, Vina, ORCA) and installs the free ones in one click. A red dot on CREST means it is not connected; Atomic never fakes it."],
      fr: ["Panneau Moteurs", "Montre quels moteurs sont connectés (xTB, CREST, PySCF, ORCA). Un point rouge sur CREST signifie non connecté ; Atomic ne le simule jamais."] });

  const EXERCISES = [
    { en: ["Two shapes, one gap", "Open propane-1,3-diol. Click form #1, add form #3 with ⊕, press Superpose, then read the energy gap under the chart.", "Which atoms move the most between the two shapes?"],
      fr: ["Deux formes, un écart", "Ouvrez propane-1,3-diol. Cliquez la forme n°1, ajoutez la n°3 avec ⊕, appuyez sur Superposer, puis lisez l'écart d'énergie sous le graphique.", "Quels atomes bougent le plus entre les deux formes ?"],
      mol: "propane-1,3-diol" },
    { en: ["Stiff or floppy?", "Compare the 'Forms' column of the batch table. A rigid molecule has few forms, a flexible one has many.", "Which molecule is the most flexible, and which bond rotations explain it?"],
      fr: ["Rigide ou souple ?", "Comparez la colonne « Formes » du tableau. Une molécule rigide a peu de formes, une souple en a beaucoup.", "Quelle molécule est la plus souple, et quelles rotations de liaison l'expliquent ?"],
      mol: "n-pentane" },
    { en: ["Read a vibration", "Open 1,2-dimethoxyethane, go to the Vibrations tab and click a mode to animate it.", "Which mode is a C–H stretch, which one bends the backbone?"],
      fr: ["Lire une vibration", "Ouvrez 1,2-dimethoxyethane, allez dans l'onglet Vibrations et cliquez un mode pour l'animer.", "Quel mode est une élongation C–H, lequel plie le squelette ?"],
      mol: "1,2-dimethoxyethane", tab: "vib" },
    { en: ["Does DFT agree with xTB?", "Open propane-1,3-diol, then switch the result version above the ranking to DFT//xTB. Compare the order of the forms and read the rank correlation in the answer.", "Which form moves most, and by how many kcal/mol does DFT differ from xTB?"],
      fr: ["La DFT est-elle d'accord avec xTB ?", "Ouvrez propane-1,3-diol, puis changez la version du résultat au-dessus du classement pour DFT//xTB. Comparez l'ordre des formes et lisez la corrélation de rang dans la réponse.", "Quelle forme bouge le plus, et de combien de kcal/mol la DFT diffère-t-elle d'xTB ?"],
      mol: "propane-1,3-diol", dft: true },
    { en: ["Why is a row blocked?", "Click the blocked rows. Atomic never fakes a result: it states the reason (invalid SMILES, element outside the supported set).", "Which element is unsupported in NaCl, and why does a clean refusal beat a wrong number?"],
      fr: ["Pourquoi une ligne est bloquée ?", "Cliquez les lignes bloquées. Atomic ne simule jamais un résultat : il donne la raison (SMILES invalide, élément hors du jeu supporté).", "Quel élément n'est pas supporté dans NaCl, et pourquoi un refus net vaut mieux qu'un chiffre faux ?"],
      mol: "sodium-chloride" },
  ];

  const HELP = {
    chart: { en: ["Energy of each form", "Each stick is one shape. Its height is the energy above the most stable form found (ΔE). The filled dot is your selection. Click a dot to open that shape in 3D."],
             fr: ["Énergie de chaque forme", "Chaque bâton est une forme. Sa hauteur est l'énergie au-dessus de la forme la plus stable trouvée (ΔE). Le point plein est votre sélection. Cliquez un point pour ouvrir cette forme en 3D."] },
    rank: { en: ["Forms found", "The shapes of the selected molecule, most stable first. Click a row to display it. Press ⊕ to add it to the superposition, then use the Superpose tool in the viewer."],
            fr: ["Formes trouvées", "Les formes de la molécule sélectionnée, la plus stable d'abord. Cliquez une ligne pour l'afficher. Appuyez sur ⊕ pour l'ajouter à la superposition, puis utilisez l'outil Superposer du viewer."] },
    table: { en: ["Batch table", "One row per molecule. Click a row to open it. Filters count rows by status. A blocked row always carries its reason, and you can resume it after fixing the input."],
             fr: ["Tableau du lot", "Une ligne par molécule. Cliquez une ligne pour l'ouvrir. Les filtres comptent les lignes par statut. Une ligne bloquée porte toujours sa raison, et on peut la reprendre après correction."] },
    props: { en: ["Properties", "Details shows energies and geometry. Vibrations, Orbitals and Spectrum are enabled only when the run holds real data for them: nothing is drawn from thin air."],
             fr: ["Propriétés", "Détails montre énergies et géométrie. Vibrations, Orbitales et Spectre ne sont activés que si le calcul contient de vraies données : rien n'est dessiné de toutes pièces."] },
    out: { en: ["Method, export, share", "Method & files shows the exact protocol, raw files and a versioned replay. Export gives CSV, JSON, XYZ or a reproducible folder. Share creates a read-only exercise link."],
           fr: ["Méthode, export, partage", "Méthode et fichiers montre le protocole exact, les fichiers bruts et un rejeu versionné. Exporter donne CSV, JSON, XYZ ou un dossier reproductible. Partager crée un lien d'exercice en lecture seule."] },
  };

  const TOUR = [
    { sel: "#btn-import", en: ["Import a structure", "Paste or upload SMILES, SDF, MOL or XYZ, one molecule or up to 50. Drag a file anywhere on the page. Files are parsed, never executed."],
      fr: ["Importer une structure", "Collez ou chargez du SMILES, SDF, MOL ou XYZ, une molécule ou jusqu'à 50. Glissez un fichier n'importe où sur la page. Les fichiers sont lus, jamais exécutés."] },
    { sel: "#btn-draw", en: ["Draw or edit", "Opens the molecule editor: place atoms, draw single, double and triple bonds, stamp rings, add charges. It shows the formula and SMILES live. Use Edit structure on a result to reopen that molecule."],
      fr: ["Dessiner ou éditer", "Ouvre l'éditeur de molécule : poser des atomes, tracer des liaisons simples, doubles et triples, poser des cycles, ajouter des charges. Formule et SMILES s'affichent en direct. Utilisez Éditer sur un résultat pour rouvrir cette molécule."] },
    { sel: "#btn-example", en: ["Examples", "Ready-made inputs to see the tool work in seconds. In this demo they replay real xTB results."],
      fr: ["Exemples", "Des entrées prêtes à l'emploi pour voir l'outil travailler en quelques secondes. Dans cette démo, elles rejouent de vrais résultats xTB."] },
    { sel: "#ask", en: ["Ask a question", "Type what you want to know. A closed list of workflows answers it (today: shapes and relative stability). Out-of-scope questions such as pKa or docking get an honest 'not supported', never an invented number."],
      fr: ["Poser une question", "Écrivez ce que vous voulez savoir. Une liste fermée de workflows y répond (aujourd'hui : formes et stabilité relative). Une question hors périmètre, comme le pKa ou le docking, reçoit un « non supporté » franc, jamais un chiffre inventé."] },
    { sel: "#viewer-wrap", en: ["3D workshop", "Drag to rotate, scroll to zoom. The model always shows the form selected in the ranking."],
      fr: ["Atelier 3D", "Glissez pour tourner, molette pour zoomer. Le modèle montre toujours la forme sélectionnée dans le classement."] },
    { sel: "#vtools", en: ["Viewer tools", "H toggles hydrogens. Style switches ball-and-stick or sticks. Measure gives distance, angle and dihedral from 2 to 4 clicked atoms. Superpose overlays the ticked forms. 2D shows a flat drawing. Reset recentres."],
      fr: ["Outils du viewer", "H affiche ou masque les hydrogènes. Style alterne boules et bâtons ou bâtons. Mesurer donne distance, angle et dièdre à partir de 2 à 4 atomes cliqués. Superposer recouvre les formes cochées. 2D montre un dessin à plat. Réinitialiser recentre."] },
    { sel: "#table-wrap", en: ["Batch table", "All molecules of the batch with status, number of forms and the gap to the next form. Click a row to open it."],
      fr: ["Tableau du lot", "Toutes les molécules du lot avec statut, nombre de formes et écart avec la forme suivante. Cliquez une ligne pour l'ouvrir."] },
    { sel: "#answer", en: ["The answer", "A plain-language answer built only from the engine's numbers. Any explanation holding a number the engine did not produce is rejected."],
      fr: ["La réponse", "Une réponse en langage clair construite uniquement à partir des chiffres du moteur. Toute explication contenant un chiffre que le moteur n'a pas produit est rejetée."] },
    { sel: "#chart-card", en: ["Energy chart", "Each stick is a shape, its height the energy above the most stable form. Click to select. Units switch at the top right."],
      fr: ["Graphique d'énergie", "Chaque bâton est une forme, sa hauteur l'énergie au-dessus de la plus stable. Cliquez pour sélectionner. Les unités changent en haut à droite."] },
    { sel: "#rank-card", en: ["Ranking", "Shapes sorted by energy, with a bar for the gap and the Boltzmann share. ⊕ adds a form to the superposition."],
      fr: ["Classement", "Les formes triées par énergie, avec une barre pour l'écart et la part de Boltzmann. ⊕ ajoute une forme à la superposition."] },
    { sel: "#props-card", en: ["Properties tabs", "Details, Vibrations (click a mode to animate it in 3D), Orbitals and Spectrum, only when real data exist."],
      fr: ["Onglets de propriétés", "Détails, Vibrations (cliquez un mode pour l'animer en 3D), Orbitales et Spectre, seulement quand de vraies données existent."] },
    { sel: "#out-card", en: ["Edit, DFT, method, export, share", "Edit structure reopens the molecule in the editor. Refine (DFT) re-ranks the forms with DFT single points. Method & files shows the exact protocol and raw files, with a replay that can change engine (CREST) or solvent. Export and Share are here too."],
      fr: ["Éditer, DFT, méthode, export, partage", "Éditer rouvre la molécule dans l'éditeur. Affiner (DFT) reclasse les formes par des points simples DFT. Méthode et fichiers montre le protocole exact et les fichiers bruts, avec un rejeu qui peut changer de moteur (CREST) ou de solvant. Export et partage sont ici aussi."] },
    { sel: "#vbar", en: ["Result versions", "Every calculation on a molecule is kept. Switch between the xTB search and its DFT refinement to see how the ranking changes."],
      fr: ["Versions du résultat", "Chaque calcul sur une molécule est conservé. Basculez entre la recherche xTB et son affinage DFT pour voir comment le classement change."] },
    { sel: "#btn-history", en: ["History and protocols", "Past batches, every protocol version (a method change never overwrites an old result) and the project compute budget."],
      fr: ["Historique et protocoles", "Les lots passés, chaque version de protocole (changer de méthode n'écrase jamais un ancien résultat) et le budget de calcul du projet."] },
    { sel: "#btn-lang", en: ["Language", "Switch the whole interface and the answers between English and French."],
      fr: ["Langue", "Basculez toute l'interface et les réponses entre l'anglais et le français."] },
  ];

  /* ---------------------------------------------------------------- small helpers */
  const el = (html) => { const d = document.createElement("div"); d.innerHTML = html.trim(); return d.firstChild; };
  const closeModal = () => { $("#modal").hidden = true; };
  function openModal(html, wide) {
    const m = $("#modal"), c = $("#modal-card"); m.hidden = false;
    c.style.width = wide ? "min(900px,100%)" : ""; c.innerHTML = html;
    m.onclick = e => { if (e.target === m) closeModal(); };
    return c;
  }
  const selectMolecule = (name) => { const tr = $$("#mol-table tr.mrow").find(t => t.textContent.includes(name)); if (tr) tr.click(); return !!tr; };
  async function ensureDemo(example) { if (!S.batch) await ask({ example }); }

  /* ---------------------------------------------------------------- Learn centre */
  let learnTab = "start";
  const TABS = [["start", "Start here", "Démarrer"], ["screen", "Read the screen", "Lire l'écran"], ["concepts", "Concepts", "Concepts"], ["exercises", "Exercises", "Exercices"], ["fit", "Where Atomic fits", "Positionnement"], ["trust", "What to trust", "Ce qu'il faut croire"]];

  function learnBody() {
    if (learnTab === "start") {
      const steps = [
        [T("Load a molecule", "Charger une molécule"), T("Paste a SMILES or drop an SDF, MOL or XYZ file. Or start from an example.", "Collez un SMILES ou déposez un fichier SDF, MOL ou XYZ. Ou partez d'un exemple."), T("Open the example batch", "Ouvrir le lot d'exemple"), "batch"],
        [T("Ask a question", "Poser une question"), T("Try: “What shapes can this molecule take, and which are the most stable?”. The question picks a workflow, and the calculation runs for real with xTB.", "Essayez : « Quelles formes cette molécule peut-elle prendre, et lesquelles sont les plus stables ? ». La question choisit un workflow et le calcul tourne pour de bon avec xTB."), T("Use this question", "Utiliser cette question"), "ask"],
        [T("Explore in 3D", "Explorer en 3D"), T("Click a form in the ranking or the chart. Tick two forms with ⊕, press Superpose, then read the energy gap. Measure distances, angles and dihedrals.", "Cliquez une forme dans le classement ou le graphique. Cochez deux formes avec ⊕, appuyez sur Superposer, puis lisez l'écart d'énergie. Mesurez distances, angles et dièdres."), T("Show me the tools", "Me montrer les outils"), "tools"],
        [T("Check the method", "Vérifier la méthode"), T("Open Method & files to see the exact protocol, raw files and versions. Export CSV, JSON, XYZ or a folder anyone can replay.", "Ouvrez Méthode et fichiers pour voir le protocole exact, les fichiers bruts et les versions. Exportez CSV, JSON, XYZ ou un dossier que n'importe qui peut rejouer."), T("Open Method & files", "Ouvrir Méthode et fichiers"), "method"],
      ];
      return `<div class="l-steps">${steps.map((s, i) => `<div class="l-step"><span class="l-n">${i + 1}</span><div><b>${s[0]}</b><p>${s[1]}</p><button class="btn small" data-go="${s[3]}">${s[2]}</button></div></div>`).join("")}</div>
      <div class="l-foot"><button class="btn primary" data-go="tour">${T("Start the interface tour", "Lancer la visite de l'interface")}</button> <button class="btn" data-go="guided">${T("Play the hands-on tutorial", "Lancer le tutoriel pratique")}</button></div>`;
    }
    if (learnTab === "screen") {
      return `<p class="note">${T("Click an item to see where it lives and what it does.", "Cliquez un élément pour voir où il se trouve et ce qu'il fait.")}</p>
      <div class="l-map">${TOUR.map((s, i) => `<button class="l-chip" data-tour="${i}"><b>${i + 1}</b> ${B({ en: s.en[0], fr: s.fr[0] })}</button>`).join("")}</div>
      <div class="l-foot"><button class="btn primary" data-go="tour">${T("Walk through everything", "Tout parcourir pas à pas")}</button></div>`;
    }
    if (learnTab === "concepts") {
      return `<div class="l-gloss">${GLOSSARY.map(g => { const x = B(g); return `<div class="l-term"><b>${x[0]}</b><p>${x[1]}</p></div>`; }).join("")}</div>`;
    }
    if (learnTab === "exercises") {
      return `<p class="note">${T("Each exercise opens the right molecule for you. Think first, then check in the tool.", "Chaque exercice ouvre la bonne molécule pour vous. Réfléchissez d'abord, vérifiez ensuite dans l'outil.")}</p>
      ${EXERCISES.map((e, i) => { const x = B(e); return `<div class="l-ex"><b>${i + 1}. ${x[0]}</b><p>${x[1]}</p><p class="l-q">${T("Question", "Question")} : ${x[2]}</p><button class="btn small" data-ex="${i}">${T("Open the molecule", "Ouvrir la molécule")}</button></div>`; }).join("")}`;
    }
    if (learnTab === "fit") {
      const Y = "✅", N = "❌", P = "🟡";
      // Columns: Atomic | Rowan | WebMO | Avogadro 2 | CREST+xTB alone | ORCA / Gaussian
      const rows = [
        [T("Runs in the browser", "Fonctionne dans le navigateur"), Y, Y, Y, N, N, N],
        [T("Free, no quota on calculations", "Gratuit, sans quota de calculs"), Y, P, P, Y, Y, N],
        [T("Your molecules stay on your machine", "Vos molécules restent chez vous"), Y, N, Y, Y, Y, Y],
        [T("Draw / edit a molecule", "Dessiner / éditer une molécule"), Y, Y, Y, Y, N, N],
        [T("Conformer search (xTB)", "Recherche de conformères (xTB)"), Y, Y, P, P, Y, P],
        [T("CREST metadynamics", "Métadynamique CREST"), Y, Y, N, N, Y, N],
        [T("Implicit solvent", "Solvant implicite"), Y, Y, Y, N, Y, Y],
        [T("DFT energies", "Énergies DFT"), Y, Y, Y, P, N, Y],
        [T("DFT geometry optimisation", "Optimisation de géométrie DFT"), Y, Y, Y, P, N, Y],
        [T("Runs ORCA / Gaussian itself", "Lance ORCA / Gaussian lui-même"), P, N, Y, N, N, Y],
        [T("Machine-learned potential", "Potentiel par apprentissage"), Y + " ANI", Y, N, P, N, N],
        [T("Tautomer enumeration", "Énumération de tautomères"), Y, Y, N, N, N, N],
        [T("Bond dissociation energy (BDE)", "Énergie de dissociation (BDE)"), Y, Y, N, N, N, P],
        [T("Redox potentials", "Potentiels redox"), Y, Y, N, N, N, P],
        [T("Periodic systems (crystals)", "Systèmes périodiques (cristaux)"), Y, Y, P, N, N, P],
        [T("Transition metals", "Métaux de transition"), Y, Y, Y, Y, Y, Y],
        [T("High-throughput screening", "Criblage haut débit"), Y, Y, N, N, N, N],
        [T("Psi4 backend", "Backend Psi4"), Y, Y, Y, N, N, N],
        [T("pKa prediction", "Prédiction de pKa"), Y, Y, N, N, N, N],
        [T("Species vs pH curve", "Courbe des espèces selon le pH"), Y, Y, N, N, N, N],
        [T("Protein docking", "Docking sur protéine"), Y + " Vina", Y, N, N, N, N],
        [T("Free energy G (quasi-RRHO)", "Énergie libre G (quasi-RRHO)"), Y, P, Y, N, P, Y],
        [T("Relaxed torsion scan", "Scan de torsion relaxé"), Y, P, Y, N, N, Y],
        [T("Charges and Fukui sites", "Charges et sites de Fukui"), Y, P, P, P, N, Y],
        [T("Vertical ionisation potential", "Potentiel d'ionisation vertical"), Y, P, Y, N, N, Y],
        [T("Vibrations and IR", "Vibrations et IR"), Y, Y, Y, P, Y, Y],
        [T("Orbital surfaces in 3D", "Surfaces d'orbitales en 3D"), P + " HOMO/LUMO", P, Y, Y, N, P],
        [T("Size limit", "Limite de taille"), P + " " + T("configurable", "configurable"), Y, Y, Y, Y, Y],
        [T("MM-GBSA rescoring", "Renotation MM-GBSA"), Y, P, N, N, N, N],
        [T("Free energy perturbation (FEP)", "Perturbation d'énergie libre (FEP)"), Y, Y, N, N, N, N],
        [T("Binding affinity (ABFE / RBFE)", "Affinité de liaison (ABFE / RBFE)"), Y, Y, N, N, N, N],
        [T("ADME-Tox, solubility, alerts", "ADME-Tox, solubilité, alertes"), Y, Y, N, N, N, N],
        [T("Protein folding", "Repliement de protéines"), P, Y, N, N, N, N],
        [T("GPU-accelerated DFT", "DFT accélérée GPU"), P, Y, N, N, N, P],
        [T("Export ORCA / Gaussian / Psi4 inputs", "Export d'inputs ORCA / Gaussian / Psi4"), Y, N, Y, Y, N, N],
        [T("Batches, queue, targeted resume", "Lots, file d'attente, reprise ciblée"), Y, Y, P, N, N, N],
        [T("Question in plain language to calculation", "Question en langage naturel vers calcul"), Y, N, N, N, N, N],
        [T("Versioned protocols and replay bundle", "Protocoles versionnés et dossier de rejeu"), Y, P, P, N, N, N],
        [T("Built-in tutorial and exercises", "Didacticiel et exercices intégrés"), Y, P, P, P, N, N],
        [T("REST API", "API REST"), Y, Y, P, N, N, N],
        [T("Years of validation behind it", "Des années de validation derrière"), N, P, Y, Y, Y, Y],
      ];
      return `<p class="note">${T("Honest positioning. The Atomic column is what was actually tested on this build; the other columns come from those tools' own documentation and from general knowledge, not re-verified calculation by calculation. " + Y + " yes, " + P + " partial, " + N + " no.", "Positionnement honnête. La colonne Atomic est ce qui a été réellement testé sur cette version ; les autres colonnes viennent de la documentation de ces outils et de ma connaissance générale, sans revérification calcul par calcul. " + Y + " oui, " + P + " partiel, " + N + " non.")}</p>
      <div style="overflow-x:auto"><table class="l-cmp"><tr><th></th><th class="us">Atomic</th><th>Rowan</th><th>WebMO</th><th>Avogadro&nbsp;2</th><th>CREST+xTB</th><th>ORCA / Gaussian</th></tr>
      ${rows.map(r => `<tr><td>${r[0]}</td><td class="us">${r[1]}</td><td>${r[2]}</td><td>${r[3]}</td><td>${r[4]}</td><td>${r[5]}</td><td>${r[6]}</td></tr>`).join("")}</table></div>
      <p class="note">${T("The honest summary: Rowan is ahead on breadth of trained models and on running everything on GPUs out of the box; Atomic now covers the same ground with open engines you host yourself. Atomic's own case is that it is free, self-hosted, keeps your structures on your own machine, and puts free energy, torsion scans, reactive sites, pKa, docking and a machine-learned potential one click away with a tutorial next to them. Size limits are environment variables, not hard limits: raise them for your own hardware.", "Le résumé honnête : Rowan garde l'avance sur l'étendue des modèles entraînés et sur le GPU prêt à l'emploi ; Atomic couvre désormais le même terrain avec des moteurs libres que vous hébergez. L'argument d'Atomic, c'est d'être gratuit, auto-hébergé, de garder vos structures chez vous, et de mettre énergie libre, scans de torsion, sites réactifs, pKa, docking et potentiel par apprentissage à un clic, avec le didacticiel à côté. Les limites de taille sont des variables d'environnement, pas des plafonds en dur : relevez-les selon votre machine.")}</p>`;
    }
    return `<div class="l-trust">
      <div class="l-box ok"><b>${T("What is real", "Ce qui est réel")}</b><ul>
        <li>${T("Energies and geometries come from GFN2-xTB (or GFN1-xTB), computed server side.", "Énergies et géométries viennent de GFN2-xTB (ou GFN1-xTB), calculées côté serveur.")}</li>
        <li>${T("Vibrations, spectra and orbitals appear only when a real calculation produced them.", "Vibrations, spectres et orbitales n'apparaissent que si un vrai calcul les a produits.")}</li>
        <li>${T("Every result keeps its protocol version, so you can replay it.", "Chaque résultat garde sa version de protocole, donc vous pouvez le rejouer.")}</li></ul></div>
      <div class="l-box warn"><b>${T("What it is not", "Ce que ce n'est pas")}</b><ul>
        <li>${T("Semi-empirical gas-phase energies: good for ranking shapes, not a replacement for high-level DFT or experiments.", "Énergies semi-empiriques en phase gazeuse : bonnes pour classer des formes, pas un substitut à la DFT de haut niveau ni à l'expérience.")}</li>
        <li>${T("pKa is an empirical model, not a measurement: the error shown next to it is the real error of its calibration, and carbon acids, tautomers and zwitterions are outside it.", "Le pKa est un modèle empirique, pas une mesure : l'erreur affichée à côté est l'erreur réelle de son calibrage, et les acides carbonés, tautomères et zwitterions en sortent.")}</li>
        <li>${T("A docking score ranks poses; it is not a binding free energy. The receptor is held rigid.", "Un score de docking classe des poses ; ce n'est pas une énergie libre de liaison. Le récepteur est maintenu rigide.")}</li>
        <li>${T("ANI-2x only knows H, C, N, O, F, S, Cl, neutral molecules, and says when a molecule is outside its training data.", "ANI-2x ne connaît que H, C, N, O, F, S, Cl, molécules neutres, et signale quand une molécule sort de ses données d'entraînement.")}</li>
        <li>${T("No reaction barriers, solubility or NMR yet: those questions get a clear refusal.", "Pas encore de barrières de réaction, solubilité ni RMN : ces questions reçoivent un refus clair.")}</li>
        <li>${T("This page is a demo that replays precomputed results. Live import needs the server.", "Cette page est une démo qui rejoue des résultats précalculés. L'import en direct demande le serveur.")}</li></ul></div>
      <div class="l-box"><b>${T("Privacy", "Confidentialité")}</b><ul>
        <li>${T("Private projects by key. Imported files are never executed. The optional AI assistant never has a shell and only sees anonymised numbers.", "Projets privés par clé. Les fichiers importés ne sont jamais exécutés. L'assistant IA optionnel n'a jamais de shell et ne voit que des chiffres anonymisés.")}</li></ul></div></div>`;
  }

  function openLearn(tab) {
    if (tab) learnTab = tab;
    const c = openModal(`<div class="l-head"><h3>${T("Learn Atomic", "Apprendre Atomic")}</h3><button class="btn ghost" id="l-close">${T("Close", "Fermer")}</button></div>
      <div class="tabs l-tabs">${TABS.map(t => `<button data-lt="${t[0]}" class="${t[0] === learnTab ? "on" : ""}">${T(t[1], t[2])}</button>`).join("")}</div>
      <div class="l-body">${learnBody()}</div>`, true);
    c.dataset.kind = "learn";
    $("#l-close").onclick = closeModal;
    $$("#modal-card [data-lt]").forEach(b => b.onclick = () => openLearn(b.dataset.lt));
    $$("#modal-card [data-tour]").forEach(b => b.onclick = () => { closeModal(); uiTourStart(+b.dataset.tour); });
    $$("#modal-card [data-ex]").forEach(b => b.onclick = async () => {
      const e = EXERCISES[+b.dataset.ex]; closeModal(); await ensureDemo("batch");
      setTimeout(() => { selectMolecule(e.mol); if (e.tab) { const t = $(`#prop-tabs [data-t="${e.tab}"]`); if (t && !t.disabled) t.click(); } if (e.dft) { const b = $("#vbar [data-r]:not(.on)"); if (b) b.click(); } toast(B({ en: "Exercise: ", fr: "Exercice : " }) + B(e)[0], 3500); }, 350);
    });
    $$("#modal-card [data-go]").forEach(b => b.onclick = async () => {
      const g = b.dataset.go; closeModal();
      if (g === "batch") await ask({ example: "batch" });
      else if (g === "ask") { const q = $("#question"); q.value = T("What shapes can this molecule take, and which are the most stable?", "Quelles formes cette molécule peut-elle prendre, et lesquelles sont les plus stables ?"); q.focus(); }
      else if (g === "tools") { await ensureDemo("batch"); uiTourStart(4); }
      else if (g === "method") { await ensureDemo("batch"); if ($("#btn-method") && !$("#btn-method").hidden) openDrawer("method"); }
      else if (g === "tour") { await ensureDemo("batch"); uiTourStart(0); }
      else if (g === "guided") tourStart();
    });
  }

  /* ---------------------------------------------------------------- interface tour */
  let uiStep = -1;
  function uiTourStart(i) { S.tourStep = -1; uiStep = i || 0; uiTourRender(); }
  function uiTourRender() {
    const card = $("#tour"); $$(".spot").forEach(e => e.classList.remove("spot"));
    if (uiStep < 0) { card.hidden = true; card.classList.remove("ui"); card.style.left = card.style.right = ""; return; }
    let i = uiStep; // skip hidden targets
    while (i < TOUR.length && (!$(TOUR[i].sel) || $(TOUR[i].sel).hidden)) i++;
    if (i >= TOUR.length) { uiStep = -1; card.hidden = true; card.classList.remove("ui"); toast(T("Tour finished. Reopen it anytime from Learn.", "Visite terminée. Rouvrez-la à tout moment depuis Apprendre."), 3500); return; }
    uiStep = i; const s = TOUR[i], x = B(s), tgt = $(s.sel);
    tgt.scrollIntoView({ block: "nearest", behavior: "smooth" }); tgt.classList.add("spot");
    const r = tgt.getBoundingClientRect(); card.classList.add("ui");
    const right = (r.left + r.width / 2) < innerWidth * 0.5; card.style.left = right ? "auto" : "24px"; card.style.right = right ? "24px" : "auto";
    card.hidden = false;
    card.innerHTML = `<h4>${i + 1}/${TOUR.length} · ${x[0]}</h4><p>${x[1]}</p>
      <div class="row"><span class="dots">${TOUR.map((_, k) => `<i class="${k === i ? "on" : ""}"></i>`).join("")}</span>
      <span><button class="btn" id="ut-skip">${T("Close", "Fermer")}</button> <button class="btn" id="ut-prev" ${i === 0 ? "disabled" : ""}>←</button> <button class="btn primary" id="ut-next">${i === TOUR.length - 1 ? T("Done", "Terminer") : T("Next", "Suivant")}</button></span></div>`;
    $("#ut-skip").onclick = () => { uiStep = -1; uiTourRender(); };
    $("#ut-prev").onclick = () => { uiStep = Math.max(0, i - 1); uiTourRender(); };
    $("#ut-next").onclick = () => { uiStep = i + 1; uiTourRender(); };
  }

  /* ---------------------------------------------------------------- contextual help (i buttons) */
  function addInfo() {
    const mk = key => { const b = el(`<button class="info" type="button" data-help="${key}" aria-label="Help">i</button>`); b.onclick = e => { e.stopPropagation(); showPop(b, key); }; return b; };
    const put = (key, fn) => { if (!document.querySelector(`.info[data-help="${key}"]`)) fn(mk(key)); };
    put("chart", b => { const h = $("#chart-card .card-title"); if (h) h.insertBefore(b, h.querySelector(".units")); });
    put("rank", b => { const h = $("#rank-card .card-title"); if (h) h.appendChild(b); });
    put("table", b => { const h = $("#table-wrap .table-head"); if (h) h.insertBefore(b, $("#tsearch")); });
    put("props", b => { const c = $("#props-card"); if (c) { b.classList.add("float"); c.appendChild(b); } });
    put("out", b => { const r = $("#out-card .row"); if (r) r.appendChild(b); });
  }
  function showPop(btn, key) {
    closePop(); const x = B(HELP[key]);
    const p = el(`<div class="pop" id="pop"><b>${x[0]}</b><p>${x[1]}</p><a href="#" id="pop-more">${T("Open the Learn centre", "Ouvrir le centre d'apprentissage")}</a></div>`);
    document.body.appendChild(p);
    const r = btn.getBoundingClientRect(), w = 300;
    p.style.left = Math.max(10, Math.min(innerWidth - w - 10, r.left - w / 2)) + "px";
    p.style.top = Math.min(innerHeight - p.offsetHeight - 10, r.bottom + 8) + "px";
    $("#pop-more").onclick = e => { e.preventDefault(); closePop(); openLearn("concepts"); };
  }
  function closePop() { const p = $("#pop"); if (p) p.remove(); }
  document.addEventListener("click", e => { if (!e.target.closest(".pop,.info")) closePop(); });

  /* ---------------------------------------------------------------- workflow strip */
  function strip() {
    let s = $("#coach");
    if (LS.get("atomic.coach") === "0") { if (s) s.remove(); return; }
    if (!s) { s = el(`<div id="coach" class="coach"></div>`); $("#stage").prepend(s); }
    const has = !!(S.batch && S.run && S.run.result), asked = !!S.batch;
    const st = [[T("Import", "Importer"), asked, "#btn-import", 0], [T("Ask", "Demander"), asked, "#ask", 2], [T("Explore in 3D", "Explorer en 3D"), has, "#viewer-wrap", 3], [T("Verify and export", "Vérifier et exporter"), false, "#out-card", 10]];
    const cur = st.findIndex(x => !x[1]);
    s.innerHTML = `<div class="c-steps">${st.map((x, i) => `<button class="c-step ${x[1] ? "done" : ""} ${i === cur ? "cur" : ""}" data-s="${x[3]}"><span>${x[1] ? "✓" : i + 1}</span>${x[0]}</button>`).join('<i class="c-sep"></i>')}</div>
      <div class="c-act"><button class="btn small" id="c-learn">${T("How it works", "Comment ça marche")}</button><button class="c-x" id="c-x" aria-label="Close" title="${T("Hide", "Masquer")}">×</button></div>`;
    $$("#coach [data-s]").forEach(b => b.onclick = async () => { await ensureDemo("batch"); uiTourStart(+b.dataset.s); });
    $("#c-learn").onclick = () => openLearn("start");
    $("#c-x").onclick = () => { LS.set("atomic.coach", "0"); strip(); };
  }

  /* ---------------------------------------------------------------- History (batches, protocols, project) */
  let hTab = "batches";
  const fdate = t => new Date(t * 1000).toLocaleString(S.lang === "fr" ? "fr-FR" : "en-GB", { dateStyle: "medium", timeStyle: "short" });
  async function openHistoryRich(tab) {
    if (tab) hTab = tab;
    const [bs, pr, pj, lim] = await Promise.all([api("/api/batches"), api("/api/protocols"), api("/api/project"), api("/api/limits")]);
    let body = "";
    if (hTab === "batches") {
      body = bs.length ? bs.map(b => `<div class="entry"><a href="#" data-b="${b.id}"><b>${esc(b.names.join(", "))}${b.n_molecules > 3 ? "…" : ""}</b></a>
        <span class="tag">${b.n_molecules} ${T(b.n_molecules > 1 ? "molecules" : "molecule", b.n_molecules > 1 ? "molécules" : "molécule")}</span> ${b.is_example ? `<span class="tag">${T("example", "exemple")}</span>` : ""}
        <div class="sub">${esc(b.question || "")}</div>
        <div class="sub">${fdate(b.created)} · ${T("done", "terminés")} ${b.counts.done}, ${T("blocked", "bloqués")} ${b.counts.blocked}</div></div>`).join("")
        : `<p class="note">${T("Nothing yet.", "Rien pour l'instant.")}</p>`;
    } else if (hTab === "protocols") {
      body = `<p class="note">${T("A protocol is immutable. Changing the method creates a new version and a new linked run: the old result stays intact.", "Un protocole est immuable. Changer de méthode crée une nouvelle version et un nouveau calcul lié : l'ancien résultat reste intact.")}</p>
        <table class="mini"><tr><th>${T("Protocol", "Protocole")}</th><th>${T("Version", "Version")}</th><th>${T("Method", "Méthode")}</th><th>${T("Window", "Fenêtre")}</th><th>${T("Max forms", "Formes max")}</th><th>${T("Created", "Créé")}</th></tr>
        ${pr.map(p => `<tr><td>${esc(p.name)}</td><td>v${p.version}</td><td>${esc(p.config.method)}</td><td>${p.config.energy_window_kcal_mol} kcal/mol</td><td>${p.config.max_conformers}</td><td>${fdate(p.created)}</td></tr>`).join("")}</table>`;
    } else {
      const u = pj.compute_budget_s.used, l = pj.compute_budget_s.limit, L = lim.limits;
      body = `<div class="entry"><b>${T("Compute budget", "Budget de calcul")}</b><div class="progress"><i style="width:${Math.min(100, 100 * u / l)}%"></i></div>
        <div class="sub">${u} / ${l} s ${T("of worker wall time used by this project", "de temps de calcul utilisé par ce projet")}</div></div>
        <div class="entry"><b>${T("Safety limits", "Limites de sécurité")}</b><table class="mini">
        <tr><td>${T("Molecules per batch", "Molécules par lot")}</td><td>${L.max_molecules_per_batch}</td></tr>
        <tr><td>${T("Atoms per molecule", "Atomes par molécule")}</td><td>${L.max_atoms}</td></tr>
        <tr><td>${T("Forms per molecule", "Formes par molécule")}</td><td>${L.max_conformers}</td></tr>
        <tr><td>${T("Wall time per run", "Temps mural par calcul")}</td><td>${L.run_wall_seconds} s</td></tr>
        <tr><td>${T("Memory per run", "Mémoire par calcul")}</td><td>${L.run_memory_mb} MB</td></tr>
        <tr><td>${T("Attempts per run", "Tentatives par calcul")}</td><td>${L.max_attempts}</td></tr>
        <tr><td>${T("Upload size", "Taille d'import")}</td><td>${Math.round(L.max_upload_bytes / 1e6)} MB</td></tr></table></div>
        <div class="entry"><b>${T("Supported elements", "Éléments supportés")}</b><div class="sub">${lim.supported_elements.join(" · ")}</div></div>
        <p class="note">${T("Private project: your key stays in this browser. Imported files are never executed.", "Projet privé : votre clé reste dans ce navigateur. Les fichiers importés ne sont jamais exécutés.")}</p>`;
    }
    const c = openModal(`<div class="l-head"><h3>${T("History", "Historique")}</h3><button class="btn ghost" id="h-close">${T("Close", "Fermer")}</button></div>
      <div class="tabs l-tabs">${[["batches", "Batches", "Lots"], ["protocols", "Protocols", "Protocoles"], ["project", "Project", "Projet"]].map(t => `<button data-ht="${t[0]}" class="${t[0] === hTab ? "on" : ""}">${T(t[1], t[2])}</button>`).join("")}</div>
      <div class="l-body">${body}</div>`, true);
    c.dataset.kind = "history";
    $("#h-close").onclick = closeModal;
    $$("#modal-card [data-ht]").forEach(b => b.onclick = () => openHistoryRich(b.dataset.ht));
    $$("#modal-card a[data-b]").forEach(a => a.onclick = async e => { e.preventDefault(); closeModal(); S.run = null; S.molId = null; await loadBatch(a.dataset.b, true); drawViewer(); });
  }
  window.openHistory = () => openHistoryRich();

  /* ---------------------------------------------------------------- wiring */
  function labels() {
    const b = $("#btn-learn"); if (b) b.textContent = T("Learn", "Apprendre");
    const h = $("#btn-history"); if (h) h.textContent = T("History", "Historique");
    const t = $("#btn-tour"); if (t) t.textContent = T("Tutorial", "Tutoriel");
    strip(); addInfo();
    const m = $("#modal-card"); if (!$("#modal").hidden && m && m.dataset.kind === "learn") openLearn();
    if (uiStep >= 0) uiTourRender();
  }
  window.addEventListener("DOMContentLoaded", () => {
    const right = $(".right");
    const b = el(`<button id="btn-learn" class="btn ghost learn" title="Learn Atomic">Learn</button>`);
    right.insertBefore(b, $("#btn-history")); b.onclick = () => openLearn("start");
    setTimeout(labels, 60);
    let last = S.lang;
    new MutationObserver(() => { if (S.lang === last) return; last = S.lang; labels(); }).observe(document.documentElement, { attributes: true, attributeFilter: ["lang"] });
    new MutationObserver(() => { clearTimeout(window.__lt); window.__lt = setTimeout(() => { strip(); addInfo(); }, 80); }).observe($("#answer"), { childList: true });
  });
  window.__atomicLearn = { openLearn, uiTourStart };
})();
