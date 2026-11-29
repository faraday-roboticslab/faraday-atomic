/* Release 2 UI: molecule editor (2D sketcher), DFT refinement panel, result-version bar, engine status.
   Client-side only for drawing; every calculation still runs on the server. Bilingual EN/FR. */
(function () {
  const T = (en, fr) => (S.lang === "fr" ? fr : en);
  const el = (html) => { const d = document.createElement("div"); d.innerHTML = html.trim(); return d.firstChild; };
  const DEMO = !!window.ATOMIC_DEMO;

  /* ================================================================ chemistry helpers (client side) */
  const MASS = { H: 1.008, B: 10.81, C: 12.011, N: 14.007, O: 15.999, F: 18.998, Si: 28.085, P: 30.974, S: 32.06, Cl: 35.45, Br: 79.904, I: 126.904 };
  const VAL = { H: [1], B: [3], C: [4], N: [3], O: [2], F: [1], Si: [4], P: [3, 5], S: [2, 4, 6], Cl: [1], Br: [1], I: [1] };
  const ORGANIC = new Set(["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"]);
  const CHG_VAL = { N: { 1: [4], "-1": [2] }, O: { 1: [3], "-1": [1] }, C: { 1: [3], "-1": [3] }, B: { "-1": [4] }, S: { 1: [3, 5], "-1": [1] }, P: { 1: [4] }, Cl: { 1: [2] }, Br: { 1: [2] }, I: { 1: [2] } };
  const valences = a => (a.charge && CHG_VAL[a.el] && CHG_VAL[a.el][a.charge]) || VAL[a.el];

  function model() { return { atoms: [], bonds: [], nid: 1 }; }
  const bondsOf = (m, id) => m.bonds.filter(b => b.a === id || b.b === id);
  const bondSum = (m, id) => bondsOf(m, id).reduce((t, b) => t + b.order, 0);
  function implicitH(m, a) {
    const sum = bondSum(m, a.id), vs = valences(a);
    const v = vs.find(x => x >= sum);
    return v == null ? { h: 0, bad: true } : { h: v - sum, bad: false };
  }
  function formula(m) {
    const c = {}; m.atoms.forEach(a => { c[a.el] = (c[a.el] || 0) + 1; c.H = (c.H || 0) + implicitH(m, a).h; });
    const keys = Object.keys(c).filter(k => c[k] > 0);
    const order = keys.includes("C") ? ["C", "H", ...keys.filter(k => k !== "C" && k !== "H").sort()] : keys.sort();
    const f = order.filter(k => c[k] > 0).map(k => k + (c[k] > 1 ? c[k] : "")).join("");
    const mass = Object.entries(c).reduce((t, [k, n]) => t + (MASS[k] || 0) * n, 0);
    return { f, mass, counts: c };
  }
  function toSmiles(m) {
    if (!m.atoms.length) return "";
    const by = new Map(m.atoms.map(a => [a.id, a])), adj = new Map(m.atoms.map(a => [a.id, []]));
    m.bonds.forEach(b => { adj.get(b.a).push([b.b, b.order]); adj.get(b.b).push([b.a, b.order]); });
    const seen = new Set(), closures = [], tree = new Map(), roots = [];
    const dfs = (id, parent) => {
      seen.add(id); tree.set(id, { kids: [], close: [] });
      for (const [n, o] of adj.get(id)) {
        if (n === parent.id && !parent.used) { parent.used = true; continue; }
        if (!seen.has(n)) { tree.get(id).kids.push([n, o]); dfs(n, { id, used: false }); }
        else if (!closures.some(c => (c.a === n && c.b === id) || (c.a === id && c.b === n))) closures.push({ a: id, b: n, o });
      }
    };
    m.atoms.forEach(a => { if (!seen.has(a.id)) { roots.push(a.id); dfs(a.id, { id: -1, used: true }); } });
    const digit = new Map(); let nextD = 1; const free = [];
    closures.forEach((c, i) => { c.d = null; c.i = i; });
    const sym = a => {
      const { h } = implicitH(m, a);
      if (!a.charge && ORGANIC.has(a.el)) return a.el;
      return "[" + a.el + (h ? (h > 1 ? "H" + h : "H") : "") + (a.charge ? (a.charge > 0 ? "+" : "-") : "") + "]";
    };
    const bsym = o => (o === 2 ? "=" : o === 3 ? "#" : "");
    const emit = id => {
      let s = sym(by.get(id));
      closures.filter(c => c.a === id || c.b === id).forEach(c => {
        if (c.d == null) { c.d = free.length ? free.shift() : nextD++; s += bsym(c.o) + (c.d > 9 ? "%" + c.d : c.d); }
        else { s += (c.d > 9 ? "%" + c.d : c.d); free.push(c.d); free.sort((x, y) => x - y); }
      });
      const kids = tree.get(id).kids;
      kids.forEach(([n, o], i) => { const part = bsym(o) + emit(n); s += i < kids.length - 1 ? "(" + part + ")" : part; });
      return s;
    };
    return roots.map(emit).join(".");
  }
  function toMolblock(m, title) {
    const L = 40, f = x => x.toFixed(4).padStart(10);
    const cx = m.atoms.reduce((t, a) => t + a.x, 0) / (m.atoms.length || 1), cy = m.atoms.reduce((t, a) => t + a.y, 0) / (m.atoms.length || 1);
    const idx = new Map(m.atoms.map((a, i) => [a.id, i + 1]));
    const lines = [title || "atomic-sketch", "  Atomic 2D", "", String(m.atoms.length).padStart(3) + String(m.bonds.length).padStart(3) + "  0  0  0  0  0  0  0  0999 V2000"];
    m.atoms.forEach(a => lines.push(f((a.x - cx) / L * 1.5) + f(-(a.y - cy) / L * 1.5) + f(0) + " " + a.el.padEnd(3) + " 0  0  0  0  0  0  0  0  0  0  0  0"));
    m.bonds.forEach(b => lines.push(String(idx.get(b.a)).padStart(3) + String(idx.get(b.b)).padStart(3) + String(b.order).padStart(3) + "  0"));
    m.atoms.filter(a => a.charge).forEach(a => lines.push("M  CHG  1 " + String(idx.get(a.id)).padStart(3) + " " + String(a.charge).padStart(3)));
    lines.push("M  END");
    return lines.join("\n") + "\n";
  }
  function fromMolblock(txt) {
    const ls = txt.split("\n"), n = +ls[3].slice(0, 3), nb = +ls[3].slice(3, 6), m = model();
    const raw = [];
    for (let i = 0; i < n; i++) { const l = ls[4 + i]; raw.push({ x: +l.slice(0, 10), y: +l.slice(10, 20), el: l.slice(31, 34).trim(), charge: 0 }); }
    ls.forEach(l => { if (l.startsWith("M  CHG")) { const p = l.trim().split(/\s+/).slice(3); for (let k = 0; k + 1 < p.length; k += 2) raw[+p[k] - 1].charge = +p[k + 1]; } });
    const bl = [];
    for (let i = 0; i < nb; i++) { const l = ls[4 + n + i]; bl.push({ a: +l.slice(0, 3) - 1, b: +l.slice(3, 6) - 1, order: Math.min(3, +l.slice(6, 9)) }); }
    const avg = bl.length ? bl.reduce((t, b) => t + Math.hypot(raw[b.a].x - raw[b.b].x, raw[b.a].y - raw[b.b].y), 0) / bl.length : 1.5, k = 40 / avg;
    raw.forEach(r => m.atoms.push({ id: m.nid++, el: r.el, x: r.x * k, y: -r.y * k, charge: r.charge }));
    bl.forEach(b => m.bonds.push({ a: m.atoms[b.a].id, b: m.atoms[b.b].id, order: b.order }));
    // drop explicit hydrogens (they are implicit in the sketch)
    const hs = new Set(m.atoms.filter(a => a.el === "H").map(a => a.id));
    m.atoms = m.atoms.filter(a => !hs.has(a.id)); m.bonds = m.bonds.filter(b => !hs.has(b.a) && !hs.has(b.b));
    return m;
  }

  /* ================================================================ sketcher UI */
  const L = 40; // bond length in px
  let M = model(), tool = "draw", elem = "C", order = 1, ring = 6, hist = [], redo = [], drag = null, hover = null, cv, ctx, W = 640, H = 380;
  const snap = () => { hist.push(JSON.stringify(M)); if (hist.length > 80) hist.shift(); redo = []; };
  const undo = () => { if (hist.length) { redo.push(JSON.stringify(M)); M = JSON.parse(hist.pop()); draw(); info(); } };
  const redoF = () => { if (redo.length) { hist.push(JSON.stringify(M)); M = JSON.parse(redo.pop()); draw(); info(); } };
  const addAtom = (x, y, e) => { const a = { id: M.nid++, el: e || elem, x, y, charge: 0 }; M.atoms.push(a); return a; };
  const atomAt = (x, y) => M.atoms.find(a => Math.hypot(a.x - x, a.y - y) < 14);
  const bondAt = (x, y) => M.bonds.find(b => { const p = M.atoms.find(a => a.id === b.a), q = M.atoms.find(a => a.id === b.b); const dx = q.x - p.x, dy = q.y - p.y, t = Math.max(0, Math.min(1, ((x - p.x) * dx + (y - p.y) * dy) / (dx * dx + dy * dy))); return Math.hypot(p.x + t * dx - x, p.y + t * dy - y) < 7; });
  const link = (a, b, o) => { const ex = M.bonds.find(q => (q.a === a && q.b === b) || (q.a === b && q.b === a)); if (ex) ex.order = o === ex.order ? (ex.order % 3) + 1 : o; else M.bonds.push({ a, b, order: o }); };
  function snapPos(from, x, y) { // angles in 30 degree steps at bond length
    const ang = Math.round(Math.atan2(y - from.y, x - from.x) / (Math.PI / 6)) * (Math.PI / 6);
    return [from.x + L * Math.cos(ang), from.y + L * Math.sin(ang)];
  }
  function placeRing(x, y, at, bd) {
    const n = ring, R = L / (2 * Math.sin(Math.PI / n));
    let cxr = x, cyr = y, a0 = -Math.PI / 2;
    const pos = k => [cxr + R * Math.cos(a0 + 2 * Math.PI * k / n), cyr + R * Math.sin(a0 + 2 * Math.PI * k / n)];
    let ids = new Array(n).fill(null);
    if (at) {
      const nb = bondsOf(M, at.id).map(b => M.atoms.find(a => a.id === (b.a === at.id ? b.b : b.a)));
      let dx = 1, dy = 0; if (nb.length) { dx = -nb.reduce((t, a) => t + (a.x - at.x), 0); dy = -nb.reduce((t, a) => t + (a.y - at.y), 0); const d = Math.hypot(dx, dy) || 1; dx /= d; dy /= d; }
      cxr = at.x + dx * R; cyr = at.y + dy * R; a0 = Math.atan2(at.y - cyr, at.x - cxr); ids[0] = at.id;
    } else if (bd) {
      const p = M.atoms.find(a => a.id === bd.a), q = M.atoms.find(a => a.id === bd.b), mx = (p.x + q.x) / 2, my = (p.y + q.y) / 2;
      let nx = -(q.y - p.y) / L, ny = (q.x - p.x) / L; const gx = M.atoms.reduce((t, a) => t + a.x, 0) / M.atoms.length, gy = M.atoms.reduce((t, a) => t + a.y, 0) / M.atoms.length;
      if ((gx - mx) * nx + (gy - my) * ny > 0) { nx = -nx; ny = -ny; }
      const d = L / (2 * Math.tan(Math.PI / n)); cxr = mx + nx * d; cyr = my + ny * d; a0 = Math.atan2(p.y - cyr, p.x - cxr);
      const k1 = 1, step = 2 * Math.PI / n; const aq = Math.atan2(q.y - cyr, q.x - cxr);
      const dir = Math.sin(aq - a0) > 0 ? 1 : -1; // orientation so that vertex 1 is q
      const pp = k => [cxr + R * Math.cos(a0 + dir * step * k), cyr + R * Math.sin(a0 + dir * step * k)];
      ids[0] = p.id; ids[1] = q.id;
      for (let k = 2; k < n; k++) { const [px, py] = pp(k); ids[k] = addAtom(px, py, "C").id; }
      for (let k = 0; k < n; k++) { const a = ids[k], b = ids[(k + 1) % n]; if (!M.bonds.some(q2 => (q2.a === a && q2.b === b) || (q2.a === b && q2.b === a))) M.bonds.push({ a, b, order: 1 }); }
      return;
    }
    for (let k = 0; k < n; k++) if (ids[k] == null) { const [px, py] = pos(k); ids[k] = addAtom(px, py, "C").id; }
    for (let k = 0; k < n; k++) link(ids[k], ids[(k + 1) % n], 1);
    if (n === 6 && !at) { for (const k of [0, 2, 4]) { const b = M.bonds.find(q => (q.a === ids[k] && q.b === ids[k + 1]) || (q.b === ids[k] && q.a === ids[k + 1])); if (b) b.order = 2; } }
  }
  const pt = e => { const r = cv.getBoundingClientRect(); return [(e.clientX - r.left) * (W / r.width), (e.clientY - r.top) * (H / r.height)]; };
  function draw() {
    ctx.clearRect(0, 0, W, H);
    ctx.fillStyle = "#fbfaff"; ctx.fillRect(0, 0, W, H);
    ctx.strokeStyle = "#eeeaf9"; ctx.lineWidth = 1;
    for (let x = 0; x < W; x += 40) { ctx.beginPath(); ctx.moveTo(x, 0); ctx.lineTo(x, H); ctx.stroke(); }
    for (let y = 0; y < H; y += 40) { ctx.beginPath(); ctx.moveTo(0, y); ctx.lineTo(W, y); ctx.stroke(); }
    const get = id => M.atoms.find(a => a.id === id);
    ctx.lineCap = "round"; ctx.strokeStyle = "#1b1d36"; ctx.lineWidth = 2.2;
    M.bonds.forEach(b => {
      const p = get(b.a), q = get(b.b), dx = q.x - p.x, dy = q.y - p.y, d = Math.hypot(dx, dy) || 1, nx = -dy / d * 3.2, ny = dx / d * 3.2;
      const offs = b.order === 1 ? [0] : b.order === 2 ? [-1, 1] : [-2, 0, 2];
      offs.forEach(o => { ctx.beginPath(); ctx.moveTo(p.x + nx * o * (b.order === 2 ? 0.5 : 0.9), p.y + ny * o * (b.order === 2 ? 0.5 : 0.9)); ctx.lineTo(q.x + nx * o * (b.order === 2 ? 0.5 : 0.9), q.y + ny * o * (b.order === 2 ? 0.5 : 0.9)); ctx.stroke(); });
    });
    if (drag && drag.from) { const f = get(drag.from); ctx.strokeStyle = "#6c4dff88"; ctx.setLineDash([5, 4]); ctx.beginPath(); ctx.moveTo(f.x, f.y); ctx.lineTo(drag.x, drag.y); ctx.stroke(); ctx.setLineDash([]); }
    const COL = { O: "#d1384f", N: "#3b55d9", S: "#b8860b", P: "#d9730d", F: "#2a9d6f", Cl: "#2a9d6f", Br: "#9a4b1f", I: "#7a3fb0", C: "#1b1d36", B: "#c46a8b", Si: "#6b7280" };
    ctx.font = "600 15px Inter, system-ui, sans-serif"; ctx.textAlign = "center"; ctx.textBaseline = "middle";
    M.atoms.forEach(a => {
      const { h, bad } = implicitH(M, a), nb = bondsOf(M, a.id).length, showLabel = a.el !== "C" || a.charge || nb === 0 || bad;
      if (hover === a.id) { ctx.fillStyle = "#6c4dff22"; ctx.beginPath(); ctx.arc(a.x, a.y, 15, 0, 7); ctx.fill(); }
      if (bad) { ctx.fillStyle = "#d1384f33"; ctx.beginPath(); ctx.arc(a.x, a.y, 15, 0, 7); ctx.fill(); }
      if (showLabel) {
        ctx.fillStyle = "#fbfaff"; ctx.beginPath(); ctx.arc(a.x, a.y, 10, 0, 7); ctx.fill();
        ctx.fillStyle = COL[a.el] || "#1b1d36";
        ctx.fillText(a.el + (h ? (h > 1 ? "H" + h : "H") : ""), a.x, a.y);
        if (a.charge) { ctx.font = "700 11px Inter, system-ui"; ctx.fillText(a.charge > 0 ? "+" : "−", a.x + 13, a.y - 9); ctx.font = "600 15px Inter, system-ui, sans-serif"; }
      }
    });
  }
  function info() {
    const box = document.getElementById("sk-info"); if (!box) return;
    const f = formula(M), smi = toSmiles(M), bad = M.atoms.filter(a => implicitH(M, a).bad).length;
    box.innerHTML = M.atoms.length ? `<div><b>${T("Formula", "Formule")}</b> ${f.f || "–"} <span class="tag">${f.mass.toFixed(2)} g/mol</span></div>
      <div><b>SMILES</b> <code id="sk-smi">${smi || "–"}</code></div>
      ${bad ? `<div class="issue error">${T("Too many bonds on " + bad + " atom(s) (shown in red).", bad + " atome(s) avec trop de liaisons (en rouge).")}</div>` : ""}
      <div class="note">${T("Hydrogens are implicit. Charges: use the + / − tool.", "Les hydrogènes sont implicites. Charges : outil + / −.")}</div>` :
      `<div class="note">${T("Click the canvas to place an atom, drag from an atom to draw a bond, pick a ring to stamp it.", "Cliquez sur la zone pour poser un atome, glissez depuis un atome pour tracer une liaison, choisissez un cycle pour le poser.")}</div>`;
    const ok = document.getElementById("sk-use"); if (ok) ok.disabled = !M.atoms.length || !!bad;
  }
  function openSketch(preload) {
    M = preload || model(); hist = []; redo = []; tool = "draw"; elem = "C"; order = 1; ring = 6;
    const m = document.getElementById("modal"), c = document.getElementById("modal-card"); m.hidden = false; c.dataset.kind = "sketch"; c.style.width = "min(900px,100%)";
    const ELS = ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "Si", "B"];
    const RINGS = [[3, "△"], [4, "□"], [5, "⬠"], [6, "⬡"], [7, "7"]];
    c.innerHTML = `<div class="l-head"><h3>${T("Draw or edit a molecule", "Dessiner ou éditer une molécule")}</h3><button class="btn ghost" id="sk-close">${T("Close", "Fermer")}</button></div>
      <div class="sk-bar" id="sk-bar">
        <span class="sk-grp" data-g="tool"><button data-t="draw" class="on" title="${T("Draw: click to place, drag to bond", "Dessiner : cliquer pour poser, glisser pour lier")}">✏️ ${T("Draw", "Dessiner")}</button><button data-t="erase" title="${T("Erase an atom or a bond", "Effacer un atome ou une liaison")}">🧽 ${T("Erase", "Gomme")}</button><button data-t="move" title="${T("Move atoms", "Déplacer les atomes")}">✋ ${T("Move", "Déplacer")}</button><button data-t="plus" title="${T("Add +1 charge to an atom", "Ajouter une charge +1")}">＋</button><button data-t="minus" title="${T("Add −1 charge to an atom", "Ajouter une charge −1")}">－</button></span>
        <span class="sk-grp" data-g="elem">${ELS.map(e => `<button data-e="${e}" class="${e === "C" ? "on" : ""}">${e}</button>`).join("")}</span>
        <span class="sk-grp" data-g="ord"><button data-o="1" class="on" title="${T("Single bond", "Liaison simple")}">─</button><button data-o="2" title="${T("Double bond", "Liaison double")}">═</button><button data-o="3" title="${T("Triple bond", "Liaison triple")}">≡</button></span>
        <span class="sk-grp" data-g="ring">${RINGS.map(([n, g]) => `<button data-r="${n}" title="${T("Ring of " + n, "Cycle à " + n)}">${g}</button>`).join("")}</span>
        <span class="sk-grp"><button id="sk-undo" title="Undo">↶</button><button id="sk-redo" title="Redo">↷</button><button id="sk-clear">${T("Clear", "Effacer tout")}</button></span>
      </div>
      <canvas id="sk-cv" width="${W}" height="${H}"></canvas>
      <div id="sk-info" class="sk-info"></div>
      <div class="row" style="justify-content:space-between;margin-top:12px;flex-wrap:wrap;gap:8px">
        <span><button class="btn small" id="sk-copy">${T("Copy SMILES", "Copier le SMILES")}</button> <button class="btn small" id="sk-mol">${T("Copy MOL block", "Copier le bloc MOL")}</button></span>
        <span><button class="btn" id="sk-cancel">${T("Cancel", "Annuler")}</button> <button class="btn primary" id="sk-use">${T("Use this molecule", "Utiliser cette molécule")}</button></span></div>`;
    cv = document.getElementById("sk-cv"); ctx = cv.getContext("2d");
    const close = () => { m.hidden = true; c.dataset.kind = ""; c.style.width = ""; };
    m.onclick = e => { if (e.target === m) close(); };
    document.getElementById("sk-close").onclick = close; document.getElementById("sk-cancel").onclick = close;
    const bar = document.getElementById("sk-bar");
    const setOn = (g, btn) => { bar.querySelectorAll(`[data-g=${g}] button`).forEach(b => b.classList.toggle("on", b === btn)); };
    bar.querySelectorAll("[data-t]").forEach(b => b.onclick = () => { tool = b.dataset.t; setOn("tool", b); });
    bar.querySelectorAll("[data-e]").forEach(b => b.onclick = () => { elem = b.dataset.e; tool = "draw"; setOn("elem", b); setOn("ring", null); setOn("tool", bar.querySelector("[data-t=draw]")); });
    bar.querySelectorAll("[data-o]").forEach(b => b.onclick = () => { order = +b.dataset.o; tool = "draw"; setOn("ord", b); setOn("ring", null); setOn("tool", bar.querySelector("[data-t=draw]")); });
    bar.querySelectorAll("[data-r]").forEach(b => b.onclick = () => { ring = +b.dataset.r; tool = "ring"; setOn("ring", b); setOn("tool", null); });
    document.getElementById("sk-undo").onclick = undo; document.getElementById("sk-redo").onclick = redoF;
    document.getElementById("sk-clear").onclick = () => { snap(); M = model(); draw(); info(); };
    const copy = (txt, msg) => { try { navigator.clipboard.writeText(txt); toast(msg, 1800); } catch (e) { toast(txt, 6000); } };
    document.getElementById("sk-copy").onclick = () => copy(toSmiles(M), T("SMILES copied", "SMILES copié"));
    document.getElementById("sk-mol").onclick = () => copy(toMolblock(M), T("MOL block copied", "Bloc MOL copié"));
    document.getElementById("sk-use").onclick = () => { const smi = toSmiles(M), f = formula(M); close(); useDrawn(smi, f); };
    cv.onmousemove = e => { const [x, y] = pt(e), a = atomAt(x, y); const nh = a ? a.id : null; if (drag) { drag.x = x; drag.y = y; if (drag.move) { const at = M.atoms.find(q => q.id === drag.move); at.x = x; at.y = y; } } if (nh !== hover || drag) { hover = nh; draw(); } };
    cv.onmousedown = e => { const [x, y] = pt(e), a = atomAt(x, y); drag = { x, y, from: tool === "draw" && a ? a.id : null, move: tool === "move" && a ? a.id : null, start: [x, y], atom: a ? a.id : null }; if (drag.move) snap(); };
    cv.onmouseup = e => {
      const [x, y] = pt(e); const d = drag; drag = null; if (!d) return; const moved = Math.hypot(x - d.start[0], y - d.start[1]) > 8, a = atomAt(x, y), b = !a && bondAt(x, y);
      if (tool === "move") { draw(); info(); return; }
      if (tool === "erase") { snap(); if (a) { M.atoms = M.atoms.filter(q => q.id !== a.id); M.bonds = M.bonds.filter(q => q.a !== a.id && q.b !== a.id); } else if (b) M.bonds = M.bonds.filter(q => q !== b); }
      else if (tool === "plus" || tool === "minus") { if (a) { snap(); a.charge = Math.max(-2, Math.min(2, a.charge + (tool === "plus" ? 1 : -1))); } }
      else if (tool === "ring") { snap(); placeRing(x, y, a, b); }
      else if (tool === "draw") {
        snap();
        if (d.from && moved) {
          const src = M.atoms.find(q => q.id === d.from);
          if (a && a.id !== d.from) link(d.from, a.id, order);
          else { const [nx, ny] = snapPos(src, x, y); const ex = atomAt(nx, ny); const na = ex || addAtom(nx, ny); link(src.id, na.id, order); }
        } else if (a) { if (a.el !== elem) a.el = elem; else if (M.atoms.length === 1 || true) { /* click same element: grow a bond */ const nb = bondsOf(M, a.id).map(q => M.atoms.find(z => z.id === (q.a === a.id ? q.b : q.a))); let ang = -Math.PI / 6; if (nb.length) { const base = Math.atan2(-nb.reduce((t, z) => t + Math.sin(Math.atan2(z.y - a.y, z.x - a.x)), 0), -nb.reduce((t, z) => t + Math.cos(Math.atan2(z.y - a.y, z.x - a.x)), 0)); ang = base; } const [nx, ny] = [a.x + L * Math.cos(ang), a.y + L * Math.sin(ang)]; const na = addAtom(nx, ny); link(a.id, na.id, order); } }
        else if (b) { b.order = (b.order % 3) + 1; }
        else addAtom(x, y);
      }
      draw(); info();
    };
    draw(); info();
  }
  async function useDrawn(smi, f) {
    window.__lastSketch = { smiles: smi, formula: f.f };
    if (DEMO) { demoMatch(smi, f); return; }
    openImport(smi + " drawn-molecule");
  }
  function demoMatch(smi, f) {
    const D = window.ATOMIC_DEMO, names = {};
    Object.values(D.molecules).forEach(m => { names[m.molecule ? m.molecule.name : m.name] = m; });
    const hit = Object.values(D.molecules).map(m => ({ name: m.name || (m.molecule && m.molecule.name), formula: ((m.info || {}).formula) })).find(x => x.formula === f.f);
    const c = document.getElementById("modal-card"), m = document.getElementById("modal"); m.hidden = false; c.style.width = "";
    c.innerHTML = `<h3>${T("Your drawing", "Votre dessin")}</h3><div class="entry"><b>${f.f}</b> <span class="tag">${f.mass.toFixed(2)} g/mol</span><div class="sub"><code>${smi}</code></div></div>
      <p class="note">${T("In this demo the calculation is not run live: the page replays precomputed xTB results.", "Dans cette démo, le calcul n'est pas lancé en direct : la page rejoue des résultats xTB précalculés.")}</p>
      ${hit ? `<p>${T("A precomputed molecule has the same formula:", "Une molécule précalculée a la même formule :")} <b>${hit.name}</b></p><button class="btn primary" id="dm-open">${T("Open its results", "Ouvrir ses résultats")}</button>`
            : `<p>${T("No precomputed molecule has this formula. On a live server this drawing would be sent to the engine as a SMILES.", "Aucune molécule précalculée n'a cette formule. Sur un serveur actif, ce dessin serait envoyé au moteur sous forme de SMILES.")}</p>`}
      <div class="row" style="justify-content:flex-end;margin-top:12px"><button class="btn" id="dm-close">${T("Close", "Fermer")}</button></div>`;
    document.getElementById("dm-close").onclick = () => m.hidden = true;
    const o = document.getElementById("dm-open"); if (o) o.onclick = async () => { m.hidden = true; if (!S.batch) await ask({ example: "batch" }); setTimeout(() => { const tr = [...document.querySelectorAll("#mol-table tr.mrow")].find(t => t.textContent.includes(hit.name)); if (tr) tr.click(); }, 350); };
  }
  async function editCurrent() {
    const smi = S.run && S.run.molecule && S.run.molecule.info && S.run.molecule.info.canonical_smiles;
    if (!smi) { openSketch(); return; }
    try { const r = await api("/api/sketch/depict", { method: "POST", json: { smiles: smi } }); openSketch(fromMolblock(r.molblock)); }
    catch (e) { toast(T("This molecule cannot be opened in the editor.", "Cette molécule ne peut pas être ouverte dans l'éditeur.")); }
  }

  /* ================================================================ DFT refinement panel */
  async function openRefine() {
    if (!S.run || !S.run.result) { toast(T("Open a finished result first.", "Ouvrez d'abord un résultat terminé.")); return; }
    const eng = await engines(), d = eng.dft, res = S.run.result, isDft = res.protocol.workflow === "dft_refine";
    const n = res.symbols.length, nf = res.conformers.length, top = Math.min(6, nf);
    const m = document.getElementById("modal"), c = document.getElementById("modal-card"); m.hidden = false; c.dataset.kind = "refine"; c.style.width = "";
    const engRow = (k, label, x, hint) => `<div class="eng ${x.available ? "ok" : "no"}"><span>${x.available ? "✅" : "❌"}</span><b>${label}</b><span class="sub">${x.available ? (x.version ? "v" + x.version : T("available", "disponible")) : hint}</span></div>`;
    c.innerHTML = `<div class="l-head"><h3>${T("Refine with DFT", "Affiner en DFT")}</h3><button class="btn ghost" id="rf-close">${T("Close", "Fermer")}</button></div>
      <p class="note">${T("Re-computes the energy of each xTB form with density functional theory (single points on the xTB geometries, \"DFT//xTB\"), then compares the DFT ranking with the xTB ranking. A new linked result is created; the xTB one is untouched.", "Recalcule l'énergie de chaque forme xTB par la théorie de la fonctionnelle de la densité (points simples sur les géométries xTB, « DFT//xTB »), puis compare le classement DFT au classement xTB. Un nouveau résultat lié est créé ; celui d'xTB reste intact.")}</p>
      <div class="engs">${engRow("pyscf", "PySCF", d.pyscf, T("not installed", "non installé"))}${engRow("orca", "ORCA", d.orca, (d.orca.hint ? T(d.orca.hint, "ORCA est un logiciel sous licence : installez-le vous-même et définissez ORCA_PATH.") : T("not installed", "non installé")))}${engRow("gauss", "Gaussian", d.gaussian, T("not integrated (commercial licence)", "non intégré (licence commerciale)"))}</div>
      ${isDft ? `<div class="issue warning">${T("This result is already a DFT refinement. Open the xTB result to refine again.", "Ce résultat est déjà un affinage DFT. Ouvrez le résultat xTB pour recommencer.")}</div>` : ""}
      ${n > d.max_atoms ? `<div class="issue error">${T(n + " atoms: the DFT limit of this project is " + d.max_atoms + ".", n + " atomes : la limite DFT de ce projet est " + d.max_atoms + ".")}</div>` : ""}
      <div class="form-grid" style="margin-top:10px">
        <label>${T("Engine", "Moteur")}<select id="rf-eng"><option value="pyscf" ${d.pyscf.available ? "" : "disabled"}>PySCF</option><option value="orca" ${d.orca.available ? "" : "disabled"}>ORCA${d.orca.available ? "" : " · " + T("not installed", "non installé")}</option></select></label>
        <label>${T("Functional", "Fonctionnelle")}<select id="rf-fn">${d.functionals.map(f => `<option>${f}</option>`).join("")}</select></label>
        <label>${T("Basis set", "Base")}<select id="rf-bs">${d.basis_sets.map(f => `<option>${f}</option>`).join("")}</select></label>
        <label>${T("Dispersion", "Dispersion")}<select id="rf-di"><option value="d3bj">D3(BJ)</option><option value="">${T("none", "aucune")}</option></select></label>
        <label>${T("Forms to refine", "Formes à affiner")}<input id="rf-top" type="number" min="2" max="${d.max_forms}" value="${Math.max(2, top)}"></label></div>
      <p class="note" id="rf-est"></p>
      <div class="row" style="justify-content:flex-end;margin-top:12px"><button class="btn" id="rf-cancel">${T("Cancel", "Annuler")}</button><button class="btn primary" id="rf-run" ${isDft || n > d.max_atoms ? "disabled" : ""}>${DEMO ? T("Open the precomputed DFT result", "Ouvrir le résultat DFT précalculé") : T("Run DFT refinement", "Lancer l'affinage DFT")}</button></div>`;
    const close = () => { m.hidden = true; c.dataset.kind = ""; };
    document.getElementById("rf-close").onclick = close; document.getElementById("rf-cancel").onclick = close; m.onclick = e => { if (e.target === m) close(); };
    const est = () => { const k = +document.getElementById("rf-top").value || 2, tz = /TZVP/.test(document.getElementById("rf-bs").value) ? 2.2 : 1; const s = Math.round(k * (0.7 * n) * tz); document.getElementById("rf-est").textContent = T("Rough time on one core: about " + s + " s (grows steeply with atoms and basis size).", "Durée approximative sur un cœur : environ " + s + " s (augmente vite avec les atomes et la base)."); };
    ["rf-top", "rf-bs"].forEach(i => document.getElementById(i).oninput = est); est();
    document.getElementById("rf-run").onclick = async () => {
      if (DEMO) { close(); const vs = await versions(); const dv = vs.find(x => x.status === "done" && /DFT/.test(x.protocol)); if (dv) { await openMolecule(S.molId, dv.id); } else toast(T("The demo holds a precomputed DFT result for propane-1,3-diol only.", "La démo contient un résultat DFT précalculé pour le propane-1,3-diol seulement.")); return; }
      try {
        await api(`/api/runs/${S.run.id}/refine`, { method: "POST", json: { engine: document.getElementById("rf-eng").value, functional: document.getElementById("rf-fn").value, basis: document.getElementById("rf-bs").value, dispersion: document.getElementById("rf-di").value || null, top_n: +document.getElementById("rf-top").value } });
        close(); toast(T("DFT refinement queued.", "Affinage DFT lancé.")); await afterNewRun();
      } catch (ex) { toast(ex.message, 7000); }
    };
  }
  async function versions() { if (!S.molId) return []; const m = await api(`/api/molecules/${S.molId}`); return m.runs || []; }

  /* ================================================================ result-version bar */
  let vbusy = false;
  async function versionBar() {
    if (vbusy || !S.molId || !S.run || !S.run.result) { const o = document.getElementById("vbar"); if (o && !S.run) o.remove(); return; }
    vbusy = true;
    try {
      const rs = (await versions()).filter(x => x.status === "done");
      let bar = document.getElementById("vbar");
      if (rs.length < 2) { if (bar) bar.remove(); return; }
      if (!bar) { bar = el(`<div id="vbar" class="vbar"></div>`); const ans = document.getElementById("answer"); ans.parentNode.insertBefore(bar, ans.nextSibling); }
      bar.innerHTML = `<span class="sub">${T("Result version", "Version du résultat")}</span>` + rs.map(x => `<button class="vb ${x.id === S.run.id ? "on" : ""}" data-r="${x.id}" title="${x.protocol}">${/DFT/.test(x.protocol) ? "DFT//xTB" : x.protocol.replace(/Conformer search/, T("xTB search", "Recherche xTB"))}</button>`).join("");
      bar.querySelectorAll("[data-r]").forEach(b => b.onclick = () => { if (b.dataset.r !== S.run.id) openMolecule(S.molId, b.dataset.r); });
    } catch (e) { } finally { vbusy = false; }
  }

  /* ================================================================ wiring */
  window.addEventListener("DOMContentLoaded", () => {
    const draw = el(`<button id="btn-draw" class="btn">✏️ Draw</button>`);
    const imp = document.getElementById("btn-import"); imp.parentNode.insertBefore(draw, imp.nextSibling);
    draw.onclick = () => openSketch();
    const row = document.querySelector("#out-card .row");
    const rb = el(`<button id="btn-refine" class="btn">DFT</button>`), eb = el(`<button id="btn-edit" class="btn">Edit</button>`);
    row.insertBefore(rb, row.firstChild); row.insertBefore(eb, row.firstChild);
    rb.onclick = openRefine; eb.onclick = editCurrent;
    const labels = () => { draw.textContent = "✏️ " + T("Draw", "Dessiner"); rb.textContent = T("Refine (DFT)", "Affiner (DFT)"); eb.textContent = T("Edit structure", "Éditer"); rb.title = T("Re-rank the forms with DFT single points", "Reclasser les formes par DFT"); };
    labels();
    let last = S.lang; new MutationObserver(() => { if (S.lang !== last) { last = S.lang; labels(); versionBar(); } }).observe(document.documentElement, { attributes: true, attributeFilter: ["lang"] });
    new MutationObserver(() => { clearTimeout(window.__vt); window.__vt = setTimeout(versionBar, 120); }).observe(document.getElementById("answer"), { childList: true });
  });
  window.__atomicFeatures = { openSketch, toSmiles, toMolblock, fromMolblock, formula, model, openRefine };
})();
