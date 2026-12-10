/* Rfam3DRealignment website: dataset tables, pair explorer (alignments, RDG evidence, 3D superposition), results. */
"use strict";

const COL = { rf: "#E97132", st: "#00B0F0", re: "#7B4BD6", un: "#9AA3AD", nc: "#C9CED4", ta: "#1F9E89", tb: "#D9B26F", sel: "#E0218A", ink: "#17202A" };
const fmt = n => Number(n).toLocaleString("en-US");
const $ = s => document.querySelector(s);
const el = (tag, attrs = {}, html = "") => {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (html) e.innerHTML = html;
  return e;
};
const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const SVGNS = "http://www.w3.org/2000/svg";
const svg = (tag, attrs = {}) => {
  const e = document.createElementNS(SVGNS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  return e;
};

/* ---------- tooltip ---------- */
const tip = $("#tip");
function showTip(ev, html) {
  tip.innerHTML = html; tip.style.display = "block";
  const x = Math.min(ev.clientX + 14, window.innerWidth - tip.offsetWidth - 8);
  const y = ev.clientY + 16 + tip.offsetHeight > window.innerHeight ? ev.clientY - tip.offsetHeight - 10 : ev.clientY + 16;
  tip.style.left = x + "px"; tip.style.top = y + "px";
}
function hideTip() { tip.style.display = "none"; }
function hoverTip(node, html) {
  node.addEventListener("mousemove", e => showTip(e, typeof html === "function" ? html() : html));
  node.addEventListener("mouseleave", hideTip);
}

/* ---------- state ---------- */
let INDEX = null;
const S = { pair: null, data: null, sel: null, viewer: null, models: {}, pdbCache: {} };

/* ---------- hero ---------- */
function drawHero() {
  const g = $("#heroArt");
  const W = 1200, n = 46, top = [], bot = [];
  for (let i = 0; i < n; i++) {
    const x = 40 + i * (W - 80) / (n - 1);
    top.push([x, 92 + 26 * Math.sin(i / 4.2)]);
    bot.push([x, 272 + 22 * Math.sin(i / 3.6 + 1.7)]);
  }
  const path = pts => "M" + pts.map(p => p.join(",")).join(" L");
  g.appendChild(svg("path", { d: path(top), fill: "none", stroke: "#2d3b4b", "stroke-width": 2 }));
  g.appendChild(svg("path", { d: path(bot), fill: "none", stroke: "#2d3b4b", "stroke-width": 2 }));
  for (let i = 0; i < n; i++) {
    const shift = (i % 11 === 4 || i % 13 === 7) ? 1 : 0;
    const j = Math.min(n - 1, i + shift);
    const c = shift ? (i % 2 ? COL.rf : COL.st) : (i % 9 === 0 ? COL.re : "#3d4c5d");
    const ln = svg("line", { x1: top[i][0], y1: top[i][1], x2: bot[j][0], y2: bot[j][1], stroke: c, "stroke-width": shift ? 2.2 : 1.2, opacity: shift ? .95 : .7 });
    if (shift) { const a = svg("animate", { attributeName: "opacity", values: ".25;1;.25", dur: (3 + (i % 5)) + "s", repeatCount: "indefinite" }); ln.appendChild(a); }
    g.appendChild(ln);
  }
  for (const p of top) g.appendChild(svg("circle", { cx: p[0], cy: p[1], r: 5, fill: COL.ta }));
  for (const p of bot) g.appendChild(svg("circle", { cx: p[0], cy: p[1], r: 5, fill: COL.tb }));
}

function heroStats(h) {
  const items = [
    [h.families, "Rfam families"], [h.structures, "RNA 3D structures"], [h.pairs, "structure pairs"],
    [h.rdgs, "residues aligned differently (RDGs)"], [h.refinedNotInRfam, "refined matchings not in Rfam"],
  ];
  const box = $("#heroStats");
  for (const [v, label] of items) {
    const d = el("div", { class: "stat" }, `<b data-v="${v}">0</b><span>${label}</span>`);
    box.appendChild(d);
  }
  const t0 = performance.now();
  const step = t => {
    const f = Math.min(1, (t - t0) / 1100), e = 1 - Math.pow(1 - f, 3);
    box.querySelectorAll("b").forEach(b => { b.textContent = fmt(Math.round(+b.dataset.v * e)); });
    if (f < 1) requestAnimationFrame(step);
  };
  requestAnimationFrame(step);
}

/* ---------- step illustrations ---------- */
function drawSteps() {
  const N = 7, xs = i => 22 + i * 29;
  const strands = g => {
    for (let i = 0; i < N; i++) {
      g.appendChild(svg("circle", { cx: xs(i), cy: 22, r: 7, fill: COL.ta }));
      g.appendChild(svg("circle", { cx: xs(i), cy: 88, r: 7, fill: COL.tb }));
    }
  };
  const link = (g, i, j, c, w = 2, dash = "") => g.insertBefore(svg("line", { x1: xs(i), y1: 29, x2: xs(j), y2: 81, stroke: c, "stroke-width": w, "stroke-dasharray": dash }), g.firstChild);
  // 1: two alignments
  let g = $("#ill1"); strands(g);
  [0, 1, 2, 5, 6].forEach(i => link(g, i, i, "#9aa3ad", 3));
  link(g, 3, 3, COL.rf); link(g, 4, 4, COL.rf);
  link(g, 3, 4, COL.st); link(g, 4, 5, COL.st);
  // 2: one RDG
  g = $("#ill2"); strands(g);
  [0, 1, 2, 5, 6].forEach(i => link(g, i, i, "#d5d9de", 2));
  link(g, 3, 3, COL.rf, 2.5); link(g, 3, 4, COL.st, 2.5);
  g.appendChild(svg("circle", { cx: xs(3), cy: 22, r: 10, fill: "none", stroke: COL.sel, "stroke-width": 2.5 }));
  // 3: base pair support
  g = $("#ill3"); strands(g);
  g.insertBefore(svg("path", { d: `M${xs(1)},15 Q${(xs(1) + xs(4)) / 2},-8 ${xs(4)},15`, fill: "none", stroke: COL.ta, "stroke-width": 2 }), g.firstChild);
  g.insertBefore(svg("path", { d: `M${xs(1)},95 Q${(xs(1) + xs(5)) / 2},118 ${xs(5)},95`, fill: "none", stroke: COL.tb, "stroke-width": 2 }), g.firstChild);
  link(g, 1, 1, "#9aa3ad", 3);
  link(g, 4, 4, COL.rf, 2, "4 3"); link(g, 4, 5, COL.st, 3);
  g.appendChild(svg("text", { x: xs(5) + 12, y: 62, "font-size": 15, fill: COL.st, "font-weight": 700 }));
  g.lastChild.textContent = "+1";
  // 4: refined
  g = $("#ill4"); strands(g);
  [0, 1, 2].forEach(i => link(g, i, i, COL.re, 3));
  link(g, 3, 4, COL.re, 3); link(g, 4, 5, COL.re, 3); link(g, 6, 6, COL.re, 3);
  g.appendChild(svg("rect", { x: xs(3) - 12, y: 6, width: 72, height: 98, rx: 8, fill: "none", stroke: COL.re, "stroke-dasharray": "3 3" }));
}

/* ---------- dataset ---------- */
function drawFamilies(fams) {
  const box = $("#famChart"), max = Math.max(...fams.map(f => f.pairs));
  box.appendChild(el("div", { class: "row muted small" }, "<span>family</span><span>pairs</span><span class='val'>structures</span>"));
  for (const f of fams) {
    const r = el("div", { class: "row" });
    r.innerHTML = `<span class="nm" title="${esc(f.name)}">${esc(f.name)} <small>${f.family}</small></span>
      <span><span class="bar" style="width:${Math.max(0.4, 100 * f.pairs / max)}%;display:inline-block"></span>
      <span class="val" style="margin-left:6px">${fmt(f.pairs)}</span></span><span class="val">${f.structures}</span>`;
    hoverTip(r, `<b>${esc(f.name)}</b> (${f.family})<br>${fmt(f.pairs)} pairs, ${f.structures} structures`);
    box.appendChild(r);
  }
}

function drawFunnel(h) {
  const f = $("#funnel");
  const rows = [
    [`${fmt(h.structures)} structures from ${fmt(h.pdbEntries)} PDB entries`, "#44505c", 100],
    [`${fmt(h.candidatePairs)} candidate pairs (same family, different sequences, no species in common)`, "#5b4a8a", 92],
    [`${fmt(h.pairs)} pairs pass the STAR3D coverage and gap filters`, COL.re, 84],
  ];
  for (const [t, c, w] of rows) f.appendChild(el("div", { style: `background:${c};width:${w}%` }, t));
}

function structTable(structs) {
  const t = $("#structTable");
  const head = "<tr><th>ID</th><th>Family</th><th>PDB</th><th>Chain</th><th>Length</th><th>Species</th><th>Method</th><th>Resolution (Å)</th><th>File</th></tr>";
  const fams = Object.fromEntries(INDEX.families.map(f => [f.family, f.name]));
  const render = q => {
    q = q.trim().toLowerCase();
    const rows = structs.filter(s => !q || [s.id, s.pdb, s.family, fams[s.family], s.species, s.chain].join(" ").toLowerCase().includes(q));
    t.innerHTML = head + rows.map(s => `<tr><td>${s.id}</td><td title="${esc(fams[s.family] || "")}">${s.family}</td>
      <td><a href="https://www.rcsb.org/structure/${s.pdb}" target="_blank" rel="noopener">${s.pdb}</a></td><td>${esc(s.chain)}</td>
      <td>${s.len}</td><td><i>${esc(s.species)}</i></td><td>${esc(s.method.toLowerCase())}</td><td>${esc(s.resolution)}</td>
      <td><a href="structures/${s.id}.pdb" download>PDB</a></td></tr>`).join("");
  };
  render("");
  $("#structFilter").addEventListener("input", e => render(e.target.value));
}

/* ---------- pair list ---------- */
function pairList() {
  const fs = $("#famSelect");
  fs.innerHTML = `<option value="">All families</option>` + INDEX.families.map(f => `<option value="${f.family}">${esc(f.name)}</option>`).join("");
  const render = () => {
    const q = $("#pairSearch").value.trim().toLowerCase(), fam = fs.value, so = $("#sortSelect").value;
    const fams = Object.fromEntries(INDEX.families.map(f => [f.family, f.name.toLowerCase()]));
    let rows = INDEX.pairs.filter(p => (!fam || p.family === fam) &&
      (!q || [p.id, p.pa, p.pb, p.family, fams[p.family]].join(" ").toLowerCase().includes(q)));
    const key = { rdgs: p => -p.rdgs, changed: p => -p.changed, star3d: p => -p.star3d, rfam: p => -p.rfam }[so];
    if (key) rows = rows.slice().sort((a, b) => key(a) - key(b) || a.id.localeCompare(b.id));
    $("#pairCount").textContent = `${fmt(rows.length)} of ${fmt(INDEX.pairs.length)} pairs`;
    const ul = $("#pairList"); ul.innerHTML = "";
    for (const p of rows.slice(0, 400)) {
      const li = el("li", { "data-id": p.id });
      if (S.pair === p.id) li.classList.add("on");
      const t = Math.max(1, p.rdgs);
      li.innerHTML = `<span class="pid">${p.id}</span><span class="pdbs">${p.pa.replace("_", " ")} · ${p.pb.replace("_", " ")}</span>
        <span class="mini">${[[p.rfam, COL.rf], [p.star3d, COL.st], [p.unres, COL.un], [p.nocoord, COL.nc]].map(([v, c]) => `<i style="width:${100 * v / t}%;background:${c}"></i>`).join("")}</span>`;
      hoverTip(li, `<b>${p.id}</b> ${esc(p.pa)} vs ${esc(p.pb)}<br>${p.rdgs} RDGs: Rfam ${p.rfam}, STAR3D ${p.star3d}, unresolved ${p.unres}, no coordinates ${p.nocoord}<br>${p.changed} refined matchings not in Rfam`);
      li.addEventListener("click", () => { hideTip(); setHash(p.id, null); });
      ul.appendChild(li);
    }
    if (rows.length > 400) ul.appendChild(el("li", { class: "muted small" }, `… ${rows.length - 400} more; refine the search`));
  };
  ["input", "change"].forEach(ev => { $("#pairSearch").addEventListener(ev, render); fs.addEventListener(ev, render); $("#sortSelect").addEventListener(ev, render); });
  render();
  return render;
}
let renderPairList = () => {};

/* ---------- routing ---------- */
function setHash(pid, rdg) {
  const h = `#pair=${pid}` + (rdg ? `&res=${rdg}` : "");
  if (location.hash !== h) history.replaceState(null, "", h);
  route();
}
function route() {
  const m = location.hash.match(/pair=(P\d+)(?:&res=([AB]\d+))?/);
  if (!m) return false;
  const [, pid, res] = m;
  if (S.pair !== pid) loadPair(pid).then(() => selectResidue(res || null, true));
  else selectResidue(res || null, true);
  return true;
}

/* ---------- pair ---------- */
async function loadPair(pid) {
  S.pair = pid; S.sel = null;
  renderPairList();
  const d = await (await fetch(`data/pairs/${pid}.json`)).json();
  S.data = d;
  prepare(d);
  drawHead(d);
  drawAlignments(d);
  drawRdgTable(d);
  await draw3D(d);
}

function prepare(d) {
  d.key = (i, j) => i + "|" + j;
  d.S = new Set(d.aln.rfam.filter(c => c[0] && c[1]).map(c => c[0] + "|" + c[1]));
  d.T = new Set(d.aln.star3d.filter(c => c[0] && c[1]).map(c => c[0] + "|" + c[1]));
  d.R = new Set(d.aln.refined.filter(c => c[0] && c[1]).map(c => c[0] + "|" + c[1]));
  d.rdgBy = Object.fromEntries(d.rdgs.map(r => [r.s, r]));
  d.selBy = {};
  for (const s of d.sel) (d.selBy[s.rdg] = d.selBy[s.rdg] || []).push(s);
  for (const side of ["a", "b"]) {
    const x = d[side];
    x.nc = new Set(x.noCoord);
    x.paired = new Set();
    x.bpMap = {};
    for (const [i, k, cls, can] of x.bp) {
      x.paired.add(i); x.paired.add(k);
      x.bpMap[i + "|" + k] = [cls, can, i, k]; x.bpMap[k + "|" + i] = [cls, can, i, k];
    }
  }
  // partner of each residue in each alignment (0 = gap)
  for (const [name, cols] of Object.entries(d.aln)) {
    d["pa_" + name] = {}; d["pb_" + name] = {};
    for (const [i, j] of cols) { if (i) d["pa_" + name][i] = j; if (j) d["pb_" + name][j] = i; }
  }
}

function resName(d, side, n) {
  if (!n) return "gap";
  const x = d[side.toLowerCase()];
  return `${side}${n} ${x.seq[n - 1]}`;
}
function resLong(d, side, n) {
  if (!n) return "a gap";
  const x = d[side.toLowerCase()];
  const auth = x.auth[n - 1];
  return `<b>${side}${n}</b> ${x.seq[n - 1]} <span class="muted">(${x.pdb} ${esc(x.chain)} ${esc(auth)}${x.nc.has(n) ? ", no coordinates" : ""})</span>`;
}

function drawHead(d) {
  const s = d.summary;
  $("#pairHead").innerHTML = `<h3>${d.id}</h3><span class="fam">${esc(d.familyName)} (${d.family})</span>
    <div class="chips">
      <span class="chip"><span class="sw ta"></span>A: <b>${d.a.pdb} ${esc(d.a.chain)}</b> <i>${esc(d.a.species)}</i>, ${d.a.len} nt</span>
      <span class="chip"><span class="sw tb"></span>B: <b>${d.b.pdb} ${esc(d.b.chain)}</b> <i>${esc(d.b.species)}</i>, ${d.b.len} nt</span>
      <span class="chip">STAR3D coverage <b>${d.coverage.toFixed(3)}</b></span>
      <span class="chip"><b>${s.rdgs}</b> RDGs: <b style="color:${COL.rf}">${s.rfam}</b> Rfam · <b style="color:#0089bd">${s.star3d}</b> STAR3D · <b>${s.unresolved}</b> unresolved · <b>${s.no_coordinates}</b> no coordinates</span>
      <span class="chip"><b>${s.refined_not_in_rfam}</b> refined matchings not in Rfam</span>
      <a class="chip" href="https://github.com/Rakib-Hasan-Rahad/Rfam3DRealignment/blob/main/dataset/star3d_alignments/${d.id}.aln" target="_blank" rel="noopener">STAR3D file</a>
    </div>`;
}

/* ---------- alignment tracks ---------- */
function drawAlignments(d) {
  const box = $("#alnView"); box.innerHTML = "";
  const tracks = [["rfam", "rf", "Rfam", "seed alignment", d.T, "c-rf"], ["star3d", "st", "STAR3D", "3D alignment", d.S, "c-st"],
    ["refined", "re", "Refined", "this work", d.S, "c-re"]];
  S.scrollers = {};
  for (const [name, cls, label, sub, other, ccls] of tracks) {
    const tr = el("div", { class: "track" });
    tr.appendChild(el("div", { class: `tl ${cls}` }, `${label}<small>${sub}</small>`));
    const sc = el("div", { class: "scroller" });
    const cols = el("div", { class: "cols" });
    const frag = document.createDocumentFragment();
    for (const [i, j] of d.aln[name]) {
      const c = el("div", { class: "col" });
      c.dataset.i = i; c.dataset.j = j;
      if (i && j && !other.has(i + "|" + j)) c.classList.add(ccls);
      if (!i || !j) c.classList.add("gapcol");
      const ra = i && i % 10 === 0 ? i : "", rb = j && j % 10 === 0 ? j : "";
      const sa = i ? `<span data-r="A${i}" class="${d.a.nc.has(i) ? "nc" : ""} ${d.a.paired.has(i) ? "pr" : ""}">${d.a.seq[i - 1]}</span>` : `<span class="g">-</span>`;
      const sb = j ? `<span data-r="B${j}" class="${d.b.nc.has(j) ? "nc" : ""} ${d.b.paired.has(j) ? "pr" : ""}">${d.b.seq[j - 1]}</span>` : `<span class="g">-</span>`;
      c.innerHTML = `<span class="ruler">${ra}</span>${sa}${sb}<span class="ruler">${rb}</span>`;
      frag.appendChild(c);
    }
    cols.appendChild(frag);
    cols.addEventListener("click", e => {
      const r = e.target.closest("[data-r]");
      if (r) setHash(d.id, r.dataset.r);
    });
    cols.addEventListener("mousemove", e => {
      const c = e.target.closest(".col"); if (!c) return hideTip();
      const i = +c.dataset.i, j = +c.dataset.j;
      const dist = i && j && d.dist[i + "|" + j] != null ? `<br>distance ${d.dist[i + "|" + j].toFixed(2)} Å` : "";
      const inS = d.S.has(i + "|" + j), inT = d.T.has(i + "|" + j);
      const who = i && j ? `<br>${inS && inT ? "in both alignments" : inS ? "Rfam only" : inT ? "STAR3D only" : "refined only"}` : "";
      const rd = [i && d.rdgBy["A" + i] ? "A" + i : "", j && d.rdgBy["B" + j] ? "B" + j : ""].filter(Boolean);
      showTip(e, `${i ? resLong(d, "A", i) : "gap"} ↔ ${j ? resLong(d, "B", j) : "gap"}${who}${dist}${rd.length ? "<br>RDG " + rd.join(", ") + " (click)" : ""}`);
    });
    cols.addEventListener("mouseleave", hideTip);
    sc.appendChild(cols); tr.appendChild(sc); box.appendChild(tr);
    S.scrollers[name] = sc;
  }
  // keep the three tracks roughly in step when scrolled
  let lock = false;
  for (const sc of Object.values(S.scrollers)) {
    sc.addEventListener("scroll", () => {
      if (lock) return; lock = true;
      const f = sc.scrollLeft / Math.max(1, sc.scrollWidth - sc.clientWidth);
      for (const o of Object.values(S.scrollers)) if (o !== sc) o.scrollLeft = f * (o.scrollWidth - o.clientWidth);
      requestAnimationFrame(() => { lock = false; });
    });
  }
}

function markAlignments(res) {
  document.querySelectorAll(".col.sel").forEach(c => c.classList.remove("sel"));
  if (!res) return;
  const side = res[0], n = +res.slice(1), attr = side === "A" ? "i" : "j";
  for (const [name, sc] of Object.entries(S.scrollers)) {
    const c = sc.querySelector(`.col[data-${attr}="${n}"]`);
    if (!c) continue;
    c.classList.add("sel");
    sc.scrollLeft = c.offsetLeft - sc.clientWidth / 2;
  }
}

/* ---------- RDG table ---------- */
function outcomeLabel(o) { return o === "no coordinates" ? "no coordinates" : o; }
function drawRdgTable(d) {
  const t = $("#rdgTable"), f = $("#rdgFilter");
  const render = () => {
    const rows = d.rdgs.filter(r => !f.value || r.out === f.value);
    t.innerHTML = `<tr><th>RDG</th><th>Type</th><th>Rfam</th><th>STAR3D</th><th>d Rfam (Å)</th><th>d STAR3D (Å)</th><th>Support</th><th>Outcome</th><th>In refined</th></tr>` +
      rows.map(r => {
        const side = r.s[0];
        const m = x => x ? (side === "A" ? resName(d, "B", x[1]) : resName(d, "A", x[0])) : "";
        const oc = r.out === "Rfam" ? COL.rf : r.out === "STAR3D" ? "#0089bd" : "#6b7784";
        return `<tr class="click${S.sel === r.s ? " on" : ""}" data-r="${r.s}"><td><b>${resName(d, side, +r.s.slice(1))}</b></td><td>${r.t}</td>
          <td>${m(r.mS)}</td><td>${m(r.mT)}</td><td>${r.dS ?? ""}</td><td>${r.dT ?? ""}</td>
          <td>${r.t.startsWith("paired") ? r.vS + " : " + r.vT : ""}</td><td style="color:${oc};font-weight:600">${outcomeLabel(r.out)}</td><td>${r.inRef}</td></tr>`;
      }).join("");
  };
  f.onchange = render;
  t.onclick = e => { const r = e.target.closest("tr[data-r]"); if (r) setHash(d.id, r.dataset.r); };
  render();
  S.renderRdgTable = render;
}

/* ---------- evidence ---------- */
function bpText(d, side, x, y) {
  const b = d[side].bpMap[x + "|" + y];
  if (!b) return null;
  const [cls, can, i, k] = b, L = side.toUpperCase();
  return `${L}${i}–${L}${k} ${d[side].seq[i - 1]}-${d[side].seq[k - 1]} ${cls}${can ? " (canonical)" : ""}`;
}

function evidence(res) {
  const d = S.data, box = $("#evidence");
  if (!res) {
    box.innerHTML = `<div class="empty"><h4>Choose a residue</h4><p>Click a nucleotide in the alignments or a row of the RDG table.
      RDGs are the residues that the Rfam and STAR3D alignments match differently. Underlined nucleotides form a base pair
      (MC-Annotate); hatched ones have no coordinates in the PDB entry.</p>
      <p>Try the pair with the most RDGs, or pick one from the list.</p></div>`;
    return;
  }
  const side = res[0], n = +res.slice(1), other = side === "A" ? "B" : "A";
  const r = d.rdgBy[res];
  if (!r) {
    const pr = side === "A" ? d.pa_rfam[n] : d.pb_rfam[n], pt = side === "A" ? d.pa_star3d[n] : d.pb_star3d[n];
    const pf = side === "A" ? d.pa_refined[n] : d.pb_refined[n];
    box.innerHTML = `<div class="type">not an RDG</div><h4>${resLong(d, side, n)}</h4>
      <p class="ev-note">Rfam and STAR3D give this residue the same matching: ${resLong(d, other, pr)}.
      ${pf !== pr ? `The refined alignment matches it to ${resLong(d, other, pf)} (gap filling between anchors).` : "The refined alignment keeps it."}</p>`;
    return;
  }
  const part = m => m ? (side === "A" ? m[1] : m[0]) : 0;
  const verdict = r.out === "no coordinates" ? "nocoord" : r.out;
  const vtxt = r.out === "Rfam" ? "Rfam's matching wins" : r.out === "STAR3D" ? "STAR3D's matching wins" :
    r.out === "unresolved" ? "Unresolved" : "Residue without coordinates";
  const pips = (k, c) => Array.from({ length: Math.max(k, 0) }, () => `<i style="background:${c}"></i>`).join("");
  let html = `<div class="type">${r.t}</div><h4>RDG ${resLong(d, side, n)}</h4>
    <div class="mrow"><span class="who rf">Rfam</span><span>${resLong(d, other, part(r.mS))}</span><span class="d">${r.dS != null ? r.dS.toFixed(2) + " Å" : ""}</span></div>
    <div class="mrow"><span class="who st">STAR3D</span><span>${resLong(d, other, part(r.mT))}</span><span class="d">${r.dT != null ? r.dT.toFixed(2) + " Å" : ""}</span></div>`;
  if (r.t.startsWith("paired")) {
    html += `<div class="support"><b>Support</b> Rfam <span class="pips">${pips(r.vS, COL.rf)}</span> ${r.vS} : ${r.vT} <span class="pips">${pips(r.vT, COL.st)}</span> STAR3D</div>`;
  }
  html += `<span class="verdict ${verdict}">${vtxt}</span><span class="rule">${esc(r.rule)}</span>`;
  if (r.w) html += `<p class="ev-note">Winning matching ${r.inRef === "yes" ? "is" : "is <b>not</b>"} in the refined alignment.</p>`;
  if (r.t === "unpaired gapped" && r.out !== "no coordinates")
    html += `<p class="ev-note">One alignment leaves the residue unmatched. Its residue matching gets support only if the two residues are closer than c = ${INDEX.headline.cutoff} Å in STAR3D's superposition.</p>`;
  if (r.t === "unpaired ungapped" && r.out !== "no coordinates")
    html += `<p class="ev-note">Both alignments match the residue to a residue; the matching whose residues are closer in STAR3D's superposition gets the support.</p>`;
  if (r.out === "no coordinates")
    html += `<p class="ev-note">A residue involved has no atoms in the PDB entry, so the RDG is not counted and Rfam's matching is kept.</p>`;
  const sels = d.selBy[res] || [];
  if (sels.length) {
    html += `<p class="ev-note"><b>Base-pair partners</b> (each gives at most one support, through the matching pair that keeps a base pair in both RNAs):</p>`;
    for (const s of sels) {
      let body = `<span class="tier">${esc(s.tier)}</span><br><span class="muted">partner ${esc(s.partner)}</span>`, forw = "", ok = "";
      if (s.o) {
        const [[i1, j1], [i2, j2]] = s.o;
        const isS = r.mS && r.mS[0] === i1 && r.mS[1] === j1, isT = r.mT && r.mT[0] === i1 && r.mT[1] === j1;
        forw = isS && isT ? "both" : isS ? `<span style="color:${COL.rf}">supports Rfam</span>` : isT ? `<span style="color:#0089bd">supports STAR3D</span>` : "";
        body += `<br><span class="bpline">in A: ${bpText(d, "a", i1, i2) || "?"}<br>in B: ${bpText(d, "b", j1, j2) || "?"}</span>
          <span class="muted small"> · summed distance ${s.d != null ? s.d.toFixed(2) + " Å" : "n/a"}</span>`;
        ok = " ok";
      }
      html += `<div class="selrow${ok}">${forw ? `<span class="for">${forw}</span>` : ""}${body}</div>`;
    }
  }
  html += `<p class="hint">Distances: mean over corresponding atoms in STAR3D's superposition of the two structures.</p>`;
  box.innerHTML = html;
}

/* ---------- 3D ---------- */
function transformPDB(txt, tf) {
  const [a, b, c, d2, e, f, g, h, k, tx, ty, tz] = tf;
  const out = [];
  for (const ln of txt.split("\n")) {
    if (ln.startsWith("ATOM") || ln.startsWith("HETATM")) {
      const x = +ln.slice(30, 38), y = +ln.slice(38, 46), z = +ln.slice(46, 54);
      const X = a * x + b * y + c * z + tx, Y = d2 * x + e * y + f * z + ty, Z = g * x + h * y + k * z + tz;
      out.push(ln.slice(0, 30) + X.toFixed(3).padStart(8) + Y.toFixed(3).padStart(8) + Z.toFixed(3).padStart(8) + ln.slice(54));
    } else if (!ln.startsWith("CRYST1")) out.push(ln);
  }
  return out.join("\n");
}
async function getPDB(id) {
  if (!S.pdbCache[id]) S.pdbCache[id] = fetch(`structures/${id}.pdb`).then(r => { if (!r.ok) throw new Error(r.status); return r.text(); });
  return S.pdbCache[id];
}
async function draw3D(d) {
  const host = $("#viewer3d");
  if (typeof $3Dmol === "undefined") { host.innerHTML = `<p class="empty" style="padding:20px">3D viewer could not load.</p>`; return; }
  if (!S.viewer) S.viewer = $3Dmol.createViewer(host, { backgroundColor: "#fbfcfd", antialias: true });
  const v = S.viewer;
  v.clear();
  let ta, tb;
  try { [ta, tb] = await Promise.all([getPDB(d.a.id), getPDB(d.b.id)]); }
  catch (e) { host.insertAdjacentHTML("beforeend", `<p class="empty" style="position:absolute;padding:20px">Structure files not found.</p>`); return; }
  if (S.data !== d) return;
  S.models.a = v.addModel(transformPDB(ta, d.tf.a), "pdb");
  S.models.b = v.addModel(transformPDB(tb, d.tf.b), "pdb");
  baseStyle();
  v.zoomTo(); v.render();
}
function baseStyle() {
  const v = S.viewer, showA = $("#showA").checked, showB = $("#showB").checked;
  v.removeAllShapes(); v.removeAllLabels();
  v.setStyle({ model: S.models.a }, showA ? { cartoon: { color: COL.ta, opacity: 0.9 } } : {});
  v.setStyle({ model: S.models.b }, showB ? { cartoon: { color: COL.tb, opacity: 0.9 } } : {});
}
function c1(model, resi) {
  const at = model.selectedAtoms({ resi, atom: "C1'" });
  return at.length ? { x: at[0].x, y: at[0].y, z: at[0].z } : null;
}
function show3D(res) {
  const d = S.data, v = S.viewer;
  if (!v || !S.models.a) return;
  baseStyle();
  if (!res) { v.zoomTo(); v.render(); return; }
  const side = res[0], n = +res.slice(1);
  const mSelf = side === "A" ? S.models.a : S.models.b, mOther = side === "A" ? S.models.b : S.models.a;
  const r = d.rdgBy[res];
  const stick = (m, resi, color, radius = 0.28) => v.addStyle({ model: m, resi }, { stick: { color, radius } });
  const focus = [{ model: mSelf, resi: n }];
  stick(mSelf, n, COL.sel, 0.34);
  v.addResLabels({ model: mSelf, resi: n }, { fontSize: 12, fontColor: "white", backgroundColor: COL.sel, backgroundOpacity: 0.85, showBackground: true });
  const p0 = c1(mSelf, n);
  const partners = [];
  if (r) {
    const part = m => m ? (side === "A" ? m[1] : m[0]) : 0;
    partners.push([part(r.mS), COL.rf], [part(r.mT), COL.st]);
    // residues of the base pairs used as evidence
    for (const s of d.selBy[res] || []) {
      if (!s.o) continue;
      const [i2, j2] = s.o[1];
      if (i2) { stick(S.models.a, i2, "#5d6b78", 0.18); focus.push({ model: S.models.a, resi: i2 }); }
      if (j2) { stick(S.models.b, j2, "#5d6b78", 0.18); focus.push({ model: S.models.b, resi: j2 }); }
    }
  } else {
    const pr = side === "A" ? d.pa_rfam[n] : d.pb_rfam[n];
    partners.push([pr, "#5d6b78"]);
  }
  for (const [q, color] of partners) {
    if (!q) continue;
    stick(mOther, q, color);
    focus.push({ model: mOther, resi: q });
    const p1 = c1(mOther, q);
    if (p0 && p1) v.addCylinder({ start: p0, end: p1, radius: 0.12, color, dashed: true, fromCap: 1, toCap: 1 });
  }
  v.zoomTo({ or: focus });
  v.zoom(0.6);
  v.render();
}

/* ---------- selection ---------- */
function selectResidue(res, fromRoute) {
  S.sel = res;
  markAlignments(res);
  evidence(res);
  show3D(res);
  if (S.renderRdgTable) S.renderRdgTable();
}

/* ---------- results ---------- */
function hbars(box, rows, max, unit = "") {
  for (const [label, val, color, extra] of rows) {
    const r = el("div", { class: "hbar" });
    const w = 100 * val / max;
    r.innerHTML = `<span>${label}</span><span class="track2"><span class="fill" style="width:${w}%;background:${color}"></span>
      <span class="lab" style="left:calc(${Math.min(w, 82)}% + 6px)">${fmt(val)}${unit}</span></span>`;
    hoverTip(r, `<b>${label}</b><br>${fmt(val)}${unit}${extra ? "<br>" + extra : ""}`);
    box.appendChild(r);
  }
}
function stackBar(box, segs, widthPct = 100) {
  const tot = segs.reduce((a, s) => a + s[1], 0);
  const bar = el("div", { class: "stack", style: `width:${widthPct}%` });
  for (const [label, v, c] of segs) {
    if (!v) continue;
    const i = el("i", { style: `width:${100 * v / tot}%;background:${c}` });
    hoverTip(i, `<b>${label}</b><br>${fmt(v)} of ${fmt(tot)}`);
    bar.appendChild(i);
  }
  box.appendChild(bar);
}
function legend(box, items) {
  box.appendChild(el("div", { class: "legend" }, items.map(([l, c]) => `<span><i class="sw" style="background:${c}"></i>${l}</span>`).join("")));
}
function drawResults(h) {
  // matchings
  let b = $("#chMatch"), m = h.matchings;
  stackBar(b, [["Rfam only", m.rfamOnly, COL.rf], ["in both alignments", m.shared, "#B8BFC7"], ["STAR3D only", m.star3dOnly, COL.st]]);
  legend(b, [[`Rfam only ${fmt(m.rfamOnly)}`, COL.rf], [`both ${fmt(m.shared)}`, "#B8BFC7"], [`STAR3D only ${fmt(m.star3dOnly)}`, COL.st]]);
  $("#noteMatch").textContent = `All matchings, including matchings of a residue to a gap: Rfam ${fmt(m.rfam)}, STAR3D ${fmt(m.star3d)}. Residue–residue matchings: Rfam ${fmt(h.residueMatchings.rfam)}, STAR3D ${fmt(h.residueMatchings.star3d)}, refined ${fmt(h.residueMatchings.refined)}.`;
  // RDG outcomes
  b = $("#chRdg");
  const types = ["paired ungapped", "paired gapped", "unpaired ungapped", "unpaired gapped"];
  const outs = [["Rfam", COL.rf], ["STAR3D", COL.st], ["unresolved", COL.un], ["no coordinates", COL.nc]];
  const o = h.rdgOutcomes, tots = types.map(t => outs.reduce((a, [k]) => a + (o[`${t} | ${k}`] || 0), 0)), mx = Math.max(...tots);
  types.forEach((t, k) => {
    const r = el("div", { class: "hbar" });
    r.innerHTML = `<span>${t} <span class="muted small">${fmt(tots[k])}</span></span><span></span>`;
    stackBar(r.lastChild, outs.map(([key, c]) => [`${t}: ${key}`, o[`${t} | ${key}`] || 0, c]), 100 * tots[k] / mx);
    b.appendChild(r);
  });
  legend(b, outs.map(([k, c]) => [`${k} ${fmt(types.reduce((a, t) => a + (o[`${t} | ${k}`] || 0), 0))}`, c]));
  $("#noteRdg").textContent = `${fmt(h.rdgs)} RDGs. Paired RDGs: support from base-pairing partners. Unpaired: the shorter distance (ungapped) or distance below c = ${h.cutoff} Å (gapped). Equal support leaves an RDG unresolved; then Rfam's matching is kept.`;
  // base pairs
  b = $("#chBp");
  const bp = h.bpConserved;
  hbars(b, [["Rfam", bp.rfam, COL.rf, `canonical ${fmt(h.bpCanonical.rfam)} · non-canonical ${fmt(h.bpNoncanonical.rfam)}`],
    ["STAR3D", bp.star3d, COL.st, `canonical ${fmt(h.bpCanonical.star3d)} · non-canonical ${fmt(h.bpNoncanonical.star3d)}`],
    ["Refined", bp.refined, COL.re, `canonical ${fmt(h.bpCanonical.refined)} · non-canonical ${fmt(h.bpNoncanonical.refined)}`]], h.bpA);
  $("#noteBp").textContent = `Of ${fmt(h.bpA)} base pairs in the RNA A structures (MC-Annotate, any class), the number whose two residues are matched to two residues forming a base pair in RNA B. Canonical: Rfam ${fmt(h.bpCanonical.rfam)}, STAR3D ${fmt(h.bpCanonical.star3d)}, refined ${fmt(h.bpCanonical.refined)}. Non-canonical: ${fmt(h.bpNoncanonical.rfam)}, ${fmt(h.bpNoncanonical.star3d)}, ${fmt(h.bpNoncanonical.refined)}.`;
  // refinement tiles
  b = $("#chRef");
  b.appendChild(el("div", { class: "tiles" }, `
    <div class="tile"><b>${fmt(h.pairsChanged)}</b><span>of ${fmt(h.pairs)} pairs changed</span></div>
    <div class="tile"><b>${fmt(h.refinedNotInRfam)}</b><span>refined matchings not in Rfam</span></div>
    <div class="tile"><b>${fmt(h.pairsMoreBp)} : ${fmt(h.pairsFewerBp)}</b><span>pairs with more : fewer base pairs kept than Rfam</span></div>`));
  $("#noteRef").textContent = `Median distance of residue–residue matchings in STAR3D's superposition: Rfam ${h.medianDistance.rfam} Å, STAR3D ${h.medianDistance.star3d} Å, refined ${h.medianDistance.refined} Å.`;
}

/* ---------- start ---------- */
async function main() {
  drawHero(); drawSteps();
  INDEX = await (await fetch("data/index.json")).json();
  const h = INDEX.headline;
  heroStats(h); drawFamilies(INDEX.families); drawFunnel(h); structTable(INDEX.structures); drawResults(h);
  renderPairList = pairList();
  $("#showA").onchange = $("#showB").onchange = () => show3D(S.sel);
  $("#resetView").onclick = () => { if (S.viewer) { S.viewer.zoomTo(); S.viewer.render(); } };
  window.addEventListener("hashchange", route);
  window.addEventListener("resize", () => S.viewer && S.viewer.resize());
  if (!route()) {
    const first = INDEX.pairs.find(p => p.id === "P00181") || INDEX.pairs[0];
    await loadPair(first.id);
    selectResidue("A85");
  }
}
main().catch(e => { console.error(e); document.body.insertAdjacentHTML("afterbegin", `<p style="padding:20px;color:#b00">Could not load the data: ${esc(e.message)}</p>`); });
