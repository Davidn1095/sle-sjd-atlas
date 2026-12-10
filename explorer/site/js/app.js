// Atlas explorer: views and drawing. Data formats and decoding: data.js; data build: explorer/build_data.py.
import { loadBytes, loadJSON, parseCells, parseGene, rowsOf } from "./data.js";

const main = document.getElementById("main");
const S = { meta: null, cells: null, de: {}, deIndex: {}, comp: null, gsea: null, genes: new Map(), geneLower: null };
const TITLE = "Single-cell atlas of systemic lupus erythematosus and Sjögren's disease";
const CONTRASTS = [
  { key: "SLE_vs_HC", label: "SLE vs HC" },
  { key: "SjD_vs_HC", label: "SjD vs HC" },
  { key: "SLE_vs_SjD", label: "SLE vs SjD" },
];
const TIPS = { // header tooltips, from the manuscript's Methods
  difference: "log2FC of SLE vs HC minus log2FC of SjD vs HC, each disease against the controls of its own datasets",
  class: "Genes differentially expressed in either disease: higher in SLE or SjD if adjusted P < 0.05 and |difference| ≥ 1, equivalent if adjusted equivalence P < 0.05 (margin 1 log2FC), same direction if neither but adjusted P < 0.05 against controls in both diseases with the same sign, otherwise inconclusive",
  composition: "scCODA log2 fold change, shown only where the change is credible with every reference cell type",
  nes: "Normalised enrichment score: positive, the gene set is higher in the first group named; negative, lower",
};
const ZERO = "#e6e6e6";                                   // cells with no expression
const RAMP = ["#9ecae1", "#2171b5", "#08306b"];            // expressing cells, low to the 99th percentile
const DOT_LOW = "#e5e5e5", DOT_HIGH = "#08306b";           // mean expression, as the supplementary dot plot
const POS = "#B2182B", NEG = "#2166AC";                    // increased and decreased against controls (manuscript figures)
// the SLE vs SjD contrast has its own colours, those of the two diseases: nothing increases or decreases between them
const diseaseColour = (d) => S.meta.condition_colors[S.meta.conditions.indexOf(d)];
const isDiseases = (contrast) => contrast === "SLE vs SjD";
const scaleOf = (contrast) => (isDiseases(contrast) ? [diseaseColour("SjD"), diseaseColour("SLE")] : [NEG, POS]); // [negative end, positive end]
const shadeOf = (contrast, v) => (isDiseases(contrast) ? (v > 0 ? "hsle" : "hsjd") : v > 0 ? "up" : "down");      // cell shading
const SOURCES = { // url: where the data used can be obtained
  GSE174188: { url: "https://explore.data.humancellatlas.org/projects/9fc0064b-84ce-40a5-a768-e6eb3d364ee0", ref: "Perez et al. 2022", doi: "10.1126/science.abf1970" },
  GSE135779: { url: "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135779", ref: "Nehar-Belaid et al. 2020", doi: "10.1038/s41590-020-0743-0" },
  GSE253568: { url: "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253568", ref: "McDermott et al. 2025", doi: "10.1016/j.jaut.2025.103419" },
  GSE316482: { url: "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316482", ref: "GEO record only", doi: null },
  HRA003613: { url: "https://zenodo.org/records/10884425", ref: "Xiang et al. 2023", doi: "10.1016/j.isci.2023.107943" },
};

// ---------- small helpers ----------
function el(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v === undefined || v === null) continue;
    if (k === "class") e.className = v;
    else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (v !== undefined && v !== null) e.setAttribute(k, v);
  }
  for (const k of kids.flat()) if (k !== null && k !== undefined && k !== false) e.append(k.nodeType ? k : document.createTextNode(String(k)));
  return e;
}
const svgNS = "http://www.w3.org/2000/svg";
function sv(tag, attrs = {}, text) {
  const e = document.createElementNS(svgNS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text !== undefined) e.textContent = text;
  return e;
}
const missing = (v) => v === null || v === undefined || (typeof v === "number" && Number.isNaN(v));
const sig = (p) => !missing(p) && p < 0.05; // adjusted P < 0.05; a missing adjusted P (gene removed by independent filtering) is not
function num(v, d = 3) { return missing(v) ? "" : typeof v === "number" ? v.toFixed(d) : String(v); }
function pval(v) { return missing(v) ? "" : v === 0 ? "0" : v < 1e-3 ? v.toExponential(1) : v.toFixed(3); }
function hex(c) { return [1, 3, 5].map((i) => parseInt(c.slice(i, i + 2), 16)); }
function mix(stops, t) { // colour at t in [0, 1] along evenly spaced stops
  t = Math.max(0, Math.min(1, t));
  const s = stops.map(hex), x = t * (s.length - 1), i = Math.min(s.length - 2, Math.floor(x)), f = x - i;
  return `rgb(${s[i].map((v, j) => Math.round(v + (s[i + 1][j] - v) * f)).join(",")})`;
}
const ACRONYMS = new Set(["tnfa", "nfkb", "jak", "akt", "mtor", "uv", "dna", "myc", "kras", "tgf", "wnt", "ifn"]);
function prettySet(s) { // HALLMARK_TNFA_SIGNALING_VIA_NFKB -> TNFA signaling via NFKB
  const w = s.replace(/^HALLMARK_/, "").toLowerCase().split("_")
    .map((x) => (ACRONYMS.has(x) || /\d/.test(x) ? x.toUpperCase() : x === "dn" ? "down" : x));
  w[0] = w[0].charAt(0).toUpperCase() + w[0].slice(1);
  return w.join(" ");
}
function fail(e) { main.replaceChildren(el("p", { class: "err" }, `Error: ${e.message}`)); console.error(e); }
function setActive(view) { document.querySelectorAll("nav a").forEach((a) => a.classList.toggle("active", a.dataset.view === view)); }
let redraw = null;
window.addEventListener("resize", () => { if (redraw) redraw(); });

// ---------- data on demand ----------
async function getCells() { if (!S.cells) S.cells = parseCells(await loadBytes("data/cells.bin.gz")); return S.cells; }
async function getDE(key) {
  if (!S.de[key]) {
    const rows = rowsOf(await loadJSON(`data/de_${key}.json.gz`));
    const idx = new Map();
    rows.forEach((r, i) => { if (!idx.has(r.gene)) idx.set(r.gene, []); idx.get(r.gene).push(i); });
    S.de[key] = rows; S.deIndex[key] = idx;
  }
  return S.de[key];
}
async function getComposition() { if (!S.comp) S.comp = rowsOf(await loadJSON("data/composition.json.gz")); return S.comp; }
async function getGSEA() { if (!S.gsea) S.gsea = rowsOf(await loadJSON("data/gsea.json.gz")); return S.gsea; }
async function getGene(i) {
  if (!S.genes.has(i)) {
    const g = parseGene(await loadBytes(`data/genes/${i}.bin.gz`));
    const sorted = Float32Array.from(g.val).sort();
    g.cap = sorted.length ? sorted[Math.max(0, Math.ceil(0.99 * sorted.length) - 1)] : 0; // 99th percentile of expressing cells
    if (!(g.cap > 0)) g.cap = g.vmax;
    g.order = Array.from(g.val.keys()).sort((a, b) => g.val[a] - g.val[b]);          // highest drawn last
    S.genes.set(i, g);
  }
  return S.genes.get(i);
}
function geneIndex(symbol) {
  if (!S.geneLower) S.geneLower = new Map(S.meta.genes.map((g, i) => [g.toLowerCase(), i]));
  return S.geneLower.get(symbol.toLowerCase());
}

// ---------- tables ----------
// columns: [{key, label, fmt(value, row), cls(row), title(row), left}]. Click a header to sort.
function table(columns, rows, { limit = 2000, sortKey = null, sortDir = 1, compact = false, tall = false, height = null, maxHeight = null, fill = false, rank = null, onRowClick = null, isSelected = null, groups = null } = {}) {
  let key = sortKey, dir = sortDir, trs = [];
  const wrap = el("div");
  const rowClass = (row) => (onRowClick ? (isSelected && isSelected(row) ? "click sel" : "click") : null);
  wrap.highlight = () => { for (const [tr, row] of trs) tr.className = rowClass(row); };
  function draw() {
    let r = rows;
    if (key || rank) {
      r = rows.slice().sort((a, b) => {
        if (rank) { const d = rank(a) - rank(b); if (d) return d; }
        if (!key) return 0;
        const x = a[key], y = b[key];
        if (x === y) return 0;
        if (missing(x)) return 1;
        if (missing(y)) return -1;
        return (x < y ? -1 : 1) * dir;
      });
    }
    const head = el("tr", {}, columns.map((c) => el("th", {
      class: [c.left ? "l" : "", c.gs ? "gs" : "", c.colClass || ""].filter(Boolean).join(" "), title: c.tip || "Click to sort",
      onclick: () => { if (key === c.key) dir = -dir; else { key = c.key; dir = 1; } draw(); },
    }, c.label.split("\n").flatMap((line, i) => (i ? [el("br"), line] : [line])), key === c.key ? (dir > 0 ? " ▲" : " ▼") : "")));
    trs = [];
    const body = r.slice(0, limit).map((row) => {
      const tr = el("tr", { class: rowClass(row), tabindex: onRowClick ? 0 : null, onclick: onRowClick ? () => onRowClick(row) : null,
        onkeydown: onRowClick ? (e) => { if (e.key === "Enter") onRowClick(row); } : null }, columns.map((c) =>
        el("td", { class: [c.left ? "l" : "", c.gs ? "gs" : "", c.colClass || "", c.cls ? c.cls(row) : ""].filter(Boolean).join(" ") || null, title: c.title ? c.title(row) : null },
          c.fmt ? c.fmt(row[c.key], row) : row[c.key])));
      trs.push([tr, row]);
      return tr;
    });
    wrap.replaceChildren(el("div", { class: ["tablewrap", compact && !fill ? "fit" : "", tall ? "tall" : ""].filter(Boolean).join(" "), style: height ? `height:${height}px;max-height:none` : maxHeight ? `max-height:${maxHeight}px` : null }, el("table", { class: [compact ? "compact" : "", fill ? "fill" : ""].filter(Boolean).join(" ") || null }, el("thead", {}, groups ? el("tr", { class: "group" }, groups.map((g) => el("th", { colspan: g.span, class: ["group", g.label ? "" : "blank", g.label ? "gs" : ""].filter(Boolean).join(" "), title: g.tip || null }, g.label))) : null, head), el("tbody", {}, body))));
  }
  draw();
  return wrap;
}
function downloadCSV(name, columns, rows) {
  const q = (v) => {
    if (missing(v)) return "";
    const s = String(v);
    return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const text = [columns.map((c) => q(c.label)).join(","), ...rows.map((r) => columns.map((c) => q(c.get ? c.get(r) : r[c.key])).join(","))].join("\n");
  const a = el("a", { href: URL.createObjectURL(new Blob([text], { type: "text/csv" })), download: name });
  document.body.append(a); a.click(); a.remove();
}

// ---------- gene search ----------
function searchBox(initial, onPick) {
  const input = el("input", { type: "text", placeholder: "Gene symbol, e.g. IFI27", value: initial || "", autocomplete: "off", spellcheck: "false", "aria-label": "Gene symbol" });
  const box = el("div", { class: "suggest", style: "display:none" });
  const go = (g) => { box.style.display = "none"; onPick(g); };
  const submit = () => {
    const q = input.value.trim();
    if (!q) return;
    if (geneIndex(q) !== undefined) return go(q);
    const h = box.querySelector("div");
    go(h ? h.textContent : q);
  };
  input.addEventListener("input", () => {
    const q = input.value.trim().toLowerCase();
    if (!q) { box.style.display = "none"; return; }
    const rank = (g) => { const x = g.toLowerCase(); return x === q ? 0 : x.startsWith(q) ? 1 : 2; };
    const hits = S.meta.genes.filter((g) => g.toLowerCase().includes(q))
      .sort((a, b) => rank(a) - rank(b) || (a < b ? -1 : a > b ? 1 : 0)).slice(0, 30);
    box.replaceChildren(...hits.map((g) => el("div", { onmousedown: () => go(g) }, g)));
    box.style.display = hits.length ? "block" : "none";
  });
  input.addEventListener("keydown", (e) => { if (e.key === "Enter") submit(); });
  input.addEventListener("blur", () => setTimeout(() => { box.style.display = "none"; }, 150));
  return el("div", { class: "searchbox" }, input, box, el("button", { onclick: submit }, "Show"));
}

// ---------- UMAP drawing ----------
let ORDER = null;
function perm(n) { // fixed pseudo-random drawing order, so no group is always drawn on top
  const p = new Uint32Array(n); for (let i = 0; i < n; i++) p[i] = i;
  let s = 42;
  for (let i = n - 1; i > 0; i--) { s = (Math.imul(s, 1664525) + 1013904223) >>> 0; const j = s % (i + 1); [p[i], p[j]] = [p[j], p[i]]; }
  return p;
}
function frame(canvas, cells) {
  const dpr = window.devicePixelRatio || 1, w = canvas.clientWidth || 500;
  canvas.width = Math.round(w * dpr); canvas.height = Math.round(w * dpr);
  const ctx = canvas.getContext("2d");
  ctx.fillStyle = "#fff"; ctx.fillRect(0, 0, canvas.width, canvas.height);
  if (!cells.bounds) {
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let i = 0; i < cells.n; i++) { x0 = Math.min(x0, cells.x[i]); x1 = Math.max(x1, cells.x[i]); y0 = Math.min(y0, cells.y[i]); y1 = Math.max(y1, cells.y[i]); }
    cells.bounds = { x0, x1, y0, y1 };
  }
  const { x0, x1, y0, y1 } = cells.bounds;
  const pad = 0.03 * canvas.width, sc = (canvas.width - 2 * pad) / Math.max(x1 - x0, y1 - y0);
  const ox = (canvas.width - 2 * pad - (x1 - x0) * sc) / 2, oy = (canvas.height - 2 * pad - (y1 - y0) * sc) / 2;
  const r = Math.max(1.5, 1.7 * dpr * Math.min(1, w / 600) + 0.3);
  if (!ORDER) ORDER = perm(cells.n);
  const f = { ctx, r, px: (i) => pad + ox + (cells.x[i] - x0) * sc - r / 2, py: (i) => canvas.height - pad - oy - (cells.y[i] - y0) * sc - r / 2 };
  canvas._frame = f; // the hover label finds the cell under the pointer with it
  return f;
}
const FADE = "#f3f3f3"; // cells outside the highlighted cell type, or outside the legend entry under the pointer
function drawCategories(canvas, cells, codes, colors, focus = -1, hi = -1) {
  // focus: the cell type chosen in the table controls; hi: the legend entry under the pointer (-1: none)
  const { ctx, px, py, r } = frame(canvas, cells);
  const on = (i) => (focus < 0 || cells.cellType[i] === focus) && (hi < 0 || codes[i] === hi);
  if (focus >= 0 || hi >= 0) { // faded cells first, the highlighted ones on top
    ctx.fillStyle = FADE;
    for (const i of ORDER) if (!on(i)) ctx.fillRect(px(i), py(i), r, r);
  }
  for (const i of ORDER) {
    if (!on(i)) continue;
    ctx.fillStyle = colors[codes[i]]; ctx.fillRect(px(i), py(i), r, r);
  }
}
// hover label of a UMAP: the name of the cell under the pointer (the nearest cell within 6 px), with its colour, next to
// the pointer. labelOf(i): [colour, name] of cell i; one label element for the page, fixed to the window
let TIP = null;
const hideTip = () => { if (TIP) TIP.style.display = "none"; };
function attachHover(canvas, cells, labelOf) {
  let pending = false;
  canvas.addEventListener("mouseleave", hideTip);
  canvas.addEventListener("mousemove", (e) => {
    if (pending) return;
    pending = true;
    const show = () => {
      pending = false;
      const f = canvas._frame;
      if (!f) return;
      const b = canvas.getBoundingClientRect(), k = canvas.width / b.width;
      const mx = (e.clientX - b.left) * k, my = (e.clientY - b.top) * k;
      let best = -1, bd = (6 * k) ** 2;
      for (let i = 0; i < cells.n; i++) {
        const dx = f.px(i) + f.r / 2 - mx, dy = f.py(i) + f.r / 2 - my, d = dx * dx + dy * dy;
        if (d < bd) { bd = d; best = i; }
      }
      if (best < 0) return hideTip();
      if (!TIP) { TIP = el("div", { class: "umaptip" }); document.body.append(TIP); }
      const [col, name] = labelOf(best);
      TIP.replaceChildren(el("span", { class: "key", style: `background:${col}` }), document.createTextNode(name));
      TIP.style.left = `${e.clientX + 12}px`; TIP.style.top = `${e.clientY + 12}px`;
      TIP.style.display = "block";
    };
    if (window.requestAnimationFrame) window.requestAnimationFrame(show); else show();
  });
}
const cellTypeLabel = (cells) => (i) => [S.meta.cell_type_colors[cells.cellType[i]], S.meta.cell_types[cells.cellType[i]]];
function drawExpression(canvas, cells, gene, focus = -1) {
  const { ctx, px, py, r } = frame(canvas, cells);
  const inFocus = (i) => focus < 0 || cells.cellType[i] === focus;
  if (focus >= 0) {
    ctx.fillStyle = FADE;
    for (const i of ORDER) if (!inFocus(i)) ctx.fillRect(px(i), py(i), r, r);
  }
  ctx.fillStyle = ZERO;
  for (const i of ORDER) if (inFocus(i)) ctx.fillRect(px(i), py(i), r, r);
  const lut = Array.from({ length: 101 }, (_, k) => mix(RAMP, k / 100));
  for (const k of gene.order) {
    const i = gene.idx[k];
    if (!inFocus(i)) continue;
    ctx.fillStyle = lut[Math.round(Math.min(1, gene.val[k] / gene.cap) * 100)];
    ctx.fillRect(px(i), py(i), r, r);
  }
}
function legend(labels, colors) {
  return el("div", { class: "legend" }, labels.map((l, i) => el("span", {}, el("span", { class: "key", style: `background:${colors[i]}` }), l)));
}
function categoryChoice(cells, v) {
  const m = S.meta;
  return v === "Condition" ? [cells.condition, m.conditions, m.condition_colors]
    : v === "Dataset" ? [cells.dataset, m.datasets, m.dataset_colors] : [cells.cellType, m.cell_types, m.cell_type_colors];
}

// ---------- shared: "Cells coloured by" selector; the choice is kept across pages and genes ----------
const H = { root: null, maps: null, de: null, gene: null, seq: 0, redraw: null, colourBy: "Cell type" };
function colourChoice(canvas, cells, focus = () => -1) {
  const select = el("select", { "aria-label": "Colour by" }, ["Cell type", "Condition", "Dataset"].map((v) => el("option", { value: v }, v)));
  select.value = H.colourBy;
  const leg = el("div", { class: "legendbox" });
  const draw = () => {
    const [codes, labels, colors] = categoryChoice(cells, select.value);
    drawCategories(canvas, cells, codes, colors, focus());
    const lg = legend(labels, colors);
    // the pointer on a legend entry keeps that entry's colour and turns the other cells grey; leaving it restores the plot
    Array.from(lg.children).forEach((item, q) => {
      item.addEventListener("mouseenter", () => drawCategories(canvas, cells, codes, colors, focus(), q));
      item.addEventListener("mouseleave", () => drawCategories(canvas, cells, codes, colors, focus()));
    });
    leg.replaceChildren(lg);
  };
  select.addEventListener("change", () => { H.colourBy = select.value; draw(); });
  attachHover(canvas, cells, (i) => { const [codes, labels, colors] = categoryChoice(cells, select.value); return [colors[codes[i]], labels[codes[i]]]; });
  return { select, leg, draw };
}

// ---------- home ----------
async function viewHome() {
  const m = S.meta, t = rowsOf(m.table1);
  const donors = t.reduce((a, r) => a + r.cases + r.controls, 0);
  const figures = [[m.n_cells_analysed, "blood cells"], [donors, "donors"], [t.length, "datasets"], [m.cell_types.length, "cell types"]];
  const canvas = el("canvas", { class: "umap home", "aria-label": "UMAP of the atlas" });
  const umap = el("div", { class: "umapblock" });
  let datasets;
  const pDE = el("canvas", { class: "previewumap", "aria-label": "Preview of Differential expression" });
  const pPW = el("div", { class: "previewplot" }), pCO = el("div", { class: "previewplot" });
  const card = (href, name, preview) => el("a", { class: "card", href },
    el("div", { class: "preview" }, preview), el("div", { class: "cardname" }, el("span", {}, name), el("span", { class: "arrow" }, "→")));
  main.replaceChildren(
    el("div", { class: "hometop" },
      el("div", { class: "homeleft" },
        el("h1", { class: "hometitle" }, TITLE),
        el("div", { class: "homesearch" }, searchBox("", (g) => { // opens Differential expression with the gene, the table filtered to it
          const gi = geneIndex(g), name = gi === undefined ? g : m.genes[gi];
          H.filterGene = name;
          location.hash = `#/gene/${encodeURIComponent(name)}`;
        })),
        el("div", { class: "figures" }, figures.map(([v, l]) => el("div", { class: "figure" }, el("div", { class: "num" }, v.toLocaleString("en-US")), el("div", { class: "lab" }, l)))),
        datasets = table([
          { key: "label", label: "Dataset", left: true, fmt: (v) => el("a", { href: SOURCES[v].url, target: "_blank", rel: "noopener" }, v) },
          { key: "disease", label: "Disease", left: true }, { key: "cases", label: "Cases" }, { key: "controls", label: "Controls" },
          { key: "cells_analysed", label: "Cells", fmt: (v) => v.toLocaleString("en-US") },
          { key: "label", label: "Reference", left: true, fmt: (v) => (SOURCES[v].doi
            ? el("a", { href: `https://doi.org/${SOURCES[v].doi}`, target: "_blank", rel: "noopener" }, SOURCES[v].ref) : SOURCES[v].ref) },
        ], t, { limit: 10, compact: true, fill: true })),
      umap),
    el("div", { class: "cards" },
      card("#/de", "Differential expression", pDE), card("#/pathways", "Pathway enrichment", pPW), card("#/composition", "Cell-type composition", pCO)));
  const [cells, gsea, comp] = await Promise.all([getCells(), getGSEA(), getComposition()]);
  const cc = colourChoice(canvas, cells);
  umap.replaceChildren(el("div", { class: "panelhead" }, el("h3", {}, "Cells coloured by"), cc.select), canvas, cc.leg);
  const hm = heatmapSVG(gsea, "SLE vs HC", fig4Layout(gsea), { labels: false });
  // the whole heatmap scaled to the preview area (its own class: the plot class sets height: auto, which crops it)
  hm.setAttribute("class", "previewsvg"); hm.setAttribute("width", "100%"); hm.setAttribute("height", PREVIEW_H); hm.setAttribute("preserveAspectRatio", "none");
  pPW.replaceChildren(hm);
  pCO.replaceChildren(compositionSVG(comp, { width: 400, height: PREVIEW_H, labels: false }));
  // the UMAP, square and right-aligned, ends level with the bottom edge of the datasets table: its size is measured
  // once the page is laid out (the default size stays when the columns are stacked)
  const box = datasets.children[0];
  const fit = () => {
    canvas.style.width = canvas.style.height = ""; cc.leg.style.maxWidth = "";
    if (!box.getBoundingClientRect || !canvas.getBoundingClientRect) return;
    const t = box.getBoundingClientRect(), c = canvas.getBoundingClientRect(), s = Math.round(t.bottom - c.top);
    if (c.left >= t.right && s >= 200 && s < c.width) {
      canvas.style.width = canvas.style.height = `${s}px`;
      cc.leg.style.maxWidth = `${s}px`;
    }
  };
  redraw = () => { fit(); cc.draw(); drawCategories(pDE, cells, cells.cellType, m.cell_type_colors); };
  redraw();
  if (document.fonts && document.fonts.ready) document.fonts.ready.then(() => { if (main.className === "home") redraw(); });
}
const PREVIEW_H = 154; // drawing height inside the 170 px preview area of a card (8 px padding above and below)

// ---------- differential expression: table (top) and gene panel (below) ----------
// The page is built once and kept while other pages are shown: picking a gene (a table row, or Enter in the Gene box on
// an exact symbol) only redraws the gene panel and changes the address with pushState, so the table keeps its controls,
// sorting and scroll position.
async function viewDE({ gene = "", ct = null, contrast = null } = {}) {
  if (!H.root) {
    H.maps = el("div", { class: "genecol" });
    await getMerged(); // the cell type list of the page comes from the results
    H.de = deTable(ct, contrast);
    H.root = el("div", {}, el("h1", {}, "Differential expression"), el("div", { class: "degrid" }, H.de.node, H.maps));
    main.replaceChildren(H.root);
    H.gene = undefined;
    await H.de.update();
  } else {
    if (main.children[0] !== H.root) main.replaceChildren(H.root);
    if (ct || contrast) await H.de.set(ct, contrast);
  }
  if (H.filterGene) { await H.de.setGene(H.filterGene); H.filterGene = null; } // from the home search
  redraw = () => { if (H.redraw) H.redraw(); };
  await showGene(gene);
  redraw();
}

function pickGene(g) { // no page change
  const gi = geneIndex(g);
  const name = gi === undefined ? g : S.meta.genes[gi];
  const hash = `#/gene/${encodeURIComponent(name)}`;
  if (location.hash !== hash) { history.pushState(null, "", hash); lastHash = hash; }
  return showGene(name);
}

// ---------- differential expression table ----------
// One row per gene and cell type tested in any contrast, with the three contrasts as columns. The contrast selector sets
// which contrast the adjusted P, log2 fold change and differentially expressed filters apply to.
const SLOT = { SLE_vs_HC: "sle", SjD_vs_HC: "sjd", SLE_vs_SjD: "ind" };
const CSV_DE = [["base_mean", "Base mean"], ["log2fc", "log2FC"], ["log2fc_se", "log2FC SE"], ["stat", "Wald statistic"], ["p", "P"],
  ["padj", "Adjusted P"], ["deg", "DEG"], ["cases", "Cases"], ["controls", "Controls"], ["design", "Design"]];
const CSV_IND = [["log2fc_sle", "log2FC SLE"], ["log2fc_se_sle", "log2FC SE SLE"], ["log2fc_sjd", "log2FC SjD"], ["log2fc_se_sjd", "log2FC SE SjD"],
  ["diff", "Difference (SLE - SjD)"], ["se", "Difference SE"], ["z", "z"], ["p", "P"], ["padj", "Adjusted P"], ["p_tost", "Equivalence P"],
  ["padj_tost", "Adjusted equivalence P"], ["deg_sle", "DEG in SLE"], ["deg_sjd", "DEG in SjD"], ["class", "Class"]];
const DE_CSV = [
  { label: "Cell type", get: (r) => r.cell_type }, { label: "Gene", get: (r) => r.gene },
  ...CSV_DE.map(([k, l]) => ({ label: `SLE vs HC ${l}`, get: (r) => r.sle?.[k] })),
  ...CSV_DE.map(([k, l]) => ({ label: `SjD vs HC ${l}`, get: (r) => r.sjd?.[k] })),
  ...CSV_IND.map(([k, l]) => ({ label: `SLE vs SjD ${l}`, get: (r) => r.ind?.[k] })),
];
async function getMerged() {
  if (!S.merged) {
    const parts = await Promise.all(CONTRASTS.map((c) => getDE(c.key)));
    const byKey = new Map(), rows = [], rank = new Map(S.meta.cell_types.map((c, i) => [c, i]));
    CONTRASTS.forEach((c, j) => parts[j].forEach((r) => {
      const k = `${r.cell_type}\t${r.gene}`;
      let m = byKey.get(k);
      if (!m) { m = { gene: r.gene, cell_type: r.cell_type, ct_rank: rank.get(r.cell_type), sle: null, sjd: null, ind: null }; byKey.set(k, m); rows.push(m); }
      m[SLOT[c.key]] = r;
    }));
    for (const m of rows) {
      m.sle_lfc = m.sle ? m.sle.log2fc : null; m.sjd_lfc = m.sjd ? m.sjd.log2fc : null;
      m.diff = m.ind ? m.ind.diff : null; m.cls = m.ind ? m.ind.class : null;
      m.padj_sle = m.sle ? m.sle.padj : null; m.padj_sjd = m.sjd ? m.sjd.padj : null; m.padj_ind = m.ind ? m.ind.padj : null;
    }
    S.merged = rows;
    const withResults = new Set(rows.map((r) => r.cell_type));
    S.deCellTypes = S.meta.cell_types.filter((c) => withResults.has(c)); // a cell type without results (HSPC) is left out
  }
  return S.merged;
}

function deTable(ctInit, contrastInit) {
  const m = S.meta, ALL = "all";
  const ct = el("select", { "aria-label": "Cell type" }, el("option", { value: ALL }, "All cell types"), S.deCellTypes.map((c) => el("option", { value: c }, c)));
  const geneF = el("input", { type: "text", size: 10, autocomplete: "off", spellcheck: "false", "aria-label": "Gene" });
  geneF.addEventListener("keydown", (e) => { if (e.key === "Enter" && geneIndex(geneF.value.trim()) !== undefined) pickGene(geneF.value.trim()); });
  geneF.addEventListener("input", () => { if (geneIndex(geneF.value.trim()) !== undefined) pickGene(geneF.value.trim()); }); // exact symbol: show it
  const clsSel = el("select", { "aria-label": "Class" }, [["all", "All"], ["Equivalent", "Equivalent"], ["Higher in SLE", "Higher in SLE"],
    ["Higher in SjD", "Higher in SjD"], ["Same direction", "Same direction"], ["Inconclusive", "Inconclusive"]].map(([v, l]) => el("option", { value: v }, l)));
  const contrast = el("select", { "aria-label": "Contrast" }, CONTRASTS.map((c) => el("option", { value: c.key }, c.label)));
  const lfcF = el("input", { type: "number", step: "any", min: 0, style: "width:5em", "aria-label": "Minimum absolute log2 fold change" });
  const lfcLabel = el("span", {}, "|log2FC| ≥ ");
  const padjF = el("input", { type: "number", step: "any", min: 0, style: "width:6em", "aria-label": "Maximum adjusted P" });
  const degF = el("input", { type: "checkbox", "aria-label": "Differentially expressed only" });
  const degLabel = el("span", {}, "Differentially expressed only");
  const dl = el("button", {}, "Download CSV");
  const reset = el("button", {}, "Reset");
  const out = el("div");
  const setControls = (c, k) => {
    if (c && [ALL, ...S.deCellTypes].includes(c)) ct.value = c;
    if (k && SLOT[k]) contrast.value = k;
  };
  setControls(ctInit, contrastInit);
  let shown = [], current = null, allSameFor; // allSameFor: the gene for which every row shown is that gene's ("" if none)
  const shade = (slot, x, v) => (x && sig(x.padj) ? shadeOf(slot === "ind" ? "SLE vs SjD" : "", v) : "");
  // the rows of the gene shown in the right column are framed, unless every row of the table is that gene's
  let checkedFor = null;
  const isSelected = (r) => {
    if (checkedFor !== H.gene) { checkedFor = H.gene; allSameFor = shown.length && shown.every((x) => x.gene === H.gene) ? H.gene : ""; }
    return r.gene === H.gene && allSameFor !== H.gene;
  };
  const lfcCol = (slot, key, label, isDeg) => ({ key, label, gs: true, fmt: (v) => num(v, 2),
    cls: (r) => [shade(slot, r[slot], r[key]), r[slot] && isDeg(r[slot]) ? "deg" : ""].join(" ").trim() });
  const cols = [
    { key: "gene", label: "Gene", left: true, cls: () => "gene" },
    { key: "ct_rank", label: "Cell type", left: true, fmt: (v, r) => r.cell_type },
    lfcCol("sle", "sle_lfc", "log2FC", (x) => x.deg), { key: "padj_sle", label: "adj. P", fmt: pval },
    lfcCol("sjd", "sjd_lfc", "log2FC", (x) => x.deg), { key: "padj_sjd", label: "adj. P", fmt: pval },
    { ...lfcCol("ind", "diff", "Difference", (x) => x.class.startsWith("Higher")), tip: TIPS.difference }, { key: "padj_ind", label: "adj. P", fmt: pval },
    { key: "cls", label: "Class", left: true, colClass: "classcol", tip: TIPS.class, fmt: (v) => v || "–" },
  ];
  const groups = [{ label: "", span: 2 }, { label: "SLE vs HC", span: 2 }, { label: "SjD vs HC", span: 2 }, { label: "SLE vs SjD", span: 3 }];
  async function update() {
    const rows = await getMerged();
    const slot = SLOT[contrast.value], ind = slot === "ind";
    degLabel.textContent = ind ? "With a class only" : "Differentially expressed only";
    lfcLabel.textContent = ind ? "|Difference| ≥ " : "|log2FC| ≥ ";
    const lfcOf = (r) => (ind ? r.ind.diff : r[slot].log2fc);
    const g = geneF.value.trim().toLowerCase(), p = parseFloat(padjF.value), l = parseFloat(lfcF.value), cl = clsSel.value;
    shown = rows.filter((r) => (ct.value === ALL || r.cell_type === ct.value) && (!g || r.gene.toLowerCase().includes(g))
      && (cl === "all" || (r.ind && r.ind.class === cl))
      && (Number.isNaN(p) || (r[slot] && !missing(r[slot].padj) && r[slot].padj <= p))
      && (Number.isNaN(l) || (r[slot] && Math.abs(lfcOf(r)) >= l))
      && (!degF.checked || (r[slot] && (ind ? r.ind.class !== "" : r[slot].deg))));
    checkedFor = null;
    if (!shown.length) { current = null; out.replaceChildren(el("div", { class: "empty" }, "No results")); return; }
    // with text in the Gene box: exact name first, then names starting with the text, then names containing it
    const rank = g ? (r) => { const x = r.gene.toLowerCase(); return x === g ? 0 : x.startsWith(g) ? 1 : 2; } : null;
    current = table(cols, shown, { sortKey: `padj_${slot}`, sortDir: 1, compact: true, tall: true, rank, groups,
      onRowClick: (r) => pickGene(r.gene), isSelected });
    out.replaceChildren(current);
  }
  [ct, contrast, degF, clsSel].forEach((e) => e.addEventListener("change", update));
  ct.addEventListener("change", () => { if (H.redraw) H.redraw(); }); // the UMAPs highlight the chosen cell type
  reset.addEventListener("click", async () => {
    ct.value = ALL; contrast.value = CONTRASTS[0].key; clsSel.value = "all";
    geneF.value = ""; lfcF.value = ""; padjF.value = ""; degF.checked = false;
    await update();
    if (H.redraw) H.redraw();
  });
  [geneF, padjF, lfcF].forEach((e) => e.addEventListener("input", update));
  dl.addEventListener("click", () => downloadCSV(`differential_expression_${ct.value === ALL ? "all_cell_types" : ct.value}.csv`.replace(/[^A-Za-z0-9_.-]+/g, "_"), DE_CSV, shown));
  const key = el("div", { class: "legend tablekey" },
    el("span", {}, el("span", { class: "swatch up" }), "adjusted P < 0.05, increased"),
    el("span", {}, el("span", { class: "swatch down" }), "adjusted P < 0.05, decreased"),
    el("span", {}, el("span", { class: "swatch hsle" }), "adjusted P < 0.05, higher in SLE"),
    el("span", {}, el("span", { class: "swatch hsjd" }), "adjusted P < 0.05, higher in SjD"),
    el("span", {}, el("b", {}, "bold"), " adjusted P < 0.05 and |log2FC| ≥ 1"));
  const node = el("div", { class: "detable" },
    el("div", { class: "controls" }, el("label", {}, "Cell type ", ct), el("label", {}, "Gene ", geneF), el("label", {}, "Class ", clsSel)),
    el("div", { class: "controls filtergroup" }, el("label", {}, "Filter on ", contrast), el("label", {}, lfcLabel, lfcF),
      el("label", {}, "Adjusted P ≤ ", padjF), el("label", {}, degF, " ", degLabel), dl, reset),
    out, key);
  const focus = () => (ct.value === ALL ? -1 : m.cell_types.indexOf(ct.value));
  return { node, update, focus, highlight: () => { if (current) current.highlight(); }, set: async (c, k) => { setControls(c, k); await update(); if (H.redraw) H.redraw(); },
    setGene: async (g) => { geneF.value = g; await update(); } };
}

// ---------- right column: gene name, the two UMAPs with their headings, the colour legend and the dot plot ----------
async function showGene(symbol) {
  const m = S.meta, gi = symbol ? geneIndex(symbol) : undefined;
  if (gi !== undefined) symbol = m.genes[gi]; // canonical symbol, whatever the case typed
  if (symbol && symbol === H.gene) return;
  const seq = ++H.seq;
  H.gene = symbol || null;
  H.de.highlight();
  const name = gi === undefined ? null : m.genes[gi];
  let cells, gene;
  try {
    [cells, gene] = await Promise.all([getCells(), name ? getGene(gi) : null, ...CONTRASTS.map((c) => getDE(c.key))]);
  } catch (e) {
    if (seq !== H.seq) return;
    H.gene = undefined; H.redraw = null; // not shown: asking for the same gene again loads it again
    H.de.highlight();
    H.maps.replaceChildren(el("p", { class: "err" }, `${name || "The data"} could not be loaded.`));
    console.warn(e);
    return;
  }
  if (seq !== H.seq) return; // another gene was picked meanwhile
  const cCat = el("canvas", { class: "umap", "aria-label": "UMAP coloured by group" });
  const cc = colourChoice(cCat, cells, H.de.focus);
  const catCell = el("div", { class: "umapcell" }, el("div", { class: "panelhead" }, el("h3", {}, "Cells coloured by"), cc.select), cCat, cc.leg);
  if (!name) {
    H.maps.replaceChildren(...(symbol ? [el("p", { class: "err" }, `${symbol} is not among the genes of the atlas.`)] : []),
      el("div", { class: "pair" }, catCell));
    H.redraw = cc.draw;
    H.redraw();
    return;
  }
  const cExpr = el("canvas", { class: "umap", "aria-label": `UMAP coloured by ${name} expression` });
  H.maps.replaceChildren(
    el("h2", {}, name),
    el("div", { class: "pair" },
      el("div", { class: "umapcell" }, el("div", { class: "panelhead" }, el("h3", {}, "Expression")), cExpr,
        el("div", { class: "gradient" }, el("span", { class: "zero", style: `background:${ZERO}` }), "0",
          el("span", { class: "bar", style: `background:linear-gradient(to right, ${RAMP.join(", ")})` }), `≥ ${num(gene.cap, 2)}`)),
      catCell),
    el("h3", { class: "sub" }, "Differential expression per cell type"),
    el("div", { class: "dehm" }, deHeatmap(name)));
  attachHover(cExpr, cells, cellTypeLabel(cells));
  H.redraw = () => { drawExpression(cExpr, cells, gene, H.de.focus()); cc.draw(); };
  H.redraw();
}

// differential expression of one gene per cell type, in two blocks with the same cell type columns (slanted labels).
// Block 1, against controls: rows SLE vs HC and SjD vs HC, log2 fold change on the pathway heatmap's scale (symmetric,
// capped at +-4), coloured where adjusted P < 0.05, white otherwise, light grey where not tested; its key under it.
// Columns: the cell types with differential expression results (S.deCellTypes).
// Block 2, SLE vs SjD: the class, filled with the SLE or SjD colour when higher in that disease, white with "=" when
// equivalent, white with an arrow when the change has the same direction in both diseases (up or down, its sign), white
// when inconclusive, light grey when not classified; its key under it.
const DE_HM_W = 2 * 252 + 16; // the two DE UMAPs and the gap between them (--umap-de, --de-gap)
const LFC_LIM = 4, NOT_TESTED = "#e0e0e0";
function deHeatmap(name, width = DE_HM_W) {
  const cts = S.deCellTypes, left = 72, right = 92, top = 96, ch = 32;
  const cw = (width - left - right) / cts.length, x0 = (i) => left + i * cw;
  const b1 = top, ky1 = b1 + 2 * ch + 16, b2 = ky1 + 30, ky2 = b2 + ch + 16, H = ky2 + 10;
  const [SJD_C, SLE_C] = scaleOf("SLE vs SjD");
  const svg = sv("svg", { viewBox: `0 0 ${width} ${H}`, width, height: H, class: "plot", role: "img" });
  const byCT = (key) => new Map((S.deIndex[key].get(name) || []).map((i) => [S.de[key][i].cell_type, S.de[key][i]]));
  const cell = (x, y, fill, ct, label, title) => {
    const rect = sv("rect", { class: "decell", "data-ct": ct, "data-contrast": label, x, y, width: cw, height: ch, fill, stroke: "#ffffff", "stroke-width": 0.6 });
    rect.append(sv("title", {}, title));
    svg.append(rect);
  };
  const rowLabel = (y, label) => svg.append(sv("text", { x: left - 6, y: y + ch / 2 + 4, "text-anchor": "end", "font-size": 11, "font-weight": "bold" }, label));
  const frame = (y, n) => svg.append(sv("rect", { x: left, y, width: cts.length * cw, height: n * ch, fill: "none", stroke: "#000", "stroke-width": 1 }));
  const keyBox = (x, y, fill) => svg.append(sv("rect", { class: "keybox", x, y: y - 5, width: 14, height: 10, fill, stroke: "#bbb", "stroke-width": 0.5 }));
  const keyText = (x, y, t, anchor = "start") => svg.append(sv("text", { class: "key", x, y: y + 3.5, "font-size": 10.5, "text-anchor": anchor }, t));
  const arrow = (x, y, up, cls = "dir") => { // a 7 x 12 px arrow centred on (x, y)
    const s = up ? 1 : -1;
    svg.append(sv("path", { class: cls, "data-dir": up ? "up" : "down", "data-x": x, "data-y": y, fill: "#000",
      d: `M${x} ${y - 6 * s} L${x - 3.5} ${y - 1 * s} L${x - 0.9} ${y - 1 * s} L${x - 0.9} ${y + 6 * s} L${x + 0.9} ${y + 6 * s} L${x + 0.9} ${y - 1 * s} L${x + 3.5} ${y - 1 * s} Z` }));
  };
  cts.forEach((ct, i) => {
    const x = x0(i) + cw / 2, y = top - 6;
    svg.append(sv("text", { class: "collab", x, y, "font-size": 10.5, transform: `rotate(-45 ${x} ${y})` }, ct));
  });
  // block 1
  [["SLE_vs_HC", "SLE vs HC"], ["SjD_vs_HC", "SjD vs HC"]].forEach(([key, label], j) => {
    const y = b1 + j * ch, rows = byCT(key);
    rowLabel(y, label);
    cts.forEach((ct, i) => {
      const r = rows.get(ct);
      cell(x0(i), y, !r ? NOT_TESTED : sig(r.padj) ? nesColour(r.log2fc, LFC_LIM) : "#ffffff", ct, label,
        r ? `${ct}, ${label}: log2FC ${num(r.log2fc, 2)}, adjusted P ${missing(r.padj) ? "not computed" : pval(r.padj)}` : `${ct}, ${label}: not tested`);
    });
  });
  frame(b1, 2);
  const bw = 160;
  keyText(left - 6, ky1, "log2FC", "end");
  for (let k = 0; k < 40; k++) svg.append(sv("rect", { class: "keybar", x: left + (k * bw) / 40, y: ky1 - 5, width: bw / 40 + 0.5, height: 10, fill: nesColour(-LFC_LIM + (2 * LFC_LIM * k) / 39, LFC_LIM) }));
  [[0, `≤ −${LFC_LIM}`], [0.5, "0"], [1, `≥ ${LFC_LIM}`]].forEach(([f, t]) => svg.append(sv("text", { class: "key", x: left + f * bw, y: ky1 + 17, "font-size": 10, "text-anchor": "middle" }, t)));
  keyBox(left + bw + 28, ky1, NOT_TESTED); keyText(left + bw + 46, ky1, "not tested");
  // block 2
  const ind = byCT("SLE_vs_SjD");
  rowLabel(b2, "SLE vs SjD");
  cts.forEach((ct, i) => {
    const r = ind.get(ct), cls = r ? r.class : "";
    const fill = cls === "Higher in SLE" ? SLE_C : cls === "Higher in SjD" ? SJD_C : cls ? "#ffffff" : NOT_TESTED;
    cell(x0(i), b2, fill, ct, "SLE vs SjD", r ? `${ct}, SLE vs SjD: difference ${num(r.diff, 2)}, ${cls || "no class"}` : `${ct}, SLE vs SjD: not tested`);
    if (cls === "Equivalent") svg.append(sv("text", { class: "eq", x: x0(i) + cw / 2, y: b2 + ch / 2 + 4, "text-anchor": "middle", "font-size": 12 }, "="));
    if (cls === "Same direction") arrow(x0(i) + cw / 2, b2 + ch / 2, r.log2fc_sle > 0);
  });
  frame(b2, 1);
  let kx = 30; // the key is wider than the cells
  [[SLE_C, "higher in SLE"], [SJD_C, "higher in SjD"]].forEach(([c, t]) => { keyBox(kx, ky2, c); keyText(kx + 18, ky2, t); kx += 18 + 64 + 12; });
  keyText(kx, ky2, "= equivalent"); kx += 63 + 12;
  arrow(kx + 4, ky2, true, "keyarrow"); arrow(kx + 13, ky2, false, "keyarrow"); keyText(kx + 21, ky2, "same direction"); kx += 21 + 71 + 12;
  keyBox(kx, ky2, NOT_TESTED); keyText(kx + 18, ky2, "not classified");
  return svg;
}

// ---------- composition ----------
const COMP_ALL = [
  { key: "contrast", label: "Contrast" }, { key: "cell_type", label: "Cell type" }, { key: "reference", label: "Reference cell type" },
  { key: "final_parameter", label: "Final parameter" }, { key: "eti_lower", label: "ETI 89% lower" }, { key: "eti_upper", label: "ETI 89% upper" },
  { key: "sd", label: "SD" }, { key: "inclusion", label: "Inclusion probability" }, { key: "log2fc", label: "log2 fold change" },
  { key: "credible_with", label: "Credible with references" },
  { key: "all_references", label: "Credible with every reference" },
];
function compositionSVG(rows, { width = 760, height = null, labels = true } = {}) {
  const m = S.meta, names = CONTRASTS.map((c) => c.label), shown = rows.filter((r) => r.all_references && !r.reference);
  const left = labels ? 160 : 6, gap = labels ? 24 : 16, top = labels ? 24 : 4, bottom = labels ? 38 : 4;
  const rowH = height ? (height - top - bottom) / m.cell_types.length : 20;
  const pw = (width - left - gap * (names.length - 1) - (labels ? 10 : 6)) / names.length;
  const lim = Math.max(0.5, Math.ceil(Math.max(0, ...shown.map((r) => Math.abs(r.log2fc))) * 2) / 2);
  const step = lim > 2 ? 1 : 0.5;
  const H = height || top + m.cell_types.length * rowH + bottom;
  const svg = sv("svg", { viewBox: `0 0 ${width} ${H}`, width: labels ? width : "100%", height: H, class: labels ? "plot" : "previewsvg", role: "img" });
  svg.plotHeight = H; // from the top of the panels to the bottom of the axis
  m.cell_types.forEach((ct, i) => {
    const y = top + i * rowH + rowH / 2;
    if (labels) svg.append(sv("text", { x: left - 8, y: y + 4, "text-anchor": "end", "font-size": 11 }, ct));
    svg.append(sv("line", { x1: left, x2: width - (labels ? 10 : 6), y1: y, y2: y, stroke: "#f0f0f0", "stroke-width": 1 }));
  });
  names.forEach((k, j) => {
    const x0 = left + j * (pw + gap), sx = (v) => x0 + pw / 2 + (v / lim) * (pw / 2), yA = top + m.cell_types.length * rowH + 2;
    svg.append(sv("line", { x1: sx(0), x2: sx(0), y1: top - (labels ? 4 : 0), y2: yA, stroke: "#000", "stroke-width": 0.8 }));
    if (labels) {
      svg.append(sv("text", { x: x0 + pw / 2, y: 12, "text-anchor": "middle", "font-size": 12, "font-weight": "bold" }, k));
      svg.append(sv("line", { x1: x0, x2: x0 + pw, y1: yA, y2: yA, stroke: "#000", "stroke-width": 0.8 }));
      for (let t = -lim; t <= lim + 1e-9; t += step) {
        svg.append(sv("line", { x1: sx(t), x2: sx(t), y1: yA, y2: yA + 4, stroke: "#000", "stroke-width": 0.8 }));
        svg.append(sv("text", { x: sx(t), y: yA + 15, "text-anchor": "middle", "font-size": 10 }, String(Math.round(t * 10) / 10)));
      }
      svg.append(sv("text", { x: x0 + pw / 2, y: yA + 30, "text-anchor": "middle", "font-size": 11 }, "log2 fold change"));
    }
    shown.filter((r) => r.contrast === k).forEach((r) => {
      const i = m.cell_types.indexOf(r.cell_type);
      if (i < 0) return;
      const c = sv("circle", { cx: sx(r.log2fc), cy: top + i * rowH + rowH / 2, r: labels ? 5 : 4, fill: scaleOf(k)[r.log2fc > 0 ? 1 : 0] });
      if (labels) c.append(sv("title", {}, `${r.cell_type}, ${k}: log2 fold change ${num(r.log2fc, 2)}`));
      svg.append(c);
    });
  });
  return svg;
}

async function viewComposition() {
  const rows = await getComposition(), m = S.meta;
  const names = CONTRASTS.map((c) => c.label);
  const plot = el("div");
  const drawPlot = () => {
    plot.replaceChildren(compositionSVG(rows, { width: Math.max(560, Math.min(900, plot.clientWidth || 820)) }), legend(["increased", "decreased", "higher in SLE", "higher in SjD"],
      [POS, NEG, diseaseColour("SLE"), diseaseColour("SjD")]));
  };
  const byCT = m.cell_types.map((ct) => {
    const r = { cell_type: ct };
    names.forEach((k, j) => {
      const x = rows.find((y) => y.contrast === k && y.cell_type === ct);
      r[`l${j}`] = x && x.all_references && !x.reference ? x.log2fc : null; // credible with every reference cell type
    });
    return r;
  });
  const cols = [{ key: "cell_type", label: "Cell type", left: true }];
  names.forEach((k, j) => cols.push({ key: `l${j}`, label: "log2FC", gs: true, tip: TIPS.composition, fmt: (v) => (missing(v) ? "–" : num(v, 2)) }));
  main.replaceChildren(el("h1", {}, "Cell-type composition"),
    el("div", { class: "controls" }, el("button", { onclick: () => downloadCSV("composition.csv", COMP_ALL, rows) }, "Download CSV")),
    el("div", { class: "cols composition" }, plot,
      el("div", {}, table(cols, byCT, { limit: 50, compact: true, height: compositionSVG(rows).plotHeight, groups: [{ label: "", span: 1 }, ...names.map((k) => ({ label: k, span: 1, tip: TIPS.composition }))] }))));
  redraw = drawPlot;
  drawPlot();
}

// ---------- pathways ----------
// The heatmap follows Figure 4 (pipeline_py/08_figures.R): rows are the gene sets with adjusted P < 0.05 in at least one
// cell type of any contrast, ordered by |mean NES over cell types, SLE vs HC| + |mean NES, SjD vs HC|, descending (gene
// sets missing from those two contrasts last); columns are the cell types with results, in the figure's order; a cell is
// coloured where adjusted P < 0.05 with circlize::colorRamp2(c(-L, 0, L), c("#2166AC", "white", "#B2182B")), in SLE vs
// SjD c(SjD colour, "white", SLE colour), which interpolates in CIE Lab, with L = min(4, the largest |NES| coloured in
// any of the three panels); white otherwise.
function srgbToLab(c) {
  const [r, g, b] = hex(c).map((v) => { v /= 255; return v <= 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4; });
  const X = (0.4124 * r + 0.3576 * g + 0.1805 * b) / 0.95047, Y = 0.2126 * r + 0.7152 * g + 0.0722 * b, Z = (0.0193 * r + 0.1192 * g + 0.9505 * b) / 1.08883;
  const f = (t) => (t > 216 / 24389 ? Math.cbrt(t) : (24389 / 27 * t + 16) / 116);
  return [116 * f(Y) - 16, 500 * (f(X) - f(Y)), 200 * (f(Y) - f(Z))];
}
function labToHex([L, a, b]) {
  const fy = (L + 16) / 116, fx = fy + a / 500, fz = fy - b / 200;
  const inv = (t) => (t ** 3 > 216 / 24389 ? t ** 3 : (116 * t - 16) / (24389 / 27));
  const X = inv(fx) * 0.95047, Y = inv(fy), Z = inv(fz) * 1.08883;
  const lin = [3.2406 * X - 1.5372 * Y - 0.4986 * Z, -0.9689 * X + 1.8758 * Y + 0.0415 * Z, 0.0557 * X - 0.2040 * Y + 1.0570 * Z];
  return "#" + lin.map((v) => {
    v = v <= 0.0031308 ? 12.92 * v : 1.055 * v ** (1 / 2.4) - 0.055;
    return Math.round(Math.max(0, Math.min(1, v)) * 255).toString(16).padStart(2, "0");
  }).join("");
}
function nesColour(v, lim, [neg, pos] = [NEG, POS]) { // colorRamp2(c(-lim, 0, lim), c(neg, "white", pos)), Lab space, clamped at the ends
  const t = Math.max(-1, Math.min(1, v / lim));
  const [a, b, f] = t < 0 ? [srgbToLab(neg), srgbToLab("#ffffff"), 1 + t] : [srgbToLab("#ffffff"), srgbToLab(pos), t];
  return labToHex(a.map((x, i) => x + (b[i] - x) * f));
}
function fig4Layout(rows) {
  const m = S.meta, sigSets = new Set(rows.filter((r) => sig(r.padj)).map((r) => r.gene_set));
  const tot = new Map();
  for (const k of ["SLE vs HC", "SjD vs HC"]) {
    const acc = new Map();
    rows.filter((r) => r.contrast === k && sigSets.has(r.gene_set)).forEach((r) => {
      const a = acc.get(r.gene_set) || [0, 0]; a[0] += r.nes; a[1] += 1; acc.set(r.gene_set, a);
    });
    acc.forEach(([s, n], g) => tot.set(g, (tot.get(g) || 0) + Math.abs(s / n)));
  }
  const firstSeen = [...new Set(rows.map((r) => r.gene_set))]; // ties keep the order of first appearance, as data.table
  const sets = [...tot.keys()].sort((a, b) => tot.get(b) - tot.get(a) || firstSeen.indexOf(a) - firstSeen.indexOf(b));
  firstSeen.forEach((g) => { if (sigSets.has(g) && !tot.has(g)) sets.push(g); });
  const cts = m.cell_types.filter((c) => rows.some((r) => r.cell_type === c));
  const ok = new Set(sets), okCT = new Set(cts);
  const lim = Math.min(4, Math.max(...rows.filter((r) => sig(r.padj) && ok.has(r.gene_set) && okCT.has(r.cell_type)).map((r) => Math.abs(r.nes))));
  return { sets, cts, lim };
}

function heatmapSVG(rows, k, { sets, cts, lim }, { sel = null, setSel = null, labels = true } = {}) {
  const byKey = new Map(rows.filter((r) => r.contrast === k).map((r) => [`${r.gene_set}|${r.cell_type}`, r]));
  const rowsShown = sets;
  const left = labels ? 190 : 0, right = labels ? 64 : 0, top = labels ? 96 : 0, ch = 13, cw = 22;
  const W = left + cts.length * cw + right, H = top + rowsShown.length * ch + (labels ? 4 : 0);
  const svg = sv("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, class: "plot", role: "img" });
  if (labels) cts.forEach((c, j) => {
    const x = left + j * cw + cw / 2;
    svg.append(sv("text", { class: "collab", x, y: top - 5, "font-size": 10.5, "font-weight": c === sel ? "bold" : "normal", transform: `rotate(-45 ${x} ${top - 5})` }, c));
  });
  rowsShown.forEach((s, i) => {
    if (labels) svg.append(sv("text", { class: "rowlab", x: left - 6, y: top + i * ch + ch / 2 + 3.5, "text-anchor": "end", "font-size": 10.5, "font-weight": s === setSel ? "bold" : "normal" }, prettySet(s)));
    cts.forEach((c, j) => {
      const r = byKey.get(`${s}|${c}`);
      const fill = r && sig(r.padj) ? nesColour(r.nes, lim, scaleOf(k)) : "#ffffff";
      const rect = sv("rect", { class: "cell", "data-set": s, "data-ct": c, x: left + j * cw, y: top + i * ch, width: cw, height: ch, fill, stroke: "#ffffff", "stroke-width": 0.6 });
      if (labels) rect.append(sv("title", {}, r ? `${prettySet(s)}, ${c}: NES ${num(r.nes, 2)}, adjusted P ${pval(r.padj)}` : `${prettySet(s)}, ${c}: not tested`));
      svg.append(rect);
    });
  });
  svg.append(sv("rect", { x: left, y: top, width: cts.length * cw, height: rowsShown.length * ch, fill: "none", stroke: "#000", "stroke-width": 1 }));
  const jSel = cts.indexOf(sel);
  if (jSel >= 0) svg.append(sv("rect", { class: "colsel", x: left + jSel * cw, y: top - 1, width: cw, height: rowsShown.length * ch + 2, fill: "none", stroke: "#000", "stroke-width": 2.5 }));
  const iSel = rowsShown.indexOf(setSel); // the chosen gene set: its row framed as the chosen cell type's column
  if (iSel >= 0) svg.append(sv("rect", { class: "rowsel", x: left - 1, y: top + iSel * ch, width: cts.length * cw + 2, height: ch, fill: "none", stroke: "#000", "stroke-width": 2.5 }));
  svg.plotHeight = H;
  svg.frameTop = top; svg.frameHeight = rowsShown.length * ch; // the frame of the cells: the table beside it starts and ends with it
  return svg;
}

async function viewPathways() {
  const rows = await getGSEA(), m = S.meta;
  const { sets, cts, lim } = fig4Layout(rows);
  const contrast = el("select", { "aria-label": "Contrast" }, CONTRASTS.map((c) => el("option", { value: c.label }, c.label)));
  const ALL = "all";
  const ctSel = el("select", { "aria-label": "Cell type" }, el("option", { value: ALL }, "All cell types"), cts.map((c) => el("option", { value: c }, c)));
  const setNames = [...new Set(rows.map((r) => r.gene_set))].sort((a, b) => prettySet(a).localeCompare(prettySet(b)));
  // at most 200 px wide, so that the row of controls stays on one line (the longest names are cut in the closed box only)
  const setSel = el("select", { "aria-label": "Gene set", style: "max-width:200px" }, el("option", { value: ALL }, "All gene sets"), setNames.map((g) => el("option", { value: g }, prettySet(g))));
  const nesF = el("input", { type: "number", step: "any", min: 0, style: "width:5em", "aria-label": "Minimum absolute NES" });
  const padjF = el("input", { type: "number", step: "any", min: 0, style: "width:6em", "aria-label": "Maximum adjusted P" });
  const sigF = el("input", { type: "checkbox", "aria-label": "Significant only" });
  const dl = el("button", {}, "Download CSV");
  const reset = el("button", {}, "Reset");
  const heat = el("div", { class: "heat" }), tab = el("div", { class: "pwtable" });
  const cols = [
    { key: "cell_type", label: "Cell type", left: true }, { key: "gene_set", label: "Gene set", left: true, fmt: prettySet },
    { key: "nes", label: "NES", tip: TIPS.nes, fmt: (v) => num(v, 2), cls: (r) => (sig(r.padj) ? shadeOf(r.contrast, r.nes) : "") },
    { key: "padj", label: "Adjusted P", fmt: pval },
  ];
  const csvCols = [{ key: "contrast", label: "Contrast" }, { key: "cell_type", label: "Cell type" }, { key: "gene_set", label: "Gene set" },
    { key: "nes", label: "NES" }, { key: "p", label: "P" }, { key: "padj", label: "Adjusted P" }];
  let shown = [];
  function drawHeat() {
    const svg = heatmapSVG(rows, contrast.value, { sets, cts, lim }, { sel: ctSel.value, setSel: setSel.value });
    const k = contrast.value, ends = isDiseases(k) ? ["higher in SjD", "higher in SLE"] : [`−${num(lim, 1)}`, `+${num(lim, 1)}`];
    heat.replaceChildren(svg, el("div", { class: "gradient" }, el("span", {}, ends[0]),
      el("span", { class: "bar", style: `background:linear-gradient(to right, ${[-1, -0.5, 0, 0.5, 1].map((t) => nesColour(t * lim, lim, scaleOf(k))).join(", ")})` }),
      el("span", {}, ends[1]), el("span", { class: "keyname" }, "NES")));
    tab.style.setProperty("--frame-top", `${svg.frameTop}px`); // the table's top edge level with the top edge of the heatmap's frame
    return svg;
  }
  function update() {
    const svg = drawHeat();
    const p = parseFloat(padjF.value), nl = parseFloat(nesF.value);
    shown = rows.filter((r) => r.contrast === contrast.value && (ctSel.value === ALL || r.cell_type === ctSel.value) && (setSel.value === ALL || r.gene_set === setSel.value)
      && (Number.isNaN(nl) || (!missing(r.nes) && Math.abs(r.nes) >= nl)) && (Number.isNaN(p) || r.padj <= p) && (!sigF.checked || sig(r.padj)));
    // no taller than the frame: more rows scroll inside the table, under its header
    tab.replaceChildren(table(cols, shown, { sortKey: "padj", limit: 1000, compact: true, fill: true, maxHeight: svg.frameHeight }));
  }
  contrast.addEventListener("change", update); ctSel.addEventListener("change", update); setSel.addEventListener("change", update); nesF.addEventListener("input", update); padjF.addEventListener("input", update); sigF.addEventListener("change", update);
  dl.addEventListener("click", () => downloadCSV(`gsea_${contrast.value.replace(/ /g, "_")}.csv`, csvCols, shown));
  reset.addEventListener("click", () => { contrast.value = CONTRASTS[0].label; ctSel.value = ALL; setSel.value = ALL; nesF.value = ""; padjF.value = ""; sigF.checked = false; update(); });
  main.replaceChildren(el("h1", {}, "Pathway enrichment"),
    el("div", { class: "controls" }, el("label", {}, "Contrast ", contrast), el("label", {}, "Cell type ", ctSel),
      el("label", {}, "Gene set ", setSel), el("label", {}, "|NES| ≥ ", nesF), el("label", {}, "Adjusted P ≤ ", padjF), el("label", {}, sigF, " Significant only"), dl, reset),
    el("div", { class: "cols pathways" }, heat, tab));
  redraw = drawHeat;
  update();
}

// ---------- routing ----------
// Addresses: #/home, #/de (differential expression), #/gene/<symbol> (differential expression with that gene),
// #/composition, #/pathways. The old #/celltype/<cell type>/<contrast> address opens differential expression with those
// table settings; any other address opens the home page.
let lastHash = null, lastGroup = null;
async function route() {
  if (location.hash === lastHash) return; // hashchange and popstate can both report one navigation
  lastHash = location.hash;
  const [view, ...params] = (location.hash.replace(/^#\/?/, "") || "home").split("/");
  const group = ["composition", "pathways"].includes(view) ? view : ["de", "gene", "celltype"].includes(view) ? "de" : "home";
  setActive(group);
  if (group !== lastGroup && window.scrollTo) window.scrollTo(0, 0); // a new page starts at the top; a gene change does not scroll
  lastGroup = group;
  main.className = group;
  redraw = null;
  hideTip();
  try {
    if (view === "composition") await viewComposition();
    else if (view === "pathways") await viewPathways();
    else if (view === "de") await viewDE();
    else if (view === "gene") await viewDE({ gene: params[0] ? decodeURIComponent(params[0]) : "" });
    else if (view === "celltype") await viewDE({ ct: params[0] ? decodeURIComponent(params[0]) : null, contrast: params[1] || null });
    else await viewHome();
  } catch (e) { fail(e); }
}

(async () => {
  try { S.meta = await loadJSON("data/meta.json"); } catch (e) { fail(new Error(`could not load data/meta.json (${e.message}). Open the site through a local web server, not as a file: see README.`)); return; }
  for (const [v, d] of [["--hsle", "SLE"], ["--hsjd", "SjD"]]) main.style.setProperty(v, mix(["#ffffff", diseaseColour(d)], 0.25));
  window.addEventListener("hashchange", route);
  window.addEventListener("popstate", route);
  route();
})();
