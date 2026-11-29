// Runs the viewer's JavaScript in Node (no browser needed): data.js decoding against the built files, then every
// view of app.js with a minimal stand-in for the DOM and canvas (records calls; draws nothing).
// Usage: node test_node.mjs <extracted site folder> <fig4_reference.json from fig4_reference.R>
import { readFile } from "node:fs/promises";
import path from "node:path";
import { pathToFileURL } from "node:url";

const SITE = path.resolve(process.argv[2]);
const FIG4 = JSON.parse(await readFile(process.argv[3], "utf8"));
let failures = 0;
const ok = (c, msg) => { console.log(`${c ? "PASS" : "FAIL"}  ${msg}`); if (!c) failures++; };

// ---------- minimal DOM ----------
class Node_ {
  constructor(tag) {
    this.tagName = tag.toUpperCase(); this.children = []; this.attrs = {}; this.listeners = {}; this.style = {};
    this.dataset = {}; this.className = ""; this._text = ""; this.value = ""; this.checked = false; this.clientWidth = 500;
    this.classList = { toggle: (c, on) => { this._cls = on; } };
  }
  get nodeType() { return 1; }
  setAttribute(k, v) { this.attrs[k] = String(v); if (k === "value") this.value = String(v); if (k.startsWith("data-")) this.dataset[k.slice(5)] = v; }
  addEventListener(t, f) { (this.listeners[t] ||= []).push(f); }
  async fire(t) { for (const f of this.listeners[t] || []) await f({ key: "Enter" }); }
  append(...k) { for (const c of k) { if (c === null || c === undefined || typeof c !== "object") { console.error(`DOM: append(${c}) would insert the text "${c}"`); continue; } this.children.push(c); if (this.tagName === "SELECT" && c.tagName === "OPTION" && this.value === "") this.value = c.value; } }
  replaceChildren(...k) { this.children = []; this.append(...k); }
  remove() {}
  click() {}
  set textContent(t) { this._text = t; this.children = []; }
  get textContent() { return this._text + this.children.map((c) => c.textContent ?? "").join(""); }
  walk(f) { f(this); for (const c of this.children) if (c instanceof Node_) c.walk(f); }
  querySelector(sel) { let r = null; this.walk((n) => { if (!r && n !== this && n.tagName === sel.toUpperCase()) r = n; }); return r; }
  find(pred) { const out = []; this.walk((n) => { if (pred(n)) out.push(n); }); return out; }
  getContext() {
    const self = this;
    self.fills = {}; // points drawn per colour since the last draw
    return { set fillStyle(v) { self.lastFill = v; }, fillRect() { self.rects = (self.rects || 0) + 1; self.fills[self.lastFill] = (self.fills[self.lastFill] || 0) + 1; } };
  }
}
class Text_ { constructor(t) { this.t = t; } get nodeType() { return 3; } get textContent() { return this.t; } }
const main = new Node_("main");
const html = await readFile(path.join(SITE, "index.html"), "utf8");
const navItems = [...html.matchAll(/data-view="([^"]+)">([^<]+)</g)].map((x) => [x[1], x[2]]);
const navLinks = navItems.map(([v]) => { const a = new Node_("a"); a.dataset.view = v; return a; });
const activeNav = () => navLinks.filter((a) => a._cls).map((a) => a.dataset.view).join(",");
const listeners = {};
globalThis.document = {
  createElement: (t) => new Node_(t), createElementNS: (_, t) => new Node_(t), createTextNode: (t) => new Text_(t),
  getElementById: () => main, querySelectorAll: () => navLinks, body: new Node_("body"),
};
let scrolls = 0;
globalThis.window = { devicePixelRatio: 1, addEventListener: (t, f) => { listeners[t] = f; }, scrollTo: () => { scrolls++; } };
globalThis.location = { hash: "" };
let pushes = 0;
globalThis.history = { replaceState: (a, b, h) => { location.hash = h; }, pushState: (a, b, h) => { pushes++; location.hash = h; } };
globalThis.addEventListener = window.addEventListener;
const errors = [];
const origError = console.error;
console.error = (...a) => { errors.push(a.map(String).join(" ")); origError(...a); };
const fetched = [];
globalThis.fetch = async (p) => {
  fetched.push(p);
  try { const b = await readFile(path.join(SITE, p)); return { ok: true, arrayBuffer: async () => b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength) }; }
  catch { return { ok: false, status: 404 }; }
};
let lastBlob = null;
URL.createObjectURL = (b) => { lastBlob = b; return "blob:test"; };
function parseCSV(text) { // RFC 4180, enough for the viewer's files
  const rows = []; let row = [], f = "", q = false;
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (q) { if (c === '"' && text[i + 1] === '"') { f += '"'; i++; } else if (c === '"') q = false; else f += c; }
    else if (c === '"') q = true; else if (c === ",") { row.push(f); f = ""; } else if (c === "\n") { row.push(f); rows.push(row); row = []; f = ""; } else f += c;
  }
  row.push(f); rows.push(row);
  return rows;
}

// ---------- data.js ----------
const D = await import(pathToFileURL(path.join(SITE, "js/data.js")));
const meta = await D.loadJSON("data/meta.json");
const cells = D.parseCells(await D.loadBytes("data/cells.bin.gz"));
ok(cells.n === meta.n_cells_subsample && cells.x.every(Number.isFinite) && Math.max(...cells.cellType) < meta.cell_types.length
  && Math.max(...cells.dataset) < meta.datasets.length && Math.max(...cells.condition) < meta.conditions.length, `cells.bin.gz: ${cells.n} cells, codes in range`);
let gbad = 0;
for (const g of ["IFI27", "CD3E", "MS4A1", "LYZ", meta.genes[0], meta.genes[meta.genes.length - 1]]) {
  const i = meta.genes.indexOf(g), x = D.parseGene(await D.loadBytes(`data/genes/${i}.bin.gz`));
  const sorted = x.idx.every((v, k) => k === 0 || v > x.idx[k - 1]);
  if (x.n !== meta.gene_nonzero_cells[i] || !sorted || (x.n && x.idx[x.n - 1] >= cells.n) || x.val.some((v) => v < 0 || v > x.vmax * 1.000001)) gbad++;
}
ok(gbad === 0, "per-gene files of 6 genes parse: counts as in meta, indices increasing and in range, values in [0, vmax]");
{
  let summaryFile = true;
  try { await readFile(path.join(SITE, "data/summary.bin.gz")); } catch { summaryFile = false; }
  ok(!summaryFile && !D.summaryOfGene && !D.halfToFloat && !Object.keys(meta).some((k) => k.startsWith("summary")), "summary table removed (no data/summary.bin.gz, no decoder, no summary fields in meta.json)");
}
for (const f of ["de_SLE_vs_HC", "de_SjD_vs_HC", "de_SLE_vs_SjD", "composition", "gsea"]) {
  const r = D.rowsOf(await D.loadJSON(`data/${f}.json.gz`));
  ok(r.length > 0, `${f}.json.gz: ${r.length} rows, columns ${Object.keys(r[0]).join(", ")}`);
}
// plain (already decompressed) bytes pass through
ok((await D.gunzipIfNeeded(new Uint8Array([123, 125]))).length === 2, "gunzipIfNeeded passes non-gzip bytes through");

// ---------- width model: Helvetica metrics (test/phv*8a.afm, Adobe AFM; Arial has the same advance widths) ----------
async function afm(file) {
  const byCode = new Map(), byName = new Map();
  for (const line of (await readFile(new URL(file, import.meta.url), "utf8")).split("\n")) {
    const m = line.match(/^C (-?\d+) ; WX (\d+) ; N (\S+)/);
    if (m) { if (+m[1] >= 0) byCode.set(+m[1], +m[2]); byName.set(m[3], +m[2]); }
  }
  const special = { "–": "endash", "γ": "o", "δ": "o", "≤": "equal", "≥": "equal", "▲": "M", "▼": "M", "·": "periodcentered" };
  return (ch) => byCode.get(ch.charCodeAt(0)) ?? byName.get(special[ch]) ?? byName.get("M");
}
const TITLE_TEXT = "Single-cell atlas of systemic lupus erythematosus and Sjögren's disease";
const AFM = { r: await afm("./test/phvr8a.afm"), b: await afm("./test/phvb8a.afm") };
const textW = (str, size, bold = false) => [...String(str)].reduce((a, ch) => a + (bold ? AFM.b : AFM.r)(ch), 0) / 1000 * size;
const CSS = await readFile(path.join(SITE, "css/style.css"), "utf8");
const cssNum = (re) => { const m = CSS.match(re); return m ? Number(m[1]) : NaN; };
const cssVar = (name) => { const m = CSS.match(new RegExp(`--${name}:\\s*([0-9.]+)(px)?;`)); return m ? Number(m[1]) : NaN; };
const V = { container: cssVar("container"), gap: cssVar("gap"), font: cssVar("font"), umapHome: cssVar("umap-home"), umapDE: cssVar("umap-de"),
  pairGap: cssVar("pair-gap"), dePanel: cssVar("de-panel"), padX: cssVar("cell-pad-x"), rowH: cssVar("row-h"), rows: cssVar("table-rows") };
// natural width of a table: per column the widest of its cells and header lines (bold, plus a sort arrow); cells are
// measured bold unless the column never shows bold text (regular: the indices of such columns)
function tableWidth(header, rows, regular = []) {
  const arrow = textW(" ▲", V.font, true);
  let total = 2; // the box border
  header.forEach((lines, j) => {
    let w = Math.max(...lines.map((l) => textW(l, V.font, true))) + arrow;
    for (const r of rows) w = Math.max(w, textW(r[j], V.font, !regular.includes(j)));
    total += w + 2 * V.padX + 1;
  });
  return total;
}
// the same, with the sort arrow on one column at a time (only the sorted column shows it) and the extra space before
// each comparison group (gs: indices of the columns that start a group)
function tableWidthSorted(header, rows, regular = [], gs = []) {
  const arrow = textW(" ▲", V.font, true), gg = cssNum(/--group-gap: (\d+)px;/);
  let total = 2, extra = 0;
  header.forEach((lines, j) => {
    const hw = Math.max(...lines.map((l) => textW(l, V.font, true)));
    let w = hw;
    for (const r of rows) w = Math.max(w, textW(r[j], V.font, !regular.includes(j)));
    extra = Math.max(extra, hw + arrow - w);
    total += w + 2 * V.padX + 1 + (gs.includes(j) ? gg : 0);
  });
  return total + extra;
}
// a legend laid out as the browser's flex wrap does: items side by side, a new line when the next item does not fit
function legendLayout(labels, width) {
  const boxes = []; let x = 0, line = 0;
  for (const l of labels) {
    const w0 = 8 + 4 + textW(l, 11);
    if (x > 0 && x + 10 + w0 > width) { line++; x = 0; }
    const x0 = x ? x + 10 : 0;
    boxes.push({ l, x0, x1: x0 + w0, line });
    x = x0 + w0;
  }
  const overlap = boxes.some((b, i) => boxes.some((c, j) => j > i && b.line === c.line && b.x0 < c.x1 && c.x0 < b.x1));
  return { lines: line + 1, height: (line + 1) * (11 * 1.2 + 1), width: Math.max(...boxes.map((b) => b.x1)), overlap };
}
const wrapLines = (text, size, bold, width) => { let n = 1, x = 0; for (const w of text.split(" ")) { const ww = textW(w, size, bold), sp = textW(" ", size, bold); if (x && x + sp + ww > width) { n++; x = ww; } else x += (x ? sp : 0) + ww; } return n; };
const thLines = (th) => { // header text lines, split at <br>, without the sort arrow
  const lines = [""];
  for (const k of th.children) { if (k.tagName === "BR") lines.push(""); else lines[lines.length - 1] += k.textContent; }
  return lines.map((l) => l.replace(/ [▲▼]$/, ""));
};
const domTable = (t) => ({ header: tags("th", t).filter((x) => !(x.className || "").startsWith("group")).map(thLines), rows: tags("tr", tags("tbody", t)[0]).map((tr) => tags("td", tr).map((td) => td.textContent)) });

// ---------- app.js views ----------
await import(pathToFileURL(path.join(SITE, "js/app.js")));
const settle = () => new Promise((r) => setTimeout(r, 60));
const settleAll = async () => { for (let i = 0; i < 4; i++) await settle(); };
async function go(hash) { location.hash = hash; await listeners.hashchange(); await settleAll(); }
const errs = () => main.find((n) => n.className === "err").map((n) => n.textContent);
const tags = (t, root = main) => root.find((n) => n.tagName === t.toUpperCase());
const byLabel = (l) => main.find((n) => n.attrs && n.attrs["aria-label"] === l)[0];
const rowsOfTable = (t) => (t ? t.find((x) => x.tagName === "TR").length - 1 : 0);
const dotCell = () => main.find((n) => n.className === "dehm")[0]; // the gene's differential expression heatmap
const maps = () => main.find((n) => n.className === "genecol")[0];
const panel = () => maps(); // the gene's column right of the table
const deWrap = () => main.find((n) => n.className === "tablewrap fit tall")[0];
const deRows = () => (deWrap() ? deWrap().find((n) => n.tagName === "TR" && (n.className || "").startsWith("click")) : []);
const geneOf = (tr) => tr.find((n) => n.className === "l gene")[0]?.textContent;
const panelGene = () => (maps() ? tags("h2", maps())[0]?.textContent : undefined);
function clean(view) { // no stray values printed into the page
  const txt = main.textContent, bad = txt.match(/undefined|NaN|\bnull\b|false,|true,|\[object/);
  ok(!bad, `${view}: no stray text${bad ? ` (found "${bad[0]}")` : ""}`);
}
await settleAll();

function noText(view) { // the rule: no explanatory text (only titles, labels and keys; the home page keeps its description)
  const ps = main.find((n) => n.tagName === "P" && n.className !== "err" && n.className !== "lead");
  const notes = main.find((n) => (n.className || "").split(" ").includes("note") || n.tagName === "DETAILS");
  ok(ps.length === 0 && notes.length === 0, `${view}: no explanatory text${ps.length + notes.length ? ` (found: ${[...ps, ...notes].map((n) => n.textContent.slice(0, 40)).join(" | ")})` : ""}`);
}

// --- frame and sizes (1920 x 1080 at 100% zoom) ---
ok(!/<footer/.test(html) && !main.textContent.includes("How to cite"), "footer: no citation line on any page");
ok(V.container === 1280 && /\.inner, main \{ width: var\(--container\); max-width: calc\(100% - 32px\); margin: 0 auto; padding-left: 0; padding-right: 0; \}/.test(CSS),
  "frame: one centred 1280 px container shared by the menu bar and every page (the site name and the titles start at the same left edge)");
ok(V.font === 13 && /h1 \{ font-size: 18px;/.test(CSS) && /\.brand \{ font-weight: bold; font-size: 14px;/.test(CSS), "sizes: base font 13 px, page titles 18 px, site name 14 px");
{
  const brand = html.match(/<a class="brand" href="([^"]+)">([^<]+)<\/a>/);
  ok(brand && brand[1] === "#/home" && brand[2] === "SLE and SjD atlas" && JSON.stringify(navItems.map((x) => x[1])) === JSON.stringify(["Differential expression", "Pathway enrichment", "Cell-type composition"]),
    `menu: site name "${brand && brand[2]}" links to the home page; tabs ${navItems.map((x) => x[1]).join(" | ")}`);
}
ok(/@media \(max-width: 1100px\) \{\s*\.hometop, \.cols\.pathways, \.cols\.composition \{ grid-template-columns: minmax\(0, 1fr\); \}\s*\.degrid \{ grid-template-columns: minmax\(0, 1fr\); \}/.test(CSS),
  "narrow windows: blocks stack below 1100 px (a 1366 px laptop keeps the 1280 px layout)");

// --- home page ---
ok(activeNav() === "" && main.className === "home" && errs().length === 0, "home: no tab highlighted (the site name is the home link), no error");
{
  const top = main.find((n) => n.className === "hometop")[0], left = top && top.children[0], right = top && top.children[1];
  ok(top && /\.hometop \{ display: grid; grid-template-columns: minmax\(0, 1fr\) var\(--umap-home\); gap: var\(--home-gap\); padding-top: 34px;/.test(CSS)
    && V.umapHome === 400 && cssNum(/--home-gap: (\d+)px;/) === 48 && /main\.home \{ padding-top: 0; \}/.test(CSS),
    "home: top block, left column flexible, right column 400 px, gap 48 px, 34 px above");
  const h1 = tags("h1", left)[0];
  ok(h1 && h1.textContent === "Single-cell atlas of systemic lupus erythematosus and Sjögren's disease" && h1.className === "hometitle"
    && /\.hometitle \{ font-size: 24px; font-weight: bold; line-height: 1\.25; max-width: 640px;/.test(CSS), "home: title 24 px bold, at most 640 px wide");
  const input = byLabel("Gene symbol"), button = tags("button", left)[0];
  ok(input && input.attrs.placeholder === "Gene symbol, e.g. IFI27" && button.textContent === "Show"
    && /\.homesearch \.searchbox \{ display: flex; width: 100%; max-width: 520px;/.test(CSS) && /\.homesearch \.searchbox input \{ flex: 1; min-width: 0; height: 40px; font-size: 15px;/.test(CSS)
    && /\.homesearch \.searchbox button \{ height: 40px; padding: 0 18px; font-size: 15px; background: #000; color: #fff;/.test(CSS),
    "home: search row, input up to 520 px wide and 40 px high with 15 px text and its placeholder, black Show button 40 px high");
  const t1 = D.rowsOf(meta.table1), donors = t1.reduce((a, r) => a + r.cases + r.controls, 0);
  const want = [[meta.n_cells_analysed, "blood cells"], [donors, "donors"], [t1.length, "datasets"], [meta.cell_types.length, "cell types"]];
  const got = main.find((n) => n.className === "figure").map((f) => [f.children[0].textContent, f.children[1].textContent]);
  ok(JSON.stringify(got) === JSON.stringify(want.map(([v, l]) => [v.toLocaleString("en-US"), l])) && /\.figures \{ display: flex; flex-wrap: wrap; gap: 12px 44px;/.test(CSS)
    && /\.figure \.num \{ font-size: 26px; font-weight: 600;/.test(CSS) && /\.figure \.lab \{ font-size: 12px; color: var\(--muted\); \}/.test(CSS),
    `home: four figures from the data, ${got.map((g) => g.join(" ")).join(", ")}`);
  ok(main.find((n) => n.className === "lead").length === 0, "home: no sentence with the numbers (the figures replace it)");
  const dtab = tags("table", left)[0], dt = domTable(dtab), need = tableWidth(dt.header, dt.rows), avail = V.container - V.umapHome - cssNum(/--home-gap: (\d+)px;/);
  ok(tags("table").length === 1 && dtab.className === "compact fill" && rowsOfTable(dtab) === 5 && !dt.rows.some((r) => /total/i.test(r[0]))
    && main.find((n) => n.tagName === "A" && (n.attrs.href || "").startsWith("https://doi.org/")).length === 4,
    "home: datasets table at full column width, five datasets, no totals row");
  ok(need <= avail && dt.rows.some((r) => r.includes("Nehar-Belaid et al. 2020")), `home: datasets table needs ${need.toFixed(0)} px of ${avail} px, reference column in full`);
  const canvas = tags("canvas", right)[0];
  ok(right.className === "umapblock" && tags("h3", right)[0].textContent === "Cells coloured by" && byLabel("Colour by") && canvas.className === "umap home" && canvas.rects >= cells.n
    && V.umapHome === 400 && right.children.map((n) => n.className || n.tagName).join(",") === "panelhead,umap home,legendbox"
    && /canvas\.umap\.home \{ width: var\(--umap-home\); height: var\(--umap-home\); max-width: 100%; border: 1px solid var\(--line\); \}/.test(CSS),
    "home: right column, Cells coloured by with its selector, the 400 x 400 UMAP and its legend under it");
  const legs = right.find((n) => n.className === "legendbox")[0], shown = tags("span", legs).filter((n) => n.className !== "key").map((n) => n.textContent);
  const lay = (labels) => legendLayout(labels, V.umapHome);
  const worst = [meta.cell_types, meta.conditions, meta.datasets].map(lay);
  ok(JSON.stringify(shown) === JSON.stringify(meta.cell_types) && /\.umapcell \.legendbox, \.umapblock \.legendbox \{ max-width: 100%; \}/.test(CSS)
    && worst.every((x) => x.width <= V.umapHome && !x.overlap),
    `home: legend under the UMAP, no wider than it (cell types ${Math.round(worst[0].width)} px in ${V.umapHome}, ${worst[0].lines} lines), no overlap`);
  const titleLines = wrapLines(TITLE_TEXT, 24, true, 640), legH = Math.round(worst[0].height);
  const leftH = Math.round(titleLines * 24 * 1.25 + 18 + 40 + 22 + 26 * 1.15 + 12 * 1.4 + 20 + 6 * V.rowH + 2), rightH = 30 + V.umapHome + 2 + legH;
  console.log(`      home columns: left about ${leftH} px (title in ${titleLines} lines), right about ${rightH} px (UMAP ${V.umapHome} and a ${worst[0].lines}-line legend); page about ${36 + 34 + Math.max(leftH, rightH) + 28 + 170 + 38} px`);
  const cards = main.find((n) => n.className === "card");
  ok(cards.length === 3 && cards.map((c) => c.attrs.href).join(" ") === "#/de #/pathways #/composition"
    && cards.map((c) => c.find((n) => n.className === "cardname")[0].textContent).join("|") === "Differential expression→|Pathway enrichment→|Cell-type composition→"
    && /\.cards \{ display: grid; grid-template-columns: repeat\(3, minmax\(0, 1fr\)\); gap: 24px;/.test(CSS) && cssNum(/--preview-h: (\d+)px;/) === 170
    && /\.cardname \{[^}]*font-size: 14px; font-weight: 600; \}/.test(CSS) && /\.card \{ display: block; border: 1px solid var\(--line\);/.test(CSS),
    "home: three equal cards, 24 px apart, light grey border, 170 px preview, section name 14 px semi-bold with an arrow, each a link to its section");
  const [pDE, pPW, pCO] = cards.map((c) => c.find((n) => n.className === "preview")[0]);
  const hm = tags("svg", pPW)[0], co = tags("svg", pCO)[0];
  ok(tags("canvas", pDE)[0].rects >= cells.n && tags("rect", hm).filter((r) => r.attrs.class === "cell").length === FIG4.gene_sets.length * FIG4.cell_types.length
    && tags("text", hm).length === 0 && tags("circle", co).length === D.rowsOf(await D.loadJSON("data/composition.json.gz")).filter((r) => r.all_references && !r.reference).length
    && tags("text", co).length === 0, "home: card previews drawn by the site's own code, without labels (UMAP by cell type, SLE vs HC heatmap, composition dot plot)");
  { // each preview shows the whole plot: everything drawn lies inside the drawing's viewBox, which is scaled to the preview area
    const inside = (svg) => {
      const [, , W, H] = svg.attrs.viewBox.split(" ").map(Number);
      return svg.find((n) => ["RECT", "CIRCLE", "LINE"].includes(n.tagName)).every((n) => {
        const a = n.attrs, xs = n.tagName === "RECT" ? [+a.x, +a.x + +a.width] : n.tagName === "CIRCLE" ? [+a.cx - +a.r, +a.cx + +a.r] : [+a.x1, +a.x2];
        const ys = n.tagName === "RECT" ? [+a.y, +a.y + +a.height] : n.tagName === "CIRCLE" ? [+a.cy - +a.r, +a.cy + +a.r] : [+a.y1, +a.y2];
        return Math.min(...xs) >= -0.01 && Math.max(...xs) <= W + 0.01 && Math.min(...ys) >= -0.01 && Math.max(...ys) <= H + 0.01;
      });
    };
    ok([hm, co].every((x) => x.attrs.class === "previewsvg" && x.attrs.width === "100%" && Number(x.attrs.height) === 154 && inside(x))
      && hm.attrs.preserveAspectRatio === "none" && /\.preview svg\.previewsvg \{ display: block; width: 100%; height: 154px; \}/.test(CSS)
      && tags("canvas", pDE)[0].className === "previewumap" && /canvas\.previewumap \{ width: 154px; height: 154px;/.test(CSS),
      "home: each preview shows the whole plot scaled to the 170 px preview area (heatmap, composition plot and UMAP; no crop)");
  }
}
{
  const cb = byLabel("Colour by"), before = tags("canvas")[0].rects;
  cb.value = "Condition"; await cb.fire("change");
  const leg = main.find((n) => n.className === "legendbox")[0];
  ok(tags("canvas")[0].rects >= before + cells.n && tags("span", leg).filter((n) => n.className !== "key").map((n) => n.textContent).join(",") === meta.conditions.join(","),
    "home: colouring by condition redraws the UMAP and its legend follows");
}
noText("home"); clean("home");
{ // suggestions of the home search: exact match first, then names starting with the text, then names containing it
  const sb = byLabel("Gene symbol"); sb.value = "myc"; await sb.fire("input");
  const sug = main.find((n) => n.className === "suggest")[0].children.map((d) => d.textContent);
  const rk = (g) => (g.toLowerCase() === "myc" ? 0 : g.toLowerCase().startsWith("myc") ? 1 : 2);
  ok(sug[0] === "MYC" && sug.slice(1).every((g, i) => rk(g) >= rk(sug[i])) && sug.some((g) => rk(g) === 1) && sug.every((g) => g.toLowerCase().includes("myc")),
    `home search suggestions for "myc": ${sug.slice(0, 6).join(", ")}… (MYC first, then names starting with myc, then names containing it)`);
}
{ // the home search box opens the differential expression page with that gene
  const sb = byLabel("Gene symbol"); sb.value = "ifi27"; await sb.fire("keydown");
  ok(location.hash === "#/gene/IFI27", `home search: address ${location.hash}`);
  await listeners.hashchange(); await settleAll();
}

// --- differential expression page ---
ok(activeNav() === "de" && main.className === "de" && tags("h1")[0].textContent === "Differential expression" && panelGene() === "IFI27", "home search opens Differential expression with IFI27 shown");
{ // the home search also sets the table's Gene filter to the gene, replacing a previous filter
  const gb = byLabel("Gene"), rows1 = deRows().map(geneOf);
  ok(gb.value === "IFI27" && rows1.length > 0 && rows1[0] === "IFI27" && rows1.every((g) => g.includes("IFI27")), `home search: the table's Gene filter is IFI27 (${rows1.length} rows, IFI27 first)`);
  gb.value = "CD2"; await gb.fire("input"); await settleAll();
  await go("#/home");
  const sb = byLabel("Gene symbol"); sb.value = "myc"; await sb.fire("keydown"); await listeners.hashchange(); await settleAll();
  const rows2 = deRows().map(geneOf);
  ok(panelGene() === "MYC" && byLabel("Gene").value === "MYC" && rows2[0] === "MYC" && rows2.every((g) => g.includes("MYC")),
    `home search after a previous filter (CD2): the gene panel shows MYC and the table is filtered to MYC (${rows2.length} rows, MYC first)`);
  byLabel("Gene").value = ""; await byLabel("Gene").fire("input");
  await go("#/gene/IFI27"); await settleAll();
}
const root = main.children[0];
ok(main.find((n) => n.tagName === "INPUT" && n.attrs.type === "text").length === 1 && byLabel("Gene") && !byLabel("Gene symbol"), "DE page: one gene box only, the table's Gene filter");
{ // the Class column: the width of "Inconclusive", a dash when there is no class
  const colThs = tags("th", deWrap()).filter((t) => !t.className.startsWith("group")), cls = colThs.at(-1);
  const minW = 72 + 2 * V.padX, rowsNo = deRows().filter((tr) => tags("td", tr).at(-1).textContent === "–");
  ok(cls.className.split(" ").includes("classcol") && deRows().every((tr) => tags("td", tr).at(-1).className.split(" ").includes("classcol"))
    && /th\.classcol, td\.classcol \{ min-width: calc\(72px \+ 2 \* var\(--cell-pad-x\)\); \}/.test(CSS) && textW("Inconclusive", V.font) <= 72 && rowsNo.length > 0,
    `DE table: Class column at least the width of "Inconclusive" (${textW("Inconclusive", V.font).toFixed(1)} px of text), a dash in the ${rowsNo.length} drawn rows without a class`);
}
{ // comparison groups: a vertical line and more space before each group, a rule under each group name
  const groupThs = tags("th", deWrap()).filter((t) => t.className.startsWith("group"));
  const colThs = tags("th", deWrap()).filter((t) => !t.className.startsWith("group"));
  const firstRow = tags("td", deRows()[0]);
  const gsCols = colThs.map((t, j) => (t.className.split(" ").includes("gs") ? j : -1)).filter((j) => j >= 0);
  ok(JSON.stringify(groupThs.map((t) => t.className)) === JSON.stringify(["group blank", "group gs", "group gs", "group gs"]) && JSON.stringify(gsCols) === JSON.stringify([2, 4, 6])
    && gsCols.every((j) => firstRow[j].className.split(" ").includes("gs"))
    && /th\.gs, td\.gs \{ border-left: 1px solid #bbb; padding-left: calc\(var\(--cell-pad-x\) \+ var\(--group-gap\)\); \}/.test(CSS)
    && /th\.group \{ text-align: center; border-bottom: 1px solid #777;/.test(CSS) && /th\.group\.blank \{ border-bottom-color: transparent; \}/.test(CSS),
    "DE table: a thin vertical line before SLE vs HC, SjD vs HC and SLE vs SjD, a rule under each group name, more space between groups");
}
ok(byLabel("Colour by").value === "Condition" && panel().find((n) => n.className === "legend").at(-1).children.length === 3, "DE page: the colour choice made on the home page is kept");
const src = {};
for (const c of ["SLE_vs_HC", "SjD_vs_HC", "SLE_vs_SjD"]) src[c] = new Map(D.rowsOf(await D.loadJSON(`data/de_${c}.json.gz`)).map((r) => [`${r.cell_type}\t${r.gene}`, r]));
const union = new Set([...src.SLE_vs_HC.keys(), ...src.SjD_vs_HC.keys(), ...src.SLE_vs_SjD.keys()]);
// the cell types with differential expression results in any contrast, in the atlas order (derived from the files)
const deCTs = meta.cell_types.filter((c) => [...union].some((k) => k.startsWith(`${c}\t`)));
{
  const opts = tags("option", byLabel("Cell type")).map((o) => o.attrs.value);
  ok(JSON.stringify(opts) === JSON.stringify(["all", ...deCTs]) && !opts.includes("HSPC") && deCTs.length === meta.cell_types.length - 1,
    `DE page: Cell type selector lists the ${deCTs.length} cell types with results (${meta.cell_types.filter((c) => !deCTs.includes(c)).join(", ")} left out)`);
}
{ // layout: two columns, left the controls, the table (about 20 rows, own scroll) and its key; right the gene
  const kids = root.children.map((n) => n.className || n.tagName), grid = root.children[1];
  ok(JSON.stringify(kids) === JSON.stringify(["H1", "degrid"]) && grid.children.map((n) => n.className).join(",") === "detable,genecol"
    && deWrap() && tags("table", deWrap())[0].className === "compact" && deRows().length === 2000 && tags("svg", grid.children[0]).length === 0
    && /\.degrid \{ display: grid; grid-template-columns: var\(--de-left\) minmax\(0, 1fr\);/.test(CSS)
    && V.rows === 20 && /\.tablewrap\.tall \{ max-height: calc\(var\(--table-rows\) \* var\(--row-h\) \+ 52px\); \}/.test(CSS),
    `DE page: two columns, left ${cssNum(/--de-left: (\d+)px;/)} px with the controls, the table (about 20 rows, own scroll) and its key; right the gene`);
  ok(/\.filtergroup \{ flex-wrap: wrap; width: fit-content; max-width: 100%;/.test(CSS) && /\.controls \{ display: flex; flex-wrap: wrap;/.test(CSS),
    "DE page: the controls wrap into more rows within the left column");
}
ok(JSON.stringify(tags("th", deWrap()).filter((t) => t.className.startsWith("group")).map((t) => t.textContent)) === JSON.stringify(["", "SLE vs HC", "SjD vs HC", "SLE vs SjD"])
  && JSON.stringify(tags("th", deWrap()).filter((t) => !t.className.startsWith("group")).map((t) => thLines(t).join(" "))) === JSON.stringify(["Gene", "Cell type", "log2FC", "adj. P", "log2FC", "adj. P", "Difference", "Class"]),
  "DE page: grouped header, Gene and Cell type; SLE vs HC log2FC, adj. P; SjD vs HC log2FC, adj. P; SLE vs SjD Difference, Class");
{
  const key = main.find((n) => n.className === "legend tablekey")[0];
  ok(key && key.textContent === "adjusted P < 0.05, increasedadjusted P < 0.05, decreasedbold adjusted P < 0.05 and |log2FC| ≥ 1" && key.find((n) => n.className === "swatch up").length === 1
    && key.find((n) => n.className === "swatch down").length === 1 && tags("b", key).map((b) => b.textContent).join() === "bold",
    "DE page: key under the table, shading and bold (\"bold\" in bold, then adjusted P < 0.05 and |log2FC| ≥ 1)");
}
{ // controls: first row Cell type, Gene, Class; second row one group: Filter on, |log2FC|, adjusted P, differentially expressed only, Download CSV
  const rows = main.find((n) => (n.className || "").startsWith("controls"));
  const labelText = (lab) => lab.children.filter((k) => k.nodeType === 3 || k.tagName === "SPAN").map((k) => k.textContent).join("").trim();
  const r1 = rows[0].children.map(labelText), r2 = rows[1].children.map((k) => (k.tagName === "BUTTON" ? k.textContent : labelText(k)));
  ok(JSON.stringify(r1) === JSON.stringify(["Cell type", "Gene", "Class"]) && rows[1].className === "controls filtergroup"
    && JSON.stringify(r2) === JSON.stringify(["Filter on", "|log2FC| ≥", "Adjusted P ≤", "Differentially expressed only", "Download CSV", "Reset"]),
    `DE page: controls ${r1.join(", ")} / [${r2.join(", ")}]`);
  ok(tags("option", byLabel("Class")).map((o) => o.textContent).join("|") === "All|Equivalent|Higher in SLE|Higher in SjD|Inconclusive", "DE page: Class selector with all, equivalent, higher in SLE, higher in SjD, inconclusive");
}
{ // widest possible content of the eight columns over every row, against the full container
  const f2 = (x, k) => (x ? x[k].toFixed(2) : ""), pv = (x) => (!x || x.padj === null ? "" : x.padj === 0 ? "0" : x.padj < 1e-3 ? x.padj.toExponential(1) : x.padj.toFixed(3));
  const all = [...union].map((key) => {
    const [ct, gene] = key.split("\t"), a = src.SLE_vs_HC.get(key), b = src.SjD_vs_HC.get(key), c = src.SLE_vs_SjD.get(key);
    return [gene, ct, f2(a, "log2fc"), pv(a), f2(b, "log2fc"), pv(b), f2(c, "diff"), c && c.class ? c.class : "–"];
  });
  const head = tags("th", deWrap()).filter((t) => !t.className.startsWith("group")).map(thLines);
  const need = tableWidthSorted(head, all, [1, 3, 5, 7], [2, 4, 6]), left = cssNum(/--de-left: (\d+)px;/);
  ok(need <= left, `DE table: ${need.toFixed(0)} px for its widest content over all ${all.length.toLocaleString("en-US")} rows (any one column sorted), in the ${left} px left column: no horizontal scroll`);
}
{ // the right column: gene name; the two UMAPs with their keys; the differential expression heatmap
  const col = maps(), kids = col.children.map((n) => n.className || n.tagName);
  ok(JSON.stringify(kids) === JSON.stringify(["H2", "pair", "sub", "dehm"]) && col.children[0].textContent === "IFI27" && col.children[2].textContent === "Differential expression per cell type",
    "DE page: right column, gene name, the two UMAPs with their keys under them, then Differential expression per cell type");
  const [c1, c2] = col.children[1].children, right = V.container - cssNum(/--de-left: (\d+)px;/) - V.gap, gap = cssNum(/--de-gap: (\d+)px;/);
  ok(c1.children.map((n) => n.className || n.tagName).join(",") === "panelhead,umap,gradient" && tags("h3", c1)[0].textContent === "Expression"
    && c2.children.map((n) => n.className || n.tagName).join(",") === "panelhead,umap,legendbox" && tags("h3", c2)[0].textContent === "Cells coloured by" && tags("select", c2).length === 1
    && 2 * V.umapDE + gap <= right && V.umapDE >= 270 && /\.genecol \.pair \{ display: grid; grid-template-columns: var\(--umap-de\) var\(--umap-de\);/.test(CSS),
    `DE page: expression UMAP with its scale under it, coloured UMAP with "Cells coloured by", its selector and its legend under it, ${V.umapDE} px each in the ${right} px right column`);
  // headings and keys no wider than their UMAP
  const h2w = textW("Cells coloured by", 13, true) + 8 + textW("Condition", 13) + 30;
  const scaleW = 8 + 5 + textW("0", 11) + 5 + 100 + 5 + textW("≥ 9.99", 11);
  ok(Math.max(h2w, scaleW) <= V.umapDE, `DE page: heading with selector ${Math.round(h2w)} px and scale ${Math.round(scaleW)} px within the ${V.umapDE} px UMAPs`);
  // the legend under the coloured UMAP only: no wider than that UMAP, wrapping into as many lines as needed, no overlap
  const legLabels = tags("span", c2.children[2]).filter((n) => n.className !== "key").map((n) => n.textContent);
  const lays = [meta.cell_types, meta.conditions, meta.datasets].map((l) => legendLayout(l, V.umapDE));
  ok(lays.every((x) => x.width <= V.umapDE && !x.overlap) && legLabels.length === 3,
    `DE page: legend under the coloured UMAP, no wider than it (cell types ${Math.round(lays[0].width)} px in ${V.umapDE} px, ${lays[0].lines} lines), no overlap, not under the expression UMAP`);
  const hm = tags("svg", col.children[3])[0], w = Number(hm.attrs.width), h = Number(hm.attrs.height);
  ok(w === 2 * V.umapDE + gap && w <= right, `DE page: heatmap ${w} x ${h} px, the full width of the two UMAPs (${2 * V.umapDE + gap} px) in the ${right} px right column`);
  const texts = tags("text", hm), slanted = texts.filter((t) => /rotate\(-45 /.test(t.attrs.transform || ""));
  const rowTexts = texts.filter((t) => t.attrs["text-anchor"] === "end" && t.attrs.class !== "key"), cellsHM = tags("rect", hm).filter((r) => r.attrs.class === "decell");
  const rowYs = [...new Set(cellsHM.map((r) => +r.attrs.y))].sort((a, b) => a - b), steps = rowYs.slice(1).map((y, i) => y - rowYs[i]);
  ok(JSON.stringify(slanted.map((t) => t.textContent)) === JSON.stringify(deCTs) && rowTexts.map((t) => t.textContent).join("|") === "SLE vs HC|SjD vs HC|SLE vs SjD"
    && cellsHM.length === 3 * deCTs.length && tags("circle", hm).length === 0 && steps.length === 2 && steps[1] > steps[0],
    `DE page: two blocks with the same ${deCTs.length} cell type columns (labels at 45 degrees, once): SLE vs HC and SjD vs HC, then, ${steps[1] - steps[0]} px further down, SLE vs SjD`);
  const keyEls = texts.filter((t) => t.attrs.class === "key"), keyT = keyEls.map((t) => t.textContent);
  const boxes = tags("rect", hm).filter((r) => r.attrs.class === "keybox");
  const b1Bottom = rowYs[1] + 32, b2Top = rowYs[2], b2Bottom = rowYs[2] + 32;
  const key1 = keyEls.slice(0, 5), key2 = keyEls.slice(5);
  ok(JSON.stringify(keyT) === JSON.stringify(["log2FC", "≤ −4", "0", "≥ 4", "not tested", "higher in SLE", "higher in SjD", "= equivalent", "not classified"])
    && key1.every((t) => +t.attrs.y > b1Bottom && +t.attrs.y < b2Top) && key2.every((t) => +t.attrs.y > b2Bottom)
    && JSON.stringify(boxes.map((b) => b.attrs.fill)) === JSON.stringify(["#e0e0e0", meta.condition_colors[1], meta.condition_colors[2], "#e0e0e0"])
    && tags("rect", hm).filter((r) => r.attrs.class === "keybar").every((r) => +r.attrs.y > b1Bottom && +r.attrs.y < b2Top),
    `heatmap keys: under block 1 "${key1.map((t) => t.textContent).join(", ")}"; under block 2 "${key2.map((t) => t.textContent).join(", ")}", with the SLE and SjD colour boxes and the grey boxes`);
  // slanted labels apart and inside; flat text (row labels, key) not overlapping each other, the cells or the scale; all inside
  const sl = slanted.map((t) => { const size = +t.attrs["font-size"], w0 = textW(t.textContent, size), x = +t.attrs.x, y = +t.attrs.y, c = Math.SQRT1_2;
    return { x, y, size, xEnd: x + w0 * c + 0.72 * size * c, yTop: y - w0 * c - 0.72 * size * c, yLow: y + 0.21 * size * c }; });
  const sep = Math.min(...sl.slice(1).map((p, i) => (p.x - sl[i].x) * Math.SQRT1_2)), cellTop = Math.min(...cellsHM.map((r) => +r.attrs.y));
  const box = (t) => {
    const size = +t.attrs["font-size"], w0 = textW(t.textContent, size, t.attrs["font-weight"] === "bold"), x = +t.attrs.x, a = t.attrs["text-anchor"];
    const x0 = a === "end" ? x - w0 : a === "middle" ? x - w0 / 2 : x;
    return [x0, x0 + w0, +t.attrs.y - 0.72 * size, +t.attrs.y + 0.21 * size, t.textContent];
  };
  const tb = texts.filter((t) => !t.attrs.transform).map((t) => [...box(t), t.attrs.class]);
  const shapes = tags("rect", hm).filter((r) => ["decell", "keybar", "keybox"].includes(r.attrs.class)).map((r) => [+r.attrs.x, +r.attrs.x + +r.attrs.width, +r.attrs.y, +r.attrs.y + +r.attrs.height, r.attrs.class]);
  const hit = (p, q) => p[0] < q[1] - 0.01 && q[0] < p[1] - 0.01 && p[2] < q[3] - 0.01 && q[2] < p[3] - 0.01;
  const clashes = [];
  tb.forEach((p, i) => { tb.slice(i + 1).forEach((q) => { if (hit(p, q)) clashes.push(`${p[4]}/${q[4]}`); }); shapes.forEach((q) => { if (hit(p, q) && !(p[5] === "eq" && q[4] === "decell")) clashes.push(`${p[4]}/${q[4]}`); }); });
  const eqIn = texts.filter((t) => t.attrs.class === "eq").every((t) => { const b = box(t); return cellsHM.some((r) => b[0] >= +r.attrs.x && b[1] <= +r.attrs.x + +r.attrs.width && b[2] >= +r.attrs.y && b[3] <= +r.attrs.y + +r.attrs.height); });
  ok(eqIn, "heatmap: every \"=\" lies inside its cell");
  ok(sep >= sl[0].size && sl.every((p) => p.xEnd <= w && p.yTop >= 0 && p.yLow < cellTop) && clashes.length === 0 && tb.every((p) => p[0] >= 0 && p[1] <= w && p[2] >= 0 && p[3] <= h),
    `heatmap: slanted labels ${sep.toFixed(1)} px apart, above the cells; no text overlaps another text, a cell or the scale; nothing outside the plot (${clashes.slice(0, 4).join(", ")})`);
  ok(tags("table", col).length === 0, "DE page: no table in the gene column");
  const leftH = 32 + 12 + 70 + (V.rows * V.rowH + 52) + 22, rightH = Math.round(26 + 30 + V.umapDE + 2 + 4 + lays[0].height + 30 + h);
  console.log(`      heatmap height ${h} px`);
  const est = 36 + 12 + 34 + Math.max(leftH, rightH);
  ok(est <= 900 && Math.abs(leftH - rightH) <= 40, `DE page with a gene: about ${est} px from the top of the window; the right column ends near the table: left about ${leftH} px, right about ${rightH} px (with the 16-entry legend)`);
}
{ // the values shown and the CSV
  await main.find((x) => x.tagName === "BUTTON" && x.textContent === "Download CSV")[0].fire("click");
  const csv = parseCSV(await lastBlob.text()), head = csv[0], body = csv.slice(1);
  ok(body.length === union.size && head.length === 36, `CSV with no filter: ${body.length.toLocaleString("en-US")} rows, one per gene and cell type tested in any contrast, ${head.length} columns`);
  const groups = [["SLE_vs_HC", ["base_mean", "log2fc", "log2fc_se", "stat", "p", "padj", "deg", "cases", "controls", "design"]],
    ["SjD_vs_HC", ["base_mean", "log2fc", "log2fc_se", "stat", "p", "padj", "deg", "cases", "controls", "design"]],
    ["SLE_vs_SjD", ["log2fc_sle", "log2fc_se_sle", "log2fc_sjd", "log2fc_se_sjd", "diff", "se", "z", "p", "padj", "p_tost", "padj_tost", "deg_sle", "deg_sjd", "class"]]];
  let bad = 0, n = 0;
  for (const r of body) {
    const key = `${r[0]}\t${r[1]}`;
    let col = 2;
    for (const [c, keys] of groups) {
      const x = src[c].get(key);
      for (const k of keys) { if (r[col] !== (!x || x[k] === null ? "" : String(x[k]))) bad++; n++; col++; }
    }
  }
  ok(bad === 0, `CSV values identical to the result files the viewer loads: ${n.toLocaleString("en-US")} values, ${bad} differ`);
  const pv = (x) => (!x || x.padj === null ? "" : x.padj === 0 ? "0" : x.padj < 1e-3 ? x.padj.toExponential(1) : x.padj.toFixed(3));
  const f2 = (x, k) => (x ? x[k].toFixed(2) : "");
  let badShown = 0, padjShown = 0;
  for (const tr of deRows()) {
    const t = tags("td", tr).map((d) => d.textContent), key = `${t[1]}\t${t[0]}`;
    const a = src.SLE_vs_HC.get(key), b = src.SjD_vs_HC.get(key), c = src.SLE_vs_SjD.get(key);
    const want = [f2(a, "log2fc"), pv(a), f2(b, "log2fc"), pv(b), f2(c, "diff"), c && c.class ? c.class : "–"];
    if (JSON.stringify(t.slice(2)) !== JSON.stringify(want)) badShown++;
    padjShown += (t[3] !== "") + (t[5] !== "");
  }
  ok(badShown === 0, `table cells of the ${deRows().length.toLocaleString("en-US")} rows drawn equal the result files (log2FC and difference to 2 decimals, ${padjShown.toLocaleString("en-US")} adjusted P values to 2 significant digits or 3 decimals)`);
}
for (const [lab, text] of [["Gene", "Gene"], ["Class", "Class"], ["Contrast", "Filter on"], ["Minimum absolute log2 fold change", "|log2FC| ≥"], ["Maximum adjusted P", "Adjusted P ≤"], ["Differentially expressed only", "Differentially expressed only"]]) {
  const box = byLabel(lab), label = main.find((n) => n.tagName === "LABEL" && n.children.includes(box))[0];
  ok(label && label.textContent.includes(text) && !box.attrs.placeholder, `DE page: visible label "${text}" next to its box`);
}
noText("DE page"); clean("DE page");

// filters: the contrast selector sets what the |log2FC|, adjusted P and differentially expressed boxes apply to
const contrastSel = byLabel("Contrast"), padjIn = byLabel("Maximum adjusted P"), degIn = byLabel("Differentially expressed only"), geneBox = byLabel("Gene"), clsSel = byLabel("Class");
const lfcLabelText = () => main.find((n) => n.tagName === "LABEL" && n.children.includes(byLabel("Minimum absolute log2 fold change")))[0].textContent.trim();
contrastSel.value = "SLE_vs_SjD"; await contrastSel.fire("change"); await settleAll();
ok(lfcLabelText() === "|Difference| ≥", "SLE vs SjD: the fold change box reads |Difference| ≥");
contrastSel.value = "SjD_vs_HC"; await contrastSel.fire("change"); await settleAll();
ok(lfcLabelText() === "|log2FC| ≥", "SjD vs HC: the fold change box reads |log2FC| ≥");
clsSel.value = "Equivalent"; await clsSel.fire("change"); await settleAll();
{
  await main.find((x) => x.tagName === "BUTTON" && x.textContent === "Download CSV")[0].fire("click");
  const csv = parseCSV(await lastBlob.text()), iC = csv[0].indexOf("SLE vs SjD Class");
  const want = [...src.SLE_vs_SjD.values()].filter((r) => r.class === "Equivalent").length;
  ok(csv.length - 1 === want && csv.slice(1).every((r) => r[iC] === "Equivalent"), `Class selector, Equivalent: ${csv.length - 1} rows (${want} in the result file), all equivalent`);
}
clsSel.value = "all"; await clsSel.fire("change");
padjIn.value = "0.05"; await padjIn.fire("input");
degIn.checked = true; await degIn.fire("change"); await settleAll();
{
  await main.find((x) => x.tagName === "BUTTON" && x.textContent === "Download CSV")[0].fire("click");
  const body = parseCSV(await lastBlob.text()).slice(1), h = parseCSV(await lastBlob.text())[0];
  const iP = h.indexOf("SjD vs HC Adjusted P"), iD = h.indexOf("SjD vs HC DEG");
  ok(body.length > 0 && body.every((r) => r[iP] !== "" && Number(r[iP]) <= 0.05 && r[iD] === "true"),
    `filters follow the contrast selector: SjD vs HC, adjusted P ≤ 0.05, differentially expressed only gives ${body.length} rows, all meeting them`);
}
const ths = tags("th", deWrap()).filter((t) => !t.className.startsWith("group"));
await ths[2].fire("click"); await ths[2].fire("click"); // sort by log2FC SLE vs HC, descending
const wrapBefore = deWrap(), firstRowsBefore = deRows().slice(0, 5).map(geneOf).join(",");
const scrollsBefore = scrolls, pushesBefore = pushes;
const row = deRows().find((tr) => geneOf(tr) !== panelGene()), g1 = geneOf(row); // a gene other than the one shown
await row.fire("click"); await settleAll();
ok(panelGene() === g1 && location.hash === `#/gene/${encodeURIComponent(g1)}` && pushes === pushesBefore + 1, `row click: gene panel shows ${g1} and the address is #/gene/${g1}`);
ok(main.children[0] === root && deWrap() === wrapBefore && deRows().slice(0, 5).map(geneOf).join(",") === firstRowsBefore
  && contrastSel.value === "SjD_vs_HC" && padjIn.value === "0.05" && degIn.checked && scrolls === scrollsBefore,
  "row click: same page, table, filters, sort order and scroll position kept");
const sel = deRows().filter((tr) => tr.className === "click sel");
ok(sel.length >= 1 && sel.every((tr) => geneOf(tr) === g1), `row click: ${sel.length} row(s) of ${g1} highlighted`);
ok(tags("canvas", panel()).length === 2 && tags("canvas", panel()).every((c) => c.rects >= cells.n), "row click: two UMAPs drawn");

// the Gene box order: exact name, then names starting with the text, then names containing it
{
  const c0 = contrastSel.value, p0 = padjIn.value, d0 = degIn.checked;
  padjIn.value = ""; await padjIn.fire("input"); degIn.checked = false; await degIn.fire("change");
  geneBox.value = "cd2"; await geneBox.fire("input"); await settleAll();
  ok(panelGene() === "CD2" && location.hash === "#/gene/CD2", "Gene box: typing an exact symbol (cd2) shows CD2 in the right column without Enter or a row click");
  const genes = deRows().map(geneOf), rk = (g) => (g.toLowerCase() === "cd2" ? 0 : g.toLowerCase().startsWith("cd2") ? 1 : 2);
  const ranks = genes.map(rk), iNUD = genes.indexOf("NUDCD2");
  ok(genes[0] === "CD2" && ranks.every((r, i) => !i || r >= ranks[i - 1]) && iNUD > genes.lastIndexOf(genes.filter((g) => rk(g) === 1).at(-1)),
    `Gene box "cd2": CD2 first, then ${[...new Set(genes.filter((g) => rk(g) === 1))].slice(0, 4).join(", ")}…, then NUDCD2 and other names containing it`);
  geneBox.value = ""; await geneBox.fire("input");
  contrastSel.value = c0; await contrastSel.fire("change"); padjIn.value = p0; await padjIn.fire("input"); degIn.checked = d0; await degIn.fire("change"); await settleAll();
}
// the Gene box: typing filters the table; a partial name changes nothing in the right column, an exact symbol shows the gene
const shownBefore = panelGene();
geneBox.value = "IFI"; await geneBox.fire("input"); await settleAll();
const filtered = deRows().map(geneOf);
ok(filtered.length > 0 && filtered.every((g) => g.includes("IFI")) && panelGene() === shownBefore, `Gene box: typing IFI filters the table (${filtered.length} rows), the right column stays on ${shownBefore}`);
await geneBox.fire("keydown"); await settleAll();
ok(panelGene() === shownBefore, "Gene box: Enter on a partial name does not change the gene");
geneBox.value = "ifi6"; await geneBox.fire("input"); await settleAll();
ok(panelGene() === "IFI6" && location.hash === "#/gene/IFI6" && main.children[0] === root && padjIn.value === "0.05" && scrolls === scrollsBefore,
  "Gene box: typing an exact symbol (ifi6) shows IFI6 without Enter and without leaving the page");
ok(deRows().every((tr) => tr.className !== "click sel" || geneOf(tr) === "IFI6"), "Gene box: highlight follows the gene");
geneBox.value = ""; await geneBox.fire("input"); await settleAll();
{
  const gi = meta.genes.indexOf("IFI6"), g = D.parseGene(await D.loadBytes(`data/genes/${gi}.bin.gz`));
  const s = Array.from(g.val).sort((a, b) => a - b), p99 = s[Math.ceil(0.99 * s.length) - 1];
  ok(panel().textContent.includes(`≥ ${p99.toFixed(2)}`) && p99 < g.vmax, `IFI6: colour key up to the 99th percentile ${p99.toFixed(2)} (maximum ${g.vmax.toFixed(2)})`);
}
const colourBy = byLabel("Colour by");
for (const v of ["Dataset", "Cell type"]) { colourBy.value = v; await colourBy.fire("change"); }
ok(panel().find((n) => n.className === "legend").at(-1).children.length === meta.cell_types.length, "IFI6: colour selector redraws with its legend");
ok(panel().find((n) => n.className === "legend").at(-1).textContent.includes("HSPC") && tags("option", byLabel("Cell type")).every((o) => o.attrs.value !== "HSPC"),
  "DE page: HSPC stays in the UMAP legend while it is left out of the Cell type selector");
noText("DE page with a gene"); clean("DE page with a gene");
{ // choosing a cell type highlights its cells on both UMAPs and fades the others; All cell types fades nothing
  const ctSel = byLabel("Cell type"), code = meta.cell_types.indexOf("Classical monocytes");
  const nFocus = cells.cellType.filter((c) => c === code).length;
  ctSel.value = "Classical monocytes"; await ctSel.fire("change"); await settleAll();
  const [cE, cC] = tags("canvas", panel());
  ok(cE.fills["#f3f3f3"] === cells.n - nFocus && cC.fills["#f3f3f3"] === cells.n - nFocus && cC.rects >= cells.n,
    `cell type Classical monocytes: both UMAPs fade the ${(cells.n - nFocus).toLocaleString("en-US")} other cells and draw the ${nFocus.toLocaleString("en-US")} classical monocytes on top`);
  ctSel.value = "all"; await ctSel.fire("change"); await settleAll();
  ok(!tags("canvas", panel())[0].fills["#f3f3f3"] && !tags("canvas", panel())[1].fills["#f3f3f3"], "All cell types: nothing faded");
}

// the heatmap of several genes: every cell coloured from the log2FC and adjusted P of the table's rows
{
  // genes with a cell higher in SLE or higher in SjD, so that both colours of block 2 are tested
  const higherGenes = [...new Set([...src.SLE_vs_SjD.values()].filter((x) => x.class.startsWith("Higher")).map((x) => x.gene))].slice(0, 4);
  const scale = FIG4.lfc4, chan = (c) => [1, 3, 5].map((i) => parseInt(c.slice(i, i + 2), 16));
  const refColour = (v) => scale.colours[Math.round((Math.max(-4.5, Math.min(4.5, v)) - scale.from) / scale.step)].toLowerCase();
  const fmt = (x) => (x === null ? "not computed" : x === 0 ? "0" : x < 1e-3 ? x.toExponential(1) : x.toFixed(3));
  let worst = 0;
  for (const gname of ["MYC", "IFI27", "ISG15", "CD3E", "XIST", "LYZ", "SIGLEC10", "ENSG00000273442", ...higherGenes]) {
    await go(`#/gene/${gname}`);
    const rects = tags("rect", dotCell()).filter((r) => r.attrs.class === "decell");
    let bad = 0, nCol = 0, nWhite = 0, nGrey = 0;
    let nEq = 0, eqMarks = 0, nInc = 0;
    const eqTexts = tags("text", dotCell()).filter((t) => t.attrs.class === "eq");
    for (const r of rects) {
      const c = { "SLE vs HC": "SLE_vs_HC", "SjD vs HC": "SjD_vs_HC", "SLE vs SjD": "SLE_vs_SjD" }[r.attrs["data-contrast"]], x = src[c].get(`${r.attrs["data-ct"]}\t${gname}`);
      const title = tags("title", r)[0].textContent, fill = r.attrs.fill.toLowerCase();
      let want, wantTitle;
      if (!x) { want = "#e0e0e0"; wantTitle = `${r.attrs["data-ct"]}, ${r.attrs["data-contrast"]}: not tested`; nGrey++; }
      else if (c === "SLE_vs_SjD") {
        wantTitle = `${r.attrs["data-ct"]}, SLE vs SjD: difference ${x.diff.toFixed(2)}, ${x.class || "no class"}`;
        const mark = eqTexts.filter((t) => +t.attrs.x > +r.attrs.x && +t.attrs.x < +r.attrs.x + +r.attrs.width && +t.attrs.y > +r.attrs.y && +t.attrs.y < +r.attrs.y + +r.attrs.height).length;
        if (!x.class) { want = "#e0e0e0"; nGrey++; if (mark) bad++; }
        else if (x.class === "Higher in SLE") { want = meta.condition_colors[1].toLowerCase(); nCol++; if (mark) bad++; }
        else if (x.class === "Higher in SjD") { want = meta.condition_colors[2].toLowerCase(); nCol++; if (mark) bad++; }
        else if (x.class === "Equivalent") { want = "#ffffff"; nEq++; eqMarks += mark; if (mark !== 1) bad++; }
        else { want = "#ffffff"; nInc++; if (mark) bad++; }
      } else {
        wantTitle = `${r.attrs["data-ct"]}, ${r.attrs["data-contrast"]}: log2FC ${x.log2fc.toFixed(2)}, adjusted P ${fmt(x.padj)}`;
        if (x.padj !== null && x.padj < 0.05) { want = refColour(x.log2fc); nCol++; } else { want = "#ffffff"; nWhite++; }
      }
      const d = Math.max(...chan(fill).map((v, i) => Math.abs(v - chan(want)[i])));
      if (want !== "#e0e0e0" && want !== "#ffffff" && c !== "SLE_vs_SjD") worst = Math.max(worst, d);
      if (d > 1 || title !== wantTitle) bad++;
    }
    ok(bad === 0 && rects.length === 3 * deCTs.length && eqMarks === nEq && eqTexts.length === nEq,
      `heatmap ${gname}: ${nCol} coloured (log2FC with adjusted P < 0.05, or the SLE or SjD colour for higher in SLE or SjD), ${nWhite} white, ${nEq} equivalent with "=", ${nInc} inconclusive, ${nGrey} grey; colours, marks and hover text match the table's rows (${bad} differ)`);
  }
  console.log(`      largest heatmap colour difference from R's colorRamp2 (limits +-4): ${worst} (0-255 scale)`);
  const cols = [...new Set(tags("rect", dotCell()).filter((r) => r.attrs.class === "decell").map((r) => r.attrs["data-ct"]))];
  ok(JSON.stringify(cols) === JSON.stringify(deCTs) && !cols.includes("HSPC"), `heatmap: no HSPC column in either block (${cols.length} columns)`);
}

// shading only where an adjusted P exists and is below 0.05 (a missing adjusted P compared as null < 0.05 was true)
{
  const p0 = padjIn.value, d0 = degIn.checked;
  padjIn.value = ""; await padjIn.fire("input"); degIn.checked = false; await degIn.fire("change");
  geneBox.value = "MYC"; await geneBox.fire("input"); await settleAll();
  const shadedOk = (tr) => {
    const t = tags("td", tr), key = `${t[1].textContent}\t${t[0].textContent}`;
    return [["SLE_vs_HC", 2], ["SjD_vs_HC", 4], ["SLE_vs_SjD", 6]].every(([c, j]) => {
      const x = src[c].get(key), shaded = /\b(up|down)\b/.test(t[j].className || "");
      return shaded === Boolean(x && x.padj !== null && x.padj < 0.05);
    });
  };
  const myc = deRows().filter((tr) => geneOf(tr) === "MYC"), two = myc.filter((tr) => ["Cycling T&NK", "cDC2"].includes(tags("td", tr)[1].textContent));
  ok(two.length === 2 && two.every((tr) => !/\b(up|down)\b/.test(tags("td", tr)[4].className || "") && tags("td", tr)[5].textContent === "") && myc.every(shadedOk),
    "table: MYC SjD vs HC in Cycling T&NK (0.29) and cDC2 (0.64), without an adjusted P, are no longer shaded; every MYC cell shaded only with adjusted P < 0.05");
  let n = 0, badRows = 0;
  for (const gname of ["IFI", "CD", "MT", "RP"]) {
    geneBox.value = gname; await geneBox.fire("input"); await settleAll();
    for (const tr of deRows()) { n++; if (!shadedOk(tr)) badRows++; }
  }
  const missingSjD = [...src.SjD_vs_HC.values()].filter((x) => x.padj === null).length, missingSLE = [...src.SLE_vs_HC.values()].filter((x) => x.padj === null).length;
  ok(badRows === 0, `table: shading matches adjusted P < 0.05 in all ${n.toLocaleString("en-US")} rows drawn for four gene filters; cells without an adjusted P in the data: ${missingSLE} SLE vs HC, ${missingSjD.toLocaleString("en-US")} SjD vs HC`);
  geneBox.value = ""; await geneBox.fire("input");
  padjIn.value = p0; await padjIn.fire("input"); degIn.checked = d0; await degIn.fire("change"); await settleAll();
}

// the gene's rows in the table: a light grey background only
{
  padjIn.value = ""; await padjIn.fire("input"); degIn.checked = false; await degIn.fire("change");
  geneBox.value = "MYC"; await geneBox.fire("input"); await settleAll();
  const selRows = deRows().filter((tr) => tr.className === "click sel");
  const rules = [...CSS.matchAll(/tr\.sel[^{]*\{[^}]*\}/g)].map((x) => x[0]);
  ok(selRows.length > 0 && selRows.length < deRows().length && selRows.every((tr) => geneOf(tr) === panelGene())
    && /tr\.sel td \{ box-shadow: inset 0 2px 0 #000, inset 0 -2px 0 #000; \}/.test(CSS)
    && /tr\.sel td:first-child \{ box-shadow: inset 0 2px 0 #000, inset 0 -2px 0 #000, inset 2px 0 0 #000; \}/.test(CSS)
    && /tr\.sel td:last-child \{ box-shadow: inset 0 2px 0 #000, inset 0 -2px 0 #000, inset -2px 0 0 #000; \}/.test(CSS)
    && rules.every((r) => !/background|border|bold/.test(r)),
    `table: the ${selRows.length} row(s) of ${panelGene()} among ${deRows().length} framed, 2 px black around the whole row, no change of background or shading (no grey, no bold)`);
  // a gene whose name is in no other gene's name: with its name in the Gene box every row is that gene's, and nothing is framed
  const allGenes = [...new Set([...union].map((k) => k.split("\t")[1]))];
  const solo = allGenes.find((g) => [...union].filter((k) => k.endsWith(`\t${g}`)).length >= 3 && !allGenes.some((h) => h !== g && h.toLowerCase().includes(g.toLowerCase())));
  geneBox.value = solo; await geneBox.fire("input"); await settleAll();
  ok(panelGene() === solo && deRows().length >= 3 && deRows().every((tr) => geneOf(tr) === solo) && deRows().every((tr) => tr.className === "click"),
    `table: with only ${solo}'s ${deRows().length} rows in the table, no row is framed`);
  let part = solo.slice(0, -1); // a shorter filter that is not itself a gene symbol, so the gene shown stays
  while (meta.genes.some((h) => h.toLowerCase() === part.toLowerCase())) part = part.slice(0, -1);
  geneBox.value = part; await geneBox.fire("input"); await settleAll();
  const mixed = deRows();
  ok(panelGene() === solo && mixed.some((tr) => geneOf(tr) !== solo) && mixed.filter((tr) => tr.className === "click sel").every((tr) => geneOf(tr) === solo) && mixed.some((tr) => tr.className === "click sel"),
    `table: with other genes in the table too (filter "${part}", ${mixed.length} rows), ${solo}'s rows are framed again`);
  geneBox.value = "MYC"; await geneBox.fire("input"); await settleAll();
}
// Reset on the differential expression page: every control to its initial value, the gene shown unchanged
{
  const shown = panelGene(), ctSel = byLabel("Cell type"), lfcIn = byLabel("Minimum absolute log2 fold change");
  ctSel.value = "NK"; await ctSel.fire("change"); contrastSel.value = "SjD_vs_HC"; await contrastSel.fire("change");
  clsSel.value = "Equivalent"; await clsSel.fire("change"); geneBox.value = "IF"; await geneBox.fire("input");
  lfcIn.value = "1"; await lfcIn.fire("input"); padjIn.value = "0.01"; await padjIn.fire("input"); degIn.checked = true; await degIn.fire("change"); await settleAll();
  const btn = main.find((x) => x.tagName === "BUTTON" && x.textContent === "Reset")[0], ctrl = main.find((n) => n.className === "controls filtergroup")[0];
  await btn.fire("click"); await settleAll();
  await main.find((x) => x.tagName === "BUTTON" && x.textContent === "Download CSV")[0].fire("click");
  const rowsAfter = parseCSV(await lastBlob.text()).length - 1;
  ok(ctrl.children.at(-1) === btn && ctrl.children.at(-2).textContent === "Download CSV"
    && ctSel.value === "all" && contrastSel.value === "SLE_vs_HC" && clsSel.value === "all" && geneBox.value === "" && lfcIn.value === "" && padjIn.value === "" && !degIn.checked
    && rowsAfter === union.size && panelGene() === shown && !tags("canvas", panel())[0].fills["#f3f3f3"],
    `DE page: Reset next to Download CSV returns every control to its initial value (table back to all ${rowsAfter.toLocaleString("en-US")} rows, no cell type faded) and keeps ${shown} in the right column`);
  contrastSel.value = "SjD_vs_HC"; await contrastSel.fire("change"); await settleAll(); // a setting for the next test to find kept
}

// back button, direct links, old addresses
const wrapNow = deWrap();
location.hash = `#/gene/${encodeURIComponent(g1)}`; await listeners.popstate(); await settleAll();
ok(panelGene() === g1 && deWrap() === wrapNow, `back button: ${g1} again, table kept`);
await go("#/composition");
ok(activeNav() === "composition" && main.children[0] !== root, "composition opens as its own page");
await go("#/gene/ISG15");
ok(panelGene() === "ISG15" && activeNav() === "de" && main.children[0] === root && contrastSel.value === "SjD_vs_HC", "direct link #/gene/ISG15 opens Differential expression with ISG15 (table settings kept within the visit)");
await go("#/gene/ifi27");
ok(panelGene() === "IFI27" && deRows().every((tr) => tr.className !== "click sel" || geneOf(tr) === "IFI27"), "direct link is case-insensitive (#/gene/ifi27 shows IFI27)");
await go("#/gene/NOTAGENE"); ok(errs().length === 1, "unknown gene gives an error in the gene panel");
await go("#/de");
{
  const row = maps();
  ok(row && row.children.map((n) => n.className).join(",") === "pair" && row.children[0].children[0].children.map((n) => n.className || n.tagName).join(",") === "panelhead,umap,legendbox"
    && tags("canvas", row).length === 1 && byLabel("Colour by") && !panelGene() && !dotCell(),
    "#/de before a gene is chosen: the coloured UMAP with its selector and legend");
  const ctSel = byLabel("Cell type"), code = meta.cell_types.indexOf("pDC"), nFocus = cells.cellType.filter((c) => c === code).length;
  ctSel.value = "pDC"; await ctSel.fire("change"); await settleAll();
  ok(tags("canvas", panel())[0].fills["#f3f3f3"] === cells.n - nFocus, "#/de without a gene: the UMAP also highlights the chosen cell type (pDC)");
  ctSel.value = "all"; await ctSel.fire("change"); await settleAll();
}
noText("DE page without a gene");
await go("#/home"); ok(activeNav() === "" && tags("h1")[0].textContent.startsWith("Single-cell atlas"), "#/home opens the home page");

// the table per contrast (old #/celltype addresses still work)
await go("#/de");
padjIn.value = ""; await padjIn.fire("input"); degIn.checked = false; await degIn.fire("change"); await settleAll();
for (const c of ["SLE_vs_HC", "SjD_vs_HC", "SLE_vs_SjD"]) {
  await go(`#/celltype/Classical%20monocytes/${c}`);
  const t = tags("table", deWrap())[0], nth = tags("th", t).filter((x) => !x.className.startsWith("group")).length;
  ok(errs().length === 0 && activeNav() === "de" && byLabel("Cell type").value === "Classical monocytes" && contrastSel.value === c && rowsOfTable(t) - 1 > 100 && nth === 8,
    `old address #/celltype/Classical monocytes/${c}: table with ${rowsOfTable(t) - 1} rows, ${nth} columns`);
  await tags("th", deWrap()).filter((x) => !x.className.startsWith("group"))[1].fire("click");
  await main.find((x) => x.tagName === "BUTTON" && x.textContent === "Download CSV")[0].fire("click");
  ok(errs().length === 0, "  sort and CSV download run");
  clean(`table ${c}`);
}
await go("#/celltype/all/SLE_vs_SjD");
degIn.checked = true; await degIn.fire("change"); await settleAll();
{
  const label = main.find((n) => n.tagName === "LABEL" && n.children.includes(degIn))[0].textContent;
  await main.find((x) => x.tagName === "BUTTON" && x.textContent === "Download CSV")[0].fire("click");
  const csv = parseCSV(await lastBlob.text()), iC = csv[0].indexOf("SLE vs SjD Class");
  ok(label.includes("With a class only") && csv.length > 1 && csv.slice(1).every((r) => r[iC] !== ""), `SLE vs SjD: the box reads "With a class only" and keeps ${csv.length - 1} rows, all with a class`);
}
degIn.checked = false; await degIn.fire("change"); await settleAll();
await go("#/celltype/HSPC/SLE_vs_HC");
ok(byLabel("Cell type").value === "all" && deWrap() && !tags("option", byLabel("Cell type")).some((o) => o.attrs.value === "HSPC"),
  "old address with HSPC (no DE results): HSPC is not a choice, the table stays on all cell types");
await go("#/methods"); ok(activeNav() === "", "old Data and methods address opens the home page");

// --- composition ---
await go("#/composition");
const comp = D.rowsOf(await D.loadJSON("data/composition.json.gz"));
const nCred = comp.filter((r) => r.all_references && !r.reference).length;
ok(errs().length === 0 && tags("circle").length === nCred, `composition: ${tags("circle").length} points, one per change credible with every reference (${nCred})`);
{
  const side = main.find((n) => n.className === "cols composition")[0];
  ok(side && tags("svg", side.children[0]).length === 1 && tags("table", side.children[1]).length === 1, "composition: plot on the left, table on the right");
  const iCtrl = main.children.findIndex((n) => n.className === "controls"), iSide = main.children.indexOf(side);
  ok(iCtrl > -1 && iCtrl < iSide && side.children[1].children[0].className === "" && tags("table", side.children[1].children[0].children[0]).length === 1,
    "composition: download above both columns, so the plot and the table start at the same height");
}
{
  const dt = domTable(tags("table")[0]), need = tableWidth(dt.header, dt.rows), plotW = Number(tags("svg")[0].attrs.width);
  ok(need + V.gap + 560 <= V.container && plotW >= 560, `composition: table ${need.toFixed(0)} px, plot ${plotW} px (fills the rest of the container); no horizontal scroll`);
}
ok(main.className === "composition" && rowsOfTable(tags("table")[0]) - 1 === meta.cell_types.length
  && tags("th").filter((t) => !t.className.startsWith("group")).map((t) => t.textContent.replace(/ [▲▼]$/, "")).join("|") === "Cell type|log2FC|log2FC|log2FC"
  && tags("th").filter((t) => t.className.startsWith("group")).map((t) => t.textContent).join("|") === "|SLE vs HC|SjD vs HC|SLE vs SjD"
  && JSON.stringify(tags("th").filter((t) => t.className.startsWith("group")).map((t) => t.className)) === JSON.stringify(["group blank", "group gs", "group gs", "group gs"])
  && tags("td", tags("tr", tags("tbody")[0])[0]).slice(1).every((td) => td.className.split(" ").includes("gs")),
  "composition: one group per contrast (SLE vs HC, SjD vs HC, SLE vs SjD) over its log2FC column, with the vertical line, rule and space between groups");
{
  const trs = tags("tr", tags("tbody")[0]);
  let bad = 0, values = 0;
  trs.forEach((tr) => {
    const tds = tags("td", tr), ct = tds[0].textContent;
    ["SLE vs HC", "SjD vs HC", "SLE vs SjD"].forEach((k, j) => {
      const x = comp.find((r) => r.contrast === k && r.cell_type === ct);
      const want = x && x.all_references && !x.reference ? x.log2fc.toFixed(2) : "–";
      if (tds[j + 1].textContent !== want) bad++;
      if (want !== "–") values++;
    });
  });
  ok(bad === 0 && values === nCred, `composition table: ${values} log2 fold changes, only where credible with every reference (the plotted points), a dash elsewhere; ${bad} differ from the result file`);
  ok(main.find((n) => n.className === "legend")[0].textContent === "increaseddecreased", "composition: legend reads increased, decreased");
}
await tags("button")[0].fire("click");
noText("composition"); clean("composition");

// --- header tooltips (title on hover, nothing visible) ---
{
  const TIP = {
    difference: "log2FC of SLE vs HC minus log2FC of SjD vs HC, each disease against the controls of its own datasets",
    class: "Genes differentially expressed in either disease: higher in SLE or SjD if adjusted P < 0.05 and |difference| ≥ 1, equivalent if adjusted equivalence P < 0.05 (margin 1 log2FC), otherwise inconclusive",
    composition: "scCODA log2 fold change, shown only where the change is credible with every reference cell type",
    nes: "Normalised enrichment score: positive, the gene set is higher in the first group named; negative, lower",
  };
  const compThs = tags("th").filter((t) => t.className.split(" ").includes("gs"));
  ok(compThs.length === 6 && compThs.every((t) => t.attrs.title === TIP.composition), "tooltip: the contrast columns of the composition table (group and column headers)");
  await go("#/celltype/all/SLE_vs_HC");
  const deThs = tags("th", deWrap()).filter((t) => !t.className.startsWith("group"));
  const dth = deThs.find((t) => thLines(t)[0] === "Difference"), cth = deThs.find((t) => thLines(t)[0] === "Class");
  ok(dth.attrs.title === TIP.difference && cth.attrs.title === TIP.class, "tooltip: Difference and Class headers of the differential expression table");
  await go("#/pathways");
  const nth = tags("th").find((t) => thLines(t)[0] === "NES");
  ok(nth.attrs.title === TIP.nes, "tooltip: NES header of the pathway enrichment table");
  await go("#/composition");
}

// --- pathways ---
await go("#/pathways");
{
  const ctrl = main.find((n) => n.className === "controls");
  const kinds = ctrl.length === 1 ? ctrl[0].find((n) => ["SELECT", "INPUT", "BUTTON"].includes(n.tagName)).map((n) => n.tagName).join(",") : "";
  ok(kinds === "SELECT,SELECT,INPUT,INPUT,INPUT,BUTTON,BUTTON" && main.className === "pathways", `pathways: one row of controls (contrast, cell type, gene set, adjusted P, significant only, download, reset): ${kinds}`);
  const sig = byLabel("Significant only"), sigLabel = main.find((n) => n.tagName === "LABEL" && n.children.includes(sig))[0];
  sig.checked = true; await sig.fire("change");
  await main.find((x) => x.tagName === "BUTTON" && x.textContent === "Download CSV")[0].fire("click");
  const body = parseCSV(await lastBlob.text()).slice(1), want = D.rowsOf(await D.loadJSON("data/gsea.json.gz")).filter((r) => r.contrast === "SLE vs HC" && r.padj < 0.05).length;
  ok(sigLabel.textContent.trim() === "Significant only" && body.length === want && body.every((r) => Number(r[5]) < 0.05),
    `pathways: Significant only keeps the ${body.length} gene sets with adjusted P < 0.05 (SLE vs HC: ${want} in the result file)`);
  sig.checked = false; await sig.fire("change");
  for (const [lab, text] of [["Contrast", "Contrast"], ["Cell type", "Cell type"], ["Gene set contains", "Gene set"], ["Maximum adjusted P", "Adjusted P ≤"]]) {
    const box = byLabel(lab), label = main.find((n) => n.tagName === "LABEL" && n.children.includes(box))[0];
    ok(label && label.textContent.startsWith(text) && !box.attrs.placeholder, `pathways: visible label "${text}" next to its box`);
  }
  ok(tags("option", byLabel("Cell type"))[0].textContent === "All cell types", "pathways: the cell type selector starts with All cell types");
  { // the cell types with pathway results, derived from the file; HSPC left out of the selector and the heatmap
    const gs = D.rowsOf(await D.loadJSON("data/gsea.json.gz")), pwCTs = meta.cell_types.filter((c) => gs.some((r) => r.cell_type === c));
    const opts = tags("option", byLabel("Cell type")).slice(1).map((o) => o.attrs.value);
    const cols = [...new Set(tags("rect").filter((r) => r.attrs.class === "cell").map((r) => r.attrs["data-ct"]))];
    ok(JSON.stringify(opts) === JSON.stringify(pwCTs) && JSON.stringify(cols) === JSON.stringify(pwCTs) && !opts.includes("HSPC") && !cols.includes("HSPC"),
      `pathways: selector and heatmap columns are the ${pwCTs.length} cell types with pathway results (${meta.cell_types.filter((c) => !pwCTs.includes(c)).join(", ")} left out)`);
  }
  const side = main.find((n) => n.className === "cols pathways")[0];
  ok(side && side.children[0].className === "heat" && tags("svg", side.children[0]).length === 1 && tags("table", side.children[1]).length === 1, "pathways: heatmap on the left, table on the right");
  const svg = tags("svg", side.children[0])[0], svgH = Number(svg.attrs.height), svgW = Number(svg.attrs.width);
  const wrap = side.children[1].find((n) => (n.className || "").startsWith("tablewrap"))[0];
  ok(wrap.attrs.style === `height:${svgH}px;max-height:none` && tags("table", wrap)[0].className === "compact fill", `pathways: table box as tall as the heatmap (${svgH} px), own scroll, filling the remaining width`);
  const cellH = Number(tags("rect", svg).find((r) => r.attrs.class === "cell").attrs.height);
  ok(cellH === 13 && svgH <= 700, `pathways: heatmap rows ${cellH} px; the 44 rows and the column labels in ${svgH} px`);
  let worstNeed = 0;
  for (const v of ["SLE vs HC", "SjD vs HC", "SLE vs SjD"]) {
    const s = tags("select")[0]; s.value = v; await s.fire("change");
    const dt = domTable(tags("table", main.find((n) => n.className === "cols pathways")[0].children[1])[0]);
    worstNeed = Math.max(worstNeed, tableWidth(dt.header, dt.rows));
  }
  tags("select")[0].value = "SLE vs HC"; await tags("select")[0].fire("change");
  const avail = V.container - svgW - V.gap;
  ok(worstNeed <= avail, `pathways: heatmap ${svgW} px; table needs ${worstNeed.toFixed(0)} px of the remaining ${avail} px: no horizontal scroll`);
}
const hexOf = (c) => c.toLowerCase();
const chan = (c) => [1, 3, 5].map((i) => parseInt(c.slice(i, i + 2), 16));
let worst = 0;
for (const v of ["SLE vs HC", "SjD vs HC", "SLE vs SjD"]) {
  const s = tags("select")[0]; s.value = v; await s.fire("change");
  const cellsR = tags("rect").filter((r) => r.attrs.class === "cell");
  const rowSets = [...new Set(cellsR.map((r) => r.attrs["data-set"]))], colCTs = [...new Set(cellsR.map((r) => r.attrs["data-ct"]))];
  ok(JSON.stringify(rowSets) === JSON.stringify(FIG4.gene_sets) && JSON.stringify(colCTs) === JSON.stringify(FIG4.cell_types),
    `pathways ${v}: ${rowSets.length} rows and ${colCTs.length} columns in the order of Figure 4`);
  const ref = new Map(FIG4.cells.filter((c) => c.contrast === v).map((c) => [`${c.gene_set}|${c.cell_type}`, c.colour]));
  let mismatch = 0, coloured = 0;
  for (const r of cellsR) {
    const want = ref.get(`${r.attrs["data-set"]}|${r.attrs["data-ct"]}`) || "#FFFFFF";
    const d = Math.max(...chan(hexOf(r.attrs.fill)).map((x, i) => Math.abs(x - chan(hexOf(want))[i])));
    worst = Math.max(worst, d);
    if (d > 1) mismatch++;
    if (hexOf(r.attrs.fill) !== "#ffffff") coloured++;
  }
  ok(mismatch === 0 && coloured === ref.size, `pathways ${v}: ${coloured} coloured cells as in Figure 4 (${ref.size}), colours within 1 unit per channel of R's colorRamp2`);
}
console.log(`      largest colour difference from R: ${worst} (0-255 scale)`);
{
  const setF = byLabel("Gene set contains"); setF.value = "interferon"; await setF.fire("input");
  const rowSets = [...new Set(tags("rect").filter((r) => r.attrs.class === "cell").map((r) => r.attrs["data-set"]))];
  const tableRows = rowsOfTable(tags("table")[0]);
  ok(JSON.stringify(rowSets) === JSON.stringify(FIG4.gene_sets.filter((g) => g.includes("INTERFERON"))) && tableRows > 0,
    `pathways: the gene set filter applies to the heatmap (${rowSets.length} rows, same order) and to the table (${tableRows} rows)`);
  setF.value = ""; await setF.fire("input");
  await main.find((x) => x.tagName === "BUTTON" && x.textContent === "Download CSV")[0].fire("click");
}
{
  const ctSel = byLabel("Cell type"); ctSel.value = "NK"; await ctSel.fire("change");
  const trs = tags("tr", tags("tbody")[0]), sel = tags("rect").filter((r) => r.attrs.class === "colsel");
  const j = FIG4.cell_types.indexOf("NK"), firstCell = tags("rect").filter((r) => r.attrs.class === "cell" && r.attrs["data-ct"] === "NK")[0];
  ok(trs.length > 0 && trs.every((tr) => tags("td", tr)[0].textContent === "NK") && sel.length === 1 && sel[0].attrs.x === firstCell.attrs.x
    && tags("text").find((t) => t.attrs.class === "collab" && t.textContent === "NK").attrs["font-weight"] === "bold",
    `pathways, cell type NK: table filtered to NK (${trs.length} rows), NK column framed and its label bold in the heatmap (column ${j + 1})`);
  ctSel.value = "all"; await ctSel.fire("change");
  ok(tags("rect").filter((r) => r.attrs.class === "colsel").length === 0, "pathways, All cell types: no column framed");
}
ok(main.textContent.includes("TNFA signaling via NFKB") && !main.textContent.includes("HALLMARK_"), "pathways: readable gene set names");
{ // Reset on the pathway enrichment page
  const [cSel, ctS] = tags("select"), setIn = byLabel("Gene set contains"), pIn = byLabel("Maximum adjusted P"), sIn = byLabel("Significant only");
  cSel.value = "SjD vs HC"; await cSel.fire("change"); ctS.value = "NK"; await ctS.fire("change");
  setIn.value = "interferon"; await setIn.fire("input"); pIn.value = "0.01"; await pIn.fire("input"); sIn.checked = true; await sIn.fire("change");
  const btn = main.find((x) => x.tagName === "BUTTON" && x.textContent === "Reset")[0];
  await btn.fire("click");
  await main.find((x) => x.tagName === "BUTTON" && x.textContent === "Download CSV")[0].fire("click");
  const rowsAfter = parseCSV(await lastBlob.text()).length - 1, want = D.rowsOf(await D.loadJSON("data/gsea.json.gz")).filter((r) => r.contrast === "SLE vs HC").length;
  const ctrlRow = main.find((n) => n.className === "controls")[0].children;
  ok(ctrlRow.at(-1) === btn && ctrlRow.at(-2).textContent === "Download CSV" && cSel.value === "SLE vs HC" && ctS.value === "all" && setIn.value === "" && pIn.value === "" && !sIn.checked
    && rowsAfter === want && tags("rect").filter((r) => r.attrs.class === "colsel").length === 0
    && [...new Set(tags("rect").filter((r) => r.attrs.class === "cell").map((r) => r.attrs["data-set"]))].length === FIG4.gene_sets.length,
    `pathways: Reset next to Download CSV returns every control to its initial value (SLE vs HC, ${rowsAfter} rows, all ${FIG4.gene_sets.length} heatmap rows, no column framed)`);
}
noText("pathways"); clean("pathways");
ok(errors.length === 0, `console.error calls: ${errors.length}`);
ok(fetched.every((p) => !/^https?:/.test(p)), `no external requests (${fetched.length} fetches, all relative paths)`);
console.log(failures ? `${failures} FAILED` : "ALL PASS");
process.exit(failures ? 1 : 0);
