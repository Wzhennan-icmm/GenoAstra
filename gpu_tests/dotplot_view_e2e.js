// End-to-end test of the interactive dot plot page in headless Chrome: zoom buttons and axis lock, the overview,
// region selection (ranges, alignments in the region), alignment selection, sequence extraction checked base by
// base against the FASTA files, base-level alignment, exports; first served by mumsyn-gui (sequences read by the
// server), then opened as a local file with the FASTA files read in the browser (one of them gzipped).
//
//   node dotplot_view_e2e.js PAGE_URL PAGE_FILE REF.fa QRY.fa OUT_DIR [CHROME]
//
// PAGE_URL: the page as served by mumsyn-gui (/files/JOB/KEY/X.dotplot.html); PAGE_FILE: the same page on disk.
// With MUMSYN (environment: the mumsyn script), also a page holding only some of its alignments, served by
// mumsyn-gui: the alignments of zoomed views read from the alignment file, equal to a scan of the file; and a
// session (view, filters, selected alignment) saved, drawn by mumsyn dotplot --session with the same alignments,
// loaded back into a new page.
"use strict";
const fs = require("fs");
const path = require("path");
const zlib = require("zlib");
const os = require("os");
const { startChrome, openPage, sleep } = require("./gui_e2e_test.js");

const [URL1, FILE1, REF, QRY, OUT, CHROME] = process.argv.slice(2);
if (!URL1 || !FILE1 || !REF || !QRY || !OUT) {
  console.error("usage: node dotplot_view_e2e.js PAGE_URL PAGE_FILE REF.fa QRY.fa OUT_DIR [CHROME]"); process.exit(2);
}
if (CHROME) process.env.MXG_CHROME = CHROME;
fs.mkdirSync(OUT, { recursive: true });
let failures = 0;
function ok(c, what) { console.log((c ? "ok   " : "FAIL ") + what); if (!c) failures++; }

function readFasta(p) {
  const m = new Map();
  let name = null, buf = [];
  for (const line of fs.readFileSync(p, "utf8").split(/\r?\n/)) {
    if (line.startsWith(">")) { if (name !== null) m.set(name, buf.join("")); name = line.slice(1).trim().split(/\s+/)[0]; buf = []; }
    else buf.push(line.trim());
  }
  if (name !== null) m.set(name, buf.join(""));
  return m;
}
const COMP = { A: "T", C: "G", G: "C", T: "A", N: "N", a: "t", c: "g", g: "c", t: "a", n: "n" };
const rc = s => s.split("").reverse().map(c => COMP[c] || c).join("");
const genomes = { x: readFasta(REF), y: readFasta(QRY) };
function parseFasta(text) {
  const recs = [];
  for (const block of text.split(/^>/m).slice(1)) {
    const lines = block.split("\n");
    recs.push({ head: lines[0], seq: lines.slice(1).join("").replace(/\s/g, "") });
  }
  return recs;
}
// ">GENOME|seq:start-end(+|-) ..." -> the expected sequence
function truth(head, axisOf) {
  const m = /^([^|]+)\|(.+):(\d+)-(\d+)\(([+-])\)/.exec(head);
  if (!m) return null;
  const g = genomes[axisOf(m[1])], s = g && g.get(m[2]);
  if (!s) return null;
  const sub = s.slice(+m[3] - 1, +m[4]);
  return m[5] === "-" ? rc(sub) : sub;
}
function checkFasta(text, axisOf, what) {
  const recs = parseFasta(text);
  let good = recs.length > 0, bad = "";
  for (const r of recs) {
    const t = truth(r.head, axisOf);
    if (t === null || t.toUpperCase() !== r.seq.toUpperCase()) { good = false; bad = r.head + " (" + r.seq.length + " vs " + (t ? t.length : "?") + ")"; break; }
  }
  ok(good, what + ": " + recs.length + " sequence(s) identical to the FASTA files" + (bad ? "; first difference " + bad : ""));
  return recs;
}

async function drag(page, x0, y0, x1, y1) {
  await page.s("Input.dispatchMouseEvent", { type: "mouseMoved", x: x0, y: y0 });
  await page.s("Input.dispatchMouseEvent", { type: "mousePressed", x: x0, y: y0, button: "left", clickCount: 1 });
  for (let k = 1; k <= 8; k++) await page.s("Input.dispatchMouseEvent", { type: "mouseMoved", x: x0 + (x1 - x0) * k / 8, y: y0 + (y1 - y0) * k / 8, button: "left", buttons: 1 });
  await page.s("Input.dispatchMouseEvent", { type: "mouseReleased", x: x1, y: y1, button: "left", clickCount: 1 });
}
async function clickAt(page, x, y) {
  for (const type of ["mouseMoved", "mousePressed", "mouseReleased"])
    await page.s("Input.dispatchMouseEvent", { type, x, y, button: "left", clickCount: 1 });
}
// page geometry: the plot frame and the alignments, at the current view (computed like the page does)
const GEOM = `(() => {
  const D = JSON.parse(document.getElementById('dotdata').textContent), st = DotPlot.makeState(D);
  const cv = document.getElementById('cv'), b = cv.getBoundingClientRect(), lay = DotPlot.layout(st, parseFloat(cv.style.width));
  const A = st.A, out = [];
  for (let i = 0; i < st.nA; i++) { const o = i * 12; out.push([A[o], A[o + 1], A[o + 2], A[o + 3], A[o + 11], A[o + 7] - A[o + 6] + 1]); }
  return { left: b.left, top: b.top, L: lay.L, T: lay.T, PW: lay.PW, PH: lay.PH, X: st.AX.total, Y: st.AY.total, alns: out,
           xname: st.AX.name, yname: st.AY.name };
})()`;
function px(g, x, y) { return [g.left + g.L + x / g.X * g.PW, g.top + g.T + g.PH - y / g.Y * g.PH]; }
let DL = null;
async function outText(page) {
  await page.wait(`(() => { const t = document.querySelector('#out textarea'); return t && t.value.length ? t.value : null; })()`, "extracted sequences", 60000);
  // the whole FASTA file: the download (the page shows the first 200 kB)
  for (const f of fs.readdirSync(DL)) fs.rmSync(path.join(DL, f), { force: true });
  const okb = await page.eval(`(() => { const b = [...document.querySelectorAll('#out button')].find(b => b.textContent === '下载 FASTA'); if (!b) return false; b.click(); return true; })()`);
  if (!okb) throw new Error("no download button");
  for (let i = 0; i < 300; i++) {
    const fs1 = fs.readdirSync(DL).filter(f => !f.endsWith(".crdownload"));
    if (fs1.length) { await sleep(100); return fs.readFileSync(path.join(DL, fs1[0]), "utf8"); }
    await sleep(100);
  }
  throw new Error("FASTA file not downloaded");
}
async function changed(page, before, what) {
  try { await page.wait(`document.querySelector('#status').textContent !== ${JSON.stringify(before)}`, what, 3000); return true; }
  catch (e) { return false; }
}
async function sideButton(page, label) {
  const okb = await page.eval(`(() => { const b = [...document.querySelectorAll('#sidebody button')].find(b => b.textContent === ${JSON.stringify(label)}); if (!b) return false; b.click(); return true; })()`);
  if (!okb) throw new Error("no button " + label + " in the side panel");
}

async function scenario(cdp, url, mode, errors) {
  const page = await openPage(cdp, url, errors, OUT);
  await page.wait(`document.querySelector('#status') && document.querySelector('#status').textContent.length > 10`, "viewer loaded");
  const g = await page.eval(GEOM);
  const axisOf = n => n === g.xname ? "x" : "y";
  if (mode === "server") {
    await page.wait(`/GenoAstra/.test(document.querySelector('#seqs').textContent)`, "sequences through mumsyn-gui", 10000);
    ok(true, "served by mumsyn-gui: sequences read by the server");
  } else ok(/序列…/.test(await page.eval(`document.querySelector('#seqs').textContent`)), "local file: no sequence source yet");

  // zoom buttons, axis lock, overview
  const s0 = await page.eval(`document.querySelector('#status').textContent`);
  await page.click("#zin");
  ok(await changed(page, s0, "zoom in"), "zoom in button");
  const s1 = await page.eval(`document.querySelector('#status').textContent`);
  ok(await page.wait(`getComputedStyle(document.querySelector('#mini')).display === 'block'`, "overview shown"), "overview of the whole plot shown while zoomed in");
  await page.eval(`(() => { const z = document.querySelector('#zax'); z.value = 'x'; z.dispatchEvent(new Event('change')); })()`);
  await page.click("#zin");
  await changed(page, s1, "zoom x");
  const s2 = await page.eval(`document.querySelector('#status').textContent`);
  const yPart = s => s.split("纵轴")[1].split("　·　")[0], xPart = s => s.split("纵轴")[0];
  ok(xPart(s2) !== xPart(s1) && yPart(s2) === yPart(s1), "zoom of the horizontal axis only");
  const mb = await page.eval(`(() => { const r = document.querySelector('#mini').getBoundingClientRect(); return [r.left, r.top, r.width, r.height]; })()`);
  await clickAt(page, mb[0] + mb[2] * 0.9, mb[1] + mb[3] * 0.1);
  ok(await changed(page, s2, "overview click"), "click on the overview moves the view");
  await page.eval(`(() => { const z = document.querySelector('#zax'); z.value = ''; z.dispatchEvent(new Event('change')); })()`);
  await page.click("#reset");
  await page.wait(`getComputedStyle(document.querySelector('#mini')).display === 'none'`, "overview hidden at full view");
  await page.shot(mode + "_01_full");

  // region: a box around the longest alignment (and its neighbours)
  const L = g.alns.map((a, i) => [a[5], i]).sort((p, q) => q[0] - p[0])[0][1], a = g.alns[L];
  const p0 = px(g, Math.min(a[0], a[2]), Math.min(a[1], a[3])), p1 = px(g, Math.max(a[0], a[2]), Math.max(a[1], a[3]));
  await page.click("#tsel");
  await drag(page, p0[0] - 12, p1[1] - 12, p1[0] + 12, p0[1] + 12);
  await page.wait(`!document.querySelector('#side').hidden && /选中的区域/.test(document.querySelector('#sidetitle').textContent)`, "region panel");
  const nrows = await page.eval(`document.querySelectorAll('#sidebody tbody tr').length`);
  ok(nrows >= 1, "region: ranges and " + nrows + " alignment(s) listed");
  ok(await page.eval(`/区域内的比对：\\d+ 个/.test(document.querySelector('#sidebody').textContent)`), "region: summary of the alignments in it");
  if (mode === "file") {
    await sideButton(page, "区域序列");
    await page.wait(`document.querySelector('#seqdlg').open`, "FASTA dialog opens when sequences are needed");
    ok(true, "local file: extraction asks for the FASTA files");
    const doc = await page.s("DOM.getDocument", { depth: 0 });
    for (const [sel, f] of [["#fx", REF], ["#fy", QRY + ".gz"]]) {
      const n = await page.s("DOM.querySelector", { nodeId: doc.root.nodeId, selector: sel });
      await page.s("DOM.setFileInputFiles", { nodeId: n.nodeId, files: [path.resolve(f)] });
    }
    await page.wait(`/已读取/.test(document.querySelector('#sdxs').textContent) && /已读取/.test(document.querySelector('#sdys').textContent)`, "FASTA files read in the browser", 120000);
    ok(true, "local FASTA files indexed in the browser (" + path.basename(REF) + ", " + path.basename(QRY) + ".gz)");
    await page.wait(`!document.querySelector('#seqdlg').open && document.querySelector('#out textarea')`, "the requested extraction runs once the files are read", 60000);
    ok(true, "the requested extraction runs once the files are read");
  }
  await sideButton(page, "区域序列");
  const reg = await outText(page);
  checkFasta(reg, axisOf, "region sequences");
  await sideButton(page, "比对上的部分");
  await page.wait(`(() => { const t = document.querySelector('#out textarea'); return t && /aln1 /.test(t.value); })()`, "aligned parts");
  checkFasta(await outText(page), axisOf, "aligned parts of the region (reverse alignments reverse complemented)");
  await page.shot(mode + "_03_region");

  // alignment: the first row of the table
  await page.eval(`document.querySelector('#sidebody tbody tr').click()`);
  await page.wait(`/比对（/.test(document.querySelector('#sidetitle').textContent)`, "alignment panel");
  await sideButton(page, "两段序列");
  await page.wait(`(() => { const t = document.querySelector('#out textarea'); return t && /identity=/.test(t.value); })()`, "alignment sequences");
  const recs = checkFasta(await outText(page), axisOf, "the two sequences of an alignment");
  ok(recs.length === 2, "alignment: one sequence from each genome");
  // base alignment of a 4 kb part: zoom the horizontal axis on the middle of the alignment
  const head = recs[0].head, m = /\|(.+):(\d+)-(\d+)/.exec(head), mid = Math.round((+m[2] + +m[3]) / 2);
  await page.eval(`(() => { document.querySelector('#gox').value = ${JSON.stringify(m[1] + ":" + (mid - 2000) + "-" + (mid + 2000))}; document.querySelector('#goy').value = ''; document.querySelector('#go').click(); })()`);
  await sleep(300);
  await sideButton(page, "碱基比对");
  await page.wait(`document.querySelector('pre.bal') && document.querySelector('pre.bal').textContent.length > 100`, "base alignment", 60000);
  const sum = await page.eval(`[...document.querySelectorAll('#out .sum')].map(e => e.textContent).join(' ')`);
  const idy = parseFloat((/identity ([\d.]+)%/.exec(sum) || [])[1]);
  ok(idy > 85 && /列/.test(sum), "base alignment of the part in view: " + sum.replace(/\s+/g, " ").slice(0, 160));
  // the aligned rows rebuilt from the text are the bases of the genomes
  const pre = await page.eval(`document.querySelector('pre.bal').textContent`);
  const rows = pre.split("\n").filter(l => l.trim());
  const xr = rows.filter((_, k) => k % 3 === 0).map(l => l.trim().split(/\s+/)), first = xr[0], last = xr[xr.length - 1];
  const xs = xr.map(t => t[2]).join("").replace(/-/g, ""), xstart = +first[1].replace(/,/g, ""), xend = +last[3].replace(/,/g, "");
  ok(xs.toUpperCase() === genomes.x.get(m[1]).slice(xstart - 1, xend).toUpperCase(), "base alignment: horizontal row = " + m[1] + ":" + xstart + "-" + xend);
  await page.shot(mode + "_04_bases", true);

  // a click on an alignment selects it
  await page.click("#reset");
  await sleep(200);
  const g2 = await page.eval(GEOM), b2 = g2.alns[L], c = px(g2, (b2[0] + b2[2]) / 2, (b2[1] + b2[3]) / 2);
  await page.click("#tzoom");
  await clickAt(page, c[0], c[1]);
  await page.wait(`/比对（/.test(document.querySelector('#sidetitle').textContent)`, "click selects an alignment");
  ok(true, "click on an alignment opens its details");
  await page.s("Input.dispatchKeyEvent", { type: "keyDown", key: "Escape", code: "Escape" });
  await page.s("Input.dispatchKeyEvent", { type: "keyUp", key: "Escape", code: "Escape" });
  await page.wait(`document.querySelector('#side').hidden`, "Esc closes the panel");
  ok(true, "Esc closes the side panel");
  return page;
}

// a page holding 300 of 3,000 alignments (synthetic, in the job folder), served by mumsyn-gui
async function windows(cdp, errors) {
  const MUMSYN = process.env.MUMSYN;
  if (!MUMSYN) { console.log("  (no MUMSYN: window queries not tested)"); return; }
  const DP = require(path.join(__dirname, "..", "scripts", "dotplot_view.js"));
  const dir = path.dirname(FILE1), base = URL1.slice(0, URL1.lastIndexOf("/") + 1);
  const R = [...genomes.x].map(([n, s]) => [n, s.length]), Q = [...genomes.y].map(([n, s]) => [n, s.length]);
  let x = 4242;
  const rnd = () => (x = (x * 1103515245 + 12345) >>> 0) / 4294967296, pick = a => a[Math.floor(rnd() * a.length)];
  const by = new Map(), recs = [];
  for (let i = 0; i < 3000; i++) {
    const [r, rl] = pick(R), [q, ql] = pick(Q), L = Math.min(rl, ql) - 1 > 50 ? 50 + Math.floor(rnd() * rnd() * Math.min(20000, Math.min(rl, ql) - 60)) : 1;
    const rs = 1 + Math.floor(rnd() * (rl - L)), qs = 1 + Math.floor(rnd() * (ql - L)), fwd = rnd() < 0.7;
    const rec = { r, q, rs, re: rs + L - 1, qs, qe: qs + L - 1, fwd, err: Math.floor(rnd() * L / 20) };
    recs.push(rec);
    const k = r + "\t" + q;
    if (!by.has(k)) by.set(k, { rl, ql, L: [] });
    by.get(k).L.push(rec);
  }
  const lines = [REF + " " + QRY, "NUCMER"];
  by.forEach((g, k) => {
    const [r, q] = k.split("\t");
    lines.push(">" + r + " " + q + " " + g.rl + " " + g.ql);
    g.L.forEach(a => { lines.push([a.rs, a.re, a.fwd ? a.qs : a.qe, a.fwd ? a.qe : a.qs, a.err, a.err, 0].join(" "), "0"); });
  });
  fs.writeFileSync(path.join(dir, "win.delta"), lines.join("\n") + "\n");
  const r = require("child_process").spawnSync(MUMSYN, ["dotplot", "win.delta", "--prefix", "win", "--formats", "svg"],
    { cwd: dir, encoding: "utf8", env: Object.assign({}, process.env, { MUMSYN_DOT_HTML_MAX_ALNS: "300" }) });
  ok(r.status === 0 && fs.existsSync(path.join(dir, "win.html")), "page holding 300 of 3,000 alignments written" + (r.status ? ": " + r.stderr : ""));
  const D = JSON.parse(/<script type="application\/json" id="dotdata">([\s\S]*?)<\/script>/.exec(fs.readFileSync(path.join(dir, "win.html"), "utf8"))[1].replace(/<\\\//g, "</"));
  ok(D.alns.length / 12 === 300 && D.meta.total === 3000 && D.meta.src === "win.delta", "the page: 300 alignments held, 3,000 in all, its alignment file");
  const st = DP.makeState(D);
  // the alignments crossing a view, from the file (as the page maps them)
  function scan(v, minlen) {
    let inView = 0; const kept = [];
    recs.forEach(a => {
      const m = DP.mapAln(st, a.r, a.rs, a.re, a.q, a.qs, a.qe, a.fwd);
      if (!m) return;
      const mm = m.map(Math.round);
      if (!DP.clipSeg(mm[0], mm[1], mm[2], mm[3], v)) return;
      inView++;
      if (a.re - a.rs + 1 >= minlen) kept.push([a.r, a.rs, a.re, a.q, a.qs, a.qe].join(":"));
    });
    return { inView, kept };
  }
  const page = await openPage(cdp, base + "win.html", errors, OUT);
  await page.wait(`document.querySelector('#status') && /3,000 个比对/.test(document.querySelector('#status').textContent)`, "capped page", 15000);
  ok(/视图内 3,000 个比对，绘制 300/.test(await page.eval(`document.querySelector('#status').textContent`)), "whole plot: 3,000 alignments, 300 drawn");
  const held = `(() => { const s = DotPlotPage.state(), out = []; for (let i = 0; i < s.nA; i++) { const r = DotPlot.alnRec(s, i), A = s.A, o = i * 12;
    out.push([s.names[A[o + 5]], A[o + 6], A[o + 7], s.names[A[o + 8]], A[o + 9], A[o + 10]].join(":")); } return out; })()`;
  let good = 0, tried = 0, msg = "";
  for (let w = 0; w < 4; w++) {
    const a = recs[(w * 997) % recs.length], m = DP.mapAln(st, a.r, a.rs, a.re, a.q, a.qs, a.qe, a.fwd);
    if (!m) continue;
    const sp = [3000, 20000, 80000, 200000][w], cx = (m[0] + m[2]) / 2, cy = (m[1] + m[3]) / 2;
    const v = { x0: Math.max(0, cx - sp), x1: Math.min(st.AX.total, cx + sp), y0: Math.max(0, cy - sp), y1: Math.min(st.AY.total, cy + sp) };
    const minlen = w === 3 ? 3000 : 0;
    if (minlen) await page.eval(`(() => { const e = document.querySelector('#minlen'); e.value = '${minlen}'; e.dispatchEvent(new Event('change')); })()`);
    await page.eval(`DotPlotPage.setView(${JSON.stringify(v)})`);
    await page.wait(`(() => { const s = DotPlotPage.state(); return s.win && s.win.key === DotPlot.viewKey(s); })()`, "window " + w, 15000);
    const got = await page.eval(`(() => { const s = DotPlotPage.state(); return [s.win.inView, s.win.kept, s.nA, s.view]; })()`);
    const want = scan(got[3], minlen), drawn = await page.eval(held);
    tried++;
    const same = got[0] === want.inView && got[1] === want.kept.length && (want.kept.length > 300 ? got[2] === 300 :
      drawn.length === want.kept.length && drawn.slice().sort().join() === want.kept.slice().sort().join());
    if (same) good++; else msg += " window " + w + ": " + got.slice(0, 3) + " vs " + want.inView + "," + want.kept.length;
  }
  ok(tried === 4 && good === tried, "zoomed views: the alignments read from the file equal a scan of it (" + good + "/" + tried + " views, filters)" + msg);
  await page.eval(`(() => { const e = document.querySelector('#minlen'); e.value = '0'; e.dispatchEvent(new Event('change')); })()`);
  await page.click("#reset");
  await page.wait(`DotPlotPage.state().win === null && /绘制 300/.test(document.querySelector('#status').textContent)`, "whole plot again", 10000);
  ok(true, "whole plot again: the alignments of the page");
  await page.shot("20_window_queries");
  await cdp.send("Target.closeTarget", { targetId: page.targetId });
}

// a session saved by the page, drawn on the command line, loaded back
async function sessions(cdp, errors) {
  const MUMSYN = process.env.MUMSYN;
  if (!MUMSYN) return;
  for (const f of fs.readdirSync(DL)) fs.rmSync(path.join(DL, f), { force: true });
  let page = await openPage(cdp, URL1, errors, OUT);
  await page.wait(`document.querySelector('#status') && document.querySelector('#status').textContent.length > 10`, "page for the session");
  const g = await page.eval(GEOM);
  let L = 0;
  g.alns.forEach((a, i) => { if (a[5] > g.alns[L][5]) L = i; });
  const a = g.alns[L], c = px(g, (a[0] + a[2]) / 2, (a[1] + a[3]) / 2);
  await page.click("#tzoom");
  await clickAt(page, c[0], c[1]);
  await page.wait(`/比对（/.test(document.querySelector('#sidetitle').textContent)`, "alignment selected for the session");
  const v = { x0: Math.min(a[0], a[2]) - 2000, x1: Math.max(a[0], a[2]) + 2000, y0: Math.min(a[1], a[3]) - 2000, y1: Math.max(a[1], a[3]) + 2000 };
  await page.eval(`DotPlotPage.setView(${JSON.stringify(v)})`);
  await page.eval(`(() => { const e = document.querySelector('#minlen'); e.value = '500'; e.dispatchEvent(new Event('change')); })()`);
  await sleep(300);
  await page.click("#sesssave");
  let sf = null;
  for (let i = 0; i < 100 && !sf; i++) { sf = fs.readdirSync(DL).find(f => f.endsWith(".session.json")); if (!sf) await sleep(100); }
  ok(!!sf, "session saved (" + sf + ")");
  if (!sf) return;
  await sleep(200);
  const S = JSON.parse(fs.readFileSync(path.join(DL, sf), "utf8"));
  const st0 = await page.eval(`(() => { const s = DotPlotPage.state(); return { view: s.view, id: DotPlot.alnId(s, ${L}) }; })()`);
  ok(S.format === "genoastra-dotplot-session" && S.view.box.join() === [st0.view.x0, st0.view.x1, st0.view.y0, st0.view.y1].join() &&
     S.options.minlen === 500 && S.selection && S.selection.id === st0.id && S.drawn.complete && S.drawn.count > 0 && S.data.src,
     "session: view, filter, selected alignment, " + S.drawn.count + " alignments drawn (crc32 " + S.drawn.crc32 + ")");
  await cdp.send("Target.closeTarget", { targetId: page.targetId });
  // the same figure on the command line: the alignment file found next to the page
  const sp = path.join(path.dirname(FILE1), "view.session.json");
  fs.copyFileSync(path.join(DL, sf), sp);
  const r = require("child_process").spawnSync(MUMSYN, ["dotplot", "--session", sp, "-p", path.join(OUT, "session_cli"), "--formats", "svg"], { encoding: "utf8" });
  const m = /the same (\d+) alignments? as the page/.exec(r.stderr || "");
  ok(r.status === 0 && m && +m[1] === S.drawn.count && fs.existsSync(path.join(OUT, "session_cli.svg")),
     "mumsyn dotplot --session: the same " + (m ? m[1] : "?") + " alignments as the page" + (r.status ? ": " + r.stderr.slice(-300) : ""));
  // loaded back into a new page
  page = await openPage(cdp, URL1, errors, OUT);
  await page.wait(`document.querySelector('#status') && document.querySelector('#status').textContent.length > 10`, "page for loading the session");
  const doc = await page.s("DOM.getDocument", { depth: 0 });
  const n = await page.s("DOM.querySelector", { nodeId: doc.root.nodeId, selector: "#sessfile" });
  await page.s("DOM.setFileInputFiles", { nodeId: n.nodeId, files: [sp] });
  await page.wait(`DotPlotPage.state().opts.minlen === 500 && /比对（/.test(document.querySelector('#sidetitle').textContent)`, "session loaded", 10000);
  const S2 = await page.eval("DotPlotPage.session()");
  ok(S2.view.box.join() === S.view.box.join() && S2.selection && S2.selection.id === S.selection.id && S2.drawn.crc32 === S.drawn.crc32 &&
     (await page.eval("document.querySelector('#minlen').value")) === "500",
     "session loaded into a new page: the same view, filter, selected alignment and alignments drawn");
  await page.shot("21_session_loaded");
  await cdp.send("Target.closeTarget", { targetId: page.targetId });
}

(async () => {
  // the gzipped copy of the query for the local-file mode
  fs.writeFileSync(QRY + ".gz", zlib.gzipSync(fs.readFileSync(QRY)));
  const { proc, cdp, dir } = await startChrome(CHROME);
  const errors = [];
  const dl = path.join(OUT, "downloads");
  fs.rmSync(dl, { recursive: true, force: true }); fs.mkdirSync(dl, { recursive: true });
  DL = dl;
  await cdp.send("Browser.setDownloadBehavior", { behavior: "allow", downloadPath: dl, eventsEnabled: true });
  try {
    const p1 = await scenario(cdp, URL1, "server", errors);
    for (const f of fs.readdirSync(dl)) fs.rmSync(path.join(dl, f), { force: true });
    await p1.click("#pdf");
    for (let i = 0; i < 100 && !fs.readdirSync(dl).some(f => f.endsWith(".pdf")); i++) await sleep(100);
    ok(fs.readdirSync(dl).some(f => f.endsWith(".pdf")), "PDF export still works");
    await cdp.send("Target.closeTarget", { targetId: p1.targetId });
    await windows(cdp, errors);
    await sessions(cdp, errors);
    const local = path.join(OUT, path.basename(FILE1));
    fs.copyFileSync(FILE1, local);
    const p2 = await scenario(cdp, "file://" + path.resolve(local), "file", errors);
    await cdp.send("Target.closeTarget", { targetId: p2.targetId });
    ok(errors.length === 0, "pages without errors " + JSON.stringify(errors));
  } catch (e) {
    console.log("FAIL " + e.message);
    failures++;
  } finally {
    proc.kill();
    await sleep(300);
    fs.rmSync(dir, { recursive: true, force: true });
    fs.rmSync(QRY + ".gz", { force: true });
  }
  console.log(failures ? failures + " failure(s)" : "all dot plot page checks passed");
  process.exit(failures ? 1 : 0);
})();
