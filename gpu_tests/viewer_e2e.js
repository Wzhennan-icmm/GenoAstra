// End-to-end test of the GenoAstra viewer (GenoAstra-Viewer.html, one file opened from the disk: no server) in
// headless Chrome, driven by the DevTools protocol.
//
//   node viewer_e2e.js BUILD_DIR GENOME_DIR WORK_DIR [CHROME]       (GENOME_DIR: A.fa B.fa C.fa of gen_synteny_genomes.py)
//
//  - the page built by scripts/build_viewer.py, opened as a file;
//  - import through the file input: a delta file (genome names from its header), a minimap2 PAF (names from the
//    file name), a bgzip SAM, the FASTA files (one bgzip) given to their genomes by their sequence names, an
//    unknown file reported; a genome shared by two files;
//  - the dot plot of a pair: zoom (wheel, box), a region selected, its sequences checked base by base against the
//    FASTA files, an alignment clicked, its two sequences, the base alignment once zoomed in, PDF / SVG / PNG of the
//    view, the query along the horizontal axis, a region of one axis;
//  - batch extraction: regions as text (spec, BED with the - strand, GFF gene) on the shared genome, counterparts in
//    the two others equal to the ones the core computes, the FASTA download checked base by base (reverse
//    complements included), one file per region (ZIP), the table, the dot plot at a counterpart;
//  - a large PAF file (about 100 MB, 400,000 alignments) read and drawn in reasonable time;
//  - no error on the page.
"use strict";
const fs = require("fs"), path = require("path"), zlib = require("zlib"), cp = require("child_process");
const { startChrome, openPage, sleep } = require("./gui_e2e_test.js");
const [B, G, W] = process.argv.slice(2, 5).map(p => path.resolve(p)), CHROME = process.argv[5];
const SRC = path.resolve(__dirname, "..", "scripts");
const MXV = require(path.join(SRC, "viewer_core.js"));
const DPm = require(path.join(SRC, "dotplot_view.js"));
fs.mkdirSync(W, { recursive: true });
const P = f => path.join(W, f), DL = P("downloads"), SHOTS = P("shots");
fs.mkdirSync(DL, { recursive: true }); fs.mkdirSync(SHOTS, { recursive: true });
for (const f of fs.readdirSync(DL)) fs.unlinkSync(path.join(DL, f));      // downloads of an earlier run
let fails = 0;
function check(c, what) { console.log((c ? "ok   " : "FAIL ") + what); if (!c) fails++; }
function run(cmd, args) { const r = cp.spawnSync(cmd, args, { cwd: W, encoding: "utf8", maxBuffer: 1 << 28 }); if (r.status) throw new Error(cmd + " " + args.join(" ") + ": " + r.stderr); return r; }
function fasta(file) {
  let t = fs.readFileSync(file);
  if (t[0] === 0x1f && t[1] === 0x8b) t = zlib.gunzipSync(t);
  const m = new Map();
  let name = null, buf = [];
  t.toString().split("\n").forEach(l => {
    if (l[0] === ">") { if (name) m.set(name, buf.join("")); name = l.slice(1).trim().split(/\s+/)[0]; buf = []; }
    else buf.push(l.trim());
  });
  if (name) m.set(name, buf.join(""));
  return m;
}
const COMP = { A: "T", C: "G", G: "C", T: "A", N: "N", a: "t", c: "g", g: "c", t: "a", n: "n" };
const rc = s => s.split("").reverse().map(c => COMP[c] || c).join("");
function records(text) {
  return text.split(/^>/m).filter(Boolean).map(r => { const k = r.indexOf("\n"); return { head: r.slice(0, k), seq: r.slice(k + 1).replace(/\s+/g, "") }; });
}
function bgzf(data, blk = 65280) {
  const parts = [];
  for (let p = 0; p < data.length; p += blk) {
    const piece = data.subarray(p, p + blk), raw = zlib.deflateRawSync(piece), h = Buffer.from([31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 0, 0]);
    h.writeUInt16LE(18 + raw.length + 8 - 1, 16);
    const t = Buffer.alloc(8); t.writeUInt32LE(MXV.crc32(piece), 0); t.writeUInt32LE(piece.length, 4);
    parts.push(h, raw, t);
  }
  parts.push(Buffer.from("1f8b08040000000000ff0600424302001b0003000000000000000000", "hex"));
  return Buffer.concat(parts);
}
async function newDownload(before, ext, ms = 30000) {
  const t0 = Date.now();
  for (;;) {
    const now = fs.readdirSync(DL).filter(f => !before.has(f) && !f.endsWith(".crdownload") && (!ext || f.endsWith(ext)));
    if (now.length) { await sleep(300); return path.join(DL, now[0]); }
    if (Date.now() - t0 > ms) throw new Error("no download " + (ext || ""));
    await sleep(150);
  }
}

(async () => {
  // ---------------------------------------------------------------- files
  const html = P("GenoAstra-Viewer.html");
  run("python3", [path.join(SRC, "build_viewer.py"), "--version", "test", "--out", html]);
  const nucmer = path.join(B, "nucmer");
  for (const f of ["A.fa", "C.fa"]) fs.copyFileSync(path.join(G, f), P(f));
  fs.writeFileSync(P("B.fa.gz"), bgzf(fs.readFileSync(path.join(G, "B.fa")), 20000));
  if (!fs.existsSync(P("A_vs_C.delta"))) run(nucmer, ["-t", "2", "-p", "A_vs_C", P("A.fa"), P("C.fa")]);
  if (!fs.existsSync(P("A_vs_C.sam"))) run(nucmer, ["-t", "2", "--sam-long", "A_vs_C.sam", P("A.fa"), P("C.fa")]);
  let haveMM = true;
  if (!fs.existsSync(P("C_vs_B.paf"))) {
    const r = cp.spawnSync(nucmer, ["-t", "2", "--aligner", "minimap2", "--paf", "C_vs_B.paf", "-p", "mmCB", P("C.fa"), path.join(G, "B.fa")], { cwd: W, encoding: "utf8" });
    haveMM = r.status === 0 && fs.existsSync(P("C_vs_B.paf")) && fs.statSync(P("C_vs_B.paf")).size > 0;
  }
  let second = "C_vs_B.paf";
  if (!haveMM) {        // no minimap2 engine: the second pair as a delta file renamed
    run(nucmer, ["-t", "2", "-p", "C_vs_B", P("C.fa"), path.join(G, "B.fa")]);
    second = "C_vs_B.delta";
  }
  fs.writeFileSync(P("A_vs_C.sam.gz"), bgzf(fs.readFileSync(P("A_vs_C.sam")), 30000));
  fs.writeFileSync(P("notes.txt"), "this is not an alignment file\n");
  const GA = fasta(P("A.fa")), GB = fasta(path.join(G, "B.fa")), GC = fasta(P("C.fa")), GEN = { A: GA, B: GB, C: GC };
  const coreDelta = await MXV.readAlignments(new Blob([fs.readFileSync(P("A_vs_C.delta"))]));
  const core2 = await MXV.readAlignments(new Blob([fs.readFileSync(P(second))]));

  const { proc, cdp } = await startChrome(CHROME);
  const errors = [];
  try {
    await cdp.send("Browser.setDownloadBehavior", { behavior: "allow", downloadPath: DL, eventsEnabled: true });
    const page = await openPage(cdp, "file://" + html, errors, SHOTS);
    // the whole dot plot in the window: mouse events land where they are aimed
    await page.s("Emulation.setDeviceMetricsOverride", { width: 1400, height: 1900, deviceScaleFactor: 1, mobile: false });
    await page.wait("document.readyState === 'complete' && window.MXApp && window.DotPlotPage", "the page", 30000);
    check((await page.eval("document.title")) === "GenoAstra 查看器" && (await page.eval("document.querySelector('#apphead .ver').textContent")) === "test",
          "the viewer opened as a file (no server): title, version");
    async function setFiles(sel, files) {
      const doc = await page.s("DOM.getDocument", { depth: 0 });
      const n = await page.s("DOM.querySelector", { nodeId: doc.root.nodeId, selector: sel });
      await page.s("DOM.setFileInputFiles", { nodeId: n.nodeId, files: files.map(f => path.resolve(f)) });
    }
    // ---------------------------------------------------------------- import
    await setFiles("#files", [P("A_vs_C.delta"), P(second), P("A.fa"), P("C.fa"), P("B.fa.gz"), P("notes.txt")]);
    await page.wait("MXApp.pairs.length === 2 && MXApp.fastas.length === 3 && document.querySelectorAll('#loading .job').length === 1 && document.querySelector('#loading .job.err')", "import", 60000);
    const g = await page.eval(`(() => { const r = {}; MXApp.genomes().forEach((v, k) => { r[k] = { n: v.lens.size, pairs: v.pairs.length, fasta: v.fasta && v.fasta.file.name }; }); return r; })()`);
    check(g.A && g.C && g.B && g.A.fasta === "A.fa" && g.C.fasta === "C.fa" && g.B.fasta === "B.fa.gz" && g.C.pairs === 2 && g.A.n === GA.size && g.B.n === GB.size,
          "import: genome names from the delta header (A, C) and from the file name (C, B); genome C shared by the two files; " +
          "the FASTA files given to their genomes by their sequence names (B.fa.gz: bgzip)");
    const pairsInfo = await page.eval("MXApp.pairs.map(p => [p.file.name, p.set.format, p.set.store.n, p.ref, p.qry])");
    check(pairsInfo[0][2] === coreDelta.store.n && pairsInfo[1][2] === core2.store.n && pairsInfo[1][1] === (haveMM ? "paf" : "delta"),
          "import: " + pairsInfo.map(p => p[0] + " " + p[1] + " " + p[2] + " alignments").join(", "));
    check(/notes\.txt/.test(await page.eval("document.querySelector('#loading .job.err').textContent")) &&
          /无法识别的格式/.test(await page.eval("document.querySelector('#loading .job.err').textContent")), "an unknown file: reported with the formats the viewer reads");
    await page.shot("01_files", true);
    // a new name for a genome: its FASTA file follows it
    await page.eval(`(() => { const i = document.querySelectorAll('.pair')[1].querySelectorAll('.names input')[1]; i.value = 'B2'; i.dispatchEvent(new Event('change')); })()`);
    const ren = await page.eval(`(() => { const g = MXApp.genomes(); return [g.has('B'), g.has('B2') && g.get('B2').fasta && g.get('B2').fasta.file.name]; })()`);
    check(ren[0] === false && ren[1] === "B.fa.gz", "a genome renamed (B -> B2): its FASTA file follows the new name");
    await page.eval(`(() => { const i = document.querySelectorAll('.pair')[1].querySelectorAll('.names input')[1]; i.value = 'B'; i.dispatchEvent(new Event('change')); })()`);
    // a bgzip SAM of the same alignments, dropped on the page: a third pair with the same genomes
    const dropAt = await page.eval("(() => { const r = document.querySelector('#drop').getBoundingClientRect(); return [r.x + r.width / 2, r.y + r.height / 2]; })()");
    const dd = { items: [], files: [path.resolve(P("A_vs_C.sam.gz"))], dragOperationsMask: 1 };
    let dropped = true;
    try {
      for (const type of ["dragEnter", "dragOver", "drop"]) await page.s("Input.dispatchDragEvent", { type, x: dropAt[0], y: dropAt[1], data: dd });
      await page.wait("MXApp.pairs.length === 3", "dropped file", 8000);
    } catch (e) { dropped = false; }
    if (dropped) check(true, "a file dropped on the page: read");
    else { console.log("     (drag and drop of files not available in this Chrome: the file input instead)"); await setFiles("#files", [P("A_vs_C.sam.gz")]); }
    await page.wait("MXApp.pairs.length === 3", "SAM imported", 30000);
    const sp = await page.eval("[MXApp.pairs[2].set.format, MXApp.pairs[2].set.store.n, MXApp.pairs[2].set.gz]");
    check(sp[0] === "sam" && sp[1] === coreDelta.store.n && sp[2], "import of A_vs_C.sam.gz (bgzip): SAM, " + sp[1] + " alignments");
    await page.eval("MXApp.pairs[2].ref = 'A'; MXApp.pairs[2].qry = 'C'");

    // ---------------------------------------------------------------- dot plot of A vs C
    await page.click(".pair[data-id] .btn.primary");
    await page.wait("!document.querySelector('#v-dot').classList.contains('hidden') && DotPlotPage.state() && document.querySelector('#status').textContent", "dot plot", 20000);
    const st0 = await page.eval("[DotPlotPage.state().nA, DotPlotPage.state().AX.name, DotPlotPage.state().AY.name, document.querySelector('#seqs').textContent]");
    check(st0[0] === coreDelta.store.n && st0[1] === "A" && st0[2] === "C" && /A\.fa/.test(st0[3]),
          "dot plot of A vs C: " + st0[0] + " alignments, the FASTA files of the genomes already given to the page (" + st0[3] + ")");
    await page.shot("02_dot");
    // canvas geometry: the layout of the page (same function, same width)
    const geo = async () => page.eval(`(() => { const st = DotPlotPage.state(), cv = document.querySelector('#cv'), r = cv.getBoundingClientRect();
      const lay = DotPlot.layout(st, parseFloat(cv.style.width)); return { left: r.left, top: r.top, L: lay.L, T: lay.T, PW: lay.PW, PH: lay.PH, v: st.view }; })()`);
    async function scrollTop() { await page.eval("window.scrollTo(0, 0)"); await sleep(100); }
    await scrollTop();
    let gm = await geo();
    const v0 = JSON.stringify(gm.v);
    await page.s("Input.dispatchMouseEvent", { type: "mouseWheel", x: gm.left + gm.L + gm.PW / 2, y: gm.top + gm.T + gm.PH / 2, deltaX: 0, deltaY: -500 });
    await sleep(300);
    const v1 = JSON.stringify((await geo()).v);
    check(v1 !== v0, "wheel: zoomed in");
    await page.eval("document.querySelector('#reset').click()");
    await sleep(200);
    // the same zoom from: wheel steps in lines (Firefox), a pinch on a trackpad (Chrome: small steps with ctrlKey;
    // Safari: gesture events); shift + wheel turned into deltaX (macOS): the horizontal axis only
    const zooms = await page.eval(`(() => {
      const cv = document.querySelector('#cv'), st = DotPlotPage.state(), b = cv.getBoundingClientRect();
      const lay = DotPlot.layout(st, parseFloat(cv.style.width)), x = b.left + lay.L + lay.PW / 2, y = b.top + lay.T + lay.PH / 2;
      const span = () => { const v = DotPlotPage.state().view; return [v.x1 - v.x0, v.y1 - v.y0]; }, full = span(), out = {};
      const run = (name, evs) => { document.querySelector('#reset').click(); evs.forEach(e => cv.dispatchEvent(e)); const s = span(); out[name] = [s[0] / full[0], s[1] / full[1]]; };
      const wheel = o => new WheelEvent('wheel', Object.assign({ clientX: x, clientY: y, bubbles: true, cancelable: true }, o));
      const gesture = (type, scale) => { const e = new Event(type, { bubbles: true, cancelable: true }); Object.defineProperties(e, { scale: { value: scale }, clientX: { value: x }, clientY: { value: y } }); return e; };
      run('pixels', [wheel({ deltaY: -300 })]);
      run('lines', [wheel({ deltaY: -9, deltaMode: 1 })]);
      run('pinch', Array.from({ length: 25 }, () => wheel({ deltaY: -2, ctrlKey: true })));
      run('safari', [gesture('gesturestart', 1), gesture('gesturechange', 1.3), gesture('gesturechange', 1.6), gesture('gestureend', 1.6)]);
      run('shift', [wheel({ deltaX: -300, shiftKey: true })]);
      document.querySelector('#reset').click();
      return out;
    })()`);
    const near = (a, b) => Math.abs(a - b) < 0.02;
    check(near(zooms.pixels[0], Math.pow(1.0015, -300)) && near(zooms.lines[0], zooms.pixels[0]) && zooms.pinch[0] < 0.7 &&
          near(zooms.safari[0], 1 / 1.6) && near(zooms.safari[1], 1 / 1.6) && near(zooms.shift[0], zooms.pixels[0]) && zooms.shift[1] === 1,
          "zoom from wheel steps in lines (Firefox), a trackpad pinch (Chrome, Safari), shift + wheel as deltaX: " +
          Object.keys(zooms).map(k => k + " " + zooms[k].map(v => v.toFixed(2)).join("/")).join(", "));
    // browsers without <dialog> (Safari before 15.4): the sequences dialog still opens above the page and closes
    const nodlg = await page.eval(`(() => {
      const d = document.querySelector('#seqdlg'), sm = d.showModal, cl = d.close;
      d.showModal = undefined; d.close = undefined;
      document.querySelector('#seqs').click();
      const r = d.getBoundingClientRect(), cs = getComputedStyle(d), shown = [d.hasAttribute('open'), cs.position, cs.display, Math.round(r.width) > 200, r.top >= 0 && r.top < 200];
      document.querySelector('#seqclose').click();
      const hidden = getComputedStyle(d).display;
      delete d.showModal; delete d.close; d.classList.remove('nodlg');
      return shown.concat([hidden]);
    })()`);
    check(JSON.stringify(nodlg) === JSON.stringify([true, "fixed", "block", true, true, "none"]),
          "a browser without <dialog>: the sequences dialog shown above the page, then closed (" + nodlg.join(" ") + ")");
    async function drag(x0, y0, x1, y1) {
      await page.s("Input.dispatchMouseEvent", { type: "mouseMoved", x: x0, y: y0 });
      await page.s("Input.dispatchMouseEvent", { type: "mousePressed", x: x0, y: y0, button: "left", clickCount: 1 });
      for (let k = 1; k <= 8; k++) await page.s("Input.dispatchMouseEvent", { type: "mouseMoved", x: x0 + (x1 - x0) * k / 8, y: y0 + (y1 - y0) * k / 8, button: "left", buttons: 1 });
      await page.s("Input.dispatchMouseEvent", { type: "mouseReleased", x: x1, y: y1, button: "left", clickCount: 1 });
      await sleep(250);
    }
    gm = await geo();
    // box zoom on the first alignment
    const seg = await page.eval("Array.from(DotPlotPage.state().A.slice(0, 4))");
    const px = (x, m) => m.left + m.L + (x - m.v.x0) / (m.v.x1 - m.v.x0) * m.PW, py = (y, m) => m.top + m.T + m.PH - (y - m.v.y0) / (m.v.y1 - m.v.y0) * m.PH;
    // a box a little larger than the alignment, inside the plot (the alignment may start at an edge)
    const inX = x => Math.max(gm.left + gm.L + 2, Math.min(gm.left + gm.L + gm.PW - 2, x)), inY = y => Math.max(gm.top + gm.T + 2, Math.min(gm.top + gm.T + gm.PH - 2, y));
    await drag(inX(px(Math.min(seg[0], seg[2]), gm) - 5), inY(py(Math.max(seg[1], seg[3]), gm) - 5), inX(px(Math.max(seg[0], seg[2]), gm) + 5), inY(py(Math.min(seg[1], seg[3]), gm) + 5));
    const vz = (await geo()).v;
    check(vz.x1 - vz.x0 < (await page.eval("DotPlotPage.state().AX.total")) * 0.6, "box zoom: the view around the longest alignment");
    // a region selected: its sequences, checked base by base
    await page.eval("document.querySelector('#tsel').click()");
    gm = await geo();
    const mx = (seg[0] + seg[2]) / 2, my = (seg[1] + seg[3]) / 2, span = Math.abs(seg[2] - seg[0]) / 6;
    await drag(px(mx - span, gm), py(my + span, gm), px(mx + span, gm), py(my - span, gm));
    await page.wait("!document.querySelector('#side').hidden && document.querySelector('#sidetitle').textContent === '选中的区域'", "region panel");
    await page.eval("[...document.querySelectorAll('#side button')].find(b => b.textContent === '区域序列').click()");
    await page.wait("document.querySelector('#out textarea')", "region sequences", 20000);
    const regFa = await page.eval("document.querySelector('#out textarea').value");
    let good = true, nrec = 0;
    records(regFa).forEach(r => {
      const m = /^(\w+)\|(\S+):(\d+)-(\d+)\(([+-])\)/.exec(r.head);
      if (!m) { good = false; return; }
      let want = GEN[m[1]].get(m[2]).slice(+m[3] - 1, +m[4]);
      if (m[5] === "-") want = rc(want);
      nrec++;
      if (r.seq !== want) good = false;
    });
    check(good && nrec >= 2, "selected region: " + nrec + " sequences equal to the FASTA files (as drawn: reverse complements on flipped axes)");
    await page.shot("03_region");
    // an alignment clicked: its two sequences, its base alignment once the view shows <= 10 kb of it
    await page.eval("document.querySelector('#tzoom').click(); document.querySelector('#sideclose').click(); document.querySelector('#reset').click()");
    await sleep(300);
    gm = await geo();
    await page.s("Input.dispatchMouseEvent", { type: "mouseMoved", x: px(mx, gm), y: py(my, gm) });
    for (const type of ["mousePressed", "mouseReleased"]) await page.s("Input.dispatchMouseEvent", { type, x: px(mx, gm), y: py(my, gm), button: "left", clickCount: 1 });
    await page.wait("!document.querySelector('#side').hidden && /比对/.test(document.querySelector('#sidetitle').textContent)", "alignment panel");
    await page.eval("[...document.querySelectorAll('#side button')].find(b => b.textContent === '两段序列').click()");
    await page.wait("document.querySelector('#out textarea')", "alignment sequences", 20000);
    // the panel shows the first 200 kB: the downloaded file has all of it
    let before = new Set(fs.readdirSync(DL));
    await page.eval("[...document.querySelectorAll('#out button')].find(b => b.textContent === '下载 FASTA').click()");
    const recs2 = records(fs.readFileSync(await newDownload(before, ".fa"), "utf8"));
    let ok2 = recs2.length === 2;
    recs2.forEach(r => {
      const m = /^(\w+)\|(\S+):(\d+)-(\d+)\(([+-])\)/.exec(r.head);
      let want = m && GEN[m[1]].get(m[2]).slice(+m[3] - 1, +m[4]);
      if (m && m[5] === "-") want = rc(want);
      if (!m || r.seq !== want) ok2 = false;
    });
    check(ok2, "clicked alignment: its two sequences equal to the FASTA files");
    const A0 = await page.eval("Array.from(DotPlotPage.state().A.slice(0, 12))");
    const cx = A0[0] + (A0[2] - A0[0]) * 0.5, cy = A0[1] + (A0[3] - A0[1]) * 0.5;
    await page.eval(`DotPlotPage.setView({ x0: ${cx - 3000}, x1: ${cx + 3000}, y0: ${cy - 3000}, y1: ${cy + 3000} })`);
    await sleep(300);
    await page.eval("[...document.querySelectorAll('#side button')].find(b => b.textContent === '碱基比对').click()");
    await page.wait("document.querySelector('#out pre.bal')", "base alignment", 30000);
    const bal = await page.eval("document.querySelector('#out').textContent");
    const idm = /identity ([\d.]+)%/.exec(bal);
    check(idm && +idm[1] > 80, "base alignment of the part in the view (identity " + (idm && idm[1]) + "%)");
    await page.shot("04_alignment");
    // exports of the view
    before = new Set(fs.readdirSync(DL));
    await page.eval("document.querySelector('#pdf').click()");
    const pdf = await newDownload(before, ".pdf");
    before = new Set(fs.readdirSync(DL));
    await page.eval("document.querySelector('#svg').click()");
    const svg = await newDownload(before, ".svg");
    before = new Set(fs.readdirSync(DL));
    await page.eval("document.querySelector('#png').click()");
    const png = await newDownload(before, ".png");
    check(fs.readFileSync(pdf).slice(0, 8).toString() === "%PDF-1.4" && /<svg[\s\S]*<path/.test(fs.readFileSync(svg, "utf8")) &&
          fs.readFileSync(png).slice(1, 4).toString() === "PNG" && /A_vs_C/.test(path.basename(pdf)),
          "PDF, SVG and PNG of the view downloaded (" + [pdf, svg, png].map(f => path.basename(f)).join(", ") + ")");
    // back, the query along the horizontal axis, one region of it
    await page.click("#dotback");
    await page.wait("!document.querySelector('#v-files').classList.contains('hidden')", "back to the files");
    const cseq = Array.from(GC.keys())[0];
    await page.eval(`(() => { const c = document.querySelector('.pair'); const s = c.querySelectorAll('.opts select');
      s[0].value = 'qry'; s[0].dispatchEvent(new Event('change')); const i = c.querySelectorAll('.opts input');
      i[1].value = ${JSON.stringify(cseq)}; i[1].dispatchEvent(new Event('change')); c.querySelector('.btn.primary').click(); })()`);
    await page.wait("DotPlotPage.state() && DotPlotPage.state().AX.name === 'C'", "swapped plot", 20000);
    const sw = await page.eval("[DotPlotPage.state().AX.items.map(i => i.seq), DotPlotPage.state().AY.name, DotPlotPage.state().M.swap]");
    check(sw[0].length === 1 && sw[0][0] === cseq && sw[1] === "A" && sw[2] === true,
          "query along the horizontal axis, one of its sequences (" + cseq + "); the other axis keeps the sequences aligned there");
    await page.shot("05_swapped");

    // ---------------------------------------------------------------- batch extraction from genome C
    await page.click("#apphead nav button[data-view=extract]");
    await page.wait("!document.querySelector('#v-extract').classList.contains('hidden')", "extraction page");
    await page.eval("document.querySelector('#xg').value = 'C'; document.querySelector('#xg').dispatchEvent(new Event('change'))");
    const tgs = await page.eval("[...document.querySelectorAll('#xtargets input')].map(i => i.value).sort()");
    check(JSON.stringify(tgs) === JSON.stringify(["A", "B"]), "genome C: its counterparts searched in A and B (the genomes aligned with it)");
    const cs = Array.from(GC.keys()), L0 = GC.get(cs[0]).length, L1 = GC.get(cs[1]).length;
    const regText = [cs[0] + ":" + Math.round(L0 * 0.2) + "-" + Math.round(L0 * 0.2 + 8000) + " r1",
                     cs[1] + "\t" + Math.round(L1 * 0.5) + "\t" + Math.round(L1 * 0.5 + 5000) + "\tr2\t0\t-",
                     cs[0] + "\tmade\tgene\t" + Math.round(L0 * 0.6) + "\t" + Math.round(L0 * 0.6 + 3000) + "\t.\t+\t.\tID=r3;Name=r3"].join("\n");
    await page.eval(`document.querySelector('#xregions').value = ${JSON.stringify(regText)}; document.querySelector('#xmode').value = 'all';
                     document.querySelector('#xregions').dispatchEvent(new Event('input'))`);
    await sleep(500);
    check(/3 个区域/.test(await page.eval("document.querySelector('#xcount').textContent")), "regions as text: a spec, a BED line (- strand), a GFF gene: 3 regions");
    await page.click("#xrun");
    await page.wait("document.querySelector('#xresult table')", "counterparts", 30000);
    const R = await page.eval(`(() => { const r = MXApp.result(); return r.res.map(x => ({ name: x.region.name, hits: x.hits.map(h => ({ g: h.genome, loci: h.loci.map(l => [l.seq, l.start, l.end, l.strand, +l.fraction.toFixed(6)]) })) })); })()`);
    // the same with the core in Node
    const sets = { A: { set: coreDelta, side: "q" }, B: { set: core2, side: haveMM ? "r" : "r" } };
    const regs = MXV.parseRegionText(regText, new Map(Array.from(GC).map(([k, v]) => [k, v.length]))).regions;
    let same = R.length === 3;
    regs.forEach((rg, k) => {
      ["A", "B"].forEach(gn => {
        const want = MXV.counterparts(sets[gn].set, sets[gn].side, rg.seq, rg.start, rg.end, { gap: 20000 }).filter(l => l.fraction >= 0.1 - 1e-12)
          .map(l => [l.seq, l.start, l.end, l.strand, +l.fraction.toFixed(6)]);
        const got = (R[k] && R[k].hits.find(h => h.g === gn) || { loci: null }).loci;
        if (JSON.stringify(got) !== JSON.stringify(want)) { same = false; console.log("     " + rg.name + " in " + gn + ": " + JSON.stringify(got) + " / " + JSON.stringify(want)); }
      });
    });
    const nl = R.reduce((a, x) => a + x.hits.reduce((b, h) => b + h.loci.length, 0), 0);
    check(same && nl >= 3, "counterparts of the 3 regions in A and B (" + nl + " loci): equal to the core of the viewer run in Node");
    await page.shot("06_extract", true);
    before = new Set(fs.readdirSync(DL));
    await page.eval("[...document.querySelectorAll('#xresult .acts button')].find(b => b.textContent === '下载 FASTA').click()");
    const xfa = await newDownload(before, ".fa", 60000);
    const xr = records(fs.readFileSync(xfa, "utf8"));
    let xok = xr.length === 3 + nl, minus = 0;
    xr.forEach(r => {
      const m = /^([^|]+)\|(\w+)\|(\S+):(\d+)-(\d+)\(([+-])\)/.exec(r.head);
      if (!m) { xok = false; return; }
      let want = GEN[m[2]].get(m[3]).slice(+m[4] - 1, +m[5]);
      if (m[6] === "-") { want = rc(want); minus++; }
      if (r.seq !== want) { xok = false; console.log("     " + r.head + ": sequence differs"); }
    });
    const r2head = xr.find(r => /^r2\|C\|/.test(r.head));
    check(xok && r2head && /\(-\)/.test(r2head.head), "FASTA download: " + xr.length + " sequences equal to the FASTA files (" + minus +
          " reverse complemented: the region on the - strand of its BED line, counterparts on the other strand)");
    before = new Set(fs.readdirSync(DL));
    await page.eval("[...document.querySelectorAll('#xresult .acts button')].find(b => /ZIP/.test(b.textContent)).click()");
    const zipf = await newDownload(before, ".zip", 60000);
    const zr = cp.spawnSync("python3", ["-c", "import zipfile,sys; z=zipfile.ZipFile(sys.argv[1]); assert z.testzip() is None; print(len(z.namelist()), sum(z.read(n).count(b'>') for n in z.namelist()))", zipf], { encoding: "utf8" });
    check(zr.status === 0 && zr.stdout.trim() === "3 " + xr.length, "one FASTA file per region in a ZIP file (" + zr.stdout.trim() + ")");
    before = new Set(fs.readdirSync(DL));
    await page.eval("[...document.querySelectorAll('#xresult .acts button')].find(b => b.textContent === '导出表格').click()");
    const tsv = fs.readFileSync(await newDownload(before, ".tsv"), "utf8").trim().split("\n");
    check(tsv[0].split("\t")[0] === "region" && tsv.length === 1 + 3 + nl, "table of the counterparts (" + (tsv.length - 1) + " rows)");
    // the dot plot at a counterpart
    await page.eval("document.querySelector('#xresult a').click()");
    await page.wait("!document.querySelector('#v-dot').classList.contains('hidden') && DotPlotPage.state().zoomed()", "dot plot at the counterpart", 20000);
    check((await page.eval("DotPlotPage.state().AX.name")) === "C", "dot plot at a counterpart: genome C along the horizontal axis, zoomed in on the region");
    await page.shot("07_at_counterpart");

    // ---------------------------------------------------------------- FASTA read in the dot plot page (sequences dialog)
    await page.click("#dotback");
    await page.eval("MXApp.pairs[0].opts.xaxis = 'ref'; MXApp.pairs[0].opts.xr = ''; MXApp.pairs[0].opts.yr = ''; " +
                    "MXApp.fastas.forEach(f => { if (f.genome === 'C') f.genome = null; }); MXApp.openDot(MXApp.pairs[0])");
    await page.wait("DotPlotPage.state() && document.querySelector('#seqs').textContent === '序列…'", "dot plot without the FASTA of C", 20000);
    await page.eval("document.querySelector('#seqs').click()");
    await setFiles("#fy", [P("C.fa")]);
    await page.wait("/已读取：C\\.fa/.test(document.querySelector('#sdys').textContent)", "FASTA read in the dialog", 20000);
    const back2 = await page.eval("[document.querySelector('#seqs').textContent, MXApp.genomes().get('C').fasta && MXApp.genomes().get('C').fasta.file.name]");
    check(/A\.fa、C\.fa/.test(back2[0]) && back2[1] === "C.fa", "a FASTA file read in the sequences dialog of the dot plot: used by the page and kept for genome C");
    await page.eval("document.querySelector('#seqclose').click()");
    // the example data
    await page.click("#dotback");
    await page.click("#demo");
    await page.wait("MXApp.pairs.length === 4 && MXApp.genomes().has('示例A') && MXApp.genomes().get('示例A').fasta && MXApp.genomes().get('示例B').fasta", "example data", 30000);
    await page.eval("document.querySelectorAll('.pair')[3].querySelector('.btn.primary').click()");
    await page.wait("DotPlotPage.state() && DotPlotPage.state().nA === 7", "example dot plot", 20000);
    check(/示例A vs 示例B/.test(await page.eval("document.querySelector('#dottitle').textContent")) && /示例A\.fa/.test(await page.eval("document.querySelector('#seqs').textContent")),
          "example data: two genomes made in the page, their PAF and FASTA files, the dot plot with the sequences");
    await page.eval("MXApp.pairs.splice(3, 1)");

    // ---------------------------------------------------------------- a large PAF
    const big = P("big.paf.gz");
    if (!fs.existsSync(big)) {
      const lines = [], ncontig = 400;
      let x = 1234567;
      const rnd = () => (x = (x * 1103515245 + 12345) >>> 0) / 4294967296;
      for (let i = 0; i < 400000; i++) {
        const t = "chr" + (1 + (i % 20)), q = "ctg" + (i % ncontig), ts = Math.floor(rnd() * 90e6), len = 500 + Math.floor(rnd() * 20000), qs = Math.floor(rnd() * 4e6);
        const ins = Math.floor(rnd() * 3), del = Math.floor(rnd() * 3), half = Math.floor(len / 2);
        const cg = half + "M" + (ins ? ins + "I" : "") + (len - half) + "M" + (del ? del + "D" : "") + "10M";
        lines.push([q, 5e6, qs, qs + len + ins + 10, rnd() < 0.3 ? "-" : "+", t, 1e8, ts, ts + len + del + 10, len - 50, len + 10 + ins + del, 60, "NM:i:" + (50 + ins + del), "cg:Z:" + cg].join("\t"));
      }
      fs.writeFileSync(big, zlib.gzipSync(Buffer.from(lines.join("\n") + "\n"), { level: 1 }));
    }
    await page.click("#dotback");
    const t0 = Date.now();
    await setFiles("#files", [big]);
    await page.wait("MXApp.pairs.length === 4 && MXApp.pairs[3].file.name === 'big.paf.gz'", "large PAF", 300000);
    const tread = (Date.now() - t0) / 1000, nbig = await page.eval("MXApp.pairs[3].set.store.n");
    const t1 = Date.now();
    await page.eval("document.querySelectorAll('.pair')[3].querySelector('.btn.primary').click()");
    await page.wait("DotPlotPage.state() && DotPlotPage.state().nA > 100000 && document.querySelector('#status').textContent", "large dot plot", 120000);
    const tdraw = (Date.now() - t1) / 1000;
    check(nbig === 400000 && tread < 120 && tdraw < 60, "large PAF (" + (fs.statSync(big).size / 1e6).toFixed(0) + " MB gzip, 400,000 alignments): read in " +
          tread.toFixed(1) + " s, dot plot in " + tdraw.toFixed(1) + " s (" + (await page.eval("DotPlotPage.state().nA")) + " alignments drawn)");
    await page.shot("08_large");
    // more alignments than a page holds (300,000): chosen by region and orientation; a zoomed view shows all its own
    check(/视图内 400,000 个比对，绘制 300,000/.test(await page.eval("document.querySelector('#status').textContent")),
          "large plot: 400,000 alignments, 300,000 drawn (status line)");
    const cover = await page.eval(`(() => {
      const st = DotPlotPage.state(), seg = st.D.segs, S = seg.S, G = 64, v = { x0: 0, x1: st.AX.total, y0: 0, y1: st.AY.total };
      const grp = i => { const c = DotPlot.clipSeg(S.x0[i], S.y0[i], S.x1[i], S.y1[i], v), t = c ? (c[0] + c[1]) / 2 : 0.5;
        const cx = Math.min(G - 1, Math.max(0, Math.floor((S.x0[i] + t * (S.x1[i] - S.x0[i])) / v.x1 * G)));
        const cy = Math.min(G - 1, Math.max(0, Math.floor((S.y0[i] + t * (S.y1[i] - S.y0[i])) / v.y1 * G)));
        return (cy * G + cx) * 2 + (S.fwd[i] ? 0 : 1); };
      const all = new Set(), held = new Set();
      for (let i = 0; i < seg.n; i++) all.add(grp(i));
      seg.held.forEach(i => held.add(grp(i)));
      return [all.size, held.size, seg.held.length];
    })()`);
    check(cover[0] === cover[1] && cover[2] === 300000, "large plot: every grid cell and orientation with alignments keeps some (" + cover[1] + " of " + cover[0] + ")");
    let wgood = 0, wmsg = "";
    for (let w = 0; w < 3; w++) {
      const t2 = Date.now();
      await page.eval(`(() => { const st = DotPlotPage.state(), S = st.D.segs.S, k = ${[7, 123457, 299999][w]}, sp = ${[2e5, 2e6, 2e7][w]};
        const cx = (S.x0[k] + S.x1[k]) / 2, cy = (S.y0[k] + S.y1[k]) / 2;
        DotPlotPage.setView({ x0: cx - sp, x1: cx + sp, y0: cy - sp, y1: cy + sp }); })()`);
      await page.wait("(() => { const s = DotPlotPage.state(); return s.win && s.win.key === DotPlot.viewKey(s); })()", "window " + w, 20000);
      const tw = (Date.now() - t2) / 1000;
      const r = await page.eval(`(() => {
        const st = DotPlotPage.state(), S = st.D.segs.S, v = st.view, want = [];
        let n = 0;
        for (let i = 0; i < st.D.segs.n; i++) if (DotPlot.clipSeg(S.x0[i], S.y0[i], S.x1[i], S.y1[i], v)) { n++; want.push(i); }
        const got = new Set(st.win.ids);
        return [st.win.inView, n, want.length <= 300000 ? want.every(i => got.has(i)) && got.size === want.length : st.win.ids.length === 300000, st.nA];
      })()`);
      if (r[0] === r[1] && r[2]) wgood++; else wmsg += " view " + w + ": " + r;
      if (w === 2) wmsg += " (" + r[1] + " alignments in the largest view, " + tw.toFixed(1) + " s)";
    }
    check(wgood === 3, "large plot, zoomed views: the alignments shown equal a scan of all 400,000" + wmsg);
    await page.click("#reset");
    await page.wait("DotPlotPage.state().win === null", "whole plot again", 10000);
    // a narrow window: nothing wider than the window on the file list
    await page.s("Emulation.setDeviceMetricsOverride", { width: 760, height: 900, deviceScaleFactor: 1, mobile: false });
    await page.click("#dotback");
    await sleep(400);
    const over = await page.eval("document.documentElement.scrollWidth - document.documentElement.clientWidth");
    check(over <= 1, "narrow window (760 px): the file list fits (" + over + " px wider)");
    await page.shot("09_narrow", true);
    check(errors.length === 0, "no error on the page" + (errors.length ? ": " + errors.slice(0, 3).join(" | ") : ""));
  } catch (e) {
    check(false, "test stopped: " + (e.stack || e) + (errors.length ? " (page errors: " + errors.slice(0, 3).join(" | ") + ")" : ""));
  } finally {
    proc.kill();
  }
  console.log(fails ? fails + " failure(s)" : "all viewer checks passed");
  process.exit(fails ? 1 : 0);
})();
