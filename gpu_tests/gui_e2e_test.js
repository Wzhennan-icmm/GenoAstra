// End-to-end test of the graphical interface (mumsyn-gui) in headless Chrome, driven by the
// DevTools protocol (Node 22: built-in WebSocket, no npm package).
//
//   node gui_e2e_test.js URL GENOME_DIR OUT_DIR [CHROME]
//   node gui_e2e_test.js URL --palette-only OUT_DIR [CHROME]  (creates its own small PAF fixture)
//
// URL: the link printed by mumsyn-gui (with ?token=); GENOME_DIR: A.fa B.fa C.fa (gen_synteny_genomes.py multi);
// OUT_DIR: screenshots and downloads. Two genomes: file browser, frame, command preview, job, results, the
// interactive dot plot opened from the results (sandboxed page) and its vector PDF export. Several genomes:
// file browser with several files, names, engines, job. Alignment files imported. Syntenic regions: a block and
// a dragged region, their counterparts, zoom, the sequences (checked base by base), the dot plot at the region, an
// imported result without FASTA files. Dropped file (copied to the results folder), settings, dark and narrow
// layouts. Fails on any page error.
"use strict";
const fs = require("fs");
const path = require("path");
const { spawn } = require("child_process");
const os = require("os");

const [URL0, GDIR, OUT0, CHROME = "google-chrome"] = process.argv.slice(2);
const OUT = OUT0 || os.tmpdir();
if (require.main === module) {
  if (!URL0 || !GDIR || !OUT0) { console.error("usage: node gui_e2e_test.js URL GENOME_DIR|--palette-only OUT_DIR [CHROME]"); process.exit(2); }
  fs.mkdirSync(OUT, { recursive: true });
}
const sleep = ms => new Promise(r => setTimeout(r, ms));
let failures = 0;
function ok(cond, what) { console.log((cond ? "ok   " : "FAIL ") + what); if (!cond) failures++; }

class CDP {
  constructor(ws) {
    this.ws = ws; this.id = 0; this.pending = new Map(); this.handlers = [];
    ws.onmessage = e => {
      const m = JSON.parse(e.data);
      if (m.id && this.pending.has(m.id)) {
        const p = this.pending.get(m.id); this.pending.delete(m.id);
        m.error ? p.rej(new Error(m.error.message + " (" + p.method + ")")) : p.res(m.result);
      } else this.handlers.forEach(h => h(m));
    };
  }
  send(method, params = {}, sessionId) {
    const id = ++this.id, msg = { id, method, params };
    if (sessionId) msg.sessionId = sessionId;
    this.ws.send(JSON.stringify(msg));
    return new Promise((res, rej) => this.pending.set(id, { res, rej, method }));
  }
}

async function startChrome(chrome) {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), "mxg-chrome-"));
  let diagnostics = "";
  const p = spawn(chrome || process.env.MXG_CHROME || "google-chrome", ["--headless", "--no-sandbox", "--disable-gpu", "--no-first-run", "--no-default-browser-check",
    "--remote-debugging-port=0", "--user-data-dir=" + dir, "--window-size=1400,1000", "about:blank"], { stdio: ["ignore", "ignore", "pipe"] });
  p.stderr.on("data", data => { diagnostics = (diagnostics + data).slice(-2000); });
  const f = path.join(dir, "DevToolsActivePort");
  for (let i = 0; i < 300 && p.exitCode === null && !fs.existsSync(f); i++) await sleep(100);
  if (!fs.existsSync(f)) {
    p.kill();
    throw new Error("Chrome did not start: " + diagnostics);
  }
  const [port, wsPath] = fs.readFileSync(f, "utf8").trim().split("\n");
  const ws = new WebSocket("ws://127.0.0.1:" + port + wsPath);
  await new Promise((res, rej) => { ws.onopen = res; ws.onerror = rej; });
  return { proc: p, cdp: new CDP(ws), dir };
}

async function openPage(cdp, url, errors, outDir) {
  const shots = outDir || OUT;
  const { targetId } = await cdp.send("Target.createTarget", { url: "about:blank" });
  const { sessionId } = await cdp.send("Target.attachToTarget", { targetId, flatten: true });
  const s = (m, p) => cdp.send(m, p, sessionId);
  cdp.handlers.push(m => {
    if (m.sessionId !== sessionId) return;
    if (m.method === "Runtime.exceptionThrown") errors.push(m.params.exceptionDetails.exception ?
      m.params.exceptionDetails.exception.description : m.params.exceptionDetails.text);
    if (m.method === "Runtime.consoleAPICalled" && m.params.type === "error")
      errors.push(m.params.args.map(a => a.value || a.description).join(" "));
  });
  await s("Page.enable"); await s("Runtime.enable");
  await s("Emulation.setDeviceMetricsOverride", { width: 1400, height: 1000, deviceScaleFactor: 1, mobile: false });
  await s("Page.navigate", { url });
  const page = {
    s, targetId, sessionId,
    async eval(expr) {
      const r = await s("Runtime.evaluate", { expression: expr, awaitPromise: true, returnByValue: true });
      if (r.exceptionDetails) throw new Error("eval: " + (r.exceptionDetails.exception ? r.exceptionDetails.exception.description : r.exceptionDetails.text));
      return r.result.value;
    },
    async wait(expr, what, ms = 30000) {
      const t0 = Date.now();
      for (;;) {
        let v = null;
        try { v = await page.eval(expr); } catch (e) { v = null; }
        if (v) return v;
        if (Date.now() - t0 > ms) throw new Error("timeout: " + what);
        await sleep(150);
      }
    },
    async shot(name, full) {
      const o = { format: "png" };
      if (full) {
        const m = await s("Page.getLayoutMetrics");
        o.clip = { x: 0, y: 0, width: m.cssContentSize.width, height: m.cssContentSize.height, scale: 1 };
        o.captureBeyondViewport = true;
      }
      const r = await s("Page.captureScreenshot", o);
      fs.writeFileSync(path.join(shots, name + ".png"), Buffer.from(r.data, "base64"));
    },
    async click(sel) {      // a real mouse click at the centre of the element
      const box = await page.eval(`(() => { const e = document.querySelector(${JSON.stringify(sel)}); if (!e) return null;
        e.scrollIntoView({block: "center"}); const r = e.getBoundingClientRect(); return [r.x + r.width / 2, r.y + r.height / 2]; })()`);
      if (!box) throw new Error("no element " + sel);
      for (const type of ["mouseMoved", "mousePressed", "mouseReleased"])
        await s("Input.dispatchMouseEvent", { type, x: box[0], y: box[1], button: "left", clickCount: 1 });
    },
    async type(sel, text) {
      await page.eval(`(() => { const e = document.querySelector(${JSON.stringify(sel)}); e.focus(); e.select && e.select(); })()`);
      await s("Input.insertText", { text });
    }
  };
  return page;
}

// the file browser: go to a folder (typed path), pick files by name
async function pick(page, dir, names, okLabel) {
  await page.wait(`document.querySelector('#picker').open && document.querySelector('#pkList').dataset.seq`, "file browser open");
  const seq = await page.eval(`document.querySelector('#pkList').dataset.seq`);
  await page.eval(`document.querySelector('#pkPath').value = ${JSON.stringify(dir)}`);
  await page.click("#pkGo");
  await page.wait(`document.querySelector('#pkList').dataset.seq !== ${JSON.stringify(seq)} && document.querySelectorAll('#pkList .pk-row').length > 0`, "listing of " + dir);
  for (const n of names) {
    await page.eval(`(() => { const r = [...document.querySelectorAll('#pkList .pk-row')].find(r => r.querySelector('.nm').textContent === ${JSON.stringify(n)}); r.click(); })()`);
  }
  if (okLabel) ok((await page.eval(`document.querySelector('#pkOk').textContent`)) === okLabel, "file browser button: " + okLabel);
  await page.click("#pkOk");
  await page.wait(`!document.querySelector('#picker').open`, "file browser closed");
}

async function waitJob(page, what, ms) {
  return page.wait(`(() => { const s = document.querySelector('#jdStatus'); return s && /done|failed|cancelled/.test(s.className) ? s.className : null; })()`, what, ms);
}

// Import one forward and one reverse block. This exercises the real server, report and
// interactive plot without running an aligner or requiring the full genome fixtures.
async function testRibbonPalettes(page, dl) {
  const dir = fs.mkdtempSync(path.join(path.resolve(OUT), "palette-"));
  const fasta = ">Chr1\n" + "ACGT".repeat(5000) + "\n>Chr2\n" + "TGCA".repeat(5000) + "\n";
  for (const name of ["A.fa", "B.fa"]) fs.writeFileSync(path.join(dir, name), fasta);
  // Include numeric aliases and both directions of links between different labels.
  const pairs = [["Chr01", "1", "+", 20000], ["Chr2", "2", "-", 20000],
                 ["Chr3", "4", "+", 16000], ["Chr4", "3", "-", 12000]];
  fs.writeFileSync(path.join(dir, "A_vs_B.paf"), pairs.map(([q, t, sign, n]) =>
    [q, 20000, 0, n, sign, t, 20000, 0, n, n, n, 60, "cg:Z:" + n + "M"].join("\t") + "\n").join(""));

  const menus = `[...document.querySelectorAll('#mRibbonPalette,#iRibbonPalette,#synRibbonPalette')]`;
  async function choose(id, value) {
    await page.eval(`(() => { const s = document.querySelector('#${id}RibbonPalette');
      s.value = '${value}'; s.dispatchEvent(new Event('change', {bubbles: true})); })()`);
    ok(await page.eval(`${menus}.every(s => s.value === '${value}')`), `${id}: ${value} synchronized across all three menus`);
  }
  async function preview(id) {
    await page.click('#' + id + 'Preview');
    await page.wait(`document.querySelector('#cmdDlg').open`, id + " command preview");
    const cmd = await page.eval(`document.querySelector('#cmdText').textContent`);
    await page.eval(`document.querySelector('#cmdDlg [data-close]').click()`);
    return cmd;
  }
  ok(await page.eval(`${menus}.length === 3 && ${menus}.every(s => s.value === 'classic' &&
    [...s.options].map(o => o.value).sort().join() === 'accessible,classic,clay,dusk,estuary,meadow')`), "six palettes, classic by default");
  await page.click('.nav[data-page=multi]');
  await page.wait(`!document.querySelector('#page-multi').hidden`, "multi page");
  await page.click('#mAdd');
  await pick(page, dir, ["A.fa", "B.fa"]);
  await page.wait(`document.querySelectorAll('#mTracks .k-seq').length === 4`, "two genomes");
  await choose("m", "estuary");
  const boxes = `[...document.querySelectorAll('.ribbon-picker input[type=checkbox]')]`;
  ok(await page.eval(`${boxes}.length === 3 && ${boxes}.every(b => !b.checked)`), "two colors by default");
  await page.click("#mRibbonLabels");
  ok(await page.eval(`${boxes}.every(b => b.checked)`), "four-color mode synchronized across menus");
  ok(/--plot-opts.*--ribbon-palette estuary --color-by label/.test(await preview("m")), "multi forwards the palette to the plotter");
  await page.click('.nav[data-page=import]');
  await page.wait(`!document.querySelector('#page-import').hidden`, "import page");
  await page.click('#iAdd');
  await pick(page, dir, ["A_vs_B.paf"]);
  await page.wait(`document.querySelectorAll('#iGenomes .gtrack').length === 2`, "PAF inspected");
  await page.eval(`document.querySelector('#iFilter').value = 'none'`);
  await page.type("#iExtra", "--formats svg");
  await choose("i", "meadow");
  ok(/--ribbon-palette meadow --color-by label/.test(await preview("i")), "import forwards the palette");
  await page.click('#iRun');
  await page.wait(`location.hash.startsWith('#jobs/')`, "import running");
  if (!/done/.test(await waitJob(page, "import"))) throw new Error(await page.eval(`document.querySelector('#jdLog').textContent`));
  const report = await page.wait(`document.querySelector('#jdResults a[href$="report.html"]')?.href`, "report link");
  const svg = (await (await fetch(report)).text()).match(/<g id="ribbons">([\s\S]*?)<\/g>/);
  ok(svg && ["#479887", "#E59B57", "#607FAC", "#AE526B"].every(c => svg[1].includes('fill="' + c + '"')),
     "all four meadow colors in the saved report");

  await page.click("#jdActions button.primary");
  await page.wait(`document.querySelector('#synSvg .rb.r') && document.querySelector('#synSvg .rb.f')`, "both strands drawn");
  await page.click("#synInv");
  await page.wait(`document.querySelector('#synInv').checked && document.querySelector('#synBlk .blk .inv')`, "inversion listed");
  await page.click("#synBlk .blk");
  await page.wait(`document.querySelector('#synSvg .rb.r.sel') && document.querySelector('#synSvg .pj.r')`, "inversion projected");
  const snapshot = () => page.eval(`(() => {
    const css = sel => getComputedStyle(document.querySelector(sel));
    return {paths: [...document.querySelectorAll('#synSvg path')].map(p => [p.getAttribute('class'), p.getAttribute('d')]),
      selection: document.querySelector('#synSel').textContent,
      forward: css('#synSvg .rb.f:not(.diff)').fill, reverse: css('#synSvg .rb.r:not(.diff)').fill, projection: css('#synSvg .pj.r').fill,
      keyF: css('.syn-legend .lg-f').backgroundColor, keyR: css('.syn-legend .lg-r').backgroundColor};
  })()`);
  async function readExport(palette) {
    await page.click("#synExportSvg");
    const output = path.join(dl, "synteny-" + palette + ".svg");
    for (let i = 0; i < 100 && !fs.existsSync(output); i++) await sleep(100);
    const exported = fs.readFileSync(output, "utf8");
    const saved = await page.eval(`(() => {
      const doc = new DOMParser().parseFromString(${JSON.stringify(exported)}, "image/svg+xml");
      return {root: doc.documentElement.localName,
        paths: [...doc.querySelectorAll('path')].map(p => [p.getAttribute('class'), p.getAttribute('d')]),
        colors: [...doc.querySelectorAll('path')].map(p => p.getAttribute('fill')),
        swatches: [...doc.querySelectorAll('svg > rect')].slice(1).map(r =>
          [r.getAttribute('fill'), r.getAttribute('fill-opacity'), r.getAttribute('opacity')]),
        legend: [...doc.querySelectorAll('text')].map(t => t.textContent)};
    })()`);
    ok(saved.root === "svg" && !exported.includes("var(") && !exported.includes("rgba("), "standalone SVG parses without external styles");
    return saved;
  }
  const before = await snapshot();
  await page.click("#synRibbonLabels");
  ok(await page.eval(`${boxes}.every(b => !b.checked) && document.querySelectorAll('.syn-legend i').length === 4 &&
    [...document.querySelectorAll('#synSvg .rb')].every(p => getComputedStyle(p).fill ===
    getComputedStyle(document.querySelector(p.classList.contains('r') ? '.lg-r' : '.lg-f')).backgroundColor)`),
    "two colors restored without losing the current view");
  const two = await readExport("meadow");
  ok(two.swatches.length === 4 && ["同向", "反向", "所选区域", "对应区域"].every(t => two.legend.includes(t)) &&
     JSON.stringify(two.paths) === JSON.stringify(before.paths) &&
     before.paths.every(([cls], i) => two.colors[i] === (cls.split(" ").includes("r") ? before.reverse : before.forward)),
     "two-color SVG has the correct paths, fills and legend");
  await page.click("#synRibbonLabels");
  await choose("syn", "dusk");
  const after = await snapshot();
  ok(after.forward !== before.forward && after.reverse !== before.reverse && after.projection !== before.projection &&
     after.forward !== after.reverse && after.forward === after.keyF && after.reverse === after.keyR,
     "switch updates ribbons, projected inversion and legend");
  ok(after.selection === before.selection && JSON.stringify(after.paths) === JSON.stringify(before.paths),
     "switch preserves all ribbon paths and the selected block");
  const saved = await readExport("dusk");
  ok(JSON.stringify(saved.paths) === JSON.stringify(after.paths), "export preserves all displayed ribbon paths");
  const colors = ["rgb(137, 120, 184)", "rgb(211, 161, 53)", "rgb(77, 146, 161)", "rgb(190, 88, 102)"];
  ok(colors.every(c => saved.colors.includes(c)) && after.paths.every(([cls], i) => {
    const tokens = cls.split(" ");
    return saved.colors[i] === colors[(tokens.includes("diff") ? 2 : 0) + Number(tokens.includes("r"))];
  }), "export uses all four selected colors for ribbons and projections");
  ok(["同名同向", "同名反向", "异名同向", "异名反向", "所选区域", "对应区域"].every(t => saved.legend.includes(t)),
     "export has the complete legend");
  const keys = saved.swatches;
  ok(keys.length === 6 && colors.every((c, i) => keys[i][0] === c && Number(keys[i][2]) === 0.55) &&
     keys[4][0] === "none" && keys[5][0] === colors[0] && Number(keys[5][1]) === 0.2,
     "standalone legend preserves colors and transparency for SVG 1.1");
  if (failures) console.log(JSON.stringify({after, saved}));
  await page.shot("synteny-dusk", true);

  await page.s("Page.reload");
  await page.wait(`performance.getEntriesByType('navigation')[0].type === 'reload' && document.querySelector('#synSvg .rb.r')`,
                  "synteny view restored");
  ok(await page.eval(`${menus}.every(s => s.value === 'dusk') && ${boxes}.every(b => b.checked)`) &&
     await page.eval(`getComputedStyle(document.querySelector('#synSvg .rb.r:not(.diff)')).fill`) === colors[1],
     "chosen palette restored on reload");
}

module.exports = { startChrome, openPage, pick, waitJob, sleep };
if (require.main === module) (async () => {
  const { proc, cdp, dir } = await startChrome(CHROME);
  const errors = [];
  const dl = path.join(OUT, "downloads");
  fs.rmSync(dl, { recursive: true, force: true }); fs.mkdirSync(dl, { recursive: true });
  await cdp.send("Browser.setDownloadBehavior", { behavior: "allow", downloadPath: dl, eventsEnabled: true });
  const downloads = [];
  cdp.handlers.push(m => { if (m.method === "Browser.downloadProgress" && m.params.state === "completed") downloads.push(m.params.guid); });
  let page = null;
  try {
    page = await openPage(cdp, URL0, errors);
    await page.wait(`document.querySelector('#ver').textContent.trim().length > 2`, "interface loaded");
    ok(!(await page.eval(`location.search`)).includes("token"), "access token removed from the address bar");
    if (GDIR === "--palette-only") {
      await testRibbonPalettes(page, dl);
      ok(errors.length === 0, "palette interface without page errors " + JSON.stringify(errors));
      return;
    }
    ok(await page.eval(`document.querySelectorAll('#pEngines .choice').length === 4`), "pair page: 4 engines listed");
    await page.shot("01_pair_empty");

    // ---- two genomes
    await page.click('#slot-ref .pick');
    await pick(page, GDIR, ["A.fa"]);
    await page.click('#slot-qry .pick');
    await pick(page, GDIR, ["C.fa"]);
    await page.wait(`document.querySelectorAll('#plotSvg line').length > 4`, "frame drawn with the sequences");
    const meta = await page.eval(`document.querySelector('#slot-ref .slot-meta').textContent`);
    ok(/条序列/.test(meta), "reference inspected: " + meta);
    ok((await page.eval(`document.querySelector('#pName').value`)) === "A_vs_C", "default name A_vs_C");
    ok(await page.eval(`document.querySelector('#plotSvg').textContent.includes('Chr1')`), "sequence names on the frame");
    await page.eval(`document.querySelector('input[name=pEngine][value=minimap2]').click()`);
    ok(await page.eval(`!document.querySelector('#pPresetF').hidden && document.querySelector('#pMummer').hidden`), "minimap2: preset shown, MUMmer options hidden");
    await page.eval(`document.querySelector('input[name=pEngine][value=mummer]').click()`);
    await page.shot("02_pair_ready");
    await page.click("#pPreview");
    await page.wait(`document.querySelector('#cmdDlg').open`, "command preview");
    const cmds = await page.eval(`document.querySelector('#cmdText').textContent`);
    ok(/nucmer .*A\.fa .*C\.fa/.test(cmds) && /delta-filter -1/.test(cmds) && /mumsyn dotplot/.test(cmds), "preview lists nucmer, delta-filter, mumsyn dotplot");
    await page.shot("03_pair_commands");
    await page.eval(`document.querySelector('#cmdDlg [data-close]').click()`);
    await page.click("#pRun");
    await page.wait(`location.hash.startsWith('#jobs/')`, "jobs page after start");
    const st = await waitJob(page, "pair job", 180000);
    ok(/done/.test(st), "pair job done (" + st + ")");
    await page.wait(`document.querySelector('#jdResults .res-list')`, "results listed");
    await page.wait(`(() => { const i = document.querySelector('#jdResults img'); return i && i.complete && i.naturalWidth > 100; })()`, "dot plot preview loaded");
    const labels = await page.eval(`[...document.querySelectorAll('#jdResults .res-list a span:first-child')].map(e => e.textContent)`);
    ok(labels.some(l => l.includes("交互式点图")) && labels.some(l => l.includes("PDF")), "results: interactive dot plot and PDF");
    ok(await page.eval(`document.querySelector('#jdLog').textContent.includes('完成')`), "log shows completion");
    ok(await page.eval(`document.querySelectorAll('#jdSteps li.ok').length === 4`), "4 steps done");
    await page.shot("04_job_pair", true);

    // the interactive dot plot from the results: sandboxed page, vector PDF export
    const href = await page.eval(`[...document.querySelectorAll('#jdResults .res-list a')].find(a => a.textContent.includes('交互式点图')).href`);
    const errs2 = [];
    const dp = await openPage(cdp, href, errs2);
    await dp.wait(`document.querySelector('#cv') && document.querySelector('#status') && document.querySelector('#status').textContent.length > 0`, "dot plot viewer");
    const n0 = downloads.length;
    await dp.click("#pdf");
    for (let i = 0; i < 100 && downloads.length === n0; i++) await sleep(100);
    const pdfs = fs.readdirSync(dl).filter(f => f.endsWith(".pdf"));
    ok(pdfs.length > 0 && fs.readFileSync(path.join(dl, pdfs[0])).subarray(0, 5).toString() === "%PDF-", "PDF exported from the sandboxed dot plot page: " + pdfs.join(","));
    await dp.shot("05_dotplot_viewer");
    ok(errs2.length === 0, "dot plot page without errors " + JSON.stringify(errs2));
    await cdp.send("Target.closeTarget", { targetId: dp.targetId });

    // ---- several genomes
    await page.click('.nav[data-page=multi]');
    await page.wait(`!document.querySelector('#page-multi').hidden`, "multi page");
    await page.shot("06_multi_empty");
    await page.click("#mAdd");
    await pick(page, GDIR, ["A.fa", "B.fa", "C.fa"]);
    await page.wait(`document.querySelectorAll('#mTracks .track').length === 3 && document.querySelectorAll('#mTracks .k-seq').length >= 9`, "3 genome tracks drawn");
    ok((await page.eval(`document.querySelector('#mName').value`)) === "A_B_C", "default name A_B_C");
    await page.type('#mTracks .track:nth-child(2) input', "B 2");
    ok((await page.eval(`document.querySelector('#mTracks .track:nth-child(2) input').getAttribute('aria-invalid')`)) === "true", "invalid genome name flagged");
    await page.click("#mRun");
    ok(/名称/.test(await page.eval(`document.querySelector('#mMsg').textContent`)), "run refused with an invalid name");
    await page.type('#mTracks .track:nth-child(2) input', "B2");
    ok((await page.eval(`document.querySelector('#mName').value`)) === "A_B2_C", "default name follows the genome names");
    await page.eval(`document.querySelector('#mTracks .track:nth-child(3) .ord button').click()`);   // C up
    ok((await page.eval(`[...document.querySelectorAll('#mTracks .track input')].map(i => i.value).join(',')`)) === "A,C,B2", "order changed");
    await page.eval(`document.querySelector('#mUnique').click()`);
    await page.shot("07_multi_ready", true);
    await page.click("#mPreview");
    await page.wait(`document.querySelector('#cmdDlg').open`, "multi command preview");
    const mc = await page.eval(`document.querySelector('#cmdText').textContent`);
    ok(/--multi/.test(mc) && /A=.*C=.*B2=/.test(mc) && /--unique/.test(mc), "multi command: genomes in order, --unique");
    await page.eval(`document.querySelector('#cmdDlg [data-close]').click()`);
    await page.click("#mRun");
    await page.wait(`location.hash.startsWith('#jobs/') && document.querySelector('#jdTitle').textContent.includes('3 个基因组')`, "multi job selected");
    const st2 = await waitJob(page, "multi job", 600000);
    ok(/done/.test(st2), "multi job done (" + st2 + ")");
    await page.wait(`document.querySelector('#jdResults .res-list')`, "multi results");
    const ml = await page.eval(`[...document.querySelectorAll('#jdResults .res-list a span:first-child')].map(e => e.textContent)`);
    ok(ml.includes("报告") && ml.some(l => l.includes("共线性图")), "multi results: report and synteny figure");
    await page.wait(`(() => { const i = document.querySelector('#jdResults img'); return i && i.complete && i.naturalWidth > 100; })()`, "synteny preview loaded");
    await page.shot("08_job_multi", true);
    const rep = await page.eval(`[...document.querySelectorAll('#jdResults .res-list a')].find(a => a.textContent.startsWith('报告')).href`);
    const errs3 = [];
    const rp = await openPage(cdp, rep, errs3);
    await rp.wait(`document.readyState === 'complete' && document.querySelectorAll('svg').length > 0`, "report loaded");
    const links = await rp.eval(`[...document.querySelectorAll('a[href$=".pdf"]')].slice(0, 3).map(a => a.href)`);
    let good = links.length > 0;
    for (const l of links) { const r = await fetch(l); good = good && r.status === 200 && (await r.arrayBuffer()).byteLength > 1000; }
    ok(good, "report: figure links work through the results address (" + links.length + ")");
    await rp.shot("09_report");
    await cdp.send("Target.closeTarget", { targetId: rp.targetId });

    // ---- alignment files of other programs (SAM of A vs C and B vs C in GENOME_DIR): synteny without aligning
    if (fs.existsSync(path.join(GDIR, "A_vs_C.sam")) && fs.existsSync(path.join(GDIR, "B_vs_C.sam"))) {
      await page.click('.nav[data-page=import]');
      await page.wait(`!document.querySelector('#page-import').hidden`, "import page");
      await page.click("#iAdd");
      await pick(page, GDIR, ["A_vs_C.sam", "B_vs_C.sam"], "选择");
      await page.wait(`document.querySelectorAll('#iFiles .itrack').length === 2 && !/正在读取/.test(document.querySelector('#iFiles').textContent)`, "alignment files read", 120000);
      ok(/SAM，10 个比对/.test(await page.eval(`document.querySelector('#iFiles').textContent`)), "import: format and number of alignments of each file");
      const gnames = await page.eval(`[...document.querySelectorAll('#iGenomes .gtrack b')].map(b => b.textContent).join(',')`);
      ok(gnames === "A,C,B", "import: genomes from the file names, in order (" + gnames + ")");
      // the FASTA file of C: all its sequences in the plots
      await page.eval(`[...document.querySelectorAll('#iGenomes .gtrack')][1].querySelector('.gbtns button').click()`);
      await pick(page, GDIR, ["C.fa"]);
      ok(/C\.fa/.test(await page.eval(`document.querySelectorAll('#iGenomes .gtrack')[1].textContent`)), "import: FASTA file of a genome");
      await page.shot("10a_import_ready", true);
      await page.click("#iPreview");
      await page.wait(`document.querySelector('#cmdDlg').open`, "import command preview");
      const ic = await page.eval(`document.querySelector('#cmdText').textContent`);
      ok(/mumsyn import/.test(ic) && /A:C=.*A_vs_C\.sam/.test(ic) && /B:C=.*B_vs_C\.sam/.test(ic) && /--genome C=/.test(ic) && /--order A,C,B/.test(ic),
         "import: command with the pairs, the FASTA file and the order");
      await page.eval(`document.querySelector('#cmdDlg [data-close]').click()`);
      await page.click("#iRun");
      await page.wait(`location.hash.startsWith('#jobs/') && /导入/.test(document.querySelector('#jdTitle').textContent)`, "import job selected");
      const st3 = await waitJob(page, "import job", 300000);
      ok(/done/.test(st3), "import job done (" + st3 + ")");
      await page.wait(`document.querySelector('#jdResults .res-list')`, "import results");
      const il = await page.eval(`[...document.querySelectorAll('#jdResults .res-list a span:first-child')].map(e => e.textContent)`);
      ok(il.includes("报告") && il.some(l => l.includes("共线性图")) && il.some(l => l.includes("交互式点图 A vs C")), "import results: report, synteny figure, dot plots");
      await page.wait(`(() => { const i = document.querySelector('#jdResults img'); return i && i.complete && i.naturalWidth > 100; })()`, "import preview loaded");
      await page.shot("10b_import_job", true);
    }

    // ---- syntenic regions: a block, its counterparts, zoom, a dragged region, sequences, the dot plot at the region
    {
      const readFa = f => { const r = {}; let n = null; for (const l of fs.readFileSync(f, "utf8").split("\n")) { if (l[0] === ">") { n = l.slice(1).split(/\s/)[0]; r[n] = []; } else if (n) r[n].push(l.trim()); } for (const k in r) r[k] = r[k].join(""); return r; };
      const rcs = s => s.split("").reverse().map(c => ({ A: "T", C: "G", G: "C", T: "A", a: "t", c: "g", g: "c", t: "a" })[c] || c).join("");
      const FAS = { A: readFa(path.join(GDIR, "A.fa")), B2: readFa(path.join(GDIR, "B.fa")), B: readFa(path.join(GDIR, "B.fa")), C: readFa(path.join(GDIR, "C.fa")) };
      const slicesOk = text => {      // every record >GENOME|SEQ:START-END(STRAND) is the slice of its genome
        const recs = text.split(">").filter(Boolean).map(r => { const ls = r.split("\n"); return [ls[0], ls.slice(1).join("")]; });
        return recs.length > 0 && recs.every(([hd, sq]) => {
          const m = /^([^|]+)\|(.+):(\d+)-(\d+)\(([+-])\)/.exec(hd);
          if (!m) return false;
          const ref = FAS[m[1]][m[2]].slice(+m[3] - 1, +m[4]);
          return sq === (m[5] === "-" ? rcs(ref) : ref);
        }) ? recs.length : 0;
      };
      const jl = await page.eval(`fetch('/api/jobs', {credentials: 'same-origin'}).then(r => r.json())`);
      const mj = jl.find(j => j.kind === "multi" && j.status === "done"), ij = jl.find(j => j.kind === "import" && j.status === "done");
      await page.eval(`location.hash = '#jobs/${mj.id}'`);
      await page.wait(`document.querySelector('#jdTitle').textContent === ${JSON.stringify(mj.title)} &&
        [...document.querySelectorAll('#jdActions button')].some(b => b.textContent === '选择区域并提取序列')`, "job detail: synteny regions button");
      await page.eval(`[...document.querySelectorAll('#jdActions button')].find(b => b.textContent === '选择区域并提取序列').click()`);
      await page.wait(`!document.querySelector('#page-synteny').hidden && document.querySelectorAll('#synSvg .rb').length > 5`, "synteny page", 60000);
      const labs = await page.eval(`[...document.querySelectorAll('#synLabs .syn-lab b')].map(b => b.textContent).join(',')`);
      ok(labs === "A,C,B2", "synteny regions: the genomes of the job in its order (" + labs + ")");
      await page.shot("13a_synteny", true);
      // the largest inverted block of A - C, from the list of blocks
      await page.eval(`(() => { const s = document.querySelector('#synBP'); s.value = 'A\\nC'; s.dispatchEvent(new Event('change'));
        const i = document.querySelector('#synInv'); i.checked = true; i.dispatchEvent(new Event('change')); })()`);
      ok(/倒位/.test(await page.eval(`document.querySelector('#synBlk .blk').textContent`)), "list of blocks: inverted blocks of A - C, largest first");
      await page.click("#synBlk .blk");
      await page.wait(`document.querySelectorAll('#synSel .reg li').length >= 3`, "block counterparts");
      const regs = await page.eval(`[...document.querySelectorAll('#synSel .reg li')].map(li => li.textContent)`);
      ok(regs.filter(t => t.includes("所选区块")).length === 2 && regs.some(t => /^B2/.test(t) && t.includes("反向") && t.includes("对应区域")),
         "block: both sides, and the counterpart in B2 on the other strand");
      ok(await page.eval(`document.querySelectorAll('#synSvg .pj').length === 2 && document.querySelectorAll('#synSvg .hl').length === 3`),
         "block: the regions marked on the chromosomes and joined");
      await page.shot("13_synteny_block", true);
      // zoom: the regions, the alignments between them, the reverse ones shown reversed
      await page.eval(`[...document.querySelectorAll('#synActs button')].find(b => b.textContent === '放大到所选区域').click()`);
      await page.wait(`!document.querySelector('#synCrumbs').hidden && document.querySelector('#synMsg').hidden && document.querySelectorAll('#synSvg .rb').length > 0`, "zoomed view");
      ok(/反向显示/.test(await page.eval(`document.querySelectorAll('#synLabs .syn-lab')[1].textContent`)), "zoom: the counterpart on the other strand shown reversed");
      ok(await page.eval(`document.querySelectorAll('#synSvg .rb.r').length === 0`), "zoom: the inverted alignments drawn parallel");
      // drag on the region of A: 30% to 60% of the view
      const box = await page.eval(`(() => { const r = document.querySelector('#synSvg .sb[data-r="0"]').getBoundingClientRect(); return [r.x, r.y, r.width, r.height]; })()`);
      const win = await page.eval(`document.querySelectorAll('#synLabs .syn-lab')[0].textContent`);
      const y = box[1] + box[3] / 2, x0 = box[0] + box[2] * 0.3, x1 = box[0] + box[2] * 0.6;
      await page.s("Input.dispatchMouseEvent", { type: "mouseMoved", x: x0, y });
      await page.s("Input.dispatchMouseEvent", { type: "mousePressed", x: x0, y, button: "left", clickCount: 1 });
      for (let k = 1; k <= 6; k++) await page.s("Input.dispatchMouseEvent", { type: "mouseMoved", x: x0 + (x1 - x0) * k / 6, y, button: "left", buttons: 1 });
      await page.s("Input.dispatchMouseEvent", { type: "mouseReleased", x: x1, y, button: "left", clickCount: 1 });
      await page.wait(`/所选区域/.test(document.querySelector('#synSel').textContent) && !/所选区块/.test(document.querySelector('#synSel').textContent)`, "dragged region");
      const w = /([\d,]+)–([\d,]+)/.exec(win), wl = +w[2].replace(/,/g, "") - +w[1].replace(/,/g, "") + 1;
      const sel = await page.eval(`[document.querySelector('#synS').value, document.querySelector('#synE').value]`);
      const sl = +sel[1].replace(/,/g, "") - +sel[0].replace(/,/g, "") + 1;
      ok(Math.abs(sl / wl - 0.3) < 0.03, "zoom: dragged region, 30% of the view (" + sl + " of " + wl + " bp)");
      await page.shot("14_synteny_zoom", true);
      // sequences: 100 bp on both sides, a file name; checked base by base against the genomes
      await page.type("#synFlank", "100");
      await page.type("#synName", "e2e_region");
      await page.click("#synGo");
      await page.wait(`document.querySelector('#synOut')`, "sequences extracted");
      ok(/已提取 3 条序列/.test(await page.eval(`document.querySelector('#synOut').textContent`)), "extract: 3 sequences, saved in the results folder");
      const nd = downloads.length;
      await page.click("#synOut a[download]");
      for (let i = 0; i < 100 && downloads.length === nd; i++) await sleep(100);
      const ef = path.join(dl, await page.eval(`document.querySelector('#synOut a[download]').getAttribute('download')`));
      ok(fs.existsSync(ef) && slicesOk(fs.readFileSync(ef, "utf8")) === 3 && /\(\+\) source/.test(fs.readFileSync(ef, "utf8")),
         "extract: downloaded FASTA, every sequence the slice of its genome (reverse complement for the other strand)");
      await page.shot("15_synteny_extract", true);
      // the dot plot of A and C opened at the two regions
      const dot = await page.eval(`(() => { const li = [...document.querySelectorAll('#synSel .reg li')].find(li => /^C/.test(li.textContent)); const a = li && li.querySelector('a'); return a && a.href; })()`);
      ok(!!dot && dot.includes("#r.A="), "dot plot link with the regions");
      if (dot) {
        const errs4 = [];
        const dp = await openPage(cdp, dot, errs4);
        await dp.wait(`document.querySelector('#status') && /横轴 A/.test(document.querySelector('#status').textContent)`, "dot plot at the region");
        const stt = await dp.eval(`document.querySelector('#status').textContent`);
        const m = /横轴 A (\S+?):([\d,]+) – \S+?:([\d,]+)/.exec(stt), a0 = +sel[0].replace(/,/g, ""), a1 = +sel[1].replace(/,/g, "");
        ok(m && +m[2].replace(/,/g, "") <= a0 && +m[3].replace(/,/g, "") >= a1 && (+m[3].replace(/,/g, "") - +m[2].replace(/,/g, "")) < 2 * (a1 - a0),
           "dot plot opened at the region (" + (m ? m[0] : stt) + ")");
        await dp.shot("15b_dotplot_region");
        ok(errs4.length === 0, "dot plot page without errors " + JSON.stringify(errs4));
        await cdp.send("Target.closeTarget", { targetId: dp.targetId });
      }
      // batch extraction: regions typed and a BED file, the counterparts in all the genomes, the alignments
      {
        const alnOk = text => {       // rows of equal length, each one the slice of its genome without the gaps
          const recs = text.split(">").filter(Boolean).map(r => { const ls = r.split("\n"); return [ls[0], ls.slice(1).join("")]; });
          return recs.length > 1 && new Set(recs.map(r => r[1].length)).size === 1 && recs.every(([hd, sq]) => {
            const t = hd.split(" "), m = /^(.+):(\d+)-(\d+)\(([+-])\)$/.exec(t[1]);
            const ref = m && FAS[t[0]][m[1]].slice(+m[2] - 1, +m[3]);
            return m && sq.replace(/-/g, "") === (m[4] === "-" ? rcs(ref) : ref);
          });
        };
        await page.eval(`document.querySelector('#synBatch').scrollIntoView({block: 'start'})`);
        ok(await page.eval(`!document.querySelector('#synBatch').hidden && [...document.querySelector('#sbG').options].map(o => o.value).join() === 'A,C,B2'`),
           "batch: the panel, the genomes of the result");
        await page.type("#sbText", "Chr1:100,000-120,000 inv1\nchr9:1-500\n");
        ok(/^2 行/.test(await page.eval(`document.querySelector('#sbCount').textContent`)), "batch: the lines counted");
        await page.click("#sbGo");
        await page.wait(`!document.querySelector('#sbErr').hidden`, "batch: error shown");
        ok(/第 2 行：基因组 A 中没有序列 chr9/.test(await page.eval(`document.querySelector('#sbErr').textContent`)), "batch: the bad line named");
        await page.type("#sbText", "Chr1:100,000-120,000 inv1\nChr4:20k-60k\n");
        fs.writeFileSync(path.join(OUT, "e2e_regs.bed"), "track name=e2e\nChr2\t199999\t230000\ttransl\t0\t-\n");
        await page.click("#sbFileBtn");
        await pick(page, OUT, ["e2e_regs.bed"]);
        ok(/e2e_regs\.bed/.test(await page.eval(`document.querySelector('#sbFile').textContent`)) &&
           (await page.eval(`document.querySelector('#sbName').value`)) === "e2e_regs", "batch: BED file chosen, the folder named after it");
        await page.click("#sbGo");
        await page.wait(`document.querySelector('#sbOut .sb-tbl')`, "batch done", 120000);
        const head = await page.eval(`[...document.querySelectorAll('#sbOut thead th')].map(th => th.textContent).join()`);
        const rows = await page.eval(`[...document.querySelectorAll('#sbOut tbody tr')].map(tr => [...tr.children].map(td => td.textContent))`);
        ok(head === "区间,位置,长度,C,B2,文件" && rows.length === 3 && rows[0][0] === "inv1" && rows[2][0] === "transl" &&
           /^100%反向/.test(rows[0][3]) && /^100%反向/.test(rows[0][4]) && /（−）/.test(rows[2][1]),
           "batch: 3 regions, their counterparts in C and B2 (inversion: reverse), the BED region on - (" + JSON.stringify(rows[0]) + ")");
        ok(/已提取 3 个区间、9 条序列/.test(await page.eval(`document.querySelector('#sbOut').textContent`)) &&
           !/没有对应区域/.test(await page.eval(`document.querySelector('#sbOut').textContent`)), "batch: summary");
        const links = await page.eval(`[...document.querySelectorAll('#sbOut tbody tr')[0].querySelectorAll('a')].map(a => a.href)`);
        const fa = await page.eval(`fetch(${JSON.stringify(links[0])}, {credentials: 'same-origin'}).then(r => r.text())`);
        const al = await page.eval(`fetch(${JSON.stringify(links[1])}, {credentials: 'same-origin'}).then(r => r.text())`);
        ok(slicesOk(fa) === 3 && alnOk(al), "batch: the FASTA file of a region (slices of the genomes) and its alignment (rows = the slices with gaps)");
        const nd = downloads.length;
        await page.click("#sbOut .sb-btns a.primary");
        for (let i = 0; i < 100 && downloads.length === nd; i++) await sleep(100);
        const zf = path.join(dl, await page.eval(`document.querySelector('#sbOut .sb-btns a.primary').getAttribute('download')`));
        ok(fs.existsSync(zf) && fs.readFileSync(zf).slice(0, 2).toString() === "PK", "batch: everything downloaded as a zip file");
        await page.shot("17_synteny_batch", true);
        await page.eval(`document.querySelector('#sbOut tbody tr .nm button').click()`);
        await page.wait(`/所选区域/.test(document.querySelector('#synSel').textContent) && document.querySelector('#synS').value === '100,000'`, "batch: region shown in the view");
        ok(true, "batch: a region of the table selected in the synteny view");
        // the page scrolls smoothly to the view: let it stop before the next clicks
        let y0 = -1;
        for (let i = 0; i < 40; i++) { const y = await page.eval(`window.scrollY`); if (y === y0) break; y0 = y; await sleep(150); }
      }
      // BLAST: DNA and RNA sequences against the genomes of the result, the alignments, the synteny view, the batch extraction
      {
        await page.eval(`location.hash = '#blast/${mj.id}'`);
        await page.wait(`!document.querySelector('#page-blast').hidden && document.querySelectorAll('#blGenomes .bl-g').length === 3`, "BLAST page");
        ok([...await page.eval(`[...document.querySelectorAll('#blGenomes .bl-g label')].map(l => l.textContent)`)].join() === "A,C,B2",
           "BLAST: the genomes of the result, all checked");
        if (!(await page.eval(`document.querySelector('#blNeed').hidden`))) {
          ok(/ncbi-blast\+|brew install blast/.test(await page.eval(`document.querySelector('#blNeed').textContent`)), "BLAST: no BLAST+, how to install it");
        } else {
          const A = FAS.A;
          const q = ">q_inv\n" + A.Chr1.slice(105000, 106000) + "\n>q_tx exons\n" + (A.Chr2.slice(10000, 10300) + A.Chr2.slice(12000, 12300) +
            A.Chr2.slice(15000, 15300)).replace(/T/g, "U") + "\n";
          await page.type("#blSeq", q);
          ok(/^2 条序列，1\.90 kb/.test(await page.eval(`document.querySelector('#blCount').textContent`)), "BLAST: the sequences counted");
          await page.type("#blName", "e2e");
          await page.click("#blGo");
          await page.wait(`document.querySelector('#blRes h2') && document.querySelector('#blRes h2').textContent === 'e2e' && !document.querySelector('#blRun').textContent`,
            "BLAST results", 180000);
          const rows = await page.eval(`[...document.querySelectorAll('#blRes .bl-tbl tbody tr')].map(tr => [...tr.children].map(td => td.textContent))`);
          ok(rows.length >= 3 && rows[0][0] === "A" && /^Chr1:105,00[0-3]–10[56],99\d|^Chr1:105,00[0-3]–106,00[0-3]/.test(rows[0][1]) && rows[0][2] === "同向" &&
             rows.some(r => r[0] === "C" && r[2] === "反向") && rows.some(r => r[0] === "B2" && r[2] === "反向"),
             "BLAST: q_inv at its place in A, on the other strand in C and B2 (the inversion) " + JSON.stringify(rows[0]));
          ok(await page.eval(`document.querySelectorAll('#blRes .bl-map .hit').length >= 3`), "BLAST: the hits on the map of the genomes");
          await page.eval(`[...document.querySelectorAll('#blRes .bl-q')].find(b => b.textContent.startsWith('q_tx')).click()`);
          await page.wait(`/个 HSP/.test((document.querySelector('#blRes .bl-tbl .act button') || {}).textContent || '')`, "q_tx loci");
          const tx = await page.eval(`document.querySelector('#blRes .bl-tbl tbody tr').textContent`);
          ok(/^AChr2:10,00\d–15,30\d/.test(tx) && /3 个 HSP/.test(tx), "BLAST: the RNA of 3 exons is one locus of 3 HSPs (" + tx + ")");
          await page.click("#blRes .bl-tbl tbody tr .act button");
          await page.wait(`document.querySelector('#blDet pre')`, "BLAST alignment");
          const aln = await page.eval(`document.querySelector('#blDet pre').textContent.split('\\n')`);
          ok(/^Query +1  [ACGT]{60}  60$/.test(aln[0]) && /^ +\|{60}$/.test(aln[1]) && /^Sbjct +100\d\d  [ACGT]{60}  100\d\d$/.test(aln[2]),
             "BLAST: the alignment of an HSP (Query / Sbjct lines)");
          await page.shot("18_blast", true);
          await page.eval(`[...document.querySelectorAll('#blDet button')].find(b => b.textContent === '在共线性图中查看').click()`);
          await page.wait(`!document.querySelector('#page-synteny').hidden && /所选区域/.test(document.querySelector('#synSel').textContent) &&
            document.querySelector('#synSeq').value === 'Chr2' && document.querySelectorAll('#synSel .reg li').length >= 3`, "BLAST hit in the synteny view", 60000);
          ok(true, "BLAST: a hit shown in the synteny view, with its counterparts");
          await page.eval(`history.back()`);
          await page.wait(`!document.querySelector('#page-blast').hidden && document.querySelector('#blRes .bl-tools button')`, "back to BLAST");
          await page.eval(`[...document.querySelectorAll('#blRes .bl-tools button')].find(b => b.textContent === '送到批量提取').click()`);
          await page.wait(`!document.querySelector('#page-synteny').hidden && document.querySelector('#sbText').value.split('\\n').filter(Boolean).length === 2`,
            "BLAST hits in the batch extraction", 60000);
          ok((await page.eval(`document.querySelector('#sbG').value + ' ' + document.querySelector('#sbName').value`)) === "A e2e_A" &&
             /q_inv/.test(await page.eval(`document.querySelector('#sbText').value`)), "BLAST: the hits in A sent to the batch extraction");
          let y0 = -1;
          for (let i = 0; i < 40; i++) { const y = await page.eval(`window.scrollY`); if (y === y0) break; y0 = y; await sleep(150); }
        }
      }
      // the imported result: genomes without FASTA file
      if (ij) {
        await page.eval(`(() => { const s = document.querySelector('#synJob'); s.value = '${ij.id}'; s.dispatchEvent(new Event('change')); })()`);
        await page.wait(`location.hash === '#synteny/${ij.id}' && document.querySelectorAll('#synSvg .rb').length > 0 && !document.querySelector('#synSel .reg')`, "imported result");
        await page.click("#synBlk .blk");
        await page.wait(`document.querySelectorAll('#synSel .reg li').length >= 3`, "imported: counterparts");
        ok(await page.eval(`document.querySelector('#synGo').disabled && /没有 FASTA 文件/.test(document.querySelector('#synActs').textContent)`),
           "imported without FASTA: extraction waits for the FASTA files");
        await page.eval(`[...document.querySelectorAll('#synSel .reg li')].find(li => /^A/.test(li.textContent)).querySelector('.tail button').click()`);
        await pick(page, GDIR, ["A.fa"]);
        await page.eval(`[...document.querySelectorAll('#synSel .reg li')].find(li => /^B/.test(li.textContent)).querySelector('input').click()`);
        ok(await page.eval(`!document.querySelector('#synGo').disabled`), "FASTA file of A chosen, B left out: extraction possible");
        await page.click("#synGo");
        await page.wait(`document.querySelector('#synOut')`, "imported: sequences extracted");
        ok(/已提取 2 条序列/.test(await page.eval(`document.querySelector('#synOut').textContent`)), "imported: 2 sequences extracted");
        await page.shot("16_synteny_import", true);
      }
    }

    // ---- a dropped FASTA file: copied into the results folder, then used
    await page.click('.nav[data-page=pair]');
    await page.wait(`!document.querySelector('#page-pair').hidden`, "pair page");
    const fa = ">dropped\n" + "ACGTTGCA".repeat(500) + "\n";
    await page.eval(`(() => { const dt = new DataTransfer(); dt.items.add(new File([${JSON.stringify(fa)}], 'dropped.fa'));
      const el = document.querySelector('#slot-qry');
      el.dispatchEvent(new DragEvent('dragenter', {dataTransfer: dt, bubbles: true}));
      el.dispatchEvent(new DragEvent('drop', {dataTransfer: dt, bubbles: true, cancelable: true})); })()`);
    await page.wait(`document.querySelector('#slot-qry .slot-file').textContent === 'dropped.fa' && /1 条序列/.test(document.querySelector('#slot-qry .slot-meta').textContent)`, "dropped file imported and inspected");
    ok(true, "dropped file imported");
    await page.eval(`document.querySelectorAll('#toasts .toast').forEach(t => t.remove())`);
    await page.eval(`(() => { const dt = new DataTransfer(); dt.items.add(new File([${JSON.stringify(fa)}], 'dropped.fa'));
      document.querySelector('#slot-qry').dispatchEvent(new DragEvent('drop', {dataTransfer: dt, bubbles: true, cancelable: true})); })()`);
    await page.wait(`[...document.querySelectorAll('.toast .m')].some(e => e.textContent.includes('已导入 dropped.fa'))`, "second drop imported");
    ok((await page.eval(`document.querySelector('#slot-qry .slot-file').textContent`)) === "dropped.fa", "same file dropped again: the copy is re-used (no dropped_2.fa)");

    // ---- environment, settings
    await page.click('.nav[data-page=env]');
    await page.wait(`!document.querySelector('#page-env').hidden && document.querySelector('#envKv').children.length > 6`, "environment page");
    await page.eval(`document.querySelector('#envPath').value = '/opt/none/bin'`);
    await page.click('#envPathSave');
    await page.wait(`[...document.querySelectorAll('.toast .m')].some(e => e.textContent.includes('已保存'))`, "settings saved");
    ok(true, "settings saved");
    await page.shot("10_env", true);
    await page.eval(`document.querySelector('#envPath').value = ''`);
    await page.click('#envPathSave');

    // ---- dark and narrow layouts
    await page.s("Emulation.setEmulatedMedia", { features: [{ name: "prefers-color-scheme", value: "dark" }] });
    await page.click('.nav[data-page=pair]');
    await sleep(400);
    await page.shot("11_pair_dark");
    await page.click('.nav[data-page=synteny]');
    await page.wait(`!document.querySelector('#page-synteny').hidden && document.querySelectorAll('#synSvg .rb').length > 0`, "synteny page (dark)");
    await sleep(300);
    await page.shot("11b_synteny_dark", true);
    await page.click('.nav[data-page=pair]');
    await page.s("Emulation.setEmulatedMedia", { features: [{ name: "prefers-color-scheme", value: "light" }] });
    await page.s("Emulation.setDeviceMetricsOverride", { width: 390, height: 844, deviceScaleFactor: 2, mobile: true });
    await sleep(400);
    await page.shot("12_pair_narrow");
    ok(await page.eval(`document.documentElement.scrollWidth <= 392`), "narrow layout without horizontal scrolling");
    await page.click('.nav[data-page=synteny]');
    await sleep(500);
    await page.shot("12b_synteny_narrow", true);
    ok(await page.eval(`document.documentElement.scrollWidth <= 392`), "synteny regions, narrow layout without horizontal scrolling");
    await page.s("Emulation.setDeviceMetricsOverride", { width: 1400, height: 1000, deviceScaleFactor: 1, mobile: false });

    ok(errors.length === 0, "interface without page errors " + JSON.stringify(errors));
  } catch (e) {
    console.log("FAIL " + e.message);
    failures++;
    if (page) { try { await page.shot("failure"); console.log("page errors: " + JSON.stringify(errors)); } catch (e2) {} }
  } finally {
    proc.kill();
    await sleep(300);
    fs.rmSync(dir, { recursive: true, force: true });
  }
})().then(() => {
  console.log(failures ? failures + " failure(s)" : "all GUI checks passed");
  process.exit(failures ? 1 : 0);
});
