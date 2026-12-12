#!/usr/bin/env node
// The interface on a server (mumsyn-gui --server) and its viewer (查看结果): files that stay on the server.
//
//   node server_view_e2e.js BUILD_DIR GENOME_DIR WORK_DIR [CHROME]
//
// GENOME_DIR: A.fa, B.fa, C.fa (gen_synteny_genomes.py multi). Without CHROME (or "-") only the start, the
// answers of the server and the background start are checked; with it the viewer in headless Chrome, reached
// as through an ssh tunnel (http://localhost:PORT): files of the server listed and opened, the sequences of its
// FASTA files read by the server, batch extraction, a job of the interface opened in the viewer.
"use strict";
const fs = require("fs"), path = require("path"), zlib = require("zlib"), cp = require("child_process"), http = require("http");
const [B, G, W] = process.argv.slice(2, 5).map(p => path.resolve(p));
const CHROME = process.argv[5] && process.argv[5] !== "-" ? process.argv[5] : null;
const SRC = path.resolve(__dirname, "..", "scripts");
const MXV = require(path.join(SRC, "viewer_core.js"));
const GUI = path.join(B, "mumsyn-gui");
const D = path.join(W, "data"), ST = path.join(W, "state"), ST2 = path.join(W, "state_bg"), WORK = path.join(W, "work");
const DL = path.join(W, "downloads"), SHOTS = path.join(W, "shots");
for (const d of [D, path.join(D, "faidx"), DL, SHOTS, WORK]) fs.mkdirSync(d, { recursive: true });
for (const f of fs.readdirSync(DL)) fs.unlinkSync(path.join(DL, f));
for (const d of [ST, ST2, WORK]) fs.rmSync(d, { recursive: true, force: true });
fs.mkdirSync(WORK, { recursive: true });
const TOK = "srvTok_" + process.pid, sleep = ms => new Promise(r => setTimeout(r, ms));
let fails = 0;
function check(c, what) { console.log((c ? "ok   " : "FAIL ") + what); if (!c) fails++; }
function run(cmd, args, opts) { const r = cp.spawnSync(cmd, args, Object.assign({ cwd: D, encoding: "utf8", maxBuffer: 1 << 28 }, opts)); if (r.status) throw new Error(cmd + " " + args.join(" ") + ": " + r.stderr + r.stdout); return r; }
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
function faidx(file) {         // samtools faidx: name, length, offset, bases and bytes per line
  const t = fs.readFileSync(file).toString("latin1"), rows = [];
  let p = 0;
  while (p < t.length) {
    const e = t.indexOf("\n", p), name = t.slice(p + 1, e).trim().split(/\s+/)[0];
    let q = e + 1, len = 0, lb = 0, lw = 0;
    const off = q;
    while (q < t.length && t[q] !== ">") {
      const k = t.indexOf("\n", q), n = (k < 0 ? t.length : k) - q;
      if (!lb) { lb = n; lw = n + 1; }
      len += n; q = k < 0 ? t.length : k + 1;
    }
    rows.push([name, len, off, lb, lw].join("\t"));
    p = q;
  }
  return rows.join("\n") + "\n";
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
// a request as the browser on the other end of an ssh tunnel makes it (Host: localhost:PORT)
function get(port, p, headers, method, body) {
  return new Promise((res, rej) => {
    const r = http.request({ host: "127.0.0.1", port, path: p, method: method || "GET",
                             headers: Object.assign({ Host: "localhost:" + port }, body ? { "Content-Length": Buffer.byteLength(body) } : {}, headers || {}) }, resp => {
      const chunks = [];
      resp.on("data", c => chunks.push(c));
      resp.on("end", () => res({ status: resp.statusCode, headers: resp.headers, body: Buffer.concat(chunks) }));
    });
    r.on("error", rej);
    if (body) r.write(body);
    r.end();
  });
}
const tok = { "X-Token": TOK };
function startGui(args, env) {
  const p = cp.spawn(GUI, args, { cwd: D, env: Object.assign({}, process.env, env || {}), stdio: ["ignore", "pipe", "pipe"] });
  const o = { p, text: "" };
  p.stdout.on("data", d => { o.text += d; }); p.stderr.on("data", d => { o.text += d; });
  return o;
}
async function until(fn, what, ms = 60000) {
  const t0 = Date.now();
  for (;;) {
    let v = null;
    try { v = await fn(); } catch (e) { v = null; }
    if (v) return v;
    if (Date.now() - t0 > ms) throw new Error("timeout: " + what);
    await sleep(200);
  }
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
  // ---------------------------------------------------------------- files on the "server"
  for (const f of ["A.fa", "C.fa"]) fs.copyFileSync(path.join(G, f), path.join(D, f));
  fs.writeFileSync(path.join(D, "B.fa.gz"), zlib.gzipSync(fs.readFileSync(path.join(G, "B.fa"))));
  fs.copyFileSync(path.join(G, "C.fa"), path.join(D, "faidx", "C.fa"));
  fs.writeFileSync(path.join(D, "faidx", "C.fa.fai"), faidx(path.join(D, "faidx", "C.fa")));
  const nucmer = path.join(B, "nucmer");
  if (!fs.existsSync(path.join(D, "A_vs_C.delta"))) run(nucmer, ["-t", "2", "-p", "A_vs_C", "A.fa", "C.fa"]);
  if (!fs.existsSync(path.join(D, "A_vs_C.sam.gz"))) {
    run(nucmer, ["-t", "2", "--sam-long", "A_vs_C.sam", "A.fa", "C.fa"]);
    fs.writeFileSync(path.join(D, "A_vs_C.sam.gz"), bgzf(fs.readFileSync(path.join(D, "A_vs_C.sam")), 30000));
    fs.unlinkSync(path.join(D, "A_vs_C.sam"));
  }
  fs.writeFileSync(path.join(D, "report.html"), "<!DOCTYPE html><title>report</title><p>GenoAstra report</p>");
  // a large PAF in plain text: read in pieces, compressed on the way
  const GA = fasta(path.join(D, "A.fa")), GC = fasta(path.join(D, "C.fa")), GEN = { A: GA, C: GC };
  const big = path.join(D, "big_A_vs_C.paf");
  if (!fs.existsSync(big)) {
    const an = Array.from(GA.keys()), cn = Array.from(GC.keys()), lines = [];
    let x = 12345;
    const rnd = () => { x = (x * 1103515245 + 12345) % 2147483648; return x / 2147483648; };
    for (let i = 0; i < 250000; i++) {
      const q = cn[i % cn.length], t = an[(i * 7) % an.length], ql = GC.get(q).length, tl = GA.get(t).length, L = 200 + Math.floor(rnd() * 3000);
      const qs = Math.floor(rnd() * (ql - L)), ts = Math.floor(rnd() * (tl - L)), m = Math.floor(L * (0.8 + rnd() * 0.2));
      lines.push([q, ql, qs, qs + L, rnd() < 0.5 ? "+" : "-", t, tl, ts, ts + L, m, L, 60, "tp:A:P", "NM:i:" + (L - m)].join("\t"));
    }
    fs.writeFileSync(big, lines.join("\n") + "\n");
  }
  const coreDelta = await MXV.readAlignments(new Blob([fs.readFileSync(path.join(D, "A_vs_C.delta"))]));

  // ---------------------------------------------------------------- start: the ssh command and the addresses
  const port0 = 21000 + (process.pid % 3000) * 2;
  const srv = startGui(["--server", "--port", String(port0), "--token", TOK, "--state-dir", ST, "--workdir", WORK, "A_vs_C.delta"],
                       { SSH_CONNECTION: "203.0.113.9 50022 192.0.2.7 22", USER: "tester" });
  let port = null;
  try {
    await until(() => /端口 (\d+)/.test(srv.text) && /查看结果：/.test(srv.text), "start of the interface", 120000);
    port = +/端口 (\d+)/.exec(srv.text)[1];
    const vurl = "http://localhost:" + port + "/viewer?token=" + TOK + "&open=" + path.join(D, "A_vs_C.delta");
    check(srv.text.includes("ssh -N -L " + port + ":127.0.0.1:" + port + " tester@192.0.2.7") &&
          srv.text.includes("http://localhost:" + port + "/?token=" + TOK) && srv.text.includes("查看结果：" + vurl),
          "mumsyn-gui --server: the ssh command to the address of this ssh session, the addresses with the access token, the file given opened in the viewer");

    // ---------------------------------------------------------------- the answers of the server
    const no = await get(port, "/api/stat?path=" + encodeURIComponent(path.join(D, "A.fa")));
    const evil = await get(port, "/api/stat?path=" + encodeURIComponent(path.join(D, "A.fa")), Object.assign({ Host: "evil.example:" + port }, tok));
    const other = await get(port, "/api/stat?path=" + encodeURIComponent(path.join(D, "A.fa")), Object.assign({ Host: "localhost:9999" }, tok));
    const vnone = await get(port, "/viewer");
    check(no.status === 403 && evil.status === 403 && vnone.status === 403 && other.status === 200,
          "access: none without the access token, none from another host name (DNS rebinding); another local port of an ssh tunnel is fine");
    const vp = await get(port, "/viewer?token=" + TOK);
    const vh = vp.body.toString();
    check(vp.status === 200 && /mxg_token=/.test(vp.headers["set-cookie"] || "") && /window\.MX_SERVER = \{/.test(vh) &&
          JSON.parse(/window\.MX_SERVER = (\{.*?\});<\/script>/.exec(vh)[1]).start === D,
          "the viewer page: the cookie of the token, the server described to the page (the folder where the interface started)");
    const bigData = fs.readFileSync(big), off = 1234567, len = 8 << 20;
    const rg = await get(port, "/api/raw?path=" + encodeURIComponent(big) + "&off=" + off + "&len=" + len, Object.assign({ "Accept-Encoding": "gzip" }, tok));
    const plain = rg.headers["content-encoding"] === "gzip" ? zlib.gunzipSync(rg.body) : rg.body;
    check(rg.status === 200 && rg.headers["content-encoding"] === "gzip" && plain.equals(bigData.subarray(off, off + len)) &&
          +rg.headers["x-file-size"] === bigData.length,
          "a piece of a text file: the bytes asked for, gzip-compressed on the way (" + (len / 1e6).toFixed(1) + " MB as " + (rg.body.length / 1e6).toFixed(1) + " MB)");
    const gzf = path.join(D, "A_vs_C.sam.gz"), gzd = fs.readFileSync(gzf);
    const rg2 = await get(port, "/api/raw?path=" + encodeURIComponent(gzf) + "&off=100&len=50000", Object.assign({ "Accept-Encoding": "gzip" }, tok));
    check(rg2.status === 200 && !rg2.headers["content-encoding"] && rg2.body.equals(gzd.subarray(100, 50100)), "a piece of a compressed file: sent as it is");
    const vw = await get(port, "/api/raw?view=1&path=" + encodeURIComponent(path.join(D, "report.html")), tok);
    const dl = await get(port, "/api/raw?dl=1&path=" + encodeURIComponent(path.join(D, "A.fa")), tok);
    check(/^text\/html/.test(vw.headers["content-type"]) && /sandbox/.test(vw.headers["content-security-policy"] || "") &&
          /attachment; filename\*=UTF-8''A\.fa/.test(dl.headers["content-disposition"] || "") && dl.body.length === fs.statSync(path.join(D, "A.fa")).size,
          "a page of the results to look at (in a sandbox: no access to the interface), a file to download");
    // FASTA files: the index of samtools faidx, a plain file (indexed once), a gzip file (decompressed once)
    const cache = () => fs.existsSync(path.join(ST, "fai")) ? fs.readdirSync(path.join(ST, "fai")).length : 0;
    const fx = JSON.parse((await get(port, "/api/fasta?path=" + encodeURIComponent(path.join(D, "faidx", "C.fa")), tok)).body);
    const nfx = cache();
    const fp = JSON.parse((await get(port, "/api/fasta?path=" + encodeURIComponent(path.join(D, "C.fa")), tok)).body);
    const fg = JSON.parse((await get(port, "/api/fasta?path=" + encodeURIComponent(path.join(D, "B.fa.gz")), tok)).body);
    const GB = fasta(path.join(G, "B.fa"));
    const lensOk = (r, m) => r.names && JSON.stringify(r.names) === JSON.stringify(Array.from(m.keys())) && r.lens.every((l, k) => l === m.get(r.names[k]).length);
    check(lensOk(fx, GC) && lensOk(fp, GC) && lensOk(fg, GB) && nfx === 0 && cache() >= 3,
          "FASTA files: sequences and lengths from the .fai of samtools faidx (nothing read or written), from a plain file and from a gzip file (indexed once)");
    let sok = 0, sbad = [];
    for (const [file, m] of [[path.join(D, "faidx", "C.fa"), GC], [path.join(D, "C.fa"), GC], [path.join(D, "B.fa.gz"), GB]]) {
      for (const [name, seq] of m) {
        for (const [s, e] of [[1, 1], [1, 61], [59, 122], [seq.length - 70, seq.length], [Math.floor(seq.length / 2), Math.floor(seq.length / 2) + 1500000]]) {
          const r = await get(port, "/api/seq?path=" + encodeURIComponent(file) + "&name=" + encodeURIComponent(name) + "&start=" + s + "&end=" + e, tok);
          if (r.status === 200 && r.body.toString() === seq.slice(s - 1, Math.min(e, seq.length))) sok++;
          else sbad.push(path.basename(file) + " " + name + ":" + s + "-" + e);
        }
      }
    }
    const bad = await get(port, "/api/seq?path=" + encodeURIComponent(path.join(D, "C.fa")) + "&name=nope&start=1&end=10", tok);
    check(!sbad.length && /nope/.test(JSON.parse(bad.body).error), "sequences read by the server: " + sok + " ranges equal to the FASTA files " +
          "(starts, line ends, ends of sequences, past the end); a sequence not in the file: its name in the error" + (sbad.length ? " — " + sbad.slice(0, 4).join(", ") : ""));
    const mode = f => (fs.statSync(f).mode & 0o777).toString(8);
    check(mode(ST) === "700" && mode(path.join(ST, "server.json")) === "600" && !fs.readFileSync(path.join(ST, "launch.log"), "utf8").includes(TOK),
          "state folder for this user only (700; server.json 600), the access token not in the log of the starts");

    // ---------------------------------------------------------------- the viewer in Chrome, through the "tunnel"
    if (CHROME) {
      const { startChrome, openPage } = require("./gui_e2e_test.js");
      const { proc, cdp } = await startChrome(CHROME);
      const errors = [];
      try {
        await cdp.send("Browser.setDownloadBehavior", { behavior: "allow", downloadPath: DL, eventsEnabled: true });
        const base = "http://localhost:" + port;
        const page = await openPage(cdp, base + "/viewer?token=" + TOK + "&open=" + encodeURIComponent(path.join(D, "A_vs_C.delta")) +
                                    "&open=" + encodeURIComponent(path.join(D, "A.fa")) + "&open=" + encodeURIComponent(path.join(D, "faidx", "C.fa")), errors, SHOTS);
        await page.s("Emulation.setDeviceMetricsOverride", { width: 1400, height: 1500, deviceScaleFactor: 1, mobile: false });
        await page.wait("window.MXApp && MXApp.pairs.length === 1 && MXApp.genomes().get('A') && MXApp.genomes().get('A').fasta && MXApp.genomes().get('C').fasta", "files of the address", 60000);
        const st = await page.eval(`(() => { const g = MXApp.genomes(); return [location.search.includes('token'), document.querySelector('#privacy').textContent,
          MXApp.pairs[0].set.store.n, g.get('A').fasta.remote, g.get('C').fasta.remote, MXApp.srvDir() && MXApp.srvDir().path,
          document.querySelectorAll('#srvlist tr').length, !document.querySelector('#srv').classList.contains('hidden')]; })()`);
        check(st[0] === false && /^服务器 \S/.test(st[1]) && /GenoAstra 主界面/.test(st[1]) && st[2] === coreDelta.store.n && st[3] === path.join(D, "A.fa") &&
              st[4] === path.join(D, "faidx", "C.fa") && st[5] === D && st[6] >= 8 && st[7],
              "viewer of the server: the files of the address opened (" + st[2] + " alignments; FASTA files of A and C read by the server), the token taken out of the address, the folder listed");
        await page.shot("s01_files", true);
        // sequences of the genomes read through the server
        const pieces = [["A", Array.from(GA.keys())[0], 1, 130], ["C", Array.from(GC.keys())[1], 61, 4000], ["C", Array.from(GC.keys())[2], 5, 300000]];
        const got = await page.eval(`Promise.all(${JSON.stringify(pieces)}.map(p => MXApp.seq(p[0], p[1], p[2], p[3])))`);
        check(got.every((s, k) => s === GEN[pieces[k][0]].get(pieces[k][1]).slice(pieces[k][2] - 1, pieces[k][3])),
              "sequences of the genomes for the dot plot and the extraction: read by the server, equal to the FASTA files");
        // the dot plot
        await page.eval("document.querySelector('.pair .btn.primary').click()");
        await page.wait("DotPlotPage.state() && DotPlotPage.state().nA > 0 && /A\\.fa、C\\.fa/.test(document.querySelector('#seqs').textContent)", "dot plot", 30000);
        check(true, "dot plot of the alignment file of the server, sequences of both genomes available");
        await page.shot("s02_dot");
        // batch extraction from genome C: loci as the core of the viewer finds them, bases as in the FASTA files
        await page.click("#dotback");
        await page.click("#apphead nav button[data-view=extract]");
        await page.eval("document.querySelector('#xg').value = 'C'; document.querySelector('#xg').dispatchEvent(new Event('change'))");
        const cs = Array.from(GC.keys()), L0 = GC.get(cs[0]).length;
        const regText = cs[0] + ":" + Math.round(L0 * 0.2) + "-" + Math.round(L0 * 0.2 + 8000) + " r1\n" + cs[1] + ":2000-9000 r2\n";
        await page.eval(`document.querySelector('#xregions').value = ${JSON.stringify(regText)}; document.querySelector('#xmode').value = 'all';
                         document.querySelector('#xregions').dispatchEvent(new Event('input'))`);
        await page.click("#xrun");
        await page.wait("document.querySelector('#xresult table')", "counterparts", 30000);
        let before = new Set(fs.readdirSync(DL));
        await page.eval("[...document.querySelectorAll('#xresult .acts button')].find(b => b.textContent === '下载 FASTA').click()");
        const xr = records(fs.readFileSync(await newDownload(before, ".fa", 60000), "utf8"));
        const regs = MXV.parseRegionText(regText, new Map(Array.from(GC).map(([k, v]) => [k, v.length]))).regions;
        const nl = regs.reduce((a, rg) => a + MXV.counterparts(coreDelta, "q", rg.seq, rg.start, rg.end, { gap: 20000 }).filter(l => l.fraction >= 0.1 - 1e-12).length, 0);
        let xok = xr.length === 2 + nl && nl >= 2;
        xr.forEach(r => {
          const m = /^([^|]+)\|(\w+)\|(\S+):(\d+)-(\d+)\(([+-])\)/.exec(r.head);
          let want = m && GEN[m[2]].get(m[3]).slice(+m[4] - 1, +m[5]);
          if (m && m[6] === "-") want = rc(want);
          if (!m || r.seq !== want) xok = false;
        });
        check(xok, "batch extraction with the genomes on the server: " + xr.length + " sequences (2 regions, " + nl + " counterparts) equal to the FASTA files");
        // the file list of the server: a file selected and opened, a file opened with a double click
        await page.click("#apphead nav button[data-view=files]");
        await page.eval(`(() => { const r = document.querySelector('#srvlist tr[data-path="${path.join(D, "A_vs_C.sam.gz")}"]'); r.querySelector('input').click(); })()`);
        const selTxt = await page.eval("document.querySelector('#srvsel').textContent");
        await page.click("#srvopen");
        await page.wait("MXApp.pairs.length === 2", "selected file opened", 60000);
        const t0 = Date.now();
        await page.eval(`(() => { const r = document.querySelector('#srvlist tr[data-path="${big}"]'); r.dispatchEvent(new MouseEvent('dblclick', { bubbles: true })); })()`);
        await page.wait("MXApp.pairs.length === 3", "large PAF", 300000);
        const tbig = (Date.now() - t0) / 1000, nbig = await page.eval("MXApp.pairs[2].set.store.n");
        check(selTxt === "已选 1 个文件" && (await page.eval("MXApp.pairs[1].set.format")) === "sam" && nbig === 250000,
              "files of the server opened from its list: a bgzip SAM file (selected), a PAF file of " + (bigData.length / 1e6).toFixed(0) + " MB (double click; 250,000 alignments in " + tbig.toFixed(1) + " s)");
        // a FASTA file for a genome, from the server
        await page.eval(`(() => { for (let k = MXApp.fastas.length - 1; k >= 0; k--) if (MXApp.fastas[k].genome === 'C') MXApp.fastas.splice(k, 1);
          MXApp.pairs.splice(1, 2); MXApp.show('files'); document.querySelectorAll('.pair .names input')[0].dispatchEvent(new Event('change')); })()`);
        await page.wait("[...document.querySelectorAll('#genomes tr')].some(tr => /加载 FASTA/.test(tr.textContent))", "genome C without FASTA");
        await page.eval("[...document.querySelectorAll('#genomes tr')].find(tr => /加载 FASTA/.test(tr.textContent)).querySelector('button').click()");
        const forTxt = await page.eval("document.querySelector('#srvfor').classList.contains('hidden') ? '' : document.querySelector('#srvfor').textContent");
        await page.eval(`(() => { const r = document.querySelector('#srvlist tr[data-path="${path.join(D, "C.fa")}"]'); r.querySelector('input').click(); })()`);
        await page.click("#srvopen");
        await page.wait(`MXApp.genomes().get('C').fasta && MXApp.genomes().get('C').fasta.remote === ${JSON.stringify(path.join(D, "C.fa"))}`, "FASTA of C from the server", 30000);
        check(/为基因组 C 选择 FASTA 文件/.test(forTxt), "a genome without its FASTA file: one chosen in the list of the server");
        // a page of the results: looked at in a sandbox
        const view = await page.eval(`(() => { const a = [...document.querySelectorAll('#srvlist tr')].find(r => /report\\.html/.test(r.textContent)).querySelector('a[target=_blank]');
          return fetch(a.href).then(r => [r.status, r.headers.get('content-security-policy') || '']); })()`);
        check(view[0] === 200 && /sandbox/.test(view[1]), "results to look at from the list (查看): pages in a sandbox");
        await page.shot("s03_list", true);

        // ---------------------------------------------------------------- the interface: 查看结果, a job opened in the viewer
        const gui = await openPage(cdp, base + "/?token=" + TOK, errors, SHOTS);
        await gui.wait("document.querySelector('#navViewer')", "interface");
        const nav = await gui.eval("(() => { const a = document.querySelector('#navViewer'); const h0 = location.hash; a.addEventListener('click', e => e.preventDefault(), { once: true }); a.click(); return [a.getAttribute('href'), a.target, location.hash === h0]; })()");
        check(nav[0] === "/viewer" && nav[1] === "mx-viewer" && nav[2], "interface: 查看结果 opens the viewer in a tab of its own (the page of the interface stays)");
        const job = JSON.parse((await get(port, "/api/run", Object.assign({ "Content-Type": "application/json" }, tok), "POST",
          JSON.stringify({ kind: "pair", ref: path.join(D, "A.fa"), qry: path.join(D, "C.fa"), aligner: "mummer", threads: 2, filter: true, name: "srvpair" }))).body);
        const jid = job.id;
        if (!jid) throw new Error("job not started: " + JSON.stringify(job));
        const jd = await until(async () => { const j = JSON.parse((await get(port, "/api/jobs/" + jid, tok)).body); return /done|failed|cancelled/.test(j.status) ? j : null; }, "job", 300000);
        check(jd.status === "done" && jd.viewer.length === 3 && /srvpair\.filter\.delta$/.test(jd.viewer[0]) && jd.viewer[1] === path.join(D, "A.fa"),
              "a job of the interface: its alignment file (one-to-one filtered) and its genomes, for the viewer");
        await gui.eval(`location.hash = 'jobs/${jid}'`);
        const href = await gui.wait("(() => { const a = document.querySelector('#jdResults .viewer-open a'); return a && a.href; })()", "在查看器中打开", 30000);
        const v2 = await openPage(cdp, href, errors, SHOTS);
        await v2.wait("window.MXApp && MXApp.pairs.length === 1 && MXApp.genomes().get('A') && MXApp.genomes().get('A').fasta && MXApp.genomes().get('C') && MXApp.genomes().get('C').fasta", "job in the viewer", 60000);
        check(/srvpair\.filter\.delta/.test(await v2.eval("MXApp.pairs[0].file.name")), "在查看器中打开 (job page): the alignments of the job and its genomes in the viewer");
        await gui.shot("s04_job");
        check(errors.length === 0, "no error on the pages" + (errors.length ? ": " + errors.slice(0, 3).join(" | ") : ""));
      } catch (e) {
        check(false, "browser part stopped: " + (e.stack || e) + (errors.length ? " (page errors: " + errors.slice(0, 3).join(" | ") + ")" : ""));
      } finally {
        proc.kill();
      }
    }
  } catch (e) {
    check(false, "stopped: " + (e.stack || e) + "\n" + srv.text.slice(-2000));
  } finally {
    srv.p.kill("SIGTERM");
  }

  // ---------------------------------------------------------------- in the background (after logging out), stopped
  try {
    const port2 = port0 + 1, env = { SSH_CONNECTION: "203.0.113.9 50022 192.0.2.7 22", USER: "tester" };
    const bg = run(GUI, ["--server", "--background", "--port", String(port2), "--state-dir", ST2, "--workdir", WORK], { env: Object.assign({}, process.env, env), timeout: 180000 });
    const info = JSON.parse(fs.readFileSync(path.join(ST2, "server.json"), "utf8"));
    const p2 = +/:(\d+)\//.exec(info.url)[1], t2 = /token=([\w-]+)/.exec(info.url)[1];
    const alive = (await get(p2, "/api/info", { "X-Token": t2 })).status === 200;
    let sid = null;
    try { sid = fs.readFileSync("/proc/" + info.pid + "/stat", "utf8").split(") ")[1].split(" ")[3]; } catch (e) { /* no /proc */ }
    check(bg.status === 0 && /在后台运行/.test(bg.stdout) && bg.stdout.includes("ssh -N -L " + p2 + ":127.0.0.1:" + p2 + " tester@192.0.2.7") && alive &&
          (sid === null || +sid === info.pid) && (fs.statSync(path.join(ST2, "server.log")).mode & 0o777) === 0o600,
          "mumsyn-gui --server --background: returns, the interface answers in a session of its own (it goes on after logging out), its log for this user only");
    const again = run(GUI, ["--server", "--state-dir", ST2], { env: Object.assign({}, process.env, env), timeout: 60000 });
    check(/已经在运行/.test(again.stdout) && again.stdout.includes("ssh -N -L " + p2 + ":127.0.0.1:" + p2) && again.stdout.includes("token=" + t2),
          "mumsyn-gui --server again: the running interface and how to reach it");
    const stop = run(GUI, ["--stop", "--state-dir", ST2], { timeout: 60000 });
    await sleep(300);
    check(/已停止/.test(stop.stdout) && !fs.existsSync("/proc/" + info.pid) && !fs.existsSync(path.join(ST2, "server.json")) &&
          /没有正在运行/.test(run(GUI, ["--stop", "--state-dir", ST2]).stdout), "mumsyn-gui --stop: the interface ends (a second --stop: nothing running)");
    const lan = startGui(["--server", "--host", "0.0.0.0", "--port", String(port2), "--token", TOK, "--state-dir", ST2, "--workdir", WORK]);
    await until(() => /不加密/.test(lan.text), "start on 0.0.0.0", 60000);
    lan.p.kill("SIGTERM");
    check(/在同一网络中的电脑上用浏览器打开/.test(lan.text) && new RegExp("http://[0-9.]+:" + port2 + "/\\?token=" + TOK).test(lan.text),
          "mumsyn-gui --server --host 0.0.0.0: the addresses of the server in its networks, and a warning (no encryption)");
  } catch (e) {
    check(false, "background start stopped: " + (e.stack || e));
  }
  console.log(fails ? fails + " checks failed" : "all server checks passed");
  process.exit(fails ? 1 : 0);
})();
