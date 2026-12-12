// Test of the core of the GenoAstra viewer (scripts/viewer_core.js, and the file reading of dotplot_view.js) in Node.
//
//   node viewer_core_test.js BUILD_DIR GENOME_DIR WORK_DIR        (GENOME_DIR: A.fa B.fa C.fa of gen_synteny_genomes.py)
//
//  - gzip in JavaScript against zlib: levels, strategies, stored / fixed / dynamic blocks, several members, bgzip
//    blocks, an empty member, padding; truncated and foreign data refused;
//  - the same alignments in every format (nucmer -p: delta; nucmer --sam-long: SAM; nucmer --aligner minimap2
//    --paf: PAF with cg:Z; BAM written here from the SAM, gzip and bgzip, one CIGAR in the CG tag; BLAST tabular
//    written here from the delta; gzip and bgzip copies): read by the viewer, coordinates, strands and indels equal
//    to the delta file (SAM, BAM), to the minimap2 delta (PAF);
//  - the data of the dot plot page equal to the page mumsyn dotplot writes for the same file (alignments, axes,
//    names, identity range), with sorting, auto layout, regions, at most N sequences;
//  - more alignments than a page holds: the same ones chosen as mumsyn dotplot (by region and orientation), every
//    cell of the grid kept; the alignments of a zoomed view (binned index) equal to a scan of all of them;
//    alignments without base-level path marked (drawn dashed);
//  - positions mapped through the alignments equal to mumsyn.py (DeltaAln.ref_to_qry, qry_to_ref);
//  - counterparts of regions; regions as text (specs, BED, GFF); ZIP files read back by Python.
"use strict";
const fs = require("fs"), path = require("path"), zlib = require("zlib"), cp = require("child_process");
const [B, G, W] = process.argv.slice(2).map(p => path.resolve(p));
const SRC = path.resolve(__dirname, "..", "scripts");
const DP = require(path.join(SRC, "dotplot_view.js"));
const MXV = require(path.join(SRC, "viewer_core.js"));
fs.mkdirSync(W, { recursive: true });
let fails = 0;
function check(c, what) { console.log((c ? "ok   " : "FAIL ") + what); if (!c) fails++; }
function P(f) { return path.join(W, f); }
function run(cmd, args) { return cp.spawnSync(cmd, args, { cwd: W, encoding: "utf8", maxBuffer: 1 << 28 }); }
function blobOf(f) { return new Blob([fs.readFileSync(f)]); }
function eqBytes(a, b) { if (a.length !== b.length) return false; for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false; return true; }

function rnd(n, alpha, seed) { let x = seed; const b = Buffer.alloc(n); for (let i = 0; i < n; i++) { x = (x * 1103515245 + 12345) >>> 0; b[i] = alpha.charCodeAt((x >>> 16) % alpha.length); } return b; }
function noise(n, seed) { const b = Buffer.alloc(n); let x = seed; for (let i = 0; i < n; i++) { x ^= x << 13; x ^= x >>> 17; x ^= x << 5; b[i] = x & 255; } return b; }
function gunzipJS(buf, chunk) { const g = new DP.GZ.Gunzip(new Uint8Array(buf), chunk); const parts = []; let p; while ((p = g.next())) parts.push(Buffer.from(p)); return Buffer.concat(parts); }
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

(async () => {
  // ---------------------------------------------------------------- 1. gzip
  const datas = [Buffer.alloc(0), Buffer.from("a"), rnd(1000, "ACGT", 1), rnd(300000, "ACGT", 2), rnd(200000, "ACGTN\n", 3),
                 Buffer.concat([rnd(70000, "A", 4), rnd(70000, "ACGTACGTTTGA", 5)]), noise(150000, 7)];
  let ok = true, n = 0;
  for (const d of datas) for (const o of [{ level: 0 }, { level: 1 }, { level: 9 }, { strategy: zlib.constants.Z_HUFFMAN_ONLY },
                                         { strategy: zlib.constants.Z_FIXED }, { strategy: zlib.constants.Z_RLE }]) {
    for (const chunk of [1 << 16, 1 << 22]) { n++; if (!eqBytes(gunzipJS(zlib.gzipSync(d, o), chunk), d)) ok = false; }
  }
  check(ok, "gzip in JavaScript: " + n + " files equal to zlib (stored, fixed, dynamic blocks, Huffman only, RLE; small output pieces)");
  const m1 = rnd(100000, "ACGT", 8), m2 = rnd(50000, "TTAGGG", 9);
  check(eqBytes(gunzipJS(Buffer.concat([zlib.gzipSync(m1), zlib.gzipSync(Buffer.alloc(0)), zlib.gzipSync(m2, { level: 9 }), Buffer.alloc(16)])),
                Buffer.concat([m1, m2])), "gzip: several members, an empty one, zero padding at the end");
  const bd = rnd(1000000, "ACGTN\n", 10);
  check(eqBytes(gunzipJS(bgzf(bd)), bd) && DP.GZ.bgzfSize(new Uint8Array(bgzf(bd)), 0) > 0, "bgzip blocks (size in the BC field), end block");
  let errs = [];
  for (const [buf, what] of [[zlib.gzipSync(rnd(100000, "ACGT", 11)).subarray(0, 1500), "truncated"], [Buffer.from("hello world"), "not gzip"],
                             [Buffer.concat([zlib.gzipSync(Buffer.from("abc")), Buffer.from("junk")]), "data after the end"]]) {
    try { gunzipJS(buf); errs.push(what + ": no error"); } catch (e) { if (!/gzip/.test(e.message)) errs.push(what + ": " + e.message); }
  }
  check(!errs.length, "gzip: truncated file, foreign data, data after the end refused" + (errs.length ? " — " + errs.join("; ") : ""));

  // ---------------------------------------------------------------- 2. the same alignments in every format
  const A = path.join(G, "A.fa"), C = path.join(G, "C.fa"), nucmer = path.join(B, "nucmer"), mumsyn = path.join(B, "mumsyn");
  if (!fs.existsSync(P("A_vs_C.delta"))) {
    let r = run(nucmer, ["-t", "2", "-p", "A_vs_C", A, C]);
    if (r.status) throw new Error("nucmer: " + r.stderr);
    r = run(nucmer, ["-t", "2", "--sam-long", "A_vs_C.sam", A, C]);
    if (r.status) throw new Error("nucmer --sam-long: " + r.stderr);
    run(nucmer, ["-t", "2", "--aligner", "minimap2", "--paf", "mm_A_vs_C.paf", "-p", "mm_A_vs_C", A, C]);
  }
  // delta: the truth (Python: parse_delta_full gives the indels)
  const py = run("python3", ["-c", `
import importlib.machinery, importlib.util, json, sys
l = importlib.machinery.SourceFileLoader("m", sys.argv[1]); s = importlib.util.spec_from_loader("m", l); M = importlib.util.module_from_spec(s); l.exec_module(M)
out = {}
for f in sys.argv[2:]:
    res = []
    for k, d in enumerate(M.parse_delta_full(f)):
        rp = [d.s1 + (d.e1 - d.s1) * j // 7 for j in range(8)]
        qlo, qhi = min(d.s2, d.e2), max(d.s2, d.e2)
        qp = [qlo + (qhi - qlo) * j // 7 for j in range(8)]
        res.append({"r": d.r, "q": d.q, "s1": d.s1, "e1": d.e1, "s2": d.s2, "e2": d.e2,
                    "r2q": [[x, d.ref_to_qry(x)] for x in rp], "q2r": [[y, d.qry_to_ref(y)] for y in qp]})
    out[f] = res
print(json.dumps(out))`, mumsyn, P("A_vs_C.delta")].concat(fs.existsSync(P("mm_A_vs_C.delta")) ? [P("mm_A_vs_C.delta")] : []));
  if (py.status) throw new Error(py.stderr);
  const truth = JSON.parse(py.stdout);
  const delta = await MXV.readAlignments(blobOf(P("A_vs_C.delta")));
  const T = truth[P("A_vs_C.delta")];
  const heads = fs.readFileSync(P("A_vs_C.delta"), "utf8").split("\n").filter(l => l[0] === ">").map(l => l.slice(1).split(" "));
  check(delta.format === "delta" && delta.store.n === T.length && delta.files.length === 2 && delta.rlens.size === new Set(heads.map(h => h[0])).size &&
        delta.qlens.size === new Set(heads.map(h => h[1])).size,
        "delta: " + delta.store.n + " alignments, FASTA files of the header, " + delta.rlens.size + " + " + delta.qlens.size + " sequences");
  function key(st, i) { const a = st.aln(i); return [a.r, a.q, a.rs, a.re, a.qs, a.qe, a.strand].join(" "); }
  function indels(st, i) { return Array.from(st.ind.subarray(st.io[i], st.io[i] + st.ni[i])).join(","); }
  function sameAlns(s, ref, what) {
    const k1 = [], k2 = [];
    for (let i = 0; i < s.store.n; i++) k1.push(key(s.store, i) + " | " + indels(s.store, i));
    for (let i = 0; i < ref.store.n; i++) k2.push(key(ref.store, i) + " | " + indels(ref.store, i));
    k1.sort(); k2.sort();
    const same = k1.length === k2.length && k1.every((x, i) => x === k2[i]);
    check(same, what + ": " + s.store.n + " alignments, coordinates, strands and indels equal to the delta file" +
          (same ? "" : " (first difference: " + (k1.find((x, i) => x !== k2[i]) || "count " + k1.length + "/" + k2.length) + ")"));
  }
  // mapping through the indels: mumsyn.py DeltaAln
  let mapOk = true, nmap = 0;
  T.forEach((t, i) => {
    t.r2q.forEach(([x, y]) => { nmap++; if (MXV.refToQry(delta.store, i, x) !== y) mapOk = false; });
    t.q2r.forEach(([y, x]) => { nmap++; if (MXV.qryToRef(delta.store, i, y) !== x) mapOk = false; });
  });
  check(mapOk, "positions through the indels: " + nmap + " equal to mumsyn.py DeltaAln (ref_to_qry, qry_to_ref; both strands)");

  const sam = await MXV.readAlignments(blobOf(P("A_vs_C.sam")));
  check(sam.format === "sam", "format of A_vs_C.sam: sam");
  sameAlns(sam, delta, "SAM (nucmer --sam-long)");

  // BAM from the SAM records: one CIGAR in the CG tag (placeholder kSmN), gzip and bgzip
  function bamFromSam(text, cgFirst) {
    const refs = [], recs = [];
    text.split("\n").forEach(l => {
      if (l.startsWith("@SQ")) { const d = {}; l.split("\t").slice(1).forEach(x => { d[x.slice(0, 2)] = x.slice(3); }); refs.push([d.SN, +d.LN]); }
      else if (l && !l.startsWith("@")) recs.push(l.split("\t"));
    });
    const rid = new Map(refs.map((r, i) => [r[0], i])), body = [];
    recs.forEach((t, k) => {
      const qn = Buffer.from(t[0] + "\0"), ops = MXV.parseCigar(t[5]);
      let cig = []; for (let j = 0; j < ops.length; j += 2) cig.push((ops[j] << 4 | ops[j + 1]) >>> 0);
      const seq = t[9] !== "*" ? t[9] : "";
      let tags = Buffer.alloc(0);
      const nm = t.slice(11).find(x => x.startsWith("NM:i:"));
      if (nm) { const b = Buffer.alloc(7); b.write("NMi"); b.writeInt32LE(+nm.slice(5), 3); tags = Buffer.concat([tags, b]); }
      if (cgFirst && k === 0) {
        const b = Buffer.alloc(8 + 4 * cig.length); b.write("CGBI"); b.writeInt32LE(cig.length, 4); cig.forEach((v, j) => b.writeUInt32LE(v, 8 + 4 * j));
        tags = Buffer.concat([tags, b]);
        const rsp = MXV.cigarSpans(ops)[0];
        cig = [(seq.length << 4 | 4) >>> 0, (rsp << 4 | 3) >>> 0];
      }
      const packed = Buffer.alloc((seq.length + 1) >> 1);
      for (let j = 0; j < seq.length; j++) { let v = "=ACMGRSVTWYHKDBN".indexOf(seq[j].toUpperCase()); if (v < 0) v = 15; packed[j >> 1] |= v << (j % 2 ? 0 : 4); }
      const core = Buffer.alloc(32);
      core.writeInt32LE(rid.get(t[2]), 0); core.writeInt32LE(+t[3] - 1, 4); core.writeUInt8(qn.length, 8); core.writeUInt8(+t[4], 9);
      core.writeUInt16LE(0, 10); core.writeUInt16LE(cig.length, 12); core.writeUInt16LE(+t[1], 14); core.writeInt32LE(seq.length, 16);
      core.writeInt32LE(-1, 20); core.writeInt32LE(-1, 24); core.writeInt32LE(0, 28);
      const cb = Buffer.alloc(4 * cig.length); cig.forEach((v, j) => cb.writeUInt32LE(v, 4 * j));
      const rec = Buffer.concat([core, qn, cb, packed, Buffer.alloc(seq.length, 0xff), tags]), lb = Buffer.alloc(4); lb.writeInt32LE(rec.length);
      body.push(lb, rec);
    });
    const hb = [Buffer.from("BAM\x01"), Buffer.alloc(4), Buffer.alloc(4)]; hb[2].writeInt32LE(refs.length);
    refs.forEach(([nm, ln]) => { const a = Buffer.alloc(4); a.writeInt32LE(nm.length + 1); const b = Buffer.alloc(4); b.writeInt32LE(ln); hb.push(a, Buffer.from(nm + "\0"), b); });
    return Buffer.concat(hb.concat(body));
  }
  const samText = fs.readFileSync(P("A_vs_C.sam"), "utf8"), bamRaw = bamFromSam(samText, true);
  fs.writeFileSync(P("A_vs_C.bam"), zlib.gzipSync(bamRaw));
  fs.writeFileSync(P("A_vs_C.bgzf.bam"), bgzf(bamRaw, 4000));
  for (const f of ["A_vs_C.bam", "A_vs_C.bgzf.bam"]) {
    const s = await MXV.readAlignments(blobOf(P(f)));
    check(s.format === "bam", "format of " + f + ": bam");
    sameAlns(s, delta, "BAM (" + (f.includes("bgzf") ? "bgzip" : "gzip") + ", one CIGAR in the CG tag)");
  }
  // gzip, bgzip, several gzip members (the browser's decompressor stops early: read again in JavaScript)
  const st = fs.readFileSync(P("A_vs_C.sam"));
  fs.writeFileSync(P("A_vs_C.sam.gz"), zlib.gzipSync(st));
  fs.writeFileSync(P("A_vs_C.bgzf.sam.gz"), bgzf(st, 5000));
  const cut = Math.floor(st.length / 2);
  fs.writeFileSync(P("A_vs_C.cat.sam.gz"), Buffer.concat([zlib.gzipSync(st.subarray(0, cut)), zlib.gzipSync(st.subarray(cut))]));
  for (const f of ["A_vs_C.sam.gz", "A_vs_C.bgzf.sam.gz", "A_vs_C.cat.sam.gz"]) sameAlns(await MXV.readAlignments(blobOf(P(f))), delta, f);
  fs.writeFileSync(P("A_vs_C.delta.gz"), zlib.gzipSync(fs.readFileSync(P("A_vs_C.delta"))));
  sameAlns(await MXV.readAlignments(blobOf(P("A_vs_C.delta.gz"))), delta, "A_vs_C.delta.gz");

  // BLAST tabular from the delta (subject reversed for the reverse strand): coordinates
  const blines = [];
  for (let i = 0; i < delta.store.n; i++) {
    const a = delta.store.aln(i), idy = a.idy;
    const ss = a.strand === "+" ? a.rs : a.re, se = a.strand === "+" ? a.re : a.rs;
    blines.push([a.q, a.r, idy.toFixed(3), Math.max(a.rlen, a.qlen), 0, 0, a.qs, a.qe, ss, se, "0", "1000"].join("\t"));
  }
  fs.writeFileSync(P("A_vs_C.blast"), "# BLASTN 2.15.0+\n# Fields: query acc.ver, subject acc.ver, % identity\n" + blines.join("\n") + "\n");
  const bl = await MXV.readAlignments(blobOf(P("A_vs_C.blast")));
  const kb = [], kd = [];
  for (let i = 0; i < bl.store.n; i++) kb.push(key(bl.store, i));
  for (let i = 0; i < delta.store.n; i++) kd.push(key(delta.store, i));
  kb.sort(); kd.sort();
  check(bl.format === "blast" && kb.join("\n") === kd.join("\n") && bl.estimated && !bl.baseLevel, "BLAST tabular: coordinates and strands equal to the delta file, coordinates only");

  let paf = null;
  if (fs.existsSync(P("mm_A_vs_C.paf")) && fs.statSync(P("mm_A_vs_C.paf")).size > 0) {
    paf = await MXV.readAlignments(blobOf(P("mm_A_vs_C.paf")));
    const mmd = await MXV.readAlignments(blobOf(P("mm_A_vs_C.delta")));
    check(paf.format === "paf" && paf.baseLevel, "format of mm_A_vs_C.paf: paf, every alignment with its cg:Z");
    sameAlns(paf, mmd, "PAF (minimap2 with cg:Z) against its delta");
    const tm = truth[P("mm_A_vs_C.delta")];
    let ok2 = true;
    tm.forEach((t, i) => t.r2q.forEach(([x, y]) => { if (MXV.refToQry(mmd.store, i, x) !== y) ok2 = false; }));
    check(ok2, "minimap2 alignments: positions through the indels equal to mumsyn.py");
    // without cg:Z: coordinates only
    fs.writeFileSync(P("nocg.paf"), fs.readFileSync(P("mm_A_vs_C.paf"), "utf8").split("\n").map(l => l.split("\t").filter(x => !x.startsWith("cg:Z:")).join("\t")).join("\n"));
    const nc = await MXV.readAlignments(blobOf(P("nocg.paf")));
    check(!nc.baseLevel && nc.notes.length === 1 && nc.store.n === paf.store.n, "PAF without cg:Z: read, coordinates only (a note says so)");
  } else console.log("     (no minimap2 engine: PAF not tested)");

  // a FASTA file, an unknown file, an empty one
  let e1 = null, e2 = null;
  try { await MXV.readAlignments(blobOf(A)); } catch (e) { e1 = e; }
  try { await MXV.readAlignments(new Blob(["hello\nworld\n"])); } catch (e) { e2 = e; }
  check(e1 && e1.fasta && e2 && /无法识别的格式/.test(e2.message), "a FASTA file is told apart; an unknown file is refused with the formats it could be");

  // ---------------------------------------------------------------- 3. the page data against mumsyn dotplot
  function pyData(file, args, maxAlns) {
    const pre = "dp_" + path.basename(file).replace(/\W/g, "_") + "_" + args.join("_").replace(/\W/g, "") + (maxAlns ? "_max" + maxAlns : "");
    // identity of the alignments (mumsyn dotplot reads the FASTA files of a delta file for the identity in windows;
    // the viewer shows one identity per alignment)
    const env = Object.assign({}, process.env, maxAlns ? { MUMSYN_DOT_HTML_MAX_ALNS: String(maxAlns) } : {});
    const r = cp.spawnSync(mumsyn, ["dotplot", file, "-p", pre, "--formats", "svg", "--dot-identity", "alignment"].concat(args),
                           { cwd: W, encoding: "utf8", maxBuffer: 1 << 28, env });
    if (r.status) throw new Error("mumsyn dotplot " + file + ": " + r.stderr);
    const h = fs.readFileSync(P(pre + ".html"), "utf8");
    return JSON.parse(h.match(/<script type="application\/json" id="dotdata">([\s\S]*?)<\/script>/)[1]);
  }
  function compare(J, Pd, what) {
    const diffs = [];
    if (JSON.stringify(J.alns) !== JSON.stringify(Pd.alns)) {
      let k = 0; while (k < J.alns.length && J.alns[k] === Pd.alns[k]) k++;
      diffs.push("alignments (" + J.alns.length / 12 + " / " + Pd.alns.length / 12 + ", first difference at " + k + ": " + J.alns.slice(k - k % 12, k - k % 12 + 12) + " / " + Pd.alns.slice(k - k % 12, k - k % 12 + 12) + ")");
    }
    if (JSON.stringify(J.names) !== JSON.stringify(Pd.names)) diffs.push("names");
    ["x", "y"].forEach(ax => {
      if (J[ax].name !== Pd[ax].name || J[ax].total !== Pd[ax].total) diffs.push(ax + " axis " + J[ax].name + " " + J[ax].total + " / " + Pd[ax].name + " " + Pd[ax].total);
      if (JSON.stringify(J[ax].items) !== JSON.stringify(Pd[ax].items)) diffs.push(ax + " items " + JSON.stringify(J[ax].items.slice(0, 3)) + " / " + JSON.stringify(Pd[ax].items.slice(0, 3)));
    });
    ["lo", "hi", "plo", "phi", "median", "swap", "aspect", "lw", "panel", "mode", "total"].forEach(k => { if (J.meta[k] !== Pd.meta[k]) diffs.push(k + " " + J.meta[k] + " / " + Pd.meta[k]); });
    if (JSON.stringify(J.approx || null) !== JSON.stringify(Pd.approx || null)) diffs.push("approximate alignments " + JSON.stringify(J.approx) + " / " + JSON.stringify(Pd.approx));
    check(!diffs.length, what + ": the data of the page equal to mumsyn dotplot (" + J.alns.length / 12 + " alignments)" + (diffs.length ? " — " + diffs.join("; ") : ""));
  }
  const fn = (f, s) => { const nf = MXV.namesFromFile(f); return { set: s, ref: nf[0] || "reference", qry: nf[1] || "query" }; };
  const dname = MXV.genomeLabel(delta.files[0]), qname = MXV.genomeLabel(delta.files[1]);
  const dpair = { set: delta, ref: dname, qry: qname };
  compare(MXV.dotData(dpair, {}), pyData(P("A_vs_C.delta"), []), "delta");
  compare(MXV.dotData(dpair, { sort: "length" }), pyData(P("A_vs_C.delta"), ["--sort-seqs", "length"]), "delta, sequences by length");
  compare(MXV.dotData(dpair, { sort: "file", layout: "auto" }), pyData(P("A_vs_C.delta"), ["--sort-seqs", "file", "--dot-layout", "auto"]), "delta, auto layout");
  compare(MXV.dotData(dpair, { maxSeqs: 2 }), pyData(P("A_vs_C.delta"), ["--max-seqs", "2"]), "delta, at most 2 sequences");
  const r1 = Array.from(delta.rlens.keys())[0], q1 = Array.from(delta.qlens.keys())[0];
  compare(MXV.dotData(dpair, { xRegion: r1 + ":20k-150k" }), pyData(P("A_vs_C.delta"), ["--ref-region", r1 + ":20k-150k"]), "delta, a region of the horizontal genome (clipped alignments)");
  compare(MXV.dotData(dpair, { xRegion: r1, yRegion: q1 + ":1-90000" }), pyData(P("A_vs_C.delta"), ["--ref-region", r1, "--qry-region", q1 + ":1-90000"]), "delta, regions on both axes");
  compare(MXV.dotData(fn("A_vs_C.sam", sam), {}), pyData(P("A_vs_C.sam"), []), "SAM");
  compare(MXV.dotData(fn("A_vs_C.bam", await MXV.readAlignments(blobOf(P("A_vs_C.bam")))), {}), pyData(P("A_vs_C.bam"), []), "BAM");
  compare(MXV.dotData(fn("A_vs_C.blast", bl), {}), pyData(P("A_vs_C.blast"), []), "BLAST tabular");
  if (paf) {
    compare(MXV.dotData(fn("mm_A_vs_C.paf", paf), {}), pyData(P("mm_A_vs_C.paf"), []), "PAF");
    compare(MXV.dotData(fn("mm_A_vs_C.paf", paf), { layout: "auto", sort: "length" }), pyData(P("mm_A_vs_C.paf"), ["--dot-layout", "auto", "--sort-seqs", "length"]), "PAF, auto layout");
  }
  const nf = MXV.namesFromFile("mm_A_vs_C.paf.gz");
  check(nf[0] === "mm_A" && nf[1] === "C" && MXV.namesFromFile("A__B.delta").join() === "A,B" && MXV.namesFromFile("x.paf")[0] === null,
        "genome names from the file names (A_vs_B.paf, A__B.delta) as mumsyn import gives them");
  let rerr = null;
  try { MXV.dotData(dpair, { xRegion: "nosuch:1-100" }); } catch (e) { rerr = e; }
  check(rerr && /没有序列 nosuch/.test(rerr.message), "an unknown sequence in a region: refused, with the sequences of the genome");
  // swapped: the query along the horizontal axis
  const sw = MXV.dotData(dpair, { swap: true });
  check(sw.x.name === qname && sw.y.name === dname && sw.meta.swap && sw.alns.length === MXV.dotData(dpair, {}).alns.length,
        "swapped axes: the query along the horizontal axis");
  const stt = DP.makeState(sw), lay = DP.layout(stt, 900);
  check(DP.renderSvg(stt, lay).indexOf("<path") > 0, "the page draws the data (SVG of the swapped plot)");

  // ---------------------------------------------------------------- 3b. more alignments than a page holds
  const nall = MXV.dotData(dpair, {}).alns.length / 12, cap = Math.max(2, Math.floor(nall / 2));
  MXV.setMaxAlns(cap);
  const Dc = MXV.dotData(dpair, {});
  compare(Dc, pyData(P("A_vs_C.delta"), [], cap), "page holding " + cap + " of " + nall + " alignments: the same ones as mumsyn dotplot");
  check(Dc.alns.length / 12 === cap && Dc.meta.total === nall, "page holding " + cap + " alignments, " + nall + " in all");
  const full = { x0: 0, x1: Dc.x.total, y0: 0, y1: Dc.y.total }, rw = Dc.query(full, { minlen: 0, minidy: 0, budget: 1e9 });
  check(rw.inView === nall && rw.alns.length / 12 === nall, "window query of the whole plot: all " + nall + " alignments");
  MXV.setMaxAlns(300000);
  const blD = MXV.dotData(fn("A_vs_C.blast", bl), {});
  check(blD.approx === true && MXV.dotData(dpair, {}).approx === null, "BLAST tabular (no base-level path): every alignment approximate, drawn dashed; delta: none");
  check(DP.renderSvg(DP.makeState(blD), DP.layout(DP.makeState(blD), 900)).indexOf("stroke-dasharray") > 0, "approximate alignments dashed in the SVG");
  // sessions of the viewer drawn by mumsyn dotplot --session (the alignment file given): the same alignments
  {
    const sess = (Dv, file, view, opts) => {
      const st = DP.makeState(Dv);
      Object.assign(st.opts, opts);
      const rg = (ax, a, b) => DP.axisRanges(ax, a, b).map(r => [r.seq, r.start, r.end, r.flip ? 1 : 0]);
      const xr = rg(st.AX, view.x0, view.x1), yr = rg(st.AY, view.y0, view.y1), ids = DP.drawnIds(st, xr, yr);
      const S = { format: DP.SESSION, version: 1, data: { title: Dv.meta.title, file: path.basename(file), swap: !!Dv.meta.swap,
                  x: { name: st.AX.name, sequences: [] }, y: { name: st.AY.name, sequences: [] } }, view: { x: xr, y: yr },
                  options: { color: "identity", minlen: st.opts.minlen, minidy: st.opts.minidy, lw: 1.6, panel: true },
                  drawn: { count: ids.length, crc32: DP.crc32hex(ids.join("\n")), complete: true } };
      const sp = P("sess_" + path.basename(file) + (Dv.meta.swap ? "_swap" : "") + ".json");
      fs.writeFileSync(sp, JSON.stringify(S));
      const r = run(mumsyn, ["dotplot", "--session", sp, file, "--formats", "svg"]);
      const m = /the same (\d+) alignments? as the page/.exec(r.stderr);
      return [ids.length, m ? +m[1] : -1, r.stderr.split("\n").filter(l => /warning|error/i.test(l)).join(" ")];
    };
    const Dd = MXV.dotData(dpair, {}), Ds = MXV.dotData(dpair, { swap: true });
    const z1 = sess(Dd, P("A_vs_C.delta"), { x0: Dd.x.total * 0.2, x1: Dd.x.total * 0.7, y0: 0, y1: Dd.y.total * 0.8 }, { minlen: 2000, minidy: 0 });
    const z2 = sess(Ds, P("A_vs_C.delta"), { x0: Ds.x.total * 0.1, x1: Ds.x.total * 0.9, y0: Ds.y.total * 0.1, y1: Ds.y.total }, { minlen: 0, minidy: 95 });
    let z3 = [0, 0, ""];
    if (paf) { const Dp = MXV.dotData(fn("mm_A_vs_C.paf", paf), {}); z3 = sess(Dp, P("mm_A_vs_C.paf"), { x0: 0, x1: Dp.x.total * 0.6, y0: 0, y1: Dp.y.total }, { minlen: 0, minidy: 94.5 }); }
    check(z1[0] > 0 && z1[0] === z1[1] && z2[0] === z2[1] && z3[0] === z3[1],
          "sessions of the viewer drawn by mumsyn dotplot --session: the same alignments (" + [z1, z2, z3].map(z => z[0] + "/" + z[1]).join(", ") +
          "; zoomed, swapped axes, length and identity filters)" + [z1, z2, z3].map(z => z[2]).join(" "));
  }
  // binned index of the segments against a scan: long and short segments, vertical, horizontal, points
  {
    let x = 99;
    const rnd = () => (x = (x * 1103515245 + 12345) >>> 0) / 4294967296, n = 40000, TX = 3e8, TY = 2e8;
    const S = { x0: new Float64Array(n), y0: new Float64Array(n), x1: new Float64Array(n), y1: new Float64Array(n), len: new Float64Array(n), fwd: new Uint8Array(n) };
    for (let i = 0; i < n; i++) {
      const kind = i % 10, L = kind < 6 ? rnd() * 5e4 : kind < 8 ? rnd() * 5e6 : kind < 9 ? rnd() * 1e8 : 0;
      const a = rnd() * TX, b = rnd() * TY, dir = rnd() < 0.3 ? -1 : 1;
      S.x0[i] = a; S.y0[i] = b; S.x1[i] = Math.min(TX, a + (i % 17 === 0 ? 0 : L)); S.y1[i] = Math.max(0, Math.min(TY, b + dir * (i % 19 === 0 ? 0 : L)));
      S.len[i] = Math.abs(S.x1[i] - S.x0[i]) + 1; S.fwd[i] = (S.x1[i] - S.x0[i]) * (S.y1[i] - S.y0[i]) >= 0 ? 1 : 0;
    }
    const idx = new MXV.SegIndex(S, n);
    let bad = 0, tot = 0;
    for (let w = 0; w < 200; w++) {
      const span = [1e3, 1e5, 1e7, 3e8][w % 4], cx = rnd() * TX, cy = rnd() * TY;
      const v = { x0: Math.max(0, cx - span / 2), x1: Math.min(TX, cx + span / 2), y0: w % 7 === 0 ? 0 : Math.max(0, cy - span / 2), y1: w % 7 === 0 ? TY : Math.min(TY, cy + span / 2) };
      const got = new Set(idx.candidates(v.x0, v.x1).filter(i => DP.clipSeg(S.x0[i], S.y0[i], S.x1[i], S.y1[i], v)));
      let same = true, k = 0;
      for (let i = 0; i < n; i++) if (DP.clipSeg(S.x0[i], S.y0[i], S.x1[i], S.y1[i], v)) { k++; if (!got.has(i)) same = false; }
      tot += k;
      if (!same || k !== got.size) bad++;
    }
    check(bad === 0, "binned index: 200 views, the segments found equal a scan of all " + n + " (" + tot + " in all)");
    const ids = Array.from({ length: n }, (_, i) => i), all = { x0: 0, x1: TX, y0: 0, y1: TY }, G = 64;
    const grp = i => { const c = DP.clipSeg(S.x0[i], S.y0[i], S.x1[i], S.y1[i], all), t = c ? (c[0] + c[1]) / 2 : 0.5;
      const cx = Math.min(G - 1, Math.max(0, Math.floor((S.x0[i] + t * (S.x1[i] - S.x0[i])) / TX * G)));
      const cy = Math.min(G - 1, Math.max(0, Math.floor((S.y0[i] + t * (S.y1[i] - S.y0[i])) / TY * G)));
      return (cy * G + cx) * 2 + (S.fwd[i] ? 0 : 1); };
    const keep = DP.thin(S, ids, all, 10000), ks = new Set(keep), by = new Map();
    ids.forEach(i => { const g = grp(i); if (!by.has(g)) by.set(g, []); by.get(g).push(i); });
    let longest = true;
    by.forEach(L => { L.sort((a, b) => S.len[b] - S.len[a] || a - b); let drop = false; L.forEach(i => { if (!ks.has(i)) drop = true; else if (drop) longest = false; }); });
    check(keep.length === 10000 && new Set(keep.map(grp)).size === by.size && longest,
          "selection of 10,000 of " + n + ": every one of the " + by.size + " cells and orientations kept, the longest of each first");
  }

  // ---------------------------------------------------------------- 4. counterparts of regions, regions as text
  // a region inside one alignment: its counterpart through the indels
  let best = 0;
  for (let i = 1; i < delta.store.n; i++) if (delta.store.re[i] - delta.store.rs[i] > delta.store.re[best] - delta.store.rs[best]) best = i;
  const a = delta.store.aln(best), s0 = a.rs + 1000, e0 = a.rs + 6000;
  const loci = MXV.counterparts(delta, "r", a.r, s0, e0, {});
  const y0 = MXV.refToQry(delta.store, best, s0), y1 = MXV.refToQry(delta.store, best, e0);
  check(loci.length >= 1 && loci[0].seq === a.q && loci[0].start === Math.min(y0, y1) && loci[0].end === Math.max(y0, y1) && loci[0].strand === a.strand &&
        loci[0].covered === 5001 && Math.abs(loci[0].fraction - 1) < 1e-9, "counterpart of a region inside an alignment: through its indels, strand, coverage 100%");
  const back = MXV.counterparts(delta, "q", a.q, loci[0].start, loci[0].end, {});
  check(back.length >= 1 && back[0].seq === a.r && Math.abs(back[0].start - s0) <= 2 && Math.abs(back[0].end - e0) <= 2, "and back from the query: the region again");
  const far = MXV.counterparts(delta, "r", a.r, 1, delta.rlens.get(a.r), { gap: 0 });
  check(far.length >= 1 && far.every(l => l.fraction <= 1 + 1e-9) && far.every((l, k) => !k || far[k - 1].covered >= l.covered),
        "a whole sequence: its loci, the best covered first");
  const lens = new Map([["chr1", 1000000], ["chr2", 5000]]);
  const pr = MXV.parseRegionText("# comment\nchr1:1,000-2.5k gene1\nchr1\t99\t200\tbedname\t0\t-\nchr2\t.\tgene\t10\t400\t.\t+\t.\tID=g2;Name=x\nchr2\t.\texon\t10\t400\t.\t+\t.\tID=e1\nchr2\nchrX:1-10\nchr1:500-100\n", lens);
  const want = [["chr1", 1000, 2500, "gene1", "+"], ["chr1", 100, 200, "bedname", "-"], ["chr2", 10, 400, "g2", "+"], ["chr2", 1, 5000, "chr2", "+"]];
  check(JSON.stringify(pr.regions.map(r => [r.seq, r.start, r.end, r.name, r.strand])) === JSON.stringify(want) && pr.errors.length === 2 &&
        /没有序列 chrX/.test(pr.errors[0]) && /空/.test(pr.errors[1]), "regions as text: SEQ:START-END, BED (0-based), GFF genes, a whole sequence; errors with the line");

  // ---------------------------------------------------------------- 5. ZIP read back by Python
  const z = MXV.zip([{ name: "a.fa", text: ">x\nACGT\n" }, { name: "区域/b.fa", text: ">y\n" + "ACGT".repeat(5000) + "\n" }]);
  fs.writeFileSync(P("t.zip"), z);
  const zr = run("python3", ["-c", "import zipfile,sys; z=zipfile.ZipFile(sys.argv[1]); assert z.testzip() is None; print(' '.join(n + ':' + str(len(z.read(n))) for n in z.namelist()))", P("t.zip")]);
  check(zr.status === 0 && zr.stdout.trim() === "a.fa:8 区域/b.fa:20004", "ZIP of the FASTA files: read back by Python (CRC checked, UTF-8 names)" + (zr.status ? " — " + zr.stderr : ""));

  console.log(fails ? fails + " failure(s)" : "all viewer core checks passed");
  process.exit(fails ? 1 : 0);
})().catch(e => { console.log("FAIL " + (e.stack || e)); process.exit(1); });
