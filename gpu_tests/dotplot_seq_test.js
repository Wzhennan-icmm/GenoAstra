// Unit tests of the sequence functions of the interactive dot plot (scripts/dotplot_view.js) in Node:
// FASTA index and range reading in the browser (plain, gzip, irregular lines, CRLF, ranges across the
// checkpoints), reverse complement, the sequence ranges of an axis interval (reverse-complemented
// sequences, partial bases), clipping of alignments to a box, base-level alignment (known substitutions and
// indels, free end gaps).   usage: node dotplot_seq_test.js PATH/dotplot_view.js
"use strict";
const zlib = require("zlib");
const DP = require(require("path").resolve(process.argv[2] || __dirname + "/../scripts/dotplot_view.js"));
let fails = 0;
function check(c, what) { console.log((c ? "ok   " : "FAIL ") + what); if (!c) fails++; }

let seed = 12345;
function rnd() { seed = (seed * 1103515245 + 12345) & 0x7fffffff; return seed / 0x7fffffff; }
function randSeq(n) { const a = "ACGT"; let s = ""; for (let i = 0; i < n; i++) s += a[Math.floor(rnd() * 4)]; return s; }
function fasta(recs, line, eol, irregular) {
  let out = "";
  for (const [name, seq] of recs) {
    out += ">" + name + " some description" + eol;
    let i = 0;
    while (i < seq.length) {
      const w = irregular ? 1 + Math.floor(rnd() * 120) : line;
      out += seq.slice(i, i + w) + eol; i += w;
    }
    out += eol;                                  // empty line between records
  }
  return out;
}
const CP = DP.CP;
const recs = [["chr1", randSeq(2 * CP + 12345)], ["chr2", randSeq(1000)], ["chr3", randSeq(CP + 7).toLowerCase()]];
const truth = new Map(recs);
const probes = [["chr1", 1, 1], ["chr1", CP, CP + 1], ["chr1", CP - 5, CP + 5], ["chr1", 2 * CP - 100, 2 * CP + 100],
                ["chr1", 2 * CP + 12000, 2 * CP + 12345], ["chr1", 1, 2 * CP + 12345], ["chr2", 1, 1000], ["chr2", 999, 1000],
                ["chr3", CP, CP + 7], ["chr3", 500, 600]];

async function testIndex(label, buf, opts) {
  const blob = new Blob([buf]);
  const idx = await DP.indexFasta(blob, () => {});
  check(idx.names.join(",") === "chr1,chr2,chr3" && idx.seqs.chr1.len === recs[0][1].length && idx.seqs.chr3.len === CP + 7 &&
        idx.gz === !!opts.gz, label + ": index (3 sequences, lengths" + (opts.gz ? ", gzip" : "") + ")");
  let good = true, bad = "";
  for (const [n, s, e] of probes) {
    const got = await DP.readSeq(idx, n, s, e), want = truth.get(n).slice(s - 1, e);
    if (got !== want) { good = false; bad = n + ":" + s + "-" + e; break; }
  }
  for (let k = 0; k < 40 && good; k++) {               // random ranges
    const [n, seq] = recs[Math.floor(rnd() * 3)], s = 1 + Math.floor(rnd() * seq.length), e = Math.min(seq.length, s + Math.floor(rnd() * 300000));
    if (await DP.readSeq(idx, n, s, e) !== seq.slice(s - 1, e)) { good = false; bad = n + ":" + s + "-" + e; }
  }
  check(good, label + ": ranges read back exactly (across the checkpoints, whole sequences, random)" + (bad ? " — " + bad : ""));
  const clip = await DP.readSeq(idx, "chr2", 990, 5000);
  check(clip === truth.get("chr2").slice(989), label + ": range past the end clipped");
  let err = null;
  try { await DP.readSeq(idx, "chrX", 1, 10); } catch (e) { err = e; }
  check(err && /文件中没有序列 chrX/.test(err.message), label + ": unknown sequence refused");
  return idx;
}

(async () => {
  await testIndex("60 bp lines", Buffer.from(fasta(recs, 60, "\n")), {});
  await testIndex("irregular lines", Buffer.from(fasta(recs, 0, "\n", true)), {});
  await testIndex("Windows line ends", Buffer.from(fasta(recs, 70, "\r\n")), {});
  await testIndex("gzip", zlib.gzipSync(Buffer.from(fasta(recs, 80, "\n"))), { gz: true });
  // several gzip members (cat a.gz b.gz): the browser's decompressor stops after the first one
  const txt = Buffer.from(fasta(recs, 80, "\n")), cut = Math.floor(txt.length / 3);
  await testIndex("gzip, 3 members", Buffer.concat([zlib.gzipSync(txt.subarray(0, cut)), zlib.gzipSync(txt.subarray(cut, 2 * cut)),
                                                    zlib.gzipSync(txt.subarray(2 * cut))]), { gz: true });
  // bgzip: blocks of 64 kB with their size in the header; ranges read with the block index (not kept in memory)
  function bgzf(data, blk) {
    const parts = [];
    for (let p = 0; p < data.length; p += blk) {
      const raw = zlib.deflateRawSync(data.subarray(p, p + blk)), h = Buffer.from([31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 0, 0]);
      h.writeUInt16LE(18 + raw.length + 8 - 1, 16);
      const t = Buffer.alloc(8); t.writeUInt32LE(Math.min(blk, data.length - p), 4);
      parts.push(h, raw, t);
    }
    parts.push(Buffer.from("1f8b08040000000000ff0600424302001b0003000000000000000000", "hex"));
    return Buffer.concat(parts);
  }
  for (const blk of [65280, 1000]) {
    const idx = await testIndex("bgzip, blocks of " + blk + " bytes", bgzf(Buffer.from(fasta(recs, 60, "\n")), blk), { gz: true });
    check(idx && idx.bgzf && idx.bgzf.coff.length > 1 && !idx.seqs.chr1.blocks, "bgzip, blocks of " + blk + " bytes: block index, bases not kept in memory");
  }
  let err = null;
  try { await DP.indexFasta(new Blob(["just text\nno header\n"])); } catch (e) { err = e; }
  check(err && /不是 FASTA 文件/.test(err.message), "not FASTA: refused");

  check(DP.revcomp("ACGTNacgtnRYKMBDHVSW") === "WSBDHVKMRYnacgtNACGT", "reverse complement (IUPAC, case kept)");
  check(DP.fastaRecord("x", "A".repeat(130)).split("\n").map(l => l.length).join(",") === "2,60,60,10,0", "FASTA records of 60 bp lines");

  // an axis: s1 (1..1000, forward), s2 shown reverse complemented (off 1000, 500 bp), s3 region 101..300
  const D = {
    meta: { colors: { fwd: ["#111111"], rev: ["#222222"] }, lo: 90, hi: 100 },
    x: { name: "X", total: 1700, items: [["s1", "s1", 1, 1000, 0, 0], ["s2", "s2", 1, 500, 1000, 1], ["s3", "s3", 101, 300, 1500, 0]] },
    y: { name: "Y", total: 1000, items: [["q1", "q1", 1, 1000, 0, 0]] },
    names: ["s1", "q1", "s2"],
    // alignment s1:101-300 / q1:201-400 (+); alignment s2:1-100 / q1:501-600 (-) drawn on the reverse-complemented s2
    alns: [100, 200, 300, 400, 9800, 0, 101, 300, 1, 201, 400, 1,
           1500, 500, 1400, 600, 9500, 2, 1, 100, 1, 501, 600, 0],
    windows: null
  };
  const st = DP.makeState(D);
  const R = (a, b) => DP.axisRanges(st.AX, a, b).map(r => r.seq + ":" + r.start + "-" + r.end + (r.flip ? "-" : "+")).join(" ");
  check(R(0, 1000) === "s1:1-1000+", "axis range: one whole sequence");
  check(R(99.5, 200.2) === "s1:100-201+", "axis range: partly covered bases included");
  check(R(900, 1100) === "s1:901-1000+ s2:401-500-", "axis range: across sequences, reverse-complemented s2 counted from its end");
  check(R(1450, 1600) === "s2:1-50- s3:101-200+", "axis range: a region of a sequence (s3 101-300)");
  check(JSON.stringify(DP.clipSeg(0, 0, 10, 10, { x0: 5, x1: 20, y0: 0, y1: 20 })) === "[0.5,1]" &&
        DP.clipSeg(0, 0, 10, 10, { x0: 11, x1: 20, y0: 0, y1: 20 }) === null &&
        JSON.stringify(DP.clipSeg(0, 10, 10, 0, { x0: 0, x1: 10, y0: 2, y1: 5 })) === "[0.5,0.8]", "clipping of segments to a box");
  const inBox = DP.alnsInBox(st, { x0: 150, x1: 250, y0: 0, y1: 1000 });
  check(inBox.length === 1 && inBox[0].x.seq === "s1" && inBox[0].x.start === 151 && inBox[0].x.end === 250 &&
        inBox[0].y.start === 251 && inBox[0].y.end === 350 && !inBox[0].whole, "alignment part in a box: both ranges");
  const rev = DP.alnPart(st, 1, 0, 1), rec = DP.alnRec(st, 1);
  check(rev.whole && rev.x.seq === "s2" && rev.x.start === 1 && rev.x.end === 100 && !rec.same && rec.y.start === 501,
        "whole alignment: coordinates from the alignment");
  const half = DP.alnPart(st, 1, 0, 0.5);
  check(half.x.seq === "s2" && half.x.start === 1 && half.x.end === 50 && half.y.start === 501 && half.y.end === 550,
        "part of an alignment on a reverse-complemented sequence");
  st.M.swap = true;
  const sw = DP.alnRec(st, 0);
  check(sw.x.name === "q1" && sw.y.name === "s1", "swapped pair: query on the horizontal axis");

  // base-level alignment: substitutions, a 5 bp insertion, a 3 bp deletion, unaligned flanks
  const a = randSeq(3000);
  let b = a.split("");
  const subs = [100, 700, 1500, 2200, 2900];
  for (const p of subs) b[p] = b[p] === "A" ? "C" : "A";
  b = b.join("");
  b = b.slice(0, 1000) + "GGGGG" + b.slice(1000);            // insertion in b
  b = b.slice(0, 2005) + b.slice(2008);                       // deletion of 3 bases of a
  const flank = randSeq(40), b2 = flank + b + randSeq(25);
  const r = DP.alignBases(a, b2, 64);
  check(r && r.mismatches === subs.length && r.gaps === 8 && r.gapOpens === 2, "base alignment: 5 mismatches, 8 gap columns in 2 gaps (" +
        (r ? r.mismatches + ", " + r.gaps + ", " + r.gapOpens : "none") + ")");
  check(r && r.a0 === 0 && r.a1 === 3000 && r.b0 === 40 && r.b1 === 40 + b.length, "base alignment: free end gaps (flanks left out)");
  check(r && r.a.replace(/-/g, "") === a && r.b.replace(/-/g, "") === b && r.a.length === r.b.length, "base alignment: rows rebuild the sequences");
  check(DP.alignBases("", "ACGT") === null, "base alignment: empty sequence");
  console.log(fails ? fails + " failure(s)" : "all sequence tests passed");
  process.exit(fails ? 1 : 0);
})().catch(e => { console.log("FAIL " + e.stack); process.exit(1); });
