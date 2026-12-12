// GenoAstra viewer, the part without a page (also run by Node in the tests): alignment files read in the browser
// (delta, PAF, SAM, BAM, BLAST tabular; plain, gzip or bgzip), the data of a dot plot page (as mumsyn dotplot
// writes it: scripts/mumsyn.py, DotAxis, dot_layout, write_dot_html), positions mapped through the alignments,
// regions of one genome and their counterparts in the others.
var MXV = (function () {
  "use strict";
  var DP = typeof DotPlot !== "undefined" ? DotPlot : require("./dotplot_view.js");

  // ---------- colors and defaults of mumsyn.py
  var SEQ_RAMP = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6", "#256abf", "#1c5cab",
                  "#184f95", "#104281", "#0d366b"];
  var COLORS = { fwd: SEQ_RAMP.slice(4), rev: ["#fb7744", "#eb6834", "#da5821", "#c94908", "#b34008", "#9e3705", "#892e01", "#752602", "#611e00"],
                 forward: "#2a78d6", reverse: "#eb6834", novel: "#52514e", private: "#b5b4ad", surface: "#fcfcfb", ink: "#0b0b0b",
                 ink2: "#52514e", muted: "#898781", grid: "#e1e0d9", axis: "#c3c2b7" };
  var MAX_ALNS = 300000, MAX_READ = 5000000;

  // Python's round(): halves to the even neighbour
  function pyRound(x) {
    var r = Math.round(x);
    if (Math.abs(x - Math.trunc(x)) === 0.5 && r % 2 !== 0) r -= 1;
    return r;
  }
  // Python's round(x, 2) of a value >= 0: the exact value of the double, halves to the even hundredth (99.125 ->
  // 99.12). toFixed(20) shows enough digits of a double below 128 to tell a half from a near half.
  function pyRound2(x) {
    var m = /^(\d+\.\d\d)50*$/.exec(x.toFixed(20));
    if (m) {
      var low = m[1];
      return +low[low.length - 1] % 2 === 0 ? parseFloat(low) : parseFloat((parseFloat(low) + 0.01).toFixed(2));
    }
    return parseFloat(x.toFixed(2));
  }
  function fmtBp(x) {
    if (x >= 1e9) return (x / 1e9).toFixed(2) + " Gb";
    if (x >= 1e6) return (x / 1e6).toFixed(2) + " Mb";
    if (x >= 1e3) return (x / 1e3).toFixed(1) + " kb";
    return Math.trunc(x) + " bp";
  }
  // chr2 < chr10: the natural order of mumsyn (natural_key)
  function naturalKey(s) {
    return s.split(/(\d+)/).map(function (t, i) { return i % 2 ? parseInt(t, 10) : t; });
  }
  function naturalCmp(a, b) {
    var x = naturalKey(a), y = naturalKey(b);
    for (var i = 0; i < Math.min(x.length, y.length); i++) {
      if (x[i] < y[i]) return -1;
      if (x[i] > y[i]) return 1;
    }
    return x.length - y.length;
  }
  function fmtPos(p) {                         // 1500000 -> 1.5M
    var u = [[1e9, "G"], [1e6, "M"], [1e3, "k"]];
    for (var i = 0; i < 3; i++) {
      var d = u[i][0];
      if (p >= d && p % (d / 100) === 0) return (p / d).toFixed(2).replace(/0+$/, "").replace(/\.$/, "") + u[i][1];
    }
    return String(p);
  }

  // ---------- alignments of one file: columns (positions 1-based, inclusive; the query on its forward strand)
  function Store() {
    this.n = 0; this.cap = 0;
    this.names = []; this.nid = new Map();
    this.ind = new Int32Array(1 << 16); this.nind = 0;      // the indels of all the alignments (delta encoding)
    this.grow(1024);
  }
  Store.prototype.grow = function (cap) {
    var self = this;
    ["r", "q"].forEach(function (k) { var a = new Int32Array(cap); if (self[k]) a.set(self[k]); self[k] = a; });
    ["rs", "re", "qs", "qe", "io", "idy"].forEach(function (k) { var a = new Float64Array(cap); if (self[k]) a.set(self[k]); self[k] = a; });
    ["ni"].forEach(function (k) { var a = new Int32Array(cap); if (self[k]) a.set(self[k]); self[k] = a; });
    ["st"].forEach(function (k) { var a = new Int8Array(cap); if (self[k]) a.set(self[k]); self[k] = a; });
    this.cap = cap;
  };
  Store.prototype.name = function (s) {
    var k = this.nid.get(s);
    if (k === undefined) { k = this.names.length; this.names.push(s); this.nid.set(s, k); }
    return k;
  };
  // r, q: names; strand: "+" or "-"; idy: %; ind: indels (array) or null
  Store.prototype.add = function (r, q, rs, re, qs, qe, strand, idy, ind) {
    if (this.n >= MAX_READ) throw new Error("比对超过 " + MAX_READ / 1e6 + " 百万个（read 的比对请先筛选）");
    if (this.n === this.cap) this.grow(this.cap * 2);
    var i = this.n++;
    this.r[i] = this.name(r); this.q[i] = this.name(q);
    this.rs[i] = rs; this.re[i] = re; this.qs[i] = qs; this.qe[i] = qe;
    this.st[i] = strand === "-" ? -1 : 1; this.idy[i] = idy;
    if (ind) {
      if (this.nind + ind.length > this.ind.length) {
        var a = new Int32Array(Math.max(this.ind.length * 2, this.nind + ind.length + 1024));
        a.set(this.ind.subarray(0, this.nind)); this.ind = a;
      }
      this.io[i] = this.nind; this.ni[i] = ind.length;
      for (var k = 0; k < ind.length; k++) this.ind[this.nind++] = ind[k];
    } else { this.io[i] = -1; this.ni[i] = 0; }
    return i;
  };
  Store.prototype.aln = function (i) {
    return { i: i, r: this.names[this.r[i]], q: this.names[this.q[i]], rs: this.rs[i], re: this.re[i], qs: this.qs[i], qe: this.qe[i],
             strand: this.st[i] < 0 ? "-" : "+", idy: this.idy[i], rlen: this.re[i] - this.rs[i] + 1, qlen: this.qe[i] - this.qs[i] + 1,
             based: this.io[i] >= 0 };
  };

  // ---------- CIGAR -> indels of the delta encoding (mumsyn.py cigar_indels): d > 0 a reference base against a
  // gap after d-1 aligned columns, d < 0 a query base against a gap
  var CIG = { M: 0, I: 1, D: 2, N: 3, S: 4, H: 5, P: 6, "=": 7, X: 8 };
  function parseCigar(c) {
    var ops = [], n = 0, have = false;
    for (var i = 0; i < c.length; i++) {
      var ch = c.charCodeAt(i);
      if (ch >= 48 && ch <= 57) { n = n * 10 + ch - 48; have = true; continue; }
      var op = CIG[c[i]];
      if (op === undefined || !have) throw new Error("CIGAR 有误：" + c.slice(0, 40));
      ops.push(n, op); n = 0; have = false;
    }
    if (have) throw new Error("CIGAR 有误：" + c.slice(0, 40));
    return ops;
  }
  // (reference span, aligned query span, query length with the clips, leading clip)
  function cigarSpans(ops) {
    var rsp = 0, qsp = 0, qlen = 0, lead = 0, inLead = true;
    for (var k = 0; k < ops.length; k += 2) {
      var n = ops[k], op = ops[k + 1];
      if (op === 0 || op === 2 || op === 3 || op === 7 || op === 8) rsp += n;
      if (op === 0 || op === 1 || op === 7 || op === 8) qsp += n;
      if (op !== 2 && op !== 3 && op !== 6) qlen += n;
      if (inLead && (op === 4 || op === 5)) lead += n; else inLead = false;
    }
    return [rsp, qsp, qlen, lead];
  }
  function cigarIndels(ops) {
    var res = [], since = 0;
    for (var k = 0; k < ops.length; k += 2) {
      var n = ops[k], op = ops[k + 1], j;
      if (op === 0 || op === 7 || op === 8) since += n;
      else if (op === 2 || op === 3) for (j = 0; j < n; j++) { res.push(since + 1); since = 0; }
      else if (op === 1) for (j = 0; j < n; j++) { res.push(-(since + 1)); since = 0; }
    }
    return res;
  }

  // ---------- reading a file: lines of text, or bytes (BAM)
  function LineSink(onLine) {
    var td = new TextDecoder("utf-8"), rest = "";
    return {
      data: function (b) {
        var t = rest + td.decode(b, { stream: true }), p = 0, k;
        while ((k = t.indexOf("\n", p)) >= 0) { onLine(t.charCodeAt(k - 1) === 13 ? t.slice(p, k - 1) : t.slice(p, k)); p = k + 1; }
        rest = t.slice(p);
      },
      end: function () { var t = rest + td.decode(); rest = ""; if (t) onLine(t.replace(/\r$/, "")); },
      reset: function () { rest = ""; td = new TextDecoder("utf-8"); }
    };
  }
  // the first lines of a file (sniffing): up to 64 kB of text
  function headText(blob) {
    return DP.blobBytes(blob.slice(0, 1 << 18)).then(function (u) {
      if (DP.GZ.isGzip(u)) {
        var g = new DP.GZ.Gunzip(u, 1 << 16), parts = [], n = 0;
        try { for (var p = g.next(); p && n < 65536; p = g.next()) { parts.push(p); n += p.length; } } catch (e) { /* cut: what came out */ }
        var all = new Uint8Array(n), q = 0;
        parts.forEach(function (x) { all.set(x.subarray(0, Math.min(x.length, n - q)), q); q += x.length; });
        return { gz: true, bytes: all };
      }
      return { gz: false, bytes: u.subarray(0, 65536) };
    });
  }
  // format of an alignment file from its first lines (mumsyn.py sniff_alignment); "fasta" for a FASTA file
  function sniff(bytes) {
    if (bytes.length >= 4 && bytes[0] === 66 && bytes[1] === 65 && bytes[2] === 77 && bytes[3] === 1) return "bam";
    for (var z = 0; z < Math.min(bytes.length, 4096); z++) if (bytes[z] === 0) throw new Error("二进制文件，不是比对文件");
    var lines = new TextDecoder().decode(bytes).split("\n").map(function (l) { return l.replace(/\r$/, ""); })
      .filter(function (l) { return l.trim(); }).slice(0, 50);
    if (!lines.length) throw new Error("空文件");
    if (lines[0][0] === ">" && (lines.length < 2 || /^[A-Za-z*.\-]+$/.test(lines[1].trim()) || lines[1][0] === ">")) return "fasta";
    if (lines.length >= 2 && (lines[1].trim() === "NUCMER" || lines[1].trim() === "PROMER")) return "delta";
    if (/^##maf/.test(lines[0])) return "maf";
    if (/^@(HD|SQ|RG|PG|CO)\t/.test(lines[0])) return "sam";
    if (lines.slice(0, 10).some(function (l) { return /^# BLAST/.test(l) || /^# Fields:/.test(l); })) return "blast";
    for (var i = 0; i < lines.length; i++) {
      var l = lines[i];
      if (l[0] === "#") continue;
      var t = l.split("\t");
      var dig = function (k) { return /^\d+$/.test(t[k]); };
      if (t.length >= 12 && (t[4] === "+" || t[4] === "-") && [1, 2, 3, 6, 7, 8, 9, 10].every(dig)) return "paf";
      if (t.length >= 11 && dig(1) && dig(3) && /^(\*|(\d+[MIDNSHP=X])+)$/.test(t[5])) return "sam";
      if (t.length >= 12 && /^[\d.]+$/.test(t[2]) && t.slice(3, 10).every(function (x) { return /^-?\d+$/.test(x); })) return "blast";
      break;
    }
    throw new Error("无法识别的格式（支持 PAF、delta、SAM、BAM 和 BLAST 表格 -outfmt 6）");
  }

  // one pair of genomes read from a file
  function AlnSet(format) {
    return { format: format, store: new Store(), rlens: new Map(), qlens: new Map(), files: [], notes: [], baseLevel: true,
             estimated: false, kind: "" };
  }
  function setLen(m, k, v, keepFirst) {
    if (!m.has(k)) m.set(k, v);
    else if (!keepFirst && v > m.get(k)) m.set(k, v);
  }
  function makeParser(format) {
    var s = AlnSet(format), lineNo = 0, bad = 0;
    function err(msg) { throw new Error("第 " + lineNo + " 行：" + msg); }
    if (format === "paf") {
      var nCg = 0;
      return { set: s, line: function (line) {
        lineNo++;
        if (!line || line[0] === "#") return;
        var t = line.split("\t");
        if (t.length < 12) { if (++bad > 20 && !s.store.n) err("不是 PAF（少于 12 列）"); return; }
        var ql = +t[1], qs = +t[2], qe = +t[3], tl = +t[6], ts = +t[7], te = +t[8], nm = +t[9], al = +t[10];
        if (![ql, qs, qe, tl, ts, te, nm, al].every(Number.isFinite)) return;
        if (qe <= qs || te <= ts) return;
        var ind = null;
        for (var k = 12; k < t.length; k++) {
          if (t[k].slice(0, 5) === "cg:Z:") {
            try {
              var ops = parseCigar(t[k].slice(5)), sp = cigarSpans(ops);
              if (sp[0] === te - ts && sp[1] === qe - qs) { ind = cigarIndels(ops); nCg++; }
            } catch (e) { ind = null; }
          }
        }
        if (!ind) s.baseLevel = false;
        setLen(s.rlens, t[5], tl, true); setLen(s.qlens, t[0], ql, true);
        // identity as mumsyn dotplot shows it: matching bases / alignment block length
        s.store.add(t[5], t[0], ts + 1, te, qs + 1, qe, t[4] === "-" ? "-" : "+", pyRound2(100 * nm / Math.max(1, al)), ind);
      }, end: function () {
        if (!s.baseLevel) s.notes.push((s.store.n - nCg) + " / " + s.store.n + " 个比对没有 cg:Z 标签，只有坐标");
      } };
    }
    if (format === "delta") {
      var r = null, q = null, cur = null, ind = [], head = 0, promer = false;
      return { set: s, line: function (line) {
        lineNo++;
        if (head < 2) {
          if (head === 0) s.files = line.trim().split(/\s+/).slice(0, 2);
          else { s.kind = line.trim(); promer = s.kind === "PROMER"; }
          head++;
          return;
        }
        if (line[0] === ">") {
          var p = line.slice(1).trim().split(/\s+/);
          if (p.length < 4) err("delta 的序列行有误");
          r = p[0]; q = p[1];
          setLen(s.rlens, r, +p[2], true); setLen(s.qlens, q, +p[3], true);
          return;
        }
        var f = line.trim().split(/\s+/);
        if (f.length === 7) { cur = f.map(Number); ind = []; return; }
        if (f.length === 1 && f[0] !== "" && cur) {
          var d = +f[0];
          if (d) { ind.push(d); return; }
          var s1 = cur[0], e1 = cur[1], s2 = cur[2], e2 = cur[3], strand = (s2 <= e2) === (s1 <= e1) ? "+" : "-";
          var qs = Math.min(s2, e2), qe = Math.max(s2, e2), rs = Math.min(s1, e1), re = Math.max(s1, e1);
          var ln = Math.max(re - rs + 1, qe - qs + 1);
          s.store.add(r, q, rs, re, qs, qe, strand, ln > 0 ? 100 * (1 - cur[4] / ln) : 0, promer ? null : ind);
          cur = null;
        }
      }, end: function () {
        if (promer) { s.baseLevel = false; s.notes.push("PROMER 比对：位置按比例换算"); }
      } };
    }
    if (format === "sam") {
      var noNm = 0;
      return { set: s, line: function (line) {
        lineNo++;
        if (!line) return;
        if (line[0] === "@") {
          if (line.slice(0, 3) === "@SQ") {
            var sn = null, ln = null;
            line.split("\t").slice(1).forEach(function (x) { if (x.slice(0, 3) === "SN:") sn = x.slice(3); if (x.slice(0, 3) === "LN:") ln = +x.slice(3); });
            if (sn !== null && ln !== null) s.rlens.set(sn, ln);
          }
          return;
        }
        var t = line.split("\t");
        if (t.length < 11) { if (++bad > 20 && !s.store.n) err("不是 SAM（少于 11 列）"); return; }
        var flag = +t[1], pos = +t[3];
        if (!Number.isFinite(flag) || !Number.isFinite(pos)) return;
        if (flag & 4 || t[2] === "*" || t[5] === "*") return;
        var nm = null;
        for (var k = 11; k < t.length; k++) if (t[k].slice(0, 5) === "NM:i:") nm = +t[k].slice(5);
        var ops;
        try { ops = parseCigar(t[5]); } catch (e) { err(e.message); }
        samAln(s, t[2], pos, t[0], flag, ops, nm, function () { noNm++; });
      }, end: function () { samNotes(s, noNm); } };
    }
    if (format === "blast") {
      return { set: s, line: function (line) {
        lineNo++;
        if (!line || line[0] === "#") return;
        var t = line.split("\t");
        if (t.length < 12) return;
        var pid = +t[2], len = +t[3], qs = +t[6], qe = +t[7], ss = +t[8], se = +t[9];
        if (![pid, len, qs, qe, ss, se].every(Number.isFinite)) return;
        // query = the first column; subject (reference) reversed: the reverse strand. Errors as mumsyn import
        // counts them (mumsyn.py read_blast_imp), identity over the longer span (imp_to_aln)
        var strand = (ss <= se) === (qs <= qe) ? "+" : "-";
        var rs = Math.min(ss, se), re = Math.max(ss, se), q0 = Math.min(qs, qe), q1 = Math.max(qs, qe);
        setLen(s.rlens, t[1], re); setLen(s.qlens, t[0], q1);
        var err = pyRound(len * (1 - pid / 100)), ln = Math.max(re - rs + 1, q1 - q0 + 1);
        s.store.add(t[1], t[0], rs, re, q0, q1, strand, ln > 0 ? 100 * (1 - err / ln) : 0, null);
        s.estimated = true; s.baseLevel = false;
      }, end: function () {
        s.notes.push("BLAST 表格：长度按坐标估计，没有碱基级比对");
      } };
    }
    throw new Error("不支持的格式：" + format);
  }
  // one mapped SAM / BAM record (mumsyn.py sam_aln)
  function samAln(s, rname, pos, qname, flag, ops, nm, noNm) {
    var sp = cigarSpans(ops), rsp = sp[0], qsp = sp[1], qlen = sp[2], lead = sp[3];
    if (rsp <= 0 || qsp <= 0) return;
    var qs, qe;
    if (flag & 16) { qs = qlen - lead - qsp + 1; qe = qlen - lead; } else { qs = lead + 1; qe = lead + qsp; }
    if (!s.qlens.has(qname) || qlen > s.qlens.get(qname)) s.qlens.set(qname, qlen);
    var err;
    if (nm !== null && nm !== undefined) err = nm;
    else {
      var hasX = false, xid = 0, id = 0;
      for (var k = 0; k < ops.length; k += 2) {
        var op = ops[k + 1];
        if (op === 7 || op === 8) hasX = true;
        if (op === 8 || op === 1 || op === 2) xid += ops[k];
        if (op === 1 || op === 2) id += ops[k];
      }
      if (hasX) err = xid; else { err = id; noNm(); }
    }
    var rs = pos, re = pos + rsp - 1, ln = Math.max(re - rs + 1, qe - qs + 1);
    s.store.add(rname, qname, rs, re, qs, qe, flag & 16 ? "-" : "+", ln > 0 ? 100 * (1 - err / ln) : 0, cigarIndels(ops));
  }
  function samNotes(s, noNm) {
    var st = s.store;
    for (var i = 0; i < st.n; i++) {          // references without @SQ lines: lengths from the coordinates
      var r = st.names[st.r[i]];
      if (!s.rlens.has(r)) { s.estimated = true; s.rlens.set(r, st.re[i]); }
      else if (st.re[i] > s.rlens.get(r)) s.rlens.set(r, st.re[i]);
    }
    if (s.estimated) s.notes.push("有的参考序列没有 @SQ 行：长度由比对的坐标估计");
    if (noNm) s.notes.push(noNm + " 个比对没有 NM 标签：错配数未知（identity 只计插入缺失）");
  }
  // BAM: the binary records (after BGZF)
  function bamParser() {
    var s = AlnSet("bam"), buf = new Uint8Array(1 << 20), len = 0, refs = null, stage = 0, noNm = 0;
    var td = new TextDecoder();
    function i32(p) { return buf[p] | (buf[p + 1] << 8) | (buf[p + 2] << 16) | (buf[p + 3] << 24); }
    function u32(p) { return i32(p) >>> 0; }
    function take(b) {
      if (len + b.length > buf.length) { var a = new Uint8Array(Math.max(buf.length * 2, len + b.length)); a.set(buf.subarray(0, len)); buf = a; }
      buf.set(b, len); len += b.length;
    }
    function tags(p, end) {
      var res = {};
      while (p + 3 <= end) {
        var tag = String.fromCharCode(buf[p], buf[p + 1]), ty = String.fromCharCode(buf[p + 2]);
        p += 3;
        var size = { c: 1, C: 1, s: 2, S: 2, i: 4, I: 4, f: 4, A: 1 }[ty];
        if (size) {
          if (tag === "NM") res.NM = ty === "c" ? (buf[p] << 24 >> 24) : ty === "C" ? buf[p] : ty === "s" ? ((buf[p] | buf[p + 1] << 8) << 16 >> 16)
            : ty === "S" ? (buf[p] | buf[p + 1] << 8) : i32(p);
          p += size;
        } else if (ty === "Z" || ty === "H") {
          while (p < end && buf[p]) p++;
          p++;
        } else if (ty === "B") {
          var sub = String.fromCharCode(buf[p]), cnt = i32(p + 1), sz = { c: 1, C: 1, s: 2, S: 2, i: 4, I: 4, f: 4 }[sub];
          p += 5;
          if (tag === "CG" && sub === "I") { res.CG = []; for (var k = 0; k < cnt; k++) { var v = u32(p + 4 * k); res.CG.push(v >>> 4, v & 15); } }
          p += cnt * (sz || 1);
        } else break;
      }
      return res;
    }
    function parse(final) {
      var p = 0;
      if (stage === 0) {
        if (len < 12) return;
        if (buf[0] !== 66 || buf[1] !== 65 || buf[2] !== 77 || buf[3] !== 1) throw new Error("不是 BAM 文件");
        var lt = i32(4);
        if (len < 12 + lt) return;
        var nref = i32(8 + lt), q = 12 + lt, names = [];
        for (var k = 0; k < nref; k++) {
          if (q + 4 > len) return;
          var ln = i32(q);
          if (q + 8 + ln > len) return;
          var nm = td.decode(buf.subarray(q + 4, q + 4 + ln - 1));
          names.push(nm); s.rlens.set(nm, i32(q + 4 + ln));
          q += 8 + ln;
        }
        refs = names; stage = 1; p = q;
      }
      while (p + 4 <= len) {
        var bs = i32(p);
        if (p + 4 + bs > len) break;
        var b = p + 4, ref = i32(b), pos = i32(b + 4), lrn = buf[b + 8], ncig = buf[b + 12] | (buf[b + 13] << 8), flag = buf[b + 14] | (buf[b + 15] << 8);
        var lseq = i32(b + 16), rn = td.decode(buf.subarray(b + 32, b + 32 + lrn - 1)), cp = b + 32 + lrn, ops = [];
        for (var c = 0; c < ncig; c++) { var v = u32(cp + 4 * c); ops.push(v >>> 4, v & 15); }
        var tp = cp + 4 * ncig + ((lseq + 1) >> 1) + lseq, tg = tags(tp, b + bs);
        if (ops.length === 4 && ops[1] === 4 && ops[3] === 3 && tg.CG) ops = tg.CG;     // long CIGAR in the CG tag
        if (!(flag & 4) && ref >= 0 && ops.length) samAln(s, refs[ref], pos + 1, rn, flag, ops, tg.NM === undefined ? null : tg.NM, function () { noNm++; });
        p += 4 + bs;
      }
      if (p) { buf.copyWithin(0, p, len); len -= p; }
      if (final && len) throw new Error("BAM 文件不完整");
    }
    return { set: s, bytes: function (b) { take(b); parse(false); }, end: function () { parse(true); samNotes(s, noNm); } };
  }

  // A file on the computer of the GenoAstra interface (the viewer it serves): read like a File of the browser
  // (size, slice, arrayBuffer, stream), each piece asked for when it is read (GET /api/raw?path=&off=&len=: text
  // comes gzip-compressed on the way, the browser decompresses it).
  function RemoteFile(info, a, b) {
    this.info = info; this.path = info.path; this.name = info.name; this.lastModified = (info.mtime || 0) * 1000;
    this.a = a || 0; this.b = b === undefined ? info.size : b; this.size = this.b - this.a; this.remote = true;
  }
  function serverError(text, status) {
    try { var j = JSON.parse(text); if (j && j.error) return j.error; } catch (e) { /* not JSON */ }
    return text || ("服务器错误 " + status);
  }
  RemoteFile.prototype.url = function () {
    return "/api/raw?path=" + encodeURIComponent(this.path) + "&off=" + this.a + "&len=" + this.size;
  };
  RemoteFile.prototype.slice = function (s, e) {
    var n = this.size;
    s = s === undefined ? 0 : s < 0 ? Math.max(n + s, 0) : Math.min(s, n);
    e = e === undefined ? n : e < 0 ? Math.max(n + e, 0) : Math.min(e, n);
    return new RemoteFile(this.info, this.a + s, this.a + Math.max(s, e));
  };
  RemoteFile.prototype.get = function () {
    var self = this;
    return fetch(this.url(), { credentials: "same-origin" }).then(function (r) {
      if (!r.ok) return r.text().then(function (t) { throw new Error(serverError(t, r.status)); });
      return r;
    }, function () { throw new Error("无法从服务器读取 " + self.name + "：GenoAstra 图形界面已经停止，或者连接（ssh）断开了"); });
  };
  RemoteFile.prototype.arrayBuffer = function () {
    var self = this;
    if (!this.size) return Promise.resolve(new ArrayBuffer(0));
    return this.get().then(function (r) { return r.arrayBuffer(); }).then(function (buf) {
      if (buf.byteLength !== self.size) throw new Error("从服务器读取 " + self.name + " 时连接中断");
      return buf;
    });
  };
  RemoteFile.prototype.stream = function () {
    var self = this, rd = null;
    return new ReadableStream({
      pull: function (ctl) {
        return (rd ? Promise.resolve(rd) : self.get().then(function (r) { rd = r.body.getReader(); return rd; }))
          .then(function (x) { return x.read(); }).then(function (c) { if (c.done) ctl.close(); else ctl.enqueue(c.value); });
      },
      cancel: function () { if (rd) rd.cancel(); }
    });
  };

  // read an alignment file -> Promise<AlnSet> (format, alignments, sequence lengths, notes)
  function readAlignments(file, progress) {
    return headText(file).then(function (h) {
      var format = sniff(h.bytes);
      if (format === "fasta") { var e = new Error("FASTA"); e.fasta = true; throw e; }
      if (format === "maf") throw new Error("MAF 文件请先用 mumsyn import 转换（查看器读取 PAF、delta、SAM、BAM 和 BLAST 表格）");
      var parser, sink;
      function fresh() {
        parser = format === "bam" ? bamParser() : makeParser(format);
        sink = format === "bam" ? { data: parser.bytes, reset: function () { fresh(); } } : LineSink(parser.line);
        if (format !== "bam") { var r = sink.reset; sink.reset = function () { r(); fresh(); }; }
      }
      fresh();
      return DP.readBlob(file, { data: function (b) { sink.data(b); }, reset: function () { sink.reset(); } }, progress).then(function () {
        if (sink.end) sink.end();
        parser.end();
        var s = parser.set;
        s.gz = h.gz;
        if (!s.store.n) throw new Error("文件中没有比对");
        return s;
      });
    });
  }

  // characters that are not letters or digits (of any script; ASCII only where the browser lacks \p{...})
  var NAME_BAD = (function () { try { return new RegExp("[^\\p{L}\\p{N}_.\\-]", "gu"); } catch (e) { return /[^A-Za-z0-9_.\-]/g; } })();
  // genome names from the name of an alignment file: A_vs_B.paf, A-vs-B.sam, A__B.delta, A_to_B.bam (mumsyn.py)
  function namesFromFile(fname) {
    var b = fname.split(/[\\/]/).pop().replace(/\.gz$/i, "");
    b = b.replace(/\.(delta|paf|sam|bam|maf|m8|blast\w*|tsv|txt|out|filter)$/i, "").replace(/\.(delta|paf|sam|bam|maf|filter)$/i, "");
    var m = /^(.+?)(?:[._-]vs[._-]|__|[._-]to[._-]|[._-]on[._-])(.+)$/i.exec(b);
    if (!m) return [null, null];
    // letters and digits of any script (mumsyn.py keeps only ASCII ones)
    var clean = function (x) { return x.replace(NAME_BAD, "_").replace(/^[._]+|[._]+$/g, "") || null; };
    return [clean(m[1]), clean(m[2])];
  }
  function genomeLabel(path) {                // FASTA path (delta header) -> genome name
    var b = String(path).split(/[\\/]/).pop().replace(/\.gz$/i, "").replace(/\.(fa|fasta|fna|fas|fsa|seq|ffn|mfa|dna)$/i, "");
    return b.replace(/[^A-Za-z0-9_.\-]/g, "_") || "genome";
  }

  // ---------- axes of a dot plot (mumsyn.py DotAxis): items [seq, start, end, flip], edge coordinates
  function Axis(name, items, lens) {
    this.name = name; this.items = items; this.lens = lens || new Map(); this.at = new Map();
    var x = 0;
    for (var k = 0; k < items.length; k++) {
      var it = items[k];
      this.at.set(it[0], [it[1], it[2], x, it[3]]);
      x += it[2] - it[1] + 1;
    }
    this.total = Math.max(1, x);
  }
  Axis.prototype.coord = function (seq, c) {
    var a = this.at.get(seq);
    return a[2] + (a[3] ? a[1] - c : c - (a[0] - 1));
  };
  Axis.prototype.span = function (seq, lo, hi) {
    var a = this.at.get(seq);
    if (!a) return null;
    lo = Math.max(lo, a[0] - 1); hi = Math.min(hi, a[1]);
    if (lo >= hi) return null;
    var u = this.coord(seq, lo), w = this.coord(seq, hi);
    return u <= w ? [u, w] : [w, u];
  };
  Axis.prototype.whole = function (seq) {
    var a = this.at.get(seq);
    return a[0] === 1 && (!this.lens.has(seq) || a[1] >= this.lens.get(seq));
  };
  Axis.prototype.label = function (seq) {
    var a = this.at.get(seq);
    return (this.whole(seq) ? seq : seq + ":" + fmtPos(a[0]) + "-" + fmtPos(a[1])) + (a[3] ? " (-)" : "");
  };
  function parsePosSpec(s) {
    var m = /^(\d+(?:\.\d+)?)([kKmMgG]?)[bB]?$/.exec(s.trim().replace(/[_,]/g, ""));
    if (!m) throw new Error(s);
    return Math.round(parseFloat(m[1]) * { "": 1, k: 1e3, m: 1e6, g: 1e9 }[m[2].toLowerCase()]);
  }
  // "chr1,chr2:1-5M,chr3:2000000-" -> [[seq, start, end]] (mumsyn.py parse_regions)
  function parseRegions(spec, lens, what) {
    var res = [];
    spec.split(",").map(function (x) { return x.trim(); }).filter(Boolean).forEach(function (it) {
      if (lens.has(it)) { res.push([it, 1, lens.get(it)]); return; }
      var k = it.lastIndexOf(":");
      var seq = k > 0 ? it.slice(0, k) : it;
      if (!lens.has(seq)) throw new Error(what + "：没有序列 " + seq + "（" + Array.from(lens.keys()).slice(0, 8).join("、") + (lens.size > 8 ? "……" : "") + "）");
      var rg = it.slice(k + 1).split("-"), s, e;
      try {
        s = rg[0].trim() ? parsePosSpec(rg[0]) : 1;
        e = rg.length > 1 && rg[1].trim() ? parsePosSpec(rg[1]) : lens.get(seq);
      } catch (x) { throw new Error(what + "：区域 " + it + " 有误（序列、序列:起点-终点；位置可写成 1500000 或 1.5M）"); }
      s = Math.max(1, s); e = Math.min(lens.get(seq), e);
      if (s >= e) throw new Error(what + "：区域 " + it + " 是空的（序列长 " + lens.get(seq) + "）");
      res.push([seq, s, e]);
    });
    return res;
  }
  // the axis of the sequences of one genome of a file (mumsyn.py file_axis)
  function fileAxis(name, lens, region, sort, maxSeqs, what) {
    if (region) return new Axis(name, parseRegions(region, lens, what).map(function (t) { return [t[0], t[1], t[2], false]; }), lens);
    var seqs = Array.from(lens.keys()), notes = [];
    if (sort === "name") seqs.sort(naturalCmp);
    else if (sort === "length") seqs.sort(function (a, b) { return lens.get(b) - lens.get(a); });
    if (seqs.length > maxSeqs) {
      var keep = new Set(seqs.slice().sort(function (a, b) { return lens.get(b) - lens.get(a); }).slice(0, maxSeqs));
      notes.push(name + "：显示最长的 " + maxSeqs + " 条序列（共 " + seqs.length + " 条）");
      seqs = seqs.filter(function (x) { return keep.has(x); });
    }
    var ax = new Axis(name, seqs.map(function (x) { return [x, 1, lens.get(x), false]; }), lens);
    ax.notes = notes;
    return ax;
  }
  // end points of alignment i in axis coordinates, clipped to the regions shown (mumsyn.py dot_map), or null
  function dotMap(st, i, X, Y, swap) {
    var q0, q1;
    if (st.st[i] > 0) { q0 = st.qs[i] - 1; q1 = st.qe[i]; } else { q0 = st.qe[i]; q1 = st.qs[i] - 1; }
    var r = st.names[st.r[i]], q = st.names[st.q[i]], sx, sy, x0, x1, y0, y1;
    if (swap) { sx = q; sy = r; x0 = q0; x1 = q1; y0 = st.rs[i] - 1; y1 = st.re[i]; }
    else { sx = r; sy = q; x0 = st.rs[i] - 1; x1 = st.re[i]; y0 = q0; y1 = q1; }
    var ix = X.at.get(sx), iy = Y.at.get(sy);
    if (!ix || !iy) return null;
    var t0 = 0, t1 = 1, ps = [[x0, x1, ix], [y0, y1, iy]];
    for (var k = 0; k < 2; k++) {
      var u0 = ps[k][0], u1 = ps[k][1], it = ps[k][2], lo = it[0] - 1, hi = it[1];
      if (lo <= Math.min(u0, u1) && Math.max(u0, u1) <= hi) continue;
      var d = u1 - u0;
      if (d === 0) return null;
      var ta = (lo - u0) / d, tb = (hi - u0) / d;
      if (ta > tb) { var tt = ta; ta = tb; tb = tt; }
      t0 = Math.max(t0, ta); t1 = Math.min(t1, tb);
      if (t0 >= t1) return null;
    }
    if (t0 > 0 || t1 < 1) {
      var nx0 = x0 + t0 * (x1 - x0), nx1 = x0 + t1 * (x1 - x0), ny0 = y0 + t0 * (y1 - y0), ny1 = y0 + t1 * (y1 - y0);
      x0 = nx0; x1 = nx1; y0 = ny0; y1 = ny1;
    }
    return [X.coord(sx, x0), Y.coord(sy, y0), X.coord(sx, x1), Y.coord(sy, y1)];
  }
  // order and orient the sequences of Y after their alignments with X (mumsyn.py dot_layout)
  function dotLayout(X, Y, st, swap) {
    var pos = new Map(), orient = new Map();
    for (var i = 0; i < st.n; i++) {
      var r = st.names[st.r[i]], q = st.names[st.q[i]], sx = swap ? q : r, sy = swap ? r : q;
      if (!X.at.has(sx) || !Y.at.has(sy)) continue;
      var ab = swap ? X.span(sx, st.qs[i] - 1, st.qe[i]) : X.span(sx, st.rs[i] - 1, st.re[i]);
      if (!ab) continue;
      var w = st.re[i] - st.rs[i] + 1;
      if (!pos.has(sy)) { pos.set(sy, []); orient.set(sy, 0); }
      pos.get(sy).push([(ab[0] + ab[1]) / 2, w]);
      var same = (st.st[i] > 0) !== X.at.get(sx)[3];
      orient.set(sy, orient.get(sy) + (same ? w : -w));
    }
    var order = Y.items.map(function (it, k) {
      var L = pos.get(it[0]);
      if (L && L.length) {
        L.sort(function (a, b) { return a[0] - b[0] || a[1] - b[1]; });
        var half = 0, acc = 0, med = L[L.length - 1][0];
        L.forEach(function (p) { half += p[1]; });
        half /= 2;
        for (var j = 0; j < L.length; j++) { acc += L[j][1]; if (acc >= half) { med = L[j][0]; break; } }
        return [0, med, k, [it[0], it[1], it[2], orient.get(it[0]) < 0]];
      }
      return [1, 0, k, it];
    });
    order.sort(function (a, b) { return a[0] - b[0] || a[1] - b[1] || a[2] - b[2]; });
    return new Axis(Y.name, order.map(function (t) { return t[3]; }), Y.lens);
  }
  // the axis restricted to the sequences aligned in the regions shown on the other axis (mumsyn.py restrict_axis)
  function restrictAxis(X, Y, st, swap, free) {
    var keepX = new Set(), keepY = new Set();
    for (var i = 0; i < st.n; i++) {
      if (!dotMap(st, i, X, Y, swap)) continue;
      var r = st.names[st.r[i]], q = st.names[st.q[i]];
      keepX.add(swap ? q : r); keepY.add(swap ? r : q);
    }
    if (free === "y") {
      var iy = Y.items.filter(function (it) { return keepY.has(it[0]); });
      return [X, iy.length ? new Axis(Y.name, iy, Y.lens) : Y];
    }
    var ix = X.items.filter(function (it) { return keepX.has(it[0]); });
    return [ix.length ? new Axis(X.name, ix, X.lens) : X, Y];
  }
  // color range of the identities: around the 5th and 99th percentiles weighted by length (dot_identity_range)
  function identityRange(vals) {
    if (!vals.length) return [90, 100];
    vals = vals.slice().sort(function (a, b) { return a[0] - b[0] || a[1] - b[1]; });
    var tot = 0, acc = 0, lo = vals[0][0], hi = vals[vals.length - 1][0], k;
    vals.forEach(function (v) { tot += v[1]; });
    for (k = 0; k < vals.length; k++) { acc += vals[k][1]; if (acc >= 0.05 * tot) { lo = vals[k][0]; break; } }
    acc = 0;
    for (k = 0; k < vals.length; k++) { acc += vals[k][1]; if (acc >= 0.99 * tot) { hi = vals[k][0]; break; } }
    lo = Math.floor(lo); hi = Math.min(100, Math.ceil(hi));
    if (hi - lo < 2) lo = Math.max(0, hi - 2);
    return [lo, hi];
  }
  function weightedMedian(vals) {
    vals = vals.slice().sort(function (a, b) { return a[0] - b[0] || a[1] - b[1]; });
    var half = 0, acc = 0;
    vals.forEach(function (v) { half += v[1]; });
    half /= 2;
    for (var k = 0; k < vals.length; k++) { acc += vals[k][1]; if (acc >= half) return vals[k][0]; }
    return vals.length ? vals[vals.length - 1][0] : 0;
  }
  function covered(iv) {
    iv = iv.slice().sort(function (a, b) { return a[0] - b[0] || a[1] - b[1]; });
    var tot = 0, ca = null, cb = null;
    iv.forEach(function (p) {
      if (cb === null || p[0] > cb) { if (cb !== null) tot += cb - ca; ca = p[0]; cb = p[1]; }
      else cb = Math.max(cb, p[1]);
    });
    if (cb !== null) tot += cb - ca;
    return tot;
  }

  // ---------- window queries. The mapped segments of all the alignments, binned along x: each segment in the
  // smallest bin (4 kb, then 8 times larger at each level) holding its x extent; the bins a window overlaps, at every
  // level, hold every segment that can cross it (then tested exactly)
  var BIN0 = 4096, LEVELS = 10, ID_BITS = 8388608;            // 2^23 > MAX_READ
  function SegIndex(S, n) {
    var maxX = 0, i, l, s, tot = 0;
    for (i = 0; i < n; i++) maxX = Math.max(maxX, S.x0[i], S.x1[i]);
    this.sz = []; this.off = []; this.nb = [];
    for (l = 0, s = BIN0; l < LEVELS; l++, s *= 8) {
      var nb = Math.floor(maxX / s) + 1;
      this.sz.push(s); this.off.push(tot); this.nb.push(nb); tot += nb;
    }
    var keys = new Float64Array(n);
    for (i = 0; i < n; i++) {
      var lo = Math.min(S.x0[i], S.x1[i]), hi = Math.max(S.x0[i], S.x1[i]);
      for (l = 0; l < LEVELS - 1 && Math.floor(lo / this.sz[l]) !== Math.floor(hi / this.sz[l]); l++);
      keys[i] = (this.off[l] + Math.floor(lo / this.sz[l])) * ID_BITS + i;
    }
    keys.sort();
    this.bin = new Float64Array(n); this.id = new Int32Array(n);
    for (i = 0; i < n; i++) { var b = Math.floor(keys[i] / ID_BITS); this.bin[i] = b; this.id[i] = keys[i] - b * ID_BITS; }
  }
  // the segments whose x extent may overlap [x0, x1]
  SegIndex.prototype.candidates = function (x0, x1) {
    var out = [];
    for (var l = 0; l < LEVELS; l++) {
      var a = this.off[l] + Math.max(0, Math.floor(x0 / this.sz[l])), b = this.off[l] + Math.min(this.nb[l] - 1, Math.floor(x1 / this.sz[l]));
      if (b < a) continue;
      for (var p = lowerBound(this.bin, a), q = lowerBound(this.bin, b + 1); p < q; p++) out.push(this.id[p]);
    }
    return out;
  };
  function lowerBound(a, x) {
    var lo = 0, hi = a.length;
    while (lo < hi) { var mid = (lo + hi) >> 1; if (a[mid] < x) lo = mid + 1; else hi = mid; }
    return lo;
  }
  function dotModule() { return typeof DotPlot !== "undefined" ? DotPlot : require("./dotplot_view.js"); }

  // the data of a dot plot page (mumsyn.py write_dot_html) for a pair:
  //   pair: {set: AlnSet, ref, qry: genome names, file}
  //   o: {swap, sort: name|length|file, layout: auto|none, maxSeqs, xRegion, yRegion, aspect, title}
  function dotData(pair, o) {
    o = o || {};
    var s = pair.set, st = s.store, swap = !!o.swap, notes = [];
    var xn = swap ? pair.qry : pair.ref, yn = swap ? pair.ref : pair.qry, xl = swap ? s.qlens : s.rlens, yl = swap ? s.rlens : s.qlens;
    var X = fileAxis(xn, xl, o.xRegion, o.sort || "name", o.maxSeqs || 500, "横轴范围");
    var Y = fileAxis(yn, yl, o.yRegion, o.sort || "name", o.maxSeqs || 500, "纵轴范围");
    notes = notes.concat(X.notes || [], Y.notes || []);
    if (!!o.xRegion !== !!o.yRegion) { var xy = restrictAxis(X, Y, st, swap, o.xRegion ? "y" : "x"); X = xy[0]; Y = xy[1]; }
    if ((o.layout || "none") === "auto" && !o.yRegion) Y = dotLayout(X, Y, st, swap);
    var segs = [];
    for (var i = 0; i < st.n; i++) {
      var m = dotMap(st, i, X, Y, swap);
      if (m) segs.push([m[0], m[1], m[2], m[3], i]);
    }
    segs.sort(function (a, b) { return (st.re[b[4]] - st.rs[b[4]]) - (st.re[a[4]] - st.rs[a[4]]); });
    // all the mapped segments (S): window queries; the page holds at most MAX_ALNS of them (thin)
    var total = segs.length, S = { x0: new Float64Array(total), y0: new Float64Array(total), x1: new Float64Array(total),
                                   y1: new Float64Array(total), len: new Float64Array(total), fwd: new Uint8Array(total), rec: new Int32Array(total) };
    segs.forEach(function (t, k) {
      S.x0[k] = t[0]; S.y0[k] = t[1]; S.x1[k] = t[2]; S.y1[k] = t[3]; S.rec[k] = t[4];
      S.len[k] = st.re[t[4]] - st.rs[t[4]] + 1; S.fwd[k] = (t[2] - t[0]) * (t[3] - t[1]) >= 0 ? 1 : 0;
    });
    var vals = [], bp = 0, sumI = 0, cx = [], cy = [];
    segs.forEach(function (t) {
      var k = t[4], rl = st.re[k] - st.rs[k] + 1, idy = st.idy[k];
      vals.push([idy, rl]); bp += rl; sumI += idy * rl;
      cx.push([Math.min(t[0], t[2]), Math.max(t[0], t[2])]); cy.push([Math.min(t[1], t[3]), Math.max(t[1], t[3])]);
    });
    var full = { x0: 0, x1: X.total, y0: 0, y1: Y.total }, held = null;
    if (total > MAX_ALNS) {
      var all = new Array(total);
      for (var j = 0; j < total; j++) all[j] = j;
      held = dotModule().thin(S, all, full, MAX_ALNS);
      notes.push("比对较多（" + total + " 个）：全图显示按区域选取的 " + MAX_ALNS + " 个，放大后显示视图内的全部比对");
    }
    var packed = pack(held || segs.map(function (t, k) { return k; }));
    var names = packed.names, A = packed.alns;
    function pack(ks) {
      var nm = [], nid = new Map(), out = [], apx = [];
      function ni(n) { if (!nid.has(n)) { nid.set(n, nm.length); nm.push(n); } return nid.get(n); }
      ks.forEach(function (kk, j) {
        var k = S.rec[kk];
        out.push(pyRound(S.x0[kk]), pyRound(S.y0[kk]), pyRound(S.x1[kk]), pyRound(S.y1[kk]), pyRound(st.idy[k] * 100), ni(st.names[st.r[k]]),
                 st.rs[k], st.re[k], ni(st.names[st.q[k]]), st.qs[k], st.qe[k], st.st[k] > 0 ? 1 : 0);
        if (st.io[k] < 0) apx.push(j);
      });
      return { alns: out, names: nm, approx: !apx.length ? null : apx.length === ks.length ? true : apx };
    }
    // the alignments crossing a view, passing the filters f {minlen, minidy, budget}: all, or a selection (thin)
    var index = null;
    function query(v, f) {
      if (!index) index = new SegIndex(S, total);
      var DPx = dotModule(), cand = index.candidates(v.x0, v.x1), ids = [], inView = 0;
      cand.sort(function (a, b) { return a - b; });
      for (var c = 0; c < cand.length; c++) {
        var k = cand[c];
        if (!DPx.clipSeg(S.x0[k], S.y0[k], S.x1[k], S.y1[k], v)) continue;
        inView++;
        if (S.len[k] < (f.minlen || 0) || pyRound(st.idy[S.rec[k]] * 100) / 100 < (f.minidy || 0)) continue;
        ids.push(k);
      }
      var keep = DPx.thin(S, ids, v, f.budget || MAX_ALNS), p = pack(keep);
      return { alns: p.alns, names: p.names, approx: p.approx, inView: inView, kept: ids.length, ids: keep };
    }
    var lohi = identityRange(vals), med = vals.length ? weightedMedian(vals) : 0;
    var plo = Math.max(0, Math.floor(Math.min(lohi[0], med) - 0.5)), phi = Math.min(100, Math.ceil(Math.max(lohi[1], med) + 0.5));
    if (phi - plo < 2) plo = Math.max(0, phi - 2);
    var covX = covered(cx), covY = covered(cy);
    var note = segs.length + " 个比对 · " + X.name + "：比对上 " + fmtBp(covX) + "（" + (100 * covX / X.total).toFixed(1) + "%） · " + Y.name +
      "：比对上 " + fmtBp(covY) + "（" + (100 * covY / Y.total).toFixed(1) + "%） · identity：平均 " + (bp ? sumI / bp : 0).toFixed(2) +
      "%，中位数 " + med.toFixed(2) + "%";
    var title = o.title || xn + " vs " + yn;
    var D = { meta: { title: title, note: note, lo: lohi[0], hi: lohi[1], plo: plo, phi: phi, median: pyRound2(med), window: 0,
                     mode: "identity", lw: 1.6, panel: true, swap: swap,
                     aspect: o.aspect ? Math.max(0.35, Math.min(2.5, Y.total / X.total)) : 1, file: o.file || title.replace(/[^\w.\-]+/g, "_"),
                     version: o.version || "", fasta: null, colors: COLORS, notes: notes },
             x: { name: X.name, total: X.total, items: X.items.map(function (it) { return [X.label(it[0]), it[0], it[1], it[2], X.at.get(it[0])[2], it[3] ? 1 : 0]; }) },
             y: { name: Y.name, total: Y.total, items: Y.items.map(function (it) { return [Y.label(it[0]), it[0], it[1], it[2], Y.at.get(it[0])[2], it[3] ? 1 : 0]; }) },
             names: names, alns: A, windows: null, tracks: null, blocks: null, approx: packed.approx };
    D.meta.total = total;
    Object.defineProperty(D, "query", { value: query, enumerable: false });
    Object.defineProperty(D, "segs", { value: { S: S, n: total, held: held }, enumerable: false });
    return D;
  }

  // ---------- positions through an alignment (mumsyn.py DeltaAln): matched runs from the indels
  var runCache = new Map();
  function runs(st, i) {
    var key = i;
    if (runCache.has(key) && runCache.get(key).st === st) return runCache.get(key);
    var rs = [], qs = [], lens = [], rp = st.rs[i], qo = 0, o = st.io[i], n = st.ni[i];
    for (var k = 0; k < n; k++) {
      var d = st.ind[o + k], run = Math.abs(d) - 1;
      if (run > 0) { rs.push(rp); qs.push(qo); lens.push(run); }
      rp += run; qo += run;
      if (d > 0) rp += 1; else qo += 1;
    }
    var run2 = st.re[i] - rp + 1;
    if (run2 > 0) { rs.push(rp); qs.push(qo); lens.push(run2); }
    if (!rs.length) { rs = [st.rs[i]]; qs = [0]; lens = [1]; }
    var r = { st: st, rs: rs, qs: qs, lens: lens };
    if (runCache.size > 2000) runCache.clear();
    runCache.set(key, r);
    return r;
  }
  function bisectRight(a, x) {
    var lo = 0, hi = a.length;
    while (lo < hi) { var mid = (lo + hi) >> 1; if (x < a[mid]) hi = mid; else lo = mid + 1; }
    return lo;
  }
  // reference position -> query position (forward strand coordinates)
  function refToQry(st, i, x) {
    var s2 = st.st[i] > 0 ? st.qs[i] : st.qe[i], sign = st.st[i] > 0 ? 1 : -1;
    if (st.io[i] < 0) {                       // no indels: in proportion
      var f = st.re[i] > st.rs[i] ? (x - st.rs[i]) / (st.re[i] - st.rs[i]) : 0;
      return Math.round(s2 + sign * f * (st.qe[i] - st.qs[i]));
    }
    var R = runs(st, i), k = Math.max(0, bisectRight(R.rs, x) - 1);
    return s2 + sign * (R.qs[k] + Math.max(0, Math.min(x - R.rs[k], R.lens[k] - 1)));
  }
  function qryToRef(st, i, y) {
    var s2 = st.st[i] > 0 ? st.qs[i] : st.qe[i];
    var off = st.st[i] > 0 ? y - s2 : s2 - y;
    if (st.io[i] < 0) {
      var span = st.qe[i] - st.qs[i];
      return Math.round(st.rs[i] + (span > 0 ? off / span : 0) * (st.re[i] - st.rs[i]));
    }
    var R = runs(st, i), k = Math.max(0, bisectRight(R.qs, off) - 1);
    return R.rs[k] + Math.max(0, Math.min(off - R.qs[k], R.lens[k] - 1));
  }

  // ---------- regions: "chr1:1,000-5,000 name", BED (0-based), GFF / GTF (features), one per line
  function parseRegionText(text, lens, opts) {
    opts = opts || {};
    var feats = opts.features || ["gene"], res = [], errors = [];
    function posv(s) { return parsePosSpec(s); }
    text.split(/\r?\n/).forEach(function (line, k) {
      var l = line.replace(/^﻿/, "").trim();
      if (!l || l[0] === "#" || /^(track|browser)\b/.test(l)) return;
      var t = l.split(/\t/).length >= 3 ? l.split("\t") : l.split(/\s+/), seq, s, e, name = "", strand = "+";
      try {
        var m = /^(\S+):([\d.,_]+[kKmMgG]?)-([\d.,_]+[kKmMgG]?)(?:\s+(.*))?$/.exec(l);
        if (m) { seq = m[1]; s = posv(m[2]); e = posv(m[3]); name = (m[4] || "").trim(); }
        else if (t.length >= 9 && /^\d+$/.test(t[3]) && /^\d+$/.test(t[4])) {          // GFF / GTF
          if (feats.indexOf(t[2]) < 0) return;
          seq = t[0]; s = +t[3]; e = +t[4]; strand = t[6] === "-" ? "-" : "+";
          var a = /(?:^|;)\s*(?:ID|Name|gene_id|gene_name)[=\s]"?([^";]+)"?/.exec(t[8]);
          name = a ? a[1] : "";
        } else if (t.length >= 3 && /^\d+$/.test(t[1]) && /^\d+$/.test(t[2])) {       // BED: 0-based start
          seq = t[0]; s = +t[1] + 1; e = +t[2]; name = t[3] || ""; strand = t[5] === "-" ? "-" : "+";
        } else if (lens && lens.has(l)) { seq = l; s = 1; e = lens.get(l); name = l; }
        else throw new Error("无法识别（序列:起点-终点、BED 或 GFF）");
        if (lens && !lens.has(seq)) throw new Error("没有序列 " + seq);
        if (lens) e = Math.min(e, lens.get(seq));
        if (!(s >= 1) || !(e >= s)) throw new Error("区域是空的");
        res.push({ seq: seq, start: s, end: e, name: name || seq + ":" + s + "-" + e, strand: strand, line: k + 1 });
      } catch (x) {
        if (errors.length < 8) errors.push("第 " + (k + 1) + " 行：" + x.message + "（" + l.slice(0, 60) + "）");
        else errors.more = (errors.more || 0) + 1;
      }
    });
    return { regions: res, errors: errors };
  }

  // the counterparts of a region of one genome in another one, through the alignments of a pair
  //   side: "r" when the genome is the reference of the pair, "q" the query
  //   -> loci [{seq, start, end, strand (relative to the region), covered (bases of the region), idy, pieces, approx
  //      (positions estimated: an alignment without base-level path)}]
  function counterparts(set, side, seq, start, end, o) {
    o = o || {};
    var st = set.store, sid = st.nid.get(seq), pieces = [], minLen = o.minLen || 0;
    if (sid === undefined) return [];
    for (var i = 0; i < st.n; i++) {
      var mine = side === "r" ? st.r[i] : st.q[i];
      if (mine !== sid) continue;
      var a0 = side === "r" ? st.rs[i] : st.qs[i], a1 = side === "r" ? st.re[i] : st.qe[i];
      if (a1 < start || a0 > end || st.re[i] - st.rs[i] + 1 < minLen) continue;
      var c0 = Math.max(start, a0), c1 = Math.min(end, a1), o0, o1;
      if (side === "r") { o0 = refToQry(st, i, c0); o1 = refToQry(st, i, c1); }
      else { o0 = qryToRef(st, i, c0); o1 = qryToRef(st, i, c1); }
      pieces.push({ i: i, seq: st.names[side === "r" ? st.q[i] : st.r[i]], s: Math.min(o0, o1), e: Math.max(o0, o1), strand: st.st[i],
                    a0: c0, a1: c1, idy: st.idy[i] });
    }
    // pieces on the same sequence and strand, at most `gap` apart there: one locus
    var gap = o.gap === undefined ? 20000 : o.gap, groups = new Map();
    pieces.forEach(function (p) { var k = p.seq + "\t" + p.strand; if (!groups.has(k)) groups.set(k, []); groups.get(k).push(p); });
    var loci = [];
    groups.forEach(function (L) {
      L.sort(function (a, b) { return a.s - b.s || a.e - b.e; });
      var cur = null;
      L.forEach(function (p) {
        if (cur && p.s - cur.end <= gap) { cur.end = Math.max(cur.end, p.e); cur.pieces.push(p); }
        else { cur = { seq: p.seq, start: p.s, end: p.e, strand: p.strand > 0 ? "+" : "-", pieces: [p] }; loci.push(cur); }
      });
    });
    loci.forEach(function (l) {
      l.approx = l.pieces.some(function (p) { return st.io[p.i] < 0; });   // an alignment without base-level path
      l.covered = covered(l.pieces.map(function (p) { return [p.a0 - 1, p.a1]; }));
      var w = 0, sum = 0;
      l.pieces.forEach(function (p) { var n = p.a1 - p.a0 + 1; w += n; sum += n * p.idy; });
      l.idy = w ? sum / w : 0;
      l.fraction = l.covered / (end - start + 1);
    });
    loci.sort(function (a, b) { return b.covered - a.covered || b.idy - a.idy; });
    return loci;
  }

  // ---------- ZIP (stored, no compression) of text files: [{name, text}] -> Uint8Array
  var CRC = (function () {
    var t = new Uint32Array(256);
    for (var n = 0; n < 256; n++) { var c = n; for (var k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; }
    return t;
  })();
  function crc32(u) { var c = 0xffffffff; for (var i = 0; i < u.length; i++) c = CRC[(c ^ u[i]) & 255] ^ (c >>> 8); return (c ^ 0xffffffff) >>> 0; }
  function zip(files) {
    var enc = new TextEncoder(), parts = [], central = [], off = 0;
    function le(n, b) { var a = []; for (var i = 0; i < b; i++) { a.push(n & 255); n = Math.floor(n / 256); } return a; }
    files.forEach(function (f) {
      var name = enc.encode(f.name), data = typeof f.text === "string" ? enc.encode(f.text) : f.text, crc = crc32(data);
      var head = [0x50, 0x4b, 3, 4].concat(le(20, 2), le(0x0800, 2), le(0, 2), le(0, 2), le(0x21, 2), le(crc, 4), le(data.length, 4),
                                           le(data.length, 4), le(name.length, 2), le(0, 2));
      parts.push(new Uint8Array(head), name, data);
      central.push(new Uint8Array([0x50, 0x4b, 1, 2].concat(le(20, 2), le(20, 2), le(0x0800, 2), le(0, 2), le(0, 2), le(0x21, 2), le(crc, 4),
                                   le(data.length, 4), le(data.length, 4), le(name.length, 2), le(0, 2), le(0, 2), le(0, 2), le(0, 2),
                                   le(0, 4), le(off, 4))), name);
      off += head.length + name.length + data.length;
    });
    var csize = 0;
    central.forEach(function (c) { csize += c.length; });
    var end = new Uint8Array([0x50, 0x4b, 5, 6].concat(le(0, 2), le(0, 2), le(files.length, 2), le(files.length, 2), le(csize, 4), le(off, 4), le(0, 2)));
    var all = parts.concat(central, [end]), tot = 0;
    all.forEach(function (p) { tot += p.length; });
    var out = new Uint8Array(tot), q = 0;
    all.forEach(function (p) { out.set(p, q); q += p.length; });
    return out;
  }

  return { RemoteFile: RemoteFile, serverError: serverError, Store: Store, parseCigar: parseCigar, cigarIndels: cigarIndels, cigarSpans: cigarSpans, sniff: sniff, headText: headText,
           makeParser: makeParser, bamParser: bamParser, readAlignments: readAlignments, LineSink: LineSink, namesFromFile: namesFromFile,
           genomeLabel: genomeLabel, Axis: Axis, fileAxis: fileAxis, dotMap: dotMap, dotLayout: dotLayout, dotData: dotData,
           identityRange: identityRange, weightedMedian: weightedMedian, refToQry: refToQry, qryToRef: qryToRef, parseRegions: parseRegions,
           parseRegionText: parseRegionText, counterparts: counterparts, zip: zip, crc32: crc32, fmtBp: fmtBp, naturalCmp: naturalCmp,
           pyRound: pyRound, pyRound2: pyRound2, COLORS: COLORS, SegIndex: SegIndex, MAX_ALNS: MAX_ALNS,
           setMaxAlns: function (n) { MAX_ALNS = n; } };                    // tests: pages holding fewer alignments
})();
if (typeof module !== "undefined") module.exports = MXV;
