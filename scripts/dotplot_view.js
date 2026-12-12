// Interactive dot plot of mumsyn (mumsyn dotplot, nucmer --dotplot): one
// self-contained HTML page. The scene (dot plot, identity panel, axes,
// legend) is drawn by one function for every output: the canvas of the page,
// an SVG file and a vector PDF file of the current view (PDF written here,
// no library), and a PNG at 4x.
var DotPlot = (function () {
  "use strict";

  // ---------- axes: sequences (or regions) in order, some reverse complemented
  function makeAxis(a) {
    var items = a.items.map(function (t) {
      return { label: t[0], seq: t[1], start: t[2], end: t[3], off: t[4], flip: !!t[5], len: t[3] - t[2] + 1 };
    });
    var by = Object.create(null);
    items.forEach(function (t) { if (!(t.seq in by)) by[t.seq] = t; });
    return { name: a.name, items: items, total: a.total, offs: items.map(function (t) { return t.off; }), bySeq: by };
  }
  function itemAt(ax, v) {
    var lo = 0, hi = ax.items.length - 1;
    while (lo < hi) {
      var mid = (lo + hi + 1) >> 1;
      if (ax.offs[mid] <= v) lo = mid; else hi = mid - 1;
    }
    return ax.items[lo];
  }
  // axis coordinate <-> edge coordinate of the sequence (base p spans [p - 1, p])
  function seqCoord(it, v) { var d = v - it.off; return it.flip ? it.end - d : it.start - 1 + d; }
  function axisCoord(it, c) { return it.flip ? it.off + (it.end - c) : it.off + (c - (it.start - 1)); }
  // base at an edge of the view: the first one after a start, the last one before an end
  function posText(ax, v, isEnd) {
    var u = Math.max(0, Math.min(ax.total, v)) + (isEnd ? -1e-6 : 1e-6);
    var it = itemAt(ax, Math.max(0, Math.min(ax.total - 1e-9, u)));
    var c = seqCoord(it, Math.round(v * 1e6) / 1e6), b;
    if (it.flip) b = isEnd ? Math.floor(c + 1e-6) + 1 : Math.ceil(c - 1e-6);
    else b = isEnd ? Math.ceil(c - 1e-6) : Math.floor(c + 1e-6) + 1;
    b = Math.max(it.start, Math.min(it.end, b));
    return it.seq + ":" + b.toLocaleString("en-US");
  }
  // "chr1", "chr1:1-5M", "chr1:2,000,000-3.5M" -> [axis start, axis end] (or null)
  function parsePos(s) {
    var m = /^([0-9.]+)\s*([kKmMgG]?)[bB]?$/.exec(s.replace(/[,_\s]/g, ""));
    if (!m) return null;
    return Math.round(parseFloat(m[1]) * ({ "": 1, k: 1e3, m: 1e6, g: 1e9 })[m[2].toLowerCase()]);
  }
  function regionRange(ax, spec) {
    spec = (spec || "").trim();
    if (!spec) return null;
    var lo = Infinity, hi = -Infinity, ok = false;
    spec.split(/[;\s]+|,(?=\D)/).forEach(function (part) {
      if (!part) return;
      var seq = part, a = null, b = null, k = part.lastIndexOf(":");
      var it = ax.items.filter(function (t) { return t.seq === part; })[0];
      if (!it && k > 0) {
        seq = part.slice(0, k);
        var rg = part.slice(k + 1).split("-");
        a = rg[0] ? parsePos(rg[0]) : null;
        b = rg.length > 1 && rg[1] ? parsePos(rg[1]) : null;
        it = ax.items.filter(function (t) { return t.seq === seq; })[0];
      }
      if (!it) return;
      var s = Math.max(it.start, a === null ? it.start : a), e = Math.min(it.end, b === null ? it.end : b);
      if (e <= s) return;
      var u = axisCoord(it, s - 1), w = axisCoord(it, e);
      lo = Math.min(lo, u, w); hi = Math.max(hi, u, w); ok = true;
    });
    return ok ? [lo, hi] : null;
  }

  // ---------- data
  function makeState(D) {
    var M = D.meta, st = { D: D, M: M, C: M.colors, AX: makeAxis(D.x), AY: makeAxis(D.y), names: D.names };
    st.A = D.alns; st.Wn = D.windows;
    // the alignments of the plot: total; the page holds st.A (all of them, or a selection when too many)
    st.total = Math.max(st.A.length / 12, M.total || 0);
    st.capped = st.total > st.A.length / 12;
    var nramp = st.C.fwd.length;
    st.idColors = st.C.fwd.concat(st.C.rev);
    // order of drawing: low identity first, reverse over forward at the same identity
    st.idOrder = [];
    for (var i = 0; i < nramp; i++) { st.idOrder.push(i); st.idOrder.push(nramp + i); }
    setSegs(st, approxFlags(D.approx, st.A.length / 12));
    st.base = { A: st.A, names: st.names, Wn: st.Wn, apx: st.apx };
    st.win = null;
    st.view = { x0: 0, x1: st.AX.total, y0: 0, y1: st.AY.total };
    st.opts = { mode: M.mode || "identity", minlen: 0, minidy: 0, blocks: false, tracks: !!(D.tracks && (D.tracks.x.length || D.tracks.y.length)),
                panel: M.panel !== false, lw: M.lw || 1.6 };
    st.zoomed = function () {
      var v = st.view;
      return v.x0 > 0 || v.y0 > 0 || v.x1 < st.AX.total || v.y1 < st.AY.total;
    };
    return st;
  }
  // alignments with approximate positions (no base-level alignment: drawn dashed): true (all) or their indices
  function approxFlags(ap, n) {
    if (!ap) return null;
    var f = new Uint8Array(n);
    if (ap === true) f.fill(1);
    else ap.forEach(function (i) { if (i >= 0 && i < n) f[i] = 1; });
    return f;
  }
  // drawn segments (windows of local identity, or the alignments) and their colors
  function setSegs(st, apx) {
    var M = st.M, nramp = st.C.fwd.length, lo = M.lo, hi = M.hi;
    st.nA = st.A.length / 12; st.nW = st.Wn ? st.Wn.length / 10 : 0; st.apx = apx;
    st.seg = st.Wn ? { arr: st.Wn, s: 10, n: st.nW, aln: 5 } : { arr: st.A, s: 12, n: st.nA, aln: -1 };
    var sg = st.seg, a = sg.arr;
    st.bucketId = new Uint8Array(sg.n); st.bucketStrand = new Uint8Array(sg.n);
    for (var k = 0; k < sg.n; k++) {
      var o = k * sg.s, fwd = (a[o + 2] - a[o]) * (a[o + 3] - a[o + 1]) >= 0, idy = a[o + 4] / 100;
      var t = hi > lo ? Math.min(1, Math.max(0, (idy - lo) / (hi - lo))) : 1;
      st.bucketId[k] = (fwd ? 0 : nramp) + Math.round(t * (nramp - 1));
      st.bucketStrand[k] = fwd ? 0 : 1;
    }
  }
  // the alignments of a window, from a provider (all of them, or a selection: see thin), in place of the page's
  //   w: {alns, names, approx, key (view and filters of the query), inView, kept (counts in the window)}
  function useWindow(st, w) {
    st.A = w.alns; st.names = w.names; st.Wn = null;
    setSegs(st, approxFlags(w.approx, w.alns.length / 12));
    st.win = w;
  }
  function useBase(st) {
    var b = st.base;
    st.A = b.A; st.names = b.names; st.Wn = b.Wn;
    setSegs(st, b.apx);
    st.win = null;
  }
  // view and filters: the key of a window query
  function viewKey(st) {
    var v = st.view, o = st.opts;
    return [v.x0, v.x1, v.y0, v.y1, o.minlen, o.minidy].join(",");
  }
  // alignments whose segment crosses the view, those passing the filters, those drawn
  //   (partial: the page holds a selection of the alignments and no provider answered for this view)
  function viewCounts(st) {
    if (st.win && st.win.key === viewKey(st)) return { inView: st.win.inView, kept: st.win.kept, drawn: st.nA, partial: false };
    var v = st.view, A = st.A, n = 0, k = 0;
    for (var i = 0; i < st.nA; i++) {
      var o = i * 12;
      if (!clipSeg(A[o], A[o + 1], A[o + 2], A[o + 3], v)) continue;
      n++;
      if (keep(st, i)) k++;
    }
    // the whole plot without filters: every alignment of the plot crosses it
    if (st.capped && !st.win && !st.zoomed() && !(st.opts.minlen > 0 || st.opts.minidy > 0))
      return { inView: st.total, kept: st.total, drawn: k, partial: false };
    return { inView: n, kept: k, drawn: k, partial: st.capped };
  }
  // ---------- sessions (mumsyn dotplot --session draws the same view): the alignments drawn in the sequence ranges
  // of the view, by the rule of mumsyn.py dot_map, and their identifiers ("r:rs-re|q:qs-qe|strand")
  function clipTo(ps) {
    var t0 = 0, t1 = 1;
    for (var k = 0; k < ps.length; k++) {
      var u0 = ps[k][0], u1 = ps[k][1], lo = ps[k][2], hi = ps[k][3];
      if (lo <= Math.min(u0, u1) && Math.max(u0, u1) <= hi) continue;
      var d = u1 - u0;
      if (d === 0) return false;
      var ta = (lo - u0) / d, tb = (hi - u0) / d;
      if (ta > tb) { var tt = ta; ta = tb; tb = tt; }
      t0 = Math.max(t0, ta); t1 = Math.min(t1, tb);
      if (t0 >= t1) return false;
    }
    return true;
  }
  function alnId(st, i) {
    var A = st.A, o = i * 12;
    return st.names[A[o + 5]] + ":" + A[o + 6] + "-" + A[o + 7] + "|" + st.names[A[o + 8]] + ":" + A[o + 9] + "-" + A[o + 10] + "|" + (A[o + 11] ? "+" : "-");
  }
  //   xr, yr: [[seq, start, end, flip]] of the view
  function drawnIds(st, xr, yr) {
    var bx = Object.create(null), by = Object.create(null), out = [], A = st.A, sw = st.M.swap;
    xr.forEach(function (r) { bx[r[0]] = r; });
    yr.forEach(function (r) { by[r[0]] = r; });
    for (var i = 0; i < st.nA; i++) {
      if (!keep(st, i)) continue;
      var o = i * 12, rn = st.names[A[o + 5]], qn = st.names[A[o + 8]], fwd = A[o + 11] === 1;
      var rs = A[o + 6], re = A[o + 7], qs = A[o + 9], qe = A[o + 10], q0 = fwd ? qs - 1 : qe, q1 = fwd ? qe : qs - 1;
      var ix = bx[sw ? qn : rn], iy = by[sw ? rn : qn];
      if (!ix || !iy) continue;
      var px = sw ? [q0, q1] : [rs - 1, re], py = sw ? [rs - 1, re] : [q0, q1];
      if (clipTo([[px[0], px[1], ix[1] - 1, ix[2]], [py[0], py[1], iy[1] - 1, iy[2]]])) out.push(alnId(st, i));
    }
    return out.sort();
  }
  var CRC = null;
  function crc32hex(s) {
    if (!CRC) {
      CRC = new Uint32Array(256);
      for (var n = 0; n < 256; n++) { var c = n; for (var k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; CRC[n] = c >>> 0; }
    }
    var u = new TextEncoder().encode(s), x = 0xffffffff;
    for (var i = 0; i < u.length; i++) x = CRC[(x ^ u[i]) & 255] ^ (x >>> 8);
    return ("00000000" + ((x ^ 0xffffffff) >>> 0).toString(16)).slice(-8);
  }
  // alignment of a provider (sequence coordinates) -> segment in axis coordinates, clipped to the sequences or
  // regions of the axes (mumsyn.py dot_map), or null
  function mapAln(st, r, rs, re, q, qs, qe, fwd) {
    var q0 = fwd ? qs - 1 : qe, q1 = fwd ? qe : qs - 1, sx, sy, x0, x1, y0, y1;
    if (st.M.swap) { sx = q; sy = r; x0 = q0; x1 = q1; y0 = rs - 1; y1 = re; }
    else { sx = r; sy = q; x0 = rs - 1; x1 = re; y0 = q0; y1 = q1; }
    var ix = st.AX.bySeq[sx], iy = st.AY.bySeq[sy];
    if (!ix || !iy) return null;
    var t0 = 0, t1 = 1, ps = [[x0, x1, ix], [y0, y1, iy]];
    for (var k = 0; k < 2; k++) {
      var u0 = ps[k][0], u1 = ps[k][1], it = ps[k][2], lo = it.start - 1, hi = it.end;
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
    return [axisCoord(ix, x0), axisCoord(iy, y0), axisCoord(ix, x1), axisCoord(iy, y1)];
  }
  // the segments drawn when there are more than `budget`: a grid of G x G cells over the view, the segments of each
  // cell (the middle of their part in the view) and orientation by length; the longest of every cell and
  // orientation first, then the second longest of every one, and so on: reverse alignments among many forward ones
  // stay visible. S: {x0, y0, x1, y1, len, fwd} (arrays); ids: the candidates (indices of S). -> the ids kept
  function thin(S, ids, view, budget, G) {
    var n = ids.length;
    if (n <= budget) return ids;
    G = G || 64;
    var NG = G * G * 2, grp = new Int32Array(n), cnt = new Int32Array(NG + 1);
    var w = (view.x1 - view.x0) || 1, hg = (view.y1 - view.y0) || 1, k, g, i;
    for (k = 0; k < n; k++) {
      i = ids[k];
      var x0 = S.x0[i], y0 = S.y0[i], x1 = S.x1[i], y1 = S.y1[i], c = clipSeg(x0, y0, x1, y1, view), t = c ? (c[0] + c[1]) / 2 : 0.5;
      var cx = Math.floor((x0 + t * (x1 - x0) - view.x0) / w * G), cy = Math.floor((y0 + t * (y1 - y0) - view.y0) / hg * G);
      cx = cx < 0 ? 0 : cx >= G ? G - 1 : cx; cy = cy < 0 ? 0 : cy >= G ? G - 1 : cy;
      grp[k] = (cy * G + cx) * 2 + (S.fwd[i] ? 0 : 1);
      cnt[grp[k] + 1]++;
    }
    for (g = 0; g < NG; g++) cnt[g + 1] += cnt[g];
    var pos = cnt.slice(0, NG), by = new Int32Array(n), maxSz = 0;
    for (k = 0; k < n; k++) by[pos[grp[k]]++] = k;
    var longer = function (p, q) { return S.len[ids[q]] - S.len[ids[p]] || ids[p] - ids[q]; };
    for (g = 0; g < NG; g++) {
      var sz = cnt[g + 1] - cnt[g];
      if (sz > 1) by.subarray(cnt[g], cnt[g + 1]).sort(longer);
      if (sz > maxSz) maxSz = sz;
    }
    var atRank = new Int32Array(maxSz + 1);          // groups with more than r segments
    for (g = 0; g < NG; g++) for (var r = cnt[g + 1] - cnt[g] - 1; r >= 0; r--) atRank[r]++;
    var R = 0, used = 0;
    while (R < maxSz && used + atRank[R] <= budget) { used += atRank[R]; R++; }
    var kept = new Uint8Array(n);
    for (g = 0; g < NG; g++) for (var p = cnt[g]; p < Math.min(cnt[g + 1], cnt[g] + R); p++) kept[by[p]] = 1;
    if (used < budget && R < maxSz) {
      var next = [];
      for (g = 0; g < NG; g++) if (cnt[g + 1] - cnt[g] > R) next.push(by[cnt[g] + R]);
      next.sort(longer);
      for (k = 0; k < budget - used && k < next.length; k++) kept[next[k]] = 1;
    }
    var out = [];
    for (k = 0; k < n; k++) if (kept[k]) out.push(ids[k]);
    return out;
  }
  function alnOf(st, k) { return st.seg.aln < 0 ? k : st.seg.arr[k * st.seg.s + st.seg.aln]; }
  function keep(st, i) {
    var A = st.A, o = i * 12;
    return (A[o + 7] - A[o + 6] + 1) >= st.opts.minlen && A[o + 4] / 100 >= st.opts.minidy;
  }

  // ---------- layout of the scene (CSS pixels)
  function layout(st, W) {
    var L = 128, R = 30, T = st.opts.tracks ? 110 : 92;
    var PW = Math.max(200, W - L - R);
    var PH = Math.round(PW * (st.M.aspect || 1));
    var rug = st.opts.tracks ? 14 : 0;
    var panel = st.opts.panel;
    var IPH = panel ? 120 : 0, PG = panel ? 30 : 0;
    var H = T + PH + rug + PG + IPH + 76;
    return { W: W, H: H, L: L, R: R, T: T, PW: PW, PH: PH, rug: rug, IPH: IPH, PG: PG, panel: panel,
             PT: T + PH + rug + PG };
  }

  // ---------- nice ticks
  function niceStep(span, n) {
    var raw = span / Math.max(1, n), p = Math.pow(10, Math.floor(Math.log10(raw)));
    var m = [1, 2, 2.5, 5, 10];
    for (var i = 0; i < m.length; i++) if (m[i] * p >= raw) return m[i] * p;
    return 10 * p;
  }
  function tickText(v, step) {
    if (Math.abs(v) < 1e-9) return "0";
    var u = step >= 1e6 ? [1e6, "M"] : step >= 1e3 ? [1e3, "k"] : [1, ""];
    var dec = Math.max(0, -Math.floor(Math.log10(step / u[0]) + 1e-9));
    return (v / u[0]).toFixed(Math.min(3, dec)) + u[1];
  }
  function fmtBp(n) {
    n = Math.abs(n);
    if (n >= 1e6) return (n / 1e6).toFixed(2) + " Mb";
    if (n >= 1e3) return (n / 1e3).toFixed(1) + " kb";
    return Math.round(n) + " bp";
  }

  // ---------- the scene
  function drawScene(r, st, lay, extra) {
    var M = st.M, C = st.C, v = st.view, L = lay.L, T = lay.T, PW = lay.PW, PH = lay.PH, AX = st.AX, AY = st.AY;
    var sx = PW / (v.x1 - v.x0), sy = PH / (v.y1 - v.y0);
    var px = function (x) { return L + (x - v.x0) * sx; };
    var py = function (y) { return T + PH - (y - v.y0) * sy; };
    r.rect(0, 0, lay.W, lay.H, { fill: C.surface });
    // title, information, legend
    r.text(L, 26, M.title, { size: 16, color: C.ink, bold: true });
    var vc = viewCounts(st), filt = st.opts.minlen > 0 || st.opts.minidy > 0, vn = "";
    if (st.zoomed() || filt) {
      vn = "  ·  " + (st.zoomed() ? "view: " : "") + vc.inView.toLocaleString("en-US") + " alignment" + (vc.inView === 1 ? "" : "s") +
        (vc.partial ? " held by the page" : "") + (vc.kept < vc.inView ? ", " + vc.kept.toLocaleString("en-US") + " pass the filters" : "") +
        (vc.drawn < vc.kept ? ", " + vc.drawn.toLocaleString("en-US") + " drawn" : "");
    } else if (vc.drawn < vc.kept) {
      vn = "  ·  " + vc.drawn.toLocaleString("en-US") + " drawn";      // the whole plot: the note gives the total
    }
    r.text(L, 46, M.note + vn, { size: 11, color: C.muted });
    var lx = L;
    if (st.opts.mode === "identity") {
      ["forward", "reverse"].forEach(function (lab, j) {
        r.text(lx, 72, lab, { size: 11, color: C.ink2 }); lx += r.measure(lab, 11) + 6;
        (j ? C.rev : C.fwd).forEach(function (c) { r.rect(lx, 62.5, 9, 11, { fill: c }); lx += 9; });
        lx += 14;
      });
      var it = "identity " + M.lo + "% (light) to " + M.hi + "% (dark)" + (M.window && st.Wn ? ", " + fmtBp(M.window) + " windows" : "");
      r.text(lx, 72, it, { size: 11, color: C.muted }); lx += r.measure(it, 11) + 24;
    } else {
      [[C.forward, "forward"], [C.reverse, "reverse"]].forEach(function (p) {
        r.rect(lx, 62, 12, 12, { fill: p[0], radius: 3 }); r.text(lx + 17, 72, p[1], { size: 11, color: C.ink2 });
        lx += 17 + r.measure(p[1], 11) + 22;
      });
    }
    if (st.apx || (st.base && st.base.apx)) {
      r.lines(C.ink2, 1.6, [lx, 68, lx + 22, 68], "butt", [4, 3]);
      r.text(lx + 28, 72, "approximate positions", { size: 11, color: C.ink2 });
    }
    if (st.opts.tracks) {
      lx = L;
      r.text(lx, 92, "private regions (mumsyn unique):", { size: 11, color: C.muted }); lx += r.measure("private regions (mumsyn unique):", 11) + 8;
      [[C.novel, "novel"], [C.private, "similar sequence elsewhere"]].forEach(function (p) {
        r.rect(lx, 82, 12, 12, { fill: p[0], radius: 3 }); r.text(lx + 17, 92, p[1], { size: 11, color: C.ink2 });
        lx += 17 + r.measure(p[1], 11) + 22;
      });
    }
    // frame and sequence boundaries
    r.rect(L, T, PW, PH, { stroke: C.axis, width: 1 });
    r.clip(L, T, PW, PH);
    AX.items.forEach(function (it) {
      if (it.off > v.x0 && it.off < v.x1) r.line(px(it.off), T, px(it.off), T + PH, { stroke: C.grid, width: 1 });
    });
    AY.items.forEach(function (it) {
      if (it.off > v.y0 && it.off < v.y1) r.line(L, py(it.off), L + PW, py(it.off), { stroke: C.grid, width: 1 });
    });
    // synteny blocks
    if (st.opts.blocks && st.D.blocks) {
      var B = st.D.blocks;
      for (var b = 0; b < B.length; b += 4) {
        if (B[b + 2] < v.x0 || B[b] > v.x1 || B[b + 3] < v.y0 || B[b + 1] > v.y1) continue;
        r.rect(px(B[b]), py(B[b + 3]), Math.max(1, (B[b + 2] - B[b]) * sx), Math.max(1, (B[b + 3] - B[b + 1]) * sy),
               { fill: C.ink2, fillOpacity: 0.07, stroke: C.muted, width: 1, dash: [3, 2] });
      }
    }
    // segments, by color
    var groups = collect(st, function (x0, y0, x1, y1) { return [px(x0), py(y0), px(x1), py(y1)]; }, function (x0, y0, x1, y1) {
      return !(Math.max(x0, x1) < v.x0 || Math.min(x0, x1) > v.x1 || Math.max(y0, y1) < v.y0 || Math.min(y0, y1) > v.y1);
    });
    drawGroups(r, st, groups, st.opts.lw, "round");
    r.unclip();
    // private regions along the axes
    if (st.opts.tracks) {
      var TR = st.D.tracks;
      for (var i = 0; i < TR.x.length; i += 3) {
        if (TR.x[i + 1] < v.x0 || TR.x[i] > v.x1) continue;
        var a0 = Math.max(v.x0, TR.x[i]), a1 = Math.min(v.x1, TR.x[i + 1]);
        r.rect(px(a0), T + PH + 4, Math.max(0.8, (a1 - a0) * sx), 6, { fill: TR.x[i + 2] ? C.novel : C.private });
      }
      for (i = 0; i < TR.y.length; i += 3) {
        if (TR.y[i + 1] < v.y0 || TR.y[i] > v.y1) continue;
        var b0 = Math.max(v.y0, TR.y[i]), b1 = Math.min(v.y1, TR.y[i + 1]);
        r.rect(L - 10, py(b1), 6, Math.max(0.8, (b1 - b0) * sy), { fill: TR.y[i + 2] ? C.novel : C.private });
      }
    }
    // identity panel
    var yb = T + PH + lay.rug;
    if (lay.panel) {
      var y0 = lay.PT, IPH = lay.IPH, plo = M.plo, phi = M.phi;
      var iy = function (q) { return y0 + IPH - (Math.min(phi, Math.max(plo, q)) - plo) / (phi - plo) * IPH; };
      r.text(L, y0 - 5, (M.window && st.Wn ? "identity in " + fmtBp(M.window) + " windows" : "identity of each alignment") + " along " + AX.name,
             { size: 9.5, color: C.muted });
      r.rect(L, y0, PW, IPH, { stroke: C.axis, width: 1 });
      var step = niceStep(phi - plo, 4);
      for (var t = Math.ceil(plo / step) * step; t <= phi + 1e-9; t += step) {
        var yy = iy(t);
        if (yy > y0 + 0.5 && yy < y0 + IPH - 0.5) r.line(L, yy, L + PW, yy, { stroke: C.grid, width: 0.6 });
        r.line(L - 4, yy, L, yy, { stroke: C.axis, width: 1 });
        r.text(L - 6, yy + 3, String(Math.round(t * 10) / 10), { size: 9, color: C.muted, anchor: "end" });
      }
      r.text(L - 40, y0 + IPH / 2, "identity (%)", { size: 10, color: C.ink2, anchor: "middle", rotate: -90 });
      r.clip(L, y0, PW, IPH);
      AX.items.forEach(function (it) {
        if (it.off > v.x0 && it.off < v.x1) r.line(px(it.off), y0, px(it.off), y0 + IPH, { stroke: C.grid, width: 1 });
      });
      var pg = collect(st, function (x0, y0_, x1, y1, idy) {
        var u0 = px(Math.min(x0, x1)), u1 = Math.max(px(Math.max(x0, x1)), u0 + 0.6), yi = iy(idy);
        return [u0, yi, u1, yi];
      }, function (x0, y0_, x1, y1) { return !(Math.max(x0, x1) < v.x0 || Math.min(x0, x1) > v.x1); });
      drawGroups(r, st, pg, 2.4, "butt");
      if (M.median) r.line(L, iy(M.median), L + PW, iy(M.median), { stroke: C.ink2, width: 1, dash: [4, 3] });
      r.unclip();
      if (M.median) r.text(L + PW, y0 - 5, "median " + M.median + "%", { size: 9.5, color: C.ink2, anchor: "end" });
      yb = y0 + IPH;
    }
    // x axis: ticks and sequence names
    axisX(r, st, lay, px, yb);
    axisY(r, st, lay, py);
    r.text(L + PW / 2, lay.H - 14, AX.name + " (" + fmtBp(v.x1 - v.x0) + " shown)", { size: 13, color: C.ink, anchor: "middle" });
    r.text(18, T + PH / 2, AY.name + " (" + fmtBp(v.y1 - v.y0) + " shown)", { size: 13, color: C.ink, anchor: "middle", rotate: -90 });
    if (extra) extra(r, px, py);
  }
  function visibleItems(ax, a, b) {
    return ax.items.filter(function (it) { return it.off + it.len > a && it.off < b; });
  }
  function ticksFor(it, a, b, pixels) {
    // visible part [a, b] of the axis on item it -> [[axis coord, label]]
    var c0 = seqCoord(it, Math.max(a, it.off)), c1 = seqCoord(it, Math.min(b, it.off + it.len));
    var lo = Math.min(c0, c1), hi = Math.max(c0, c1);
    if (hi - lo <= 0 || pixels < 40) return [];
    var step = niceStep(hi - lo, Math.max(2, Math.floor(pixels / 95))), out = [];
    for (var t = Math.ceil(lo / step) * step; t <= hi + 1e-9; t += step) out.push([axisCoord(it, t), tickText(t, step)]);
    return out;
  }
  function axisX(r, st, lay, px, yb) {
    var v = st.view, C = st.C, items = visibleItems(st.AX, v.x0, v.x1), last = -1e9;
    var showTicks = items.length <= 3;
    items.forEach(function (it) {
      var a = Math.max(v.x0, it.off), b = Math.min(v.x1, it.off + it.len), w = (b - a) * lay.PW / (v.x1 - v.x0);
      if (showTicks) ticksFor(it, a, b, w).forEach(function (t) {
        var x = px(t[0]);
        if (x - last < 40) return;
        last = x;
        r.line(x, yb, x, yb + 4, { stroke: C.axis, width: 1 });
        r.text(x, yb + 14, t[1], { size: 9, color: C.muted, anchor: "middle" });
      });
      var lab = it.label, cx = px((a + b) / 2), y = yb + (showTicks ? 30 : 16);
      if (w >= r.measure(lab, 10) + 4) r.text(cx, y, lab, { size: 10, color: C.ink2, anchor: "middle", link: ["x", it.off, it.off + it.len] });
      else if (w >= 9 && items.length <= 60) r.text(cx + 3, y - 4, lab, { size: 10, color: C.ink2, anchor: "end", rotate: -60, link: ["x", it.off, it.off + it.len] });
    });
  }
  function axisY(r, st, lay, py) {
    var v = st.view, C = st.C, L = lay.L - lay.rug, items = visibleItems(st.AY, v.y0, v.y1), last = 1e9;
    var showTicks = items.length <= 3;
    items.forEach(function (it) {
      var a = Math.max(v.y0, it.off), b = Math.min(v.y1, it.off + it.len), h = (b - a) * lay.PH / (v.y1 - v.y0);
      if (showTicks) ticksFor(it, a, b, h).forEach(function (t) {
        var y = py(t[0]);
        if (last - y < 16) return;
        last = y;
        r.line(L - 4, y, L, y, { stroke: C.axis, width: 1 });
        r.text(L - 6, y + 3, t[1], { size: 9, color: C.muted, anchor: "end" });
      });
      var lab = it.label, cy = py((a + b) / 2);
      if (showTicks) {
        if (h >= r.measure(lab, 10) + 4) r.text(L - 62, cy, lab, { size: 10, color: C.ink2, anchor: "middle", rotate: -90, link: ["y", it.off, it.off + it.len] });
      } else if (h >= 10) {
        r.text(L - 6, cy + 3.5, lab.length > 18 ? lab.slice(0, 17) + "…" : lab, { size: 10, color: C.ink2, anchor: "end", link: ["y", it.off, it.off + it.len] });
      }
    });
  }
  function countVisible(st) {
    var v = st.view, A = st.A, n = 0;
    for (var i = 0; i < st.nA; i++) {
      var o = i * 12;
      if (!keep(st, i)) continue;
      if (Math.max(A[o], A[o + 2]) < v.x0 || Math.min(A[o], A[o + 2]) > v.x1 ||
          Math.max(A[o + 1], A[o + 3]) < v.y0 || Math.min(A[o + 1], A[o + 3]) > v.y1) continue;
      n++;
    }
    return n;
  }
  // segments passing the filters and the visibility test, mapped, grouped by color
  function collect(st, map, visible) {
    var sg = st.seg, a = sg.arr, byId = st.opts.mode === "identity", groups = {};
    var bucket = byId ? st.bucketId : st.bucketStrand, seen = {};
    for (var k = 0; k < sg.n; k++) {
      var o = k * sg.s;
      if (!keep(st, alnOf(st, k))) continue;
      if (!visible(a[o], a[o + 1], a[o + 2], a[o + 3])) continue;
      var p = map(a[o], a[o + 1], a[o + 2], a[o + 3], a[o + 4] / 100), g = bucket[k] + (st.apx && st.apx[alnOf(st, k)] ? 256 : 0);
      var key = g + ":" + Math.round(p[0] * 2) + ":" + Math.round(p[1] * 2) + ":" + Math.round(p[2] * 2) + ":" + Math.round(p[3] * 2);
      if (seen[key]) continue;
      seen[key] = 1;
      (groups[g] || (groups[g] = [])).push(p[0], p[1], p[2], p[3]);
    }
    return groups;
  }
  function drawGroups(r, st, groups, lw, cap) {
    var byId = st.opts.mode === "identity";
    var order = byId ? st.idOrder : [0, 1], colors = byId ? st.idColors : [st.C.forward, st.C.reverse];
    var dash = [Math.max(3, lw * 2.4), Math.max(2, lw * 1.6)];
    order.forEach(function (g) { if (groups[g]) r.lines(colors[g], lw, groups[g], cap); });
    order.forEach(function (g) { if (groups[g + 256]) r.lines(colors[g], lw, groups[g + 256], "butt", dash); });
  }
  // nearest drawn segment to a point of the canvas (pixels), within tol
  function nearest(st, lay, mx, my, tol) {
    var v = st.view, sx = lay.PW / (v.x1 - v.x0), sy = lay.PH / (v.y1 - v.y0), sg = st.seg, a = sg.arr;
    var best = -1, bd = tol * tol;
    for (var k = 0; k < sg.n; k++) {
      var o = k * sg.s;
      var x0 = lay.L + (a[o] - v.x0) * sx, y0 = lay.T + lay.PH - (a[o + 1] - v.y0) * sy;
      var x1 = lay.L + (a[o + 2] - v.x0) * sx, y1 = lay.T + lay.PH - (a[o + 3] - v.y0) * sy;
      if (mx < Math.min(x0, x1) - tol || mx > Math.max(x0, x1) + tol || my < Math.min(y0, y1) - tol || my > Math.max(y0, y1) + tol) continue;
      if (!keep(st, alnOf(st, k))) continue;
      var dx = x1 - x0, dy = y1 - y0, l2 = dx * dx + dy * dy, t = l2 ? ((mx - x0) * dx + (my - y0) * dy) / l2 : 0;
      t = Math.max(0, Math.min(1, t));
      var ex = x0 + t * dx - mx, ey = y0 + t * dy - my, d = ex * ex + ey * ey;
      if (d < bd) { bd = d; best = k; }
    }
    return best;
  }
  function segInfo(st, k) {
    var A = st.A, n = st.names, i = alnOf(st, k), o = i * 12, s = [];
    var line = st.AX.name + " " + n[A[o + 5]] + ":" + A[o + 6].toLocaleString("en-US") + "-" + A[o + 7].toLocaleString("en-US") +
      "  /  " + st.AY.name + " " + n[A[o + 8]] + ":" + A[o + 9].toLocaleString("en-US") + "-" + A[o + 10].toLocaleString("en-US");
    if (st.M.swap) line = st.AX.name + " " + n[A[o + 8]] + ":" + A[o + 9].toLocaleString("en-US") + "-" + A[o + 10].toLocaleString("en-US") +
      "  /  " + st.AY.name + " " + n[A[o + 5]] + ":" + A[o + 6].toLocaleString("en-US") + "-" + A[o + 7].toLocaleString("en-US");
    s.push(line);
    s.push((A[o + 11] ? "same" : "opposite") + " strand, " + fmtBp(A[o + 7] - A[o + 6] + 1) + ", alignment identity " + (A[o + 4] / 100).toFixed(2) + "%");
    if (st.seg.aln >= 0) {
      var w = st.Wn, q = k * 10;
      s.push("window " + n[A[o + 5]] + ":" + w[q + 6].toLocaleString("en-US") + "-" + w[q + 7].toLocaleString("en-US") +
             ": identity " + (w[q + 4] / 100).toFixed(2) + "%");
    }
    return s;
  }

  // ---------- renderers
  function hexRgb(h) {
    var v = parseInt(h.slice(1), 16);
    return [(v >> 16) & 255, (v >> 8) & 255, v & 255];
  }
  var measureCtx = null;
  function measure(s, size, bold) {
    if (typeof document !== "undefined") {
      if (!measureCtx) measureCtx = document.createElement("canvas").getContext("2d");
      measureCtx.font = (bold ? "bold " : "") + size + "px Helvetica, Arial, sans-serif";
      return measureCtx.measureText(s).width;
    }
    return s.length * size * 0.56;
  }
  function CanvasRenderer(ctx) { this.ctx = ctx; this.links = []; }
  CanvasRenderer.prototype = {
    measure: function (s, size, bold) { return measure(s, size, bold); },
    rect: function (x, y, w, h, o) {
      var c = this.ctx;
      c.save();
      if (o.fill) {
        c.globalAlpha = o.fillOpacity === undefined ? 1 : o.fillOpacity;
        c.fillStyle = o.fill;
        if (o.radius) { c.beginPath(); roundRect(c, x, y, w, h, o.radius); c.fill(); } else c.fillRect(x, y, w, h);
        c.globalAlpha = 1;
      }
      if (o.stroke) {
        c.strokeStyle = o.stroke; c.lineWidth = o.width || 1; c.setLineDash(o.dash || []);
        c.strokeRect(x, y, w, h);
      }
      c.restore();
    },
    line: function (x1, y1, x2, y2, o) {
      var c = this.ctx;
      c.save(); c.strokeStyle = o.stroke; c.lineWidth = o.width || 1; c.setLineDash(o.dash || []);
      c.beginPath(); c.moveTo(x1, y1); c.lineTo(x2, y2); c.stroke(); c.restore();
    },
    lines: function (color, w, p, cap, dash) {
      var c = this.ctx;
      c.save(); c.strokeStyle = color; c.lineWidth = w; c.lineCap = cap || "round"; c.setLineDash(dash || []);
      c.beginPath();
      for (var i = 0; i < p.length; i += 4) { c.moveTo(p[i], p[i + 1]); c.lineTo(p[i + 2], p[i + 3]); }
      c.stroke(); c.restore();
    },
    text: function (x, y, s, o) {
      var c = this.ctx;
      c.save(); c.fillStyle = o.color; c.font = (o.bold ? "bold " : "") + o.size + "px system-ui, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif";
      c.textAlign = o.anchor === "middle" ? "center" : o.anchor === "end" ? "right" : "left";
      c.translate(x, y);
      if (o.rotate) c.rotate(o.rotate * Math.PI / 180);
      c.fillText(s, 0, 0); c.restore();
      if (o.link) {
        var w = measure(s, o.size), x0 = o.anchor === "middle" ? x - w / 2 : o.anchor === "end" ? x - w : x;
        if (o.rotate) this.links.push({ x0: x - o.size, x1: x + 4, y0: y - w, y1: y + w, link: o.link });
        else this.links.push({ x0: x0, x1: x0 + w, y0: y - o.size, y1: y + 4, link: o.link });
      }
    },
    clip: function (x, y, w, h) { var c = this.ctx; c.save(); c.beginPath(); c.rect(x, y, w, h); c.clip(); },
    unclip: function () { this.ctx.restore(); }
  };
  function roundRect(c, x, y, w, h, r) {
    c.moveTo(x + r, y); c.lineTo(x + w - r, y); c.quadraticCurveTo(x + w, y, x + w, y + r); c.lineTo(x + w, y + h - r);
    c.quadraticCurveTo(x + w, y + h, x + w - r, y + h); c.lineTo(x + r, y + h); c.quadraticCurveTo(x, y + h, x, y + h - r);
    c.lineTo(x, y + r); c.quadraticCurveTo(x, y, x + r, y); c.closePath();
  }
  function xmlEsc(s) {
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }
  function f2(n) { return (Math.round(n * 100) / 100).toString(); }
  function SvgRenderer(W, H) { this.W = W; this.H = H; this.p = []; this.nclip = 0; }
  SvgRenderer.prototype = {
    measure: function (s, size, bold) { return measure(s, size, bold); },
    rect: function (x, y, w, h, o) {
      this.p.push('<rect x="' + f2(x) + '" y="' + f2(y) + '" width="' + f2(w) + '" height="' + f2(h) + '"' + (o.radius ? ' rx="' + o.radius + '"' : "") +
        ' fill="' + (o.fill || "none") + '"' + (o.fillOpacity !== undefined ? ' fill-opacity="' + o.fillOpacity + '"' : "") +
        (o.stroke ? ' stroke="' + o.stroke + '" stroke-width="' + (o.width || 1) + '"' + (o.dash ? ' stroke-dasharray="' + o.dash.join(" ") + '"' : "") : "") + "/>");
    },
    line: function (x1, y1, x2, y2, o) {
      this.p.push('<line x1="' + f2(x1) + '" y1="' + f2(y1) + '" x2="' + f2(x2) + '" y2="' + f2(y2) + '" stroke="' + o.stroke +
        '" stroke-width="' + (o.width || 1) + '"' + (o.dash ? ' stroke-dasharray="' + o.dash.join(" ") + '"' : "") + "/>");
    },
    lines: function (color, w, p, cap, dash) {
      var d = [], da = dash ? ' stroke-dasharray="' + dash.map(f2).join(" ") + '"' : "";
      for (var i = 0; i < p.length; i += 4) d.push("M" + f2(p[i]) + " " + f2(p[i + 1]) + "L" + f2(p[i + 2]) + " " + f2(p[i + 3]));
      for (var j = 0; j < d.length; j += 3000)
        this.p.push('<path d="' + d.slice(j, j + 3000).join("") + '" stroke="' + color + '" stroke-width="' + w + '" stroke-linecap="' + (cap || "round") + '"' + da + ' fill="none"/>');
    },
    text: function (x, y, s, o) {
      this.p.push('<text x="' + f2(x) + '" y="' + f2(y) + '" font-size="' + o.size + '" fill="' + o.color + '"' +
        (o.anchor ? ' text-anchor="' + o.anchor + '"' : "") + (o.bold ? ' font-weight="600"' : "") +
        (o.rotate ? ' transform="rotate(' + o.rotate + " " + f2(x) + " " + f2(y) + ')"' : "") + ">" + xmlEsc(s) + "</text>");
    },
    clip: function (x, y, w, h) {
      var id = "c" + (++this.nclip);
      this.p.push('<clipPath id="' + id + '"><rect x="' + f2(x) + '" y="' + f2(y) + '" width="' + f2(w) + '" height="' + f2(h) + '"/></clipPath><g clip-path="url(#' + id + ')">');
    },
    unclip: function () { this.p.push("</g>"); },
    svg: function () {
      return '<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="' + this.W + '" height="' + this.H +
        '" viewBox="0 0 ' + this.W + " " + this.H + '" font-family="Helvetica, Arial, sans-serif">\n' + this.p.join("\n") + "\n</svg>\n";
    }
  };
  // vector PDF: page of W x H points, standard Helvetica fonts (text outside
  // Latin-1 printed as '?')
  function pdfStr(s) {
    var out = "";
    for (var i = 0; i < s.length; i++) {
      var c = s.charCodeAt(i);
      if (c === 0x2026) { out += "..."; continue; }
      if (c === 0xd7) { out += "\\327"; continue; }
      if (c === 0xb7) { out += "\\267"; continue; }
      if (c < 32 || c > 126) { out += "?"; continue; }
      var ch = s.charAt(i);
      out += ch === "(" || ch === ")" || ch === "\\" ? "\\" + ch : ch;
    }
    return "(" + out + ")";
  }
  function rgb01(h) { return hexRgb(h).map(function (x) { return (x / 255).toFixed(3); }).join(" "); }
  function PdfRenderer(W, H) { this.W = W; this.H = H; this.ops = []; this.alphas = []; }
  PdfRenderer.prototype = {
    measure: function (s, size, bold) { return measure(s, size, bold); },
    rect: function (x, y, w, h, o) {
      var s = "", yy = this.H - y - h;
      if (o.fill) {
        var al = o.fillOpacity !== undefined && o.fillOpacity < 1 ? o.fillOpacity : null, gs = "";
        if (al !== null) {
          var k = this.alphas.indexOf(al);
          if (k < 0) { this.alphas.push(al); k = this.alphas.length - 1; }
          gs = "/GA" + k + " gs ";
        }
        s += "q " + gs + rgb01(o.fill) + " rg " + f2(x) + " " + f2(yy) + " " + f2(w) + " " + f2(h) + " re f Q\n";
      }
      if (o.stroke) s += rgb01(o.stroke) + " RG " + f2(o.width || 1) + " w [" + (o.dash ? o.dash.join(" ") : "") + "] 0 d " +
        f2(x) + " " + f2(yy) + " " + f2(w) + " " + f2(h) + " re S";
      this.ops.push(s);
    },
    line: function (x1, y1, x2, y2, o) {
      this.ops.push(rgb01(o.stroke) + " RG " + f2(o.width || 1) + " w 0 J [" + (o.dash ? o.dash.join(" ") : "") + "] 0 d " +
        f2(x1) + " " + f2(this.H - y1) + " m " + f2(x2) + " " + f2(this.H - y2) + " l S");
    },
    lines: function (color, w, p, cap, dash) {
      var out = [rgb01(color) + " RG " + f2(w) + " w " + (cap === "butt" ? 0 : 1) + " J [" + (dash ? dash.map(f2).join(" ") : "") + "] 0 d"];
      for (var i = 0; i < p.length; i += 4)
        out.push(f2(p[i]) + " " + f2(this.H - p[i + 1]) + " m " + f2(p[i + 2]) + " " + f2(this.H - p[i + 3]) + " l");
      out.push("S");
      this.ops.push(out.join("\n"));
    },
    text: function (x, y, s, o) {
      var w = measure(s, o.size, o.bold), d = o.anchor === "middle" ? w / 2 : o.anchor === "end" ? w : 0;
      var X = x, Y = this.H - y, m;
      if (o.rotate === -90) m = "0 1 -1 0 " + f2(X) + " " + f2(Y - d);
      else if (o.rotate) {
        var a = -o.rotate * Math.PI / 180, c = Math.cos(a), sn = Math.sin(a);
        m = c.toFixed(4) + " " + sn.toFixed(4) + " " + (-sn).toFixed(4) + " " + c.toFixed(4) + " " + f2(X - d * c) + " " + f2(Y - d * sn);
      } else m = "1 0 0 1 " + f2(X - d) + " " + f2(Y);
      this.ops.push("BT /" + (o.bold ? "F2" : "F1") + " " + o.size + " Tf " + rgb01(o.color) + " rg " + m + " Tm " + pdfStr(s) + " Tj ET");
    },
    clip: function (x, y, w, h) { this.ops.push("q " + f2(x) + " " + f2(this.H - y - h) + " " + f2(w) + " " + f2(h) + " re W n"); },
    unclip: function () { this.ops.push("Q"); },
    content: function () { return this.ops.join("\n") + "\n"; }
  };
  // PDF file: bytes (Uint8Array); deflate when the platform offers it
  function pdfBytes(W, H, content, deflated, alphas) {
    alphas = alphas || [];
    var enc = new TextEncoder(), stream = deflated || enc.encode(content), parts = [], off = 0, offs = [];
    function add(x) { var b = typeof x === "string" ? enc.encode(x) : x; parts.push(b); off += b.length; }
    var objs = [
      "<< /Type /Catalog /Pages 2 0 R >>",
      "<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
      "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 " + W + " " + H + "] /Resources << /Font << /F1 5 0 R /F2 6 0 R >> " +
        "/ExtGState << " + alphas.map(function (a, k) { return "/GA" + k + " " + (7 + k) + " 0 R"; }).join(" ") + " >> >> /Contents 4 0 R >>",
      null,
      "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>",
      "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>"
    ].concat(alphas.map(function (a) { return "<< /Type /ExtGState /ca " + a + " /CA " + a + " >>"; }));
    add("%PDF-1.4\n%âãÏÓ\n");
    for (var i = 0; i < objs.length; i++) {
      offs.push(off);
      if (i === 3) {
        add("4 0 obj\n<< /Length " + stream.length + (deflated ? " /Filter /FlateDecode" : "") + " >>\nstream\n");
        add(stream);
        add("\nendstream\nendobj\n");
      } else add((i + 1) + " 0 obj\n" + objs[i] + "\nendobj\n");
    }
    var xref = off, x = "xref\n0 " + (objs.length + 1) + "\n0000000000 65535 f \n";
    offs.forEach(function (o) { x += ("0000000000" + o).slice(-10) + " 00000 n \n"; });
    add(x + "trailer\n<< /Size " + (objs.length + 1) + " /Root 1 0 R /Info << /Producer (mumsyn dotplot) >> >>\nstartxref\n" + xref + "\n%%EOF\n");
    var all = new Uint8Array(off), p = 0;
    parts.forEach(function (b) { all.set(b, p); p += b.length; });
    return all;
  }
  function deflate(bytes) {
    if (typeof CompressionStream === "undefined") return Promise.resolve(null);
    try {
      var s = new Blob([bytes]).stream().pipeThrough(new CompressionStream("deflate"));
      return new Response(s).arrayBuffer().then(function (b) { return new Uint8Array(b); }, function () { return null; });
    } catch (e) { return Promise.resolve(null); }
  }
  function renderPdf(st, lay, extra) {
    var r = new PdfRenderer(lay.W, lay.H);
    drawScene(r, st, lay, extra);
    var content = r.content();
    return deflate(new TextEncoder().encode(content)).then(function (z) { return pdfBytes(lay.W, lay.H, content, z, r.alphas); });
  }
  function renderSvg(st, lay) {
    var r = new SvgRenderer(lay.W, lay.H);
    drawScene(r, st, lay);
    return r.svg();
  }

  // ---------- selections: sequence ranges, alignments in a box
  // bases covered by the axis interval [a, b] of one item (edge coordinates): {seq, start, end, flip} or null
  function itemBases(it, a, b) {
    var u = Math.max(Math.min(a, b), it.off), w = Math.min(Math.max(a, b), it.off + it.len);
    if (w - u <= 1e-9) return null;
    var c0 = seqCoord(it, u), c1 = seqCoord(it, w);
    var lo = Math.round(Math.min(c0, c1) * 1e6) / 1e6, hi = Math.round(Math.max(c0, c1) * 1e6) / 1e6;
    var s = Math.max(it.start, Math.floor(lo) + 1), e = Math.min(it.end, Math.ceil(hi));
    return e >= s ? { seq: it.seq, label: it.label, start: s, end: e, flip: it.flip } : null;
  }
  // sequences shown between two axis coordinates, in axis order
  function axisRanges(ax, a, b) {
    var lo = Math.min(a, b), hi = Math.max(a, b);
    return visibleItems(ax, lo, hi).map(function (it) { return itemBases(it, lo, hi); }).filter(Boolean);
  }
  // one sequence range: the item at the middle of the interval (an alignment or a part of one)
  function midRange(ax, a, b) {
    return itemBases(itemAt(ax, Math.max(0, Math.min(ax.total - 1e-9, (a + b) / 2))), a, b);
  }
  // part [t0, t1] of a segment inside the box (Liang-Barsky), or null
  function clipSeg(x0, y0, x1, y1, b) {
    var t0 = 0, t1 = 1, dx = x1 - x0, dy = y1 - y0;
    var p = [-dx, dx, -dy, dy], q = [x0 - b.x0, b.x1 - x0, y0 - b.y0, b.y1 - y0];
    for (var k = 0; k < 4; k++) {
      if (p[k] === 0) { if (q[k] < 0) return null; continue; }
      var r = q[k] / p[k];
      if (p[k] < 0) { if (r > t1) return null; if (r > t0) t0 = r; }
      else { if (r < t0) return null; if (r < t1) t1 = r; }
    }
    return t1 > t0 || (t1 === t0 && dx === 0 && dy === 0) ? [t0, t1] : null;
  }
  // alignment i: genome coordinates of both sides (x / y as drawn: query on x when the pair is swapped)
  function alnRec(st, i) {
    var A = st.A, n = st.names, o = i * 12, sw = st.M.swap;
    var r = { name: n[A[o + 5]], start: A[o + 6], end: A[o + 7] }, q = { name: n[A[o + 8]], start: A[o + 9], end: A[o + 10] };
    return { i: i, x: sw ? q : r, y: sw ? r : q, same: !!A[o + 11], idy: A[o + 4] / 100, len: A[o + 7] - A[o + 6] + 1,
             seg: [A[o], A[o + 1], A[o + 2], A[o + 3]] };
  }
  // alignments (passing the filters) crossing the box: [{i, t0, t1, x: range, y: range}] (ranges of the part inside)
  function alnsInBox(st, b) {
    var A = st.A, res = [];
    for (var i = 0; i < st.nA; i++) {
      if (!keep(st, i)) continue;
      var o = i * 12, c = clipSeg(A[o], A[o + 1], A[o + 2], A[o + 3], b);
      if (!c) continue;
      var rec = alnPart(st, i, c[0], c[1]);
      if (rec.x && rec.y) res.push(rec);
    }
    return res;
  }
  function alnPart(st, i, t0, t1) {
    var A = st.A, o = i * 12, dx = A[o + 2] - A[o], dy = A[o + 3] - A[o + 1];
    var X0 = A[o] + dx * t0, X1 = A[o] + dx * t1, Y0 = A[o + 1] + dy * t0, Y1 = A[o + 1] + dy * t1;
    var rec = alnRec(st, i), whole = t0 <= 1e-9 && t1 >= 1 - 1e-9;
    var x = whole ? { seq: rec.x.name, start: rec.x.start, end: rec.x.end } : midRange(st.AX, X0, X1);
    var y = whole ? { seq: rec.y.name, start: rec.y.start, end: rec.y.end } : midRange(st.AY, Y0, Y1);
    return { i: i, t0: t0, t1: t1, whole: whole, x: x, y: y, same: rec.same, idy: rec.idy, len: rec.len };
  }

  // ---------- sequences
  var COMP = (function () {
    var m = {}, a = "ACGTUMRWSYKVHDBNacgtumrwsykvhdbn", b = "TGCAAKYWSRMBDHVNtgcaakywsrmbdhvn";
    for (var i = 0; i < a.length; i++) m[a[i]] = b[i];
    return m;
  })();
  function revcomp(s) {
    var o = new Array(s.length);
    for (var i = 0, n = s.length; i < n; i++) o[n - 1 - i] = COMP[s[i]] || s[i];
    return o.join("");
  }
  function fastaRecord(header, seq, width) {
    width = width || 60;
    var out = [">" + header];
    for (var i = 0; i < seq.length; i += width) out.push(seq.slice(i, i + width));
    if (!seq.length) out.push("");
    return out.join("\n") + "\n";
  }
  // ---------- gzip in JavaScript (RFC 1951, 1952): one member or several (bgzip, BAM). The browser's own
  // DecompressionStream stops at the end of the first member, and older browsers do not have it.
  var GZ = (function () {
    var LB = [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258];
    var LE = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0];
    var DB = [1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097,
              6145, 8193, 12289, 16385, 24577];
    var DE = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13];
    var ORD = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15], FAST = 9, WIN = 32768;
    function bad(what) { return new Error("gzip 数据损坏（" + what + "）"); }
    // canonical Huffman code: symbols by code length; codes up to FAST bits in a lookup table (len << 10 | symbol)
    function table(lens, n) {
      var count = new Uint16Array(16), offs = new Uint16Array(16), sym = new Uint16Array(n), fast = new Uint16Array(1 << FAST), i;
      for (i = 0; i < n; i++) count[lens[i]]++;
      count[0] = 0;
      for (i = 1; i < 16; i++) offs[i] = offs[i - 1] + count[i - 1];
      for (i = 0; i < n; i++) if (lens[i]) sym[offs[lens[i]]++] = i;
      var code = 0, k = 0;
      for (var len = 1; len <= 15; len++) {
        for (var c = 0; c < count[len]; c++, k++, code++) {
          if (len > FAST) continue;
          var rev = 0, x = code;                 // the code is sent from its most significant bit
          for (var b = 0; b < len; b++) { rev = (rev << 1) | (x & 1); x >>= 1; }
          for (var j = rev; j < (1 << FAST); j += 1 << len) fast[j] = (len << 10) | sym[k];
        }
        code <<= 1;
      }
      return { count: count, sym: sym, fast: fast };
    }
    var FIXL, FIXD;
    (function () {
      var l = new Uint8Array(288), d = new Uint8Array(30), i;
      for (i = 0; i < 288; i++) l[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8;
      for (i = 0; i < 30; i++) d[i] = 5;
      FIXL = table(l, 288); FIXD = table(d, 30);
    })();
    // bits are read from the input past its end as zeros (at most a few bytes: a code may be shorter than FAST)
    function need(s, n) {
      while (s.cnt < n) {
        if (s.pos >= s.end + 4) throw new Error("gzip 文件不完整");
        s.buf |= (s.pos < s.end ? s.inp[s.pos] : 0) << s.cnt;
        s.pos++; s.cnt += 8;
      }
    }
    function bits(s, n) {
      if (!n) return 0;
      need(s, n);
      var v = s.buf & ((1 << n) - 1);
      s.buf >>>= n; s.cnt -= n;
      return v;
    }
    function decode(s, t) {
      need(s, FAST);
      var e = t.fast[s.buf & ((1 << FAST) - 1)];
      if (e) { s.buf >>>= e >> 10; s.cnt -= e >> 10; return e & 1023; }
      var code = 0, first = 0, index = 0;
      for (var len = 1; len <= 15; len++) {
        code |= bits(s, 1);
        var cnt = t.count[len];
        if (code - cnt < first) return t.sym[index + (code - first)];
        index += cnt; first += cnt; first <<= 1; code <<= 1;
      }
      throw bad("编码");
    }
    function toByte(s) {                          // to a byte boundary; the whole bytes in the bit buffer go back
      s.buf >>>= s.cnt & 7; s.cnt -= s.cnt & 7;
      s.pos -= s.cnt >> 3; s.buf = 0; s.cnt = 0;
    }
    function dynamic(s) {
      var nlen = bits(s, 5) + 257, ndist = bits(s, 5) + 1, ncode = bits(s, 4) + 4, i;
      if (nlen > 286 || ndist > 30) throw bad("表");
      var cl = new Uint8Array(19);
      for (i = 0; i < ncode; i++) cl[ORD[i]] = bits(s, 3);
      var ct = table(cl, 19), all = new Uint8Array(nlen + ndist);
      for (i = 0; i < nlen + ndist;) {
        var sym = decode(s, ct);
        if (sym < 16) { all[i++] = sym; continue; }
        var rep, val = 0;
        if (sym === 16) { if (!i) throw bad("表"); val = all[i - 1]; rep = 3 + bits(s, 2); }
        else if (sym === 17) rep = 3 + bits(s, 3);
        else rep = 11 + bits(s, 7);
        if (i + rep > nlen + ndist) throw bad("表");
        while (rep--) all[i++] = val;
      }
      if (!all[256]) throw bad("表");
      s.lt = table(all.subarray(0, nlen), nlen);
      s.dt = table(all.subarray(nlen), ndist);
    }
    // inflate until the last block of the deflate stream ends (true) or the output reaches limit (false: call again)
    function run(s, limit) {
      var out = s.out;
      for (;;) {
        if (s.mode === 3) return true;
        if (s.op >= limit) return false;
        if (s.mode === 0) {                       // block header
          s.last = bits(s, 1);
          var type = bits(s, 2);
          if (type === 0) {
            toByte(s);
            if (s.pos + 4 > s.end) throw new Error("gzip 文件不完整");
            var u = s.inp, n = u[s.pos] | (u[s.pos + 1] << 8), nn = u[s.pos + 2] | (u[s.pos + 3] << 8);
            if ((n ^ 0xffff) !== nn) throw bad("块");
            s.pos += 4; s.rem = n; s.mode = 2;
          } else if (type === 1) { s.lt = FIXL; s.dt = FIXD; s.mode = 1; }
          else if (type === 2) { dynamic(s); s.mode = 1; }
          else throw bad("块");
          continue;
        }
        if (s.mode === 2) {                       // stored block
          var k = Math.min(s.rem, out.length - s.op);
          if (s.pos + k > s.end) throw new Error("gzip 文件不完整");
          out.set(s.inp.subarray(s.pos, s.pos + k), s.op);
          s.op += k; s.pos += k; s.rem -= k;
          if (!s.rem) s.mode = s.last ? 3 : 0;
          continue;
        }
        var lt = s.lt, dt = s.dt;
        while (s.op < limit) {
          var c = decode(s, lt);
          if (c < 256) { out[s.op++] = c; continue; }
          if (c === 256) { s.mode = s.last ? 3 : 0; break; }
          c -= 257;
          if (c >= 29) throw bad("长度");
          var len = LB[c] + bits(s, LE[c]), d = decode(s, dt);
          if (d >= 30) throw bad("距离");
          var dist = DB[d] + bits(s, DE[d]);
          if (dist > s.op) throw bad("距离");
          for (var f = s.op - dist, e = s.op + len; s.op < e;) out[s.op++] = out[f++];
        }
      }
    }
    // the gzip header at s.pos (byte aligned); false when there is no gzip member there
    function header(s) {
      var u = s.inp, p = s.pos;
      if (p + 10 > s.end || u[p] !== 0x1f || u[p + 1] !== 0x8b) return false;
      if (u[p + 2] !== 8) throw new Error("不支持的压缩方法");
      var flg = u[p + 3];
      p += 10;
      if (flg & 4) p += 2 + (u[p] | (u[p + 1] << 8));
      if (flg & 8) { while (p < s.end && u[p]) p++; p++; }
      if (flg & 16) { while (p < s.end && u[p]) p++; p++; }
      if (flg & 2) p += 2;
      if (p > s.end) throw new Error("gzip 文件不完整");
      s.pos = p; s.mode = 0; s.buf = 0; s.cnt = 0;
      return true;
    }
    function state(inp, out) {
      return { inp: inp, pos: 0, end: inp.length, buf: 0, cnt: 0, out: out, op: 0, mode: 0, last: 0, lt: null, dt: null, rem: 0 };
    }
    // Gunzip(bytes).next(): the next piece of the output (a new Uint8Array), null at the end
    function Gunzip(inp, chunk) {
      this.cap = WIN + Math.max(1 << 16, chunk || 1 << 22);
      this.s = state(inp, new Uint8Array(this.cap + 258));
      this.limit = this.cap;
      this.from = 0; this.inMember = false; this.members = 0; this.done = false;
    }
    Gunzip.prototype.next = function () {
      var s = this.s;
      while (!this.done) {
        if (!this.inMember) {
          if (s.pos < s.end && header(s)) { this.inMember = true; this.members++; }
          else {
            for (var p = s.pos; p < s.end; p++) if (s.inp[p]) throw new Error(this.members ? "gzip 文件末尾有多余的数据" : "不是 gzip 文件");
            this.done = true;
            break;
          }
        }
        if (run(s, this.limit)) {
          toByte(s);
          s.pos += 8;                             // CRC32 and size
          if (s.pos > s.end) throw new Error("gzip 文件不完整");
          this.inMember = false;
          if (s.op < this.limit) continue;
        }
        return this.take();
      }
      return s.op > this.from ? this.take() : null;
    };
    Gunzip.prototype.take = function () {
      var s = this.s, piece = s.out.slice(this.from, s.op);
      if (s.op > WIN) { s.out.copyWithin(0, s.op - WIN, s.op); s.op = WIN; }
      this.from = s.op;
      return piece;
    };
    // one member (a BGZF block) into out from offset 0: the number of bytes
    function member(inp, out) {
      var s = state(inp, out);
      if (!header(s)) throw new Error("不是 gzip 数据");
      if (!run(s, out.length)) throw bad("块太大");
      return s.op;
    }
    function isGzip(u) { return u.length >= 2 && u[0] === 0x1f && u[1] === 0x8b; }
    // BGZF (bgzip, BAM): a gzip member with the extra field BC: the size of every block is known
    function bgzfSize(u, p) {
      if (p + 18 > u.length || u[p] !== 0x1f || u[p + 1] !== 0x8b || !(u[p + 3] & 4)) return 0;
      var xlen = u[p + 10] | (u[p + 11] << 8), q = p + 12, e = q + xlen;
      while (q + 4 <= e && q + 4 <= u.length) {
        var sl = u[q + 2] | (u[q + 3] << 8);
        if (u[q] === 66 && u[q + 1] === 67 && sl === 2) return (u[q + 4] | (u[q + 5] << 8)) + 1;
        q += 4 + sl;
      }
      return 0;
    }
    return { Gunzip: Gunzip, member: member, isGzip: isGzip, bgzfSize: bgzfSize };
  })();

  // ---------- files read in pieces (File, Blob): plain, gzip, bgzip. sink.data(bytes) gets the content in order;
  // sink.block(coff, uoff) the start of every bgzip block (compressed and uncompressed offsets); sink.reset() when
  // reading starts again from the beginning (the browser's decompressor gave up). progress(fraction).
  function blobBytes(b) {
    if (b.arrayBuffer) return b.arrayBuffer().then(function (a) { return new Uint8Array(a); });
    return new Promise(function (res, rej) {
      var r = new FileReader();
      r.onload = function () { res(new Uint8Array(r.result)); };
      r.onerror = function () { rej(r.error || new Error("无法读取文件")); };
      r.readAsArrayBuffer(b);
    });
  }
  var pause = (function () {
    if (typeof MessageChannel === "undefined") return function () { return new Promise(function (r) { setTimeout(r, 0); }); };
    var ch = new MessageChannel(), q = [];
    ch.port1.onmessage = function () { var f = q.shift(); if (f) f(); };
    if (ch.port1.unref) ch.port1.unref();
    return function () { return new Promise(function (r) { q.push(r); ch.port2.postMessage(0); }); };
  })();
  var PIECE = 1 << 23;
  function readBlob(blob, sink, progress) {
    return blobBytes(blob.slice(0, 1 << 16)).then(function (head) {
      if (!GZ.isGzip(head)) return readPlain(blob, sink, progress);
      if (GZ.bgzfSize(head, 0)) return readBgzf(blob, sink, progress);
      return readGzip(blob, sink, progress);
    });
  }
  function readPlain(blob, sink, progress) {
    var pos = 0;
    function step() {
      if (pos >= blob.size) return Promise.resolve();
      return blobBytes(blob.slice(pos, pos + PIECE)).then(function (b) {
        pos += b.length;
        if (!b.length) throw new Error("无法读取文件");
        sink.data(b);
        if (progress) progress(pos / blob.size);
        return step();
      });
    }
    return step();
  }
  function readBgzf(blob, sink, progress) {
    var pos = 0, upos = 0, out = new Uint8Array(65536 + 1024);
    function step() {
      if (pos >= blob.size) return Promise.resolve();
      return blobBytes(blob.slice(pos, pos + PIECE + 65536)).then(function (b) {
        var p = 0;
        while (p < b.length) {
          var sz = GZ.bgzfSize(b, p);
          if (!sz) {
            for (var z = p; z < b.length; z++) if (b[z]) throw new Error("bgzip 文件损坏（位置 " + (pos + p) + "）");
            p = b.length; break;
          }
          if (p + sz > b.length) {
            if (p === 0) throw new Error("bgzip 文件不完整");
            break;
          }
          if (sink.block) sink.block(pos + p, upos);
          var n = GZ.member(b.subarray(p, p + sz), out);
          if (n) sink.data(out.slice(0, n));
          upos += n; p += sz;
        }
        pos += p;
        if (progress) progress(pos / blob.size);
        return pause().then(step);
      });
    }
    return step();
  }
  // gzip: the browser's decompressor when it has one, checked against the size in the last member; otherwise (or
  // when it stops early: several members) the JavaScript one, the whole compressed file in memory
  function readGzip(blob, sink, progress) {
    function js() {
      return blobBytes(blob).then(function (u) {
        var g = new GZ.Gunzip(u), t = Date.now(), n = 0;
        function step() {
          for (;;) {
            var b = g.next();
            if (!b) return Promise.resolve();
            sink.data(b);
            n += b.length;
            if (progress) progress(Math.min(0.99, g.s.pos / u.length));
            if (Date.now() - t > 60) { t = Date.now(); return pause().then(step); }
          }
        }
        return step();
      });
    }
    if (typeof DecompressionStream === "undefined" || !blob.stream || blob.size < 64) return js();
    return blobBytes(blob.slice(blob.size - 4)).then(function (tail) {
      var isize = (tail[0] | (tail[1] << 8) | (tail[2] << 16) | (tail[3] << 24)) >>> 0, total = 0, got = 0;
      var reader;
      try { reader = blob.stream().pipeThrough(new DecompressionStream("gzip")).getReader(); } catch (e) { return js(); }
      function step() {
        return reader.read().then(function (r) {
          if (r.done) return;
          total += r.value.length; got++;
          try { sink.data(r.value); } catch (e) { e.fromSink = true; throw e; }
          if (progress) progress(null);
          return step();
        });
      }
      return step().then(function () {
        if (total % 4294967296 !== isize) throw new Error("again");
      }).catch(function (e) {
        if (e && e.fromSink) throw e;
        if (sink.reset) sink.reset();
        return js();
      });
    });
  }

  // A FASTA file read in the browser (File, Blob): one pass builds an index (length of every sequence and the
  // position in the file of every CP-th base), then any range is read with a slice of the file. bgzip: the
  // blocks are indexed too (random access, like samtools faidx); gzip: the bases are kept in memory.
  var CP = 1 << 20;
  function indexFasta(blob, progress) {
    var idx = { blob: blob, gz: false, bgzf: null, seqs: {}, names: [], size: blob.size };
    var pos = 0, cur = null, inHeader = false, lineStart = true, header = "", td = new TextDecoder(), BLK = 1 << 22;
    var bcoff = [], buoff = [];
    function put(b, k, e) {                      // gzip: keep the bases in 4 MB blocks
      while (k < e) {
        var blk = cur.blocks[cur.blocks.length - 1];
        if (!blk || cur.fill === BLK) { blk = new Uint8Array(BLK); cur.blocks.push(blk); cur.fill = 0; }
        var n = Math.min(e - k, BLK - cur.fill);
        blk.set(b.subarray(k, k + n), cur.fill);
        cur.fill += n; k += n;
      }
    }
    function chunk(b) {
      var n = b.length, k = 0;
      while (k < n) {
        if (lineStart && !inHeader && b[k] === 62) { inHeader = true; header = ""; cur = null; lineStart = false; k++; continue; }
        lineStart = false;
        var nl = b.indexOf(10, k), end = nl < 0 ? n : nl;
        if (inHeader) {
          if (header.length < 4096) header += td.decode(b.subarray(k, Math.min(end, k + 4096)));
          if (nl < 0) { k = n; continue; }
          var name = header.replace(/\r$/, "").trim().split(/\s+/)[0] || "";
          cur = { name: name, len: 0, cps: [], blocks: idx.gz && !idx.bgzf ? [] : null, fill: 0 };
          if (!(name in idx.seqs)) idx.names.push(name);
          idx.seqs[name] = cur;
          inHeader = false; lineStart = true; k = nl + 1;
          continue;
        }
        var e2 = end;
        while (e2 > k && b[e2 - 1] === 13) e2--;
        var cnt = e2 - k;
        if (cur && cnt > 0) {
          for (var nx = Math.ceil(cur.len / CP) * CP; nx < cur.len + cnt; nx += CP) cur.cps.push(pos + k + (nx - cur.len));
          if (cur.blocks) put(b, k, e2);
          cur.len += cnt;
        }
        if (nl < 0) k = n; else { lineStart = true; k = nl + 1; }
      }
      pos += n;
    }
    return blobBytes(blob.slice(0, 1 << 16)).then(function (head) {
      idx.gz = GZ.isGzip(head);
      if (idx.gz && GZ.bgzfSize(head, 0)) idx.bgzf = { coff: bcoff, uoff: buoff };
      return readBlob(blob, {
        data: chunk,
        block: function (c, u) { bcoff.push(c); buoff.push(u); },
        reset: function () { pos = 0; cur = null; inHeader = false; lineStart = true; idx.seqs = {}; idx.names = []; }
      }, progress && function (f) { progress(f, pos); });
    }).then(function () {
      if (!idx.names.length) throw new Error("没有序列：不是 FASTA 文件");
      if (idx.bgzf) { idx.bgzf.end = pos; idx.bgzf.coff.push(blob.size); }
      return idx;
    });
  }
  // the uncompressed bytes [u, ...) of a bgzip file, at least `want` of them (fewer at the end of the file)
  function bgzfRead(idx, u, want) {
    var co = idx.bgzf.coff, uo = idx.bgzf.uoff, lo = 0, hi = uo.length - 1;
    while (lo < hi) { var mid = (lo + hi + 1) >> 1; if (uo[mid] <= u) lo = mid; else hi = mid - 1; }
    var last = lo;
    while (last + 1 < uo.length && uo[last + 1] < u + want) last++;
    return blobBytes(idx.blob.slice(co[lo], co[last + 1])).then(function (b) {
      var parts = [], tot = 0, p = 0, out = new Uint8Array(65536 + 1024);
      while (p < b.length) {
        var sz = GZ.bgzfSize(b, p);
        if (!sz || p + sz > b.length) break;
        var n = GZ.member(b.subarray(p, p + sz), out);
        parts.push(out.slice(0, n)); tot += n; p += sz;
      }
      var all = new Uint8Array(tot), q = 0;
      parts.forEach(function (x) { all.set(x, q); q += x.length; });
      return all.subarray(u - uo[lo]);
    });
  }
  // bases start..end (1-based, inclusive, forward strand) of a sequence of an index -> Promise<string>
  function readSeq(idx, name, start, end) {
    var s = idx.seqs[name];
    if (!s) return Promise.reject(new Error("文件中没有序列 " + name));
    start = Math.max(1, Math.floor(start)); end = Math.min(s.len, Math.floor(end));
    if (end < start) return Promise.resolve("");
    var need = end - start + 1, out = new Uint8Array(need), got = 0;
    if (s.blocks) {
      var BLK = 1 << 22, p = start - 1;
      while (got < need) {
        var blk = s.blocks[Math.floor(p / BLK)], o = p % BLK, n = Math.min(need - got, BLK - o);
        out.set(blk.subarray(o, o + n), got); got += n; p += n;
      }
      return Promise.resolve(new TextDecoder().decode(out));
    }
    var ci = Math.floor((start - 1) / CP), off = s.cps[ci], skip = start - 1 - ci * CP;
    function step() {
      var want = Math.min(Math.max(1 << 16, Math.ceil((skip + need - got) * 1.03) + 4096), 1 << 26);
      var read = idx.bgzf ? bgzfRead(idx, off, want) : blobBytes(idx.blob.slice(off, off + want));
      return read.then(function (b) {
        var k = 0;
        if (!b.length) throw new Error("读到 " + name + ":" + end + " 之前文件就结束了");
        for (; k < b.length && got < need; k++) {
          var c = b[k];
          if (c === 10 || c === 13) continue;
          if (c === 62) throw new Error("读取后文件被修改了");
          if (skip > 0) { skip--; continue; }
          out[got++] = c;
        }
        off += b.length;
        return got < need ? step() : new TextDecoder().decode(out);
      });
    }
    return step();
  }

  // ---------- base-level alignment of two sequences: affine gaps, free end gaps, in a band around the diagonal
  function alignBases(a, b, band) {
    var n = a.length, m = b.length;
    if (!n || !m) return null;
    var MA = 2, MI = -3, GO = -6, GE = -2, NEG = -1e9;
    var w = Math.max(16, band || 0, Math.abs(n - m) + 32);
    var W = 2 * w + 1, slope = m / n;
    if (n * W > 4e7) return null;
    var lo = function (i) { return Math.round(i * slope) - w; };
    var tb = new Uint8Array((n + 1) * W);
    var Hp = new Float64Array(W), Ep = new Float64Array(W), Fp = new Float64Array(W);
    var Hc = new Float64Array(W), Ec = new Float64Array(W), Fc = new Float64Array(W);
    var A = a.toUpperCase(), B = b.toUpperCase();
    var l0 = lo(0);
    for (var k = 0; k < W; k++) { var j0 = l0 + k; Hp[k] = j0 >= 0 && j0 <= m ? 0 : NEG; Ep[k] = Fp[k] = NEG; tb[k] = 3; }
    var best = NEG, bi = 0, bj = 0;
    if (l0 + W - 1 >= m) { best = 0; bi = 0; bj = m; }
    for (var i = 1; i <= n; i++) {
      var li = lo(i), lp = lo(i - 1), ai = A.charCodeAt(i - 1), row = i * W;
      for (k = 0; k < W; k++) {
        var j = li + k, t = 0;
        if (j < 0 || j > m) { Hc[k] = Ec[k] = Fc[k] = NEG; tb[row + k] = 0; continue; }
        if (j === 0) { Hc[k] = 0; Ec[k] = Fc[k] = NEG; tb[row + k] = 3; continue; }     // free start: a prefix unaligned
        // E: gap in a (b[j-1] against a gap), from the left cell of this row
        var kl = k - 1, e = NEG;
        if (kl >= 0) { var eo = Hc[kl] + GO, ee = Ec[kl] + GE; if (ee >= eo) { e = ee; t |= 4; } else e = eo; }
        // F: gap in b (a[i-1] against a gap), from the cell above
        var ku = j - lp, f = NEG;
        if (ku >= 0 && ku < W) { var fo = Hp[ku] + GO, fe = Fp[ku] + GE; if (fe >= fo) { f = fe; t |= 8; } else f = fo; }
        // diagonal
        var kd = j - 1 - lp, d = NEG;
        if (kd >= 0 && kd < W && Hp[kd] > NEG / 2) {
          var bj1 = B.charCodeAt(j - 1);
          d = Hp[kd] + (ai === bj1 && ai !== 78 ? MA : MI);
        }
        var hv = d, src = 0;
        if (e > hv) { hv = e; src = 1; }
        if (f > hv) { hv = f; src = 2; }
        Hc[k] = hv; Ec[k] = e; Fc[k] = f; tb[row + k] = t | src;
        if ((j === m || i === n) && hv > best) { best = hv; bi = i; bj = j; }       // free end gaps
      }
      var x;
      x = Hp; Hp = Hc; Hc = x; x = Ep; Ep = Ec; Ec = x; x = Fp; Fp = Fc; Fc = x;
    }
    if (best <= NEG / 2) return null;
    // trace back from the best end cell
    var ra = [], rb = [], i2 = bi, j2 = bj, state = tb[bi * W + (bj - lo(bi))] & 3, mt = 0, mm = 0, gp = 0, go = 0;
    while (i2 > 0 && j2 > 0) {
      var cell = tb[i2 * W + (j2 - lo(i2))];
      if (state === 3) break;
      if (state === 0) {
        var ca = a[i2 - 1], cb = b[j2 - 1];
        ra.push(ca); rb.push(cb);
        if (ca.toUpperCase() === cb.toUpperCase() && ca.toUpperCase() !== "N") mt++; else mm++;
        i2--; j2--;
        state = i2 > 0 && j2 > 0 ? tb[i2 * W + (j2 - lo(i2))] & 3 : 3;
      } else if (state === 1) {
        ra.push("-"); rb.push(b[j2 - 1]); gp++;
        var ext = cell & 4;
        j2--;
        if (!ext) { go++; state = j2 > 0 ? tb[i2 * W + (j2 - lo(i2))] & 3 : 3; }
      } else {
        ra.push(a[i2 - 1]); rb.push("-"); gp++;
        var ext2 = cell & 8;
        i2--;
        if (!ext2) { go++; state = i2 > 0 && j2 >= 0 ? (j2 === 0 ? 3 : tb[i2 * W + (j2 - lo(i2))] & 3) : 3; }
      }
    }
    var cols = mt + mm + gp;
    return { a: ra.reverse().join(""), b: rb.reverse().join(""), a0: i2, a1: bi, b0: j2, b1: bj, matches: mt, mismatches: mm,
             gaps: gp, gapOpens: go, columns: cols, identity: cols ? 100 * mt / cols : 0 };
  }

  return { makeState: makeState, layout: layout, drawScene: drawScene, CanvasRenderer: CanvasRenderer, SvgRenderer: SvgRenderer,
           PdfRenderer: PdfRenderer, pdfBytes: pdfBytes, renderPdf: renderPdf, renderSvg: renderSvg, nearest: nearest,
           segInfo: segInfo, regionRange: regionRange, posText: posText, itemAt: itemAt, fmtBp: fmtBp, parsePos: parsePos,
           countVisible: countVisible, axisRanges: axisRanges, midRange: midRange, clipSeg: clipSeg, alnRec: alnRec,
           alnsInBox: alnsInBox, alnPart: alnPart, keep: keep, alnOf: alnOf, revcomp: revcomp, fastaRecord: fastaRecord,
           indexFasta: indexFasta, readSeq: readSeq, alignBases: alignBases, seqCoord: seqCoord, axisCoord: axisCoord, CP: CP,
           GZ: GZ, readBlob: readBlob, blobBytes: blobBytes, pause: pause, thin: thin, mapAln: mapAln, useWindow: useWindow,
           useBase: useBase, viewKey: viewKey, viewCounts: viewCounts, approxFlags: approxFlags, drawnIds: drawnIds,
           alnId: alnId, crc32hex: crc32hex, SESSION: "genoastra-dotplot-session", LEGACY_SESSION: "mummer-x-dotplot-session" };
})();
if (typeof module !== "undefined") module.exports = DotPlot;

// ---------- page: the dot plot of the data D. A page of mumsyn dotplot has D in the page (script #dotdata) and
// shows it at once; the GenoAstra viewer builds D from alignment files and calls DotPlotPage.mount(D, options).
var DotPlotPage = typeof document === "undefined" ? null : (function () {
  "use strict";
  var DP = DotPlot, D = null, active = true, onFasta = null, same = false;
  function el(id) { return document.getElementById(id); }
  function h(tag, attrs) {
    var e = document.createElement(tag), kids = Array.prototype.slice.call(arguments, 2);
    for (var k in attrs || {}) {
      var v = attrs[k];
      if (v === null || v === undefined || v === false) continue;
      if (k === "text") e.textContent = v;
      else if (k === "class") e.className = v;
      else if (k.slice(0, 2) === "on") e.addEventListener(k.slice(2), v);
      else e.setAttribute(k, v === true ? "" : String(v));
    }
    kids.forEach(function add(c) {
      if (c === null || c === undefined || c === false) return;
      if (Array.isArray(c)) c.forEach(add);
      else e.appendChild(typeof c === "object" ? c : document.createTextNode(String(c)));
    });
    return e;
  }
  function clear(e) { while (e.firstChild) e.removeChild(e.firstChild); }
  var st = null, cv = el("cv"), ctx = cv.getContext("2d"), tip = el("tip");
  var mini = el("mini"), mctx = mini.getContext("2d"), miniBase = null, miniDirty = true, miniDrag = false;
  var side = el("side"), sideBody = el("sidebody");
  var lay = null, links = [], hist = [], drag = null, pending = false, hover = null;
  var tool = "zoom", sel = null, srcs = { x: null, y: null }, server = null;
  var full = null, FA = {};
  var BASE_MAX = 10000, EXTRACT_MAX = 200e6, SHOW_MAX = 200000;
  function loc(r) { return r.seq + ":" + r.start.toLocaleString("en-US") + "-" + r.end.toLocaleString("en-US"); }
  function base(p) { return p ? String(p).split(/[\\/]/).pop() : ""; }

  // ---- layout and drawing
  function size() {
    var avail = document.documentElement.clientWidth - 24, wide = avail >= 1000 && !side.hidden;
    var W = Math.max(520, Math.min(1400, avail - (wide ? (avail >= 1500 ? 600 : 432) : 0)));
    lay = DP.layout(st, W);
    var dpr = window.devicePixelRatio || 1;
    cv.width = Math.round(lay.W * dpr); cv.height = Math.round(lay.H * dpr);
    cv.style.width = lay.W + "px"; cv.style.height = lay.H + "px";
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    var mw = 168, mh = Math.max(60, Math.min(240, Math.round(mw * lay.PH / lay.PW)));
    st.mini = { w: mw, h: mh };
    mini.width = Math.round(mw * dpr); mini.height = Math.round(mh * dpr);
    mini.style.width = mw + "px"; mini.style.height = mh + "px";
    mini.style.left = (lay.L + lay.PW - mw - 8) + "px"; mini.style.top = (lay.T + 8) + "px";
    mctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    miniDirty = true;
  }
  function draw() {
    pending = false;
    var r = new DP.CanvasRenderer(ctx);
    ctx.clearRect(0, 0, lay.W, lay.H);
    DP.drawScene(r, st, lay, function (r2, px, py) {
      r2.clip(lay.L, lay.T, lay.PW, lay.PH);
      if (sel && sel.kind === "region") {
        var b = sel.box;
        r2.rect(px(b.x0), py(b.y1), (b.x1 - b.x0) * lay.PW / (st.view.x1 - st.view.x0), (b.y1 - b.y0) * lay.PH / (st.view.y1 - st.view.y0),
                { fill: "#eb6834", fillOpacity: 0.07, stroke: "#c94908", width: 1.4, dash: [5, 3] });
      }
      if (sel && sel.kind === "aln") {
        var s = DP.alnRec(st, sel.i).seg;
        r2.lines("#0b0b0b", st.opts.lw + 4, [px(s[0]), py(s[1]), px(s[2]), py(s[3])], "round");
        r2.lines("#ffffff", Math.max(1, st.opts.lw), [px(s[0]), py(s[1]), px(s[2]), py(s[3])], "round");
      }
      if (hover !== null) {
        var a = st.seg.arr, o = hover * st.seg.s;
        r2.lines("#0b0b0b", st.opts.lw + 2.5, [px(a[o]), py(a[o + 1]), px(a[o + 2]), py(a[o + 3])], "round");
      }
      r2.unclip();
      if (drag && drag.box) {
        var bx = drag.box, selBox = drag.mode === "select";
        r2.rect(Math.min(bx[0], bx[2]), Math.min(bx[1], bx[3]), Math.abs(bx[2] - bx[0]), Math.abs(bx[3] - bx[1]),
                { fill: selBox ? "#eb6834" : "#2a78d6", fillOpacity: 0.08, stroke: selBox ? "#c94908" : "#2a78d6", width: 1, dash: [4, 3] });
      }
    });
    links = r.links;
    visNote();
    var vc = DP.viewCounts(st), nf = function (n) { return n.toLocaleString("en-US"); };
    el("status").textContent = "横轴 " + st.AX.name + " " + DP.posText(st.AX, st.view.x0) + " – " + DP.posText(st.AX, st.view.x1, true) +
      "　·　纵轴 " + st.AY.name + " " + DP.posText(st.AY, st.view.y0) + " – " + DP.posText(st.AY, st.view.y1, true) +
      "　·　视图内 " + nf(vc.inView) + " 个比对" + (vc.kept < vc.inView ? "，筛选后 " + nf(vc.kept) : "") +
      (vc.drawn < vc.kept ? "，绘制 " + nf(vc.drawn) : "") +
      (vc.partial ? "（页面含 " + nf(st.base.A.length / 12) + " / " + nf(st.total) + " 个）" : "") + (wq.pending ? "，更新中…" : "");
    drawMini();
    scheduleQuery();
  }

  // ---- window queries: a page holding only some of the alignments (too many) gets those of the view from a
  // provider: the viewer (all the alignments read) or the interface (the alignment file of the plot). Their
  // colors are the identity of each alignment (the windows of local identity are those of the page's alignments)
  var prov = null, wq = { seq: 0, timer: 0, pending: false, key: null };
  function scheduleQuery() {
    if (!prov || !st.capped) return;
    var want = st.zoomed() || st.opts.minlen > 0 || st.opts.minidy > 0;
    if (!want) {
      if (st.win || wq.pending) { wq.seq++; wq.pending = false; wq.key = null; clearTimeout(wq.timer); swapData(null); }
      return;
    }
    var key = DP.viewKey(st);
    if ((st.win && st.win.key === key) || wq.key === key) return;
    clearTimeout(wq.timer);
    var my = ++wq.seq, v = st.view, f = { minlen: st.opts.minlen, minidy: st.opts.minidy, budget: st.base.A.length / 12 };
    wq.pending = true; wq.key = key;
    wq.timer = setTimeout(function () {
      Promise.resolve().then(function () { return prov({ x0: v.x0, x1: v.x1, y0: v.y0, y1: v.y1 }, f); }).then(function (w) {
        if (my !== wq.seq || !st) return;
        wq.pending = false; wq.key = null;
        if (w && w.alns) { w.key = key; swapData(w); }
        else { if (st.win) swapData(null); else redraw(); if (w && w.over) flash("视图内比对太多（" + w.over.toLocaleString("en-US") + " 个），显示页面所含的部分"); }
      }).catch(function (e) {
        if (my !== wq.seq) return;
        wq.pending = false; wq.key = null; redraw();
        flash("读取视图内的比对出错：" + (e && e.message || e));
      });
    }, 150);
  }
  // data of the window (w) or of the page (null); the selected alignment kept when it is in both
  function swapData(w) {
    var old = sel && sel.kind === "aln" ? DP.alnRec(st, sel.i) : null;
    if (w) DP.useWindow(st, w); else DP.useBase(st);
    hover = null;
    if (old) {
      var k = -1;
      for (var i = 0; i < st.nA && k < 0; i++) {
        var r = DP.alnRec(st, i);
        if (r.same === old.same && r.x.name === old.x.name && r.x.start === old.x.start && r.x.end === old.x.end &&
            r.y.name === old.y.name && r.y.start === old.y.start && r.y.end === old.y.end) k = i;
      }
      if (k >= 0) sel.i = k; else { sel = null; side.hidden = true; size(); }
    }
    if (pendingSel && selectById(pendingSel)) pendingSel = null;
    redraw(); refreshSide();
  }
  // the alignments of a window from the interface: their sequence coordinates mapped to the axes here
  function windowOf(j, v, f) {
    var n = j.recs.length / 8, S = { x0: [], y0: [], x1: [], y1: [], len: [], fwd: [] }, rec = [], ids = [], inView = 0;
    for (var k = 0; k < n; k++) {
      var o = k * 8, fw = j.recs[o + 6] === 1;
      var m = DP.mapAln(st, j.names[j.recs[o]], j.recs[o + 1], j.recs[o + 2], j.names[j.recs[o + 3]], j.recs[o + 4], j.recs[o + 5], fw);
      if (!m) continue;
      m = m.map(Math.round);
      if (!DP.clipSeg(m[0], m[1], m[2], m[3], v)) continue;
      inView++;
      if (j.recs[o + 2] - j.recs[o + 1] + 1 < f.minlen || j.recs[o + 7] / 100 < f.minidy) continue;
      var i = rec.length;
      rec.push(o); S.x0.push(m[0]); S.y0.push(m[1]); S.x1.push(m[2]); S.y1.push(m[3]);
      S.len.push(j.recs[o + 2] - j.recs[o + 1] + 1); S.fwd.push((m[2] - m[0]) * (m[3] - m[1]) >= 0 ? 1 : 0); ids.push(i);
    }
    var keep = DP.thin(S, ids, v, f.budget), A = [], names = [], nid = Object.create(null);
    function ni(x) { if (!(x in nid)) { nid[x] = names.length; names.push(x); } return nid[x]; }
    keep.forEach(function (i) {
      var o = rec[i], R = j.recs;
      A.push(S.x0[i], S.y0[i], S.x1[i], S.y1[i], R[o + 7], ni(j.names[R[o]]), R[o + 1], R[o + 2], ni(j.names[R[o + 3]]), R[o + 4], R[o + 5], R[o + 6]);
    });
    return { alns: A, names: names, approx: st.D.approx === true ? true : null, inView: inView, kept: ids.length };
  }
  function serverWindows(root, rel) {
    return function (v, f) {
      var rg = function (ax, a, b) { return DP.axisRanges(ax, a, b).map(function (r) { return [r.seq, r.start, r.end]; }); };
      var body = JSON.stringify({ path: rel, swap: !!st.M.swap, min_len: st.M.min_len || 0, min_idy: st.M.min_idy || 0,
                                  x: rg(st.AX, v.x0, v.x1), y: rg(st.AY, v.y0, v.y1) });
      return fetch(root + "_mxg/dotwin", { method: "POST", headers: { "Content-Type": "text/plain" }, body: body })
        .then(function (r) { return r.text().then(function (t) { if (!r.ok) throw new Error(t || ("error " + r.status)); return JSON.parse(t); }); })
        .then(function (j) { return j.over ? { over: j.over } : windowOf(j, v, f); });
    };
  }
  // ---- sessions: the view, filters and selection as a JSON file (mumsyn dotplot --session draws the same figure)
  var pendingSel = null;
  function sessionOf() {
    var v = st.view, M = st.M, o = st.opts;
    var rg = function (ax, a, b) { return DP.axisRanges(ax, a, b).map(function (r) { return [r.seq, r.start, r.end, r.flip ? 1 : 0]; }); };
    var seqs = function (ax) { return ax.items.map(function (it) { return [it.seq, it.start, it.end, it.flip ? 1 : 0]; }); };
    var xr = rg(st.AX, v.x0, v.x1), yr = rg(st.AY, v.y0, v.y1), ids = DP.drawnIds(st, xr, yr), vc = DP.viewCounts(st), se = null;
    if (sel && sel.kind === "aln") se = { kind: "alignment", id: DP.alnId(st, sel.i) };
    else if (sel && sel.kind === "region") se = { kind: "region", x: rg(st.AX, sel.box.x0, sel.box.x1), y: rg(st.AY, sel.box.y0, sel.box.y1),
                                                  box: [sel.box.x0, sel.box.x1, sel.box.y0, sel.box.y1] };
    var page = typeof location !== "undefined" ? String(location.href).replace(/#.*$/, "") : "";
    return { format: DP.SESSION, version: 1, created: new Date().toISOString(),
             program: { name: "GenoAstra", version: M.version || "" },
             data: { title: M.title, file: M.file || "", page: /^(https?|file):/.test(page) ? page : "", src: M.src || null,
                     src_sha256: M.src_sha256 || null, swap: !!M.swap, min_len: M.min_len || 0, min_idy: M.min_idy || 0, total: st.total,
                     x: { name: st.AX.name, sequences: seqs(st.AX) }, y: { name: st.AY.name, sequences: seqs(st.AY) }, fasta: FA },
             view: { x: xr, y: yr, box: [v.x0, v.x1, v.y0, v.y1] },
             options: { color: o.mode, minlen: o.minlen, minidy: o.minidy, lw: o.lw, panel: o.panel, tracks: o.tracks, blocks: o.blocks },
             selection: se,
             drawn: { count: ids.length, crc32: DP.crc32hex(ids.join("\n")), complete: !vc.partial && vc.drawn === vc.kept } };
  }
  function selectById(id) {
    for (var i = 0; i < st.nA; i++) if (DP.alnId(st, i) === id) { selectAln(i); return true; }
    return false;
  }
  function loadSession(s) {
    if (!s || (s.format !== DP.SESSION && s.format !== DP.LEGACY_SESSION)) throw new Error("不是 GenoAstra 点图会话文件");
    var d = s.data || {}, o = s.options || {}, v = s.view || {};
    var seqs = function (ax) { return JSON.stringify(ax.items.map(function (it) { return [it.seq, it.start, it.end, it.flip ? 1 : 0]; })); };
    if ((d.x && d.x.name !== st.AX.name) || (d.y && d.y.name !== st.AY.name)) throw new Error("会话的基因组（" + (d.x || {}).name + " / " + (d.y || {}).name + "）不是这张点图的");
    if (o.color === "identity" || o.color === "strand") { st.opts.mode = o.color; el("color").value = o.color; }
    st.opts.minlen = Math.max(0, +o.minlen || 0); el("minlen").value = String(st.opts.minlen);
    st.opts.minidy = Math.max(0, +o.minidy || 0); el("minidy").value = String(st.opts.minidy);
    if (+o.lw > 0) { st.opts.lw = +o.lw; el("lw").value = String(st.opts.lw); }
    if (typeof o.panel === "boolean") { st.opts.panel = o.panel; el("panel").checked = o.panel; }
    if (typeof o.tracks === "boolean" && !el("tracks").disabled) { st.opts.tracks = o.tracks; el("tracks").checked = o.tracks; }
    if (typeof o.blocks === "boolean" && !el("blocks").disabled) { st.opts.blocks = o.blocks; el("blocks").checked = o.blocks; }
    miniDirty = true; size();
    var same = d.x && d.y && JSON.stringify(d.x.sequences) === seqs(st.AX) && JSON.stringify(d.y.sequences) === seqs(st.AY);
    var spec = function (L) { return (L || []).map(function (r) { return r[0] + ":" + r[1] + "-" + r[2]; }).join(";"); };
    var box = function (b, xr, yr) {
      if (same && b && b.length === 4) return { x0: b[0], x1: b[1], y0: b[2], y1: b[3] };
      var gx = DP.regionRange(st.AX, spec(xr)), gy = DP.regionRange(st.AY, spec(yr));
      return { x0: gx ? gx[0] : 0, x1: gx ? gx[1] : st.AX.total, y0: gy ? gy[0] : 0, y1: gy ? gy[1] : st.AY.total };
    };
    sel = null; side.hidden = true; pendingSel = null;
    setView(box(v.box, v.x, v.y));
    var se = s.selection;
    if (se && se.kind === "alignment" && !selectById(se.id)) pendingSel = se.id;          // after the window query
    else if (se && se.kind === "region") selectRegion(box(se.box, se.x, se.y));
    size(); redraw();
  }
  function saveSession() {
    var j = JSON.stringify(sessionOf(), null, 1);
    save(new Blob([j + "\n"], { type: "application/json" }), (D.meta.file || "dotplot") + ".session.json");
  }

  // path of a file of the job, relative to the page: from the root of the job
  function jobPath(pagePath, rel) {
    var parts = pagePath.split("/").slice(0, -1).map(decodeURIComponent);
    rel.split("/").forEach(function (x) { if (x === "..") parts.pop(); else if (x && x !== ".") parts.push(x); });
    return parts.join("/");
  }
  function redraw() { if (!pending) { pending = true; requestAnimationFrame(draw); } }
  // overview of the whole plot with the current view, while zoomed in
  function renderMiniBase() {
    var w = st.mini.w, hh = st.mini.h, dpr = window.devicePixelRatio || 1, X = st.AX.total, Y = st.AY.total;
    miniBase = document.createElement("canvas");
    miniBase.width = Math.round(w * dpr); miniBase.height = Math.round(hh * dpr);
    var c = miniBase.getContext("2d");
    c.setTransform(dpr, 0, 0, dpr, 0, 0);
    c.fillStyle = "#ffffff"; c.fillRect(0, 0, w, hh);
    c.strokeStyle = st.C.grid; c.lineWidth = 0.6;
    c.beginPath();
    st.AX.items.forEach(function (it) { if (it.off > 0) { c.moveTo(it.off / X * w, 0); c.lineTo(it.off / X * w, hh); } });
    st.AY.items.forEach(function (it) { if (it.off > 0) { c.moveTo(0, hh - it.off / Y * hh); c.lineTo(w, hh - it.off / Y * hh); } });
    c.stroke();
    [1, 0].forEach(function (same) {
      c.strokeStyle = same ? st.C.forward : st.C.reverse; c.lineWidth = 1.3; c.lineCap = "round";
      c.beginPath();
      var A = st.base.A, n = A.length / 12;
      for (var i = 0; i < n; i++) {
        var o = i * 12;
        if (A[o + 11] !== same || A[o + 7] - A[o + 6] + 1 < st.opts.minlen || A[o + 4] / 100 < st.opts.minidy) continue;
        c.moveTo(A[o] / X * w, hh - A[o + 1] / Y * hh); c.lineTo(Math.max(A[o + 2] / X * w, A[o] / X * w + 0.3), hh - A[o + 3] / Y * hh);
      }
      c.stroke();
    });
  }
  function drawMini() {
    var show = st.zoomed();
    mini.style.display = show ? "block" : "none";
    if (!show) return;
    if (miniDirty || !miniBase) { renderMiniBase(); miniDirty = false; }
    var w = st.mini.w, hh = st.mini.h, v = st.view, X = st.AX.total, Y = st.AY.total;
    mctx.clearRect(0, 0, w, hh);
    mctx.drawImage(miniBase, 0, 0, w, hh);
    var rx = v.x0 / X * w, ry = hh - v.y1 / Y * hh, rw = Math.max(3, (v.x1 - v.x0) / X * w), rh = Math.max(3, (v.y1 - v.y0) / Y * hh);
    mctx.fillStyle = "rgba(42,120,214,0.16)"; mctx.fillRect(rx, ry, rw, rh);
    mctx.strokeStyle = "#0b0b0b"; mctx.lineWidth = 1.2; mctx.strokeRect(rx, ry, rw, rh);
    mctx.strokeStyle = st.C.axis; mctx.lineWidth = 1; mctx.strokeRect(0.5, 0.5, w - 1, hh - 1);
  }
  function miniMove(e) {
    var b = mini.getBoundingClientRect(), v = st.view;
    var cx = (e.clientX - b.left) / st.mini.w * st.AX.total, cy = (1 - (e.clientY - b.top) / st.mini.h) * st.AY.total;
    var wx = v.x1 - v.x0, wy = v.y1 - v.y0;
    var x0 = Math.max(0, Math.min(st.AX.total - wx, cx - wx / 2)), y0 = Math.max(0, Math.min(st.AY.total - wy, cy - wy / 2));
    setView({ x0: x0, x1: x0 + wx, y0: y0, y1: y0 + wy }, false);
  }
  mini.addEventListener("mousedown", function (e) { e.preventDefault(); e.stopPropagation(); hist.push(st.view); miniDrag = true; miniMove(e); });

  function setView(v, push) {
    var minSpan = 20;
    var x0 = Math.max(0, Math.min(v.x0, v.x1)), x1 = Math.min(st.AX.total, Math.max(v.x0, v.x1));
    var y0 = Math.max(0, Math.min(v.y0, v.y1)), y1 = Math.min(st.AY.total, Math.max(v.y0, v.y1));
    if (x1 - x0 < minSpan) { var cx = (x0 + x1) / 2; x0 = Math.max(0, cx - minSpan / 2); x1 = Math.min(st.AX.total, x0 + minSpan); }
    if (y1 - y0 < minSpan) { var cy = (y0 + y1) / 2; y0 = Math.max(0, cy - minSpan / 2); y1 = Math.min(st.AY.total, y0 + minSpan); }
    if (push !== false) { hist.push(st.view); if (hist.length > 200) hist.shift(); }
    st.view = { x0: x0, x1: x1, y0: y0, y1: y1 };
    redraw();
  }
  function toData(mx, my) {
    var v = st.view;
    return [v.x0 + (mx - lay.L) / lay.PW * (v.x1 - v.x0), v.y0 + (lay.T + lay.PH - my) / lay.PH * (v.y1 - v.y0)];
  }
  function inPlot(mx, my) { return mx >= lay.L && mx <= lay.L + lay.PW && my >= lay.T && my <= lay.T + lay.PH; }
  function inPanel(mx, my) { return lay.panel && mx >= lay.L && mx <= lay.L + lay.PW && my >= lay.PT && my <= lay.PT + lay.IPH; }
  function zoomAt(mx, my, f, ax) {
    var v = st.view, d = toData(mx, my), nv = { x0: v.x0, x1: v.x1, y0: v.y0, y1: v.y1 };
    if (ax !== "y") { nv.x0 = d[0] - (d[0] - v.x0) * f; nv.x1 = d[0] + (v.x1 - d[0]) * f; }
    if (ax !== "x") { nv.y0 = d[1] - (d[1] - v.y0) * f; nv.y1 = d[1] + (v.y1 - d[1]) * f; }
    if (f > 1) {               // keep the span when it reaches an edge
      var wx = Math.min(st.AX.total, nv.x1 - nv.x0), wy = Math.min(st.AY.total, nv.y1 - nv.y0);
      if (nv.x0 < 0) { nv.x0 = 0; nv.x1 = wx; } if (nv.x1 > st.AX.total) { nv.x1 = st.AX.total; nv.x0 = st.AX.total - wx; }
      if (nv.y0 < 0) { nv.y0 = 0; nv.y1 = wy; } if (nv.y1 > st.AY.total) { nv.y1 = st.AY.total; nv.y0 = st.AY.total - wy; }
    }
    setView(nv, false);
  }
  function zoomAxis() { return el("zax").value || null; }
  function centre() { return [lay.L + lay.PW / 2, lay.T + lay.PH / 2]; }
  function setTool(t) {
    tool = t;
    [["tzoom", "zoom"], ["tsel", "select"], ["tpan", "pan"]].forEach(function (b) { el(b[0]).className = t === b[1] ? "on" : ""; });
  }
  el("tzoom").onclick = function () { setTool("zoom"); };
  el("tsel").onclick = function () { setTool("select"); };
  el("tpan").onclick = function () { setTool("pan"); };

  // ---- mouse
  function pos(e) { var b = cv.getBoundingClientRect(); return [e.clientX - b.left, e.clientY - b.top]; }
  // wheel steps in pixels: Firefox may count lines or pages; shift + wheel turns into deltaX in browsers on macOS;
  // a pinch on a trackpad (Chrome, Edge, Firefox) comes as small steps with ctrlKey
  function wheelStep(e) {
    var d = e.deltaY;
    if (!d && e.shiftKey) d = e.deltaX;
    if (e.deltaMode === 1) d *= 33; else if (e.deltaMode === 2) d *= 600;
    if (e.ctrlKey && Math.abs(d) < 50) d *= 6;
    return d;
  }
  cv.addEventListener("wheel", function (e) {
    if (!st) return;
    var p = pos(e);
    if (!inPlot(p[0], p[1]) && !inPanel(p[0], p[1])) return;
    e.preventDefault();
    var f = Math.pow(1.0015, wheelStep(e));
    zoomAt(p[0], p[1], f, e.shiftKey || inPanel(p[0], p[1]) ? "x" : e.altKey ? "y" : zoomAxis());
  }, { passive: false });
  // a pinch on a trackpad in Safari (macOS): gesture events, not wheel events
  var gesture = null;
  cv.addEventListener("gesturestart", function (e) {
    if (!st) return;
    var p = pos(e);
    if (!inPlot(p[0], p[1]) && !inPanel(p[0], p[1])) return;
    e.preventDefault();
    gesture = { p: p, scale: 1, ax: inPanel(p[0], p[1]) ? "x" : zoomAxis() };
  });
  cv.addEventListener("gesturechange", function (e) {
    if (!st || !gesture || !(e.scale > 0)) return;
    e.preventDefault();
    zoomAt(gesture.p[0], gesture.p[1], gesture.scale / e.scale, gesture.ax);
    gesture.scale = e.scale;
  });
  cv.addEventListener("gestureend", function (e) { if (gesture) e.preventDefault(); gesture = null; });
  cv.addEventListener("mousedown", function (e) {
    if (!st) return;
    var p = pos(e);
    if (!inPlot(p[0], p[1]) && !inPanel(p[0], p[1])) return;
    e.preventDefault();
    var pan = tool === "pan" || e.shiftKey || e.button === 1 || e.button === 2;
    drag = { mode: pan ? "pan" : tool === "select" && !inPanel(p[0], p[1]) ? "select" : "zoom", start: p, view: st.view,
             panel: inPanel(p[0], p[1]), moved: false };
  });
  window.addEventListener("mousemove", function (e) {
    if (!st || !active) return;
    if (miniDrag) { miniMove(e); return; }
    var p = pos(e);
    if (drag) {
      if (Math.abs(p[0] - drag.start[0]) + Math.abs(p[1] - drag.start[1]) > 3) drag.moved = true;
      if (drag.mode === "pan") {
        var v = drag.view, dx = (p[0] - drag.start[0]) / lay.PW * (v.x1 - v.x0), dy = (p[1] - drag.start[1]) / lay.PH * (v.y1 - v.y0);
        if (drag.panel) dy = 0;
        dx = Math.max(-v.x0, Math.min(st.AX.total - v.x1, -dx)); dy = Math.max(-v.y0, Math.min(st.AY.total - v.y1, dy));
        st.view = { x0: v.x0 + dx, x1: v.x1 + dx, y0: v.y0 + dy, y1: v.y1 + dy };
      } else {
        var x = Math.max(lay.L, Math.min(lay.L + lay.PW, p[0]));
        if (drag.panel) drag.box = [drag.start[0], lay.T, x, lay.T + lay.PH];
        else drag.box = [drag.start[0], drag.start[1], x, Math.max(lay.T, Math.min(lay.T + lay.PH, p[1]))];
      }
      tip.style.display = "none";
      redraw();
      return;
    }
    showTip(e, p);
  });
  window.addEventListener("mouseup", function (e) {
    if (!st) return;
    if (miniDrag) { miniDrag = false; return; }
    if (!drag) return;
    var d = drag; drag = null;
    if (d.mode === "pan") { if (d.moved) { hist.push(d.view); } redraw(); return; }
    if (d.box && d.moved && Math.abs(d.box[2] - d.box[0]) > 4 && (d.panel || Math.abs(d.box[3] - d.box[1]) > 4)) {
      var a = toData(Math.min(d.box[0], d.box[2]), Math.max(d.box[1], d.box[3])), b = toData(Math.max(d.box[0], d.box[2]), Math.min(d.box[1], d.box[3]));
      if (d.mode === "select") { selectRegion({ x0: a[0], x1: b[0], y0: a[1], y1: b[1] }); return; }
      hist.push(d.view);
      st.view = d.view;
      setView({ x0: a[0], x1: b[0], y0: d.panel ? st.view.y0 : a[1], y1: d.panel ? st.view.y1 : b[1] }, false);
      return;
    }
    if (!d.moved && inPlot(d.start[0], d.start[1])) {     // a click: the alignment under the mouse
      var k = DP.nearest(st, lay, d.start[0], d.start[1], 6);
      if (k >= 0) { selectAln(DP.alnOf(st, k)); return; }
    }
    redraw();
  });
  cv.addEventListener("contextmenu", function (e) { e.preventDefault(); });
  cv.addEventListener("dblclick", function (e) {
    if (!st) return;
    var p = pos(e);
    if (inPlot(p[0], p[1])) { hist.push(st.view); zoomAt(p[0], p[1], 2, zoomAxis()); }
  });
  cv.addEventListener("click", function (e) {
    if (!st) return;
    var p = pos(e);
    for (var i = 0; i < links.length; i++) {
      var l = links[i];
      if (p[0] >= l.x0 && p[0] <= l.x1 && p[1] >= l.y0 && p[1] <= l.y1) {
        var v = st.view;
        if (l.link[0] === "x") setView({ x0: l.link[1], x1: l.link[2], y0: v.y0, y1: v.y1 });
        else setView({ x0: v.x0, x1: v.x1, y0: l.link[1], y1: l.link[2] });
        return;
      }
    }
  });
  function showTip(e, p) {
    var k = -1;
    if (inPlot(p[0], p[1])) k = DP.nearest(st, lay, p[0], p[1], 6);
    var old = hover;
    hover = k >= 0 ? k : null;
    if (hover !== old) redraw();
    var lines = null;
    if (k >= 0) lines = DP.segInfo(st, k).concat(["click: details and sequences"]);
    else if (inPlot(p[0], p[1])) {
      var d = toData(p[0], p[1]);
      lines = [st.AX.name + " " + DP.posText(st.AX, d[0]), st.AY.name + " " + DP.posText(st.AY, d[1])];
    } else {
      for (var i = 0; i < links.length; i++) {
        var l = links[i];
        if (p[0] >= l.x0 && p[0] <= l.x1 && p[1] >= l.y0 && p[1] <= l.y1) { lines = ["click: zoom to this sequence"]; break; }
      }
    }
    cv.style.cursor = lines && lines[0] === "click: zoom to this sequence" || k >= 0 ? "pointer" :
      inPlot(p[0], p[1]) || inPanel(p[0], p[1]) ? (tool === "pan" ? "grab" : "crosshair") : "default";
    if (!lines) { tip.style.display = "none"; return; }
    clear(tip);
    lines.forEach(function (s, j) { var dv = document.createElement("div"); dv.textContent = s; if (j === 0) dv.style.fontWeight = "600"; tip.appendChild(dv); });
    tip.style.display = "block";
    var x = e.clientX + 14, y = e.clientY + 14;
    if (x + 470 > window.innerWidth) x = e.clientX - 480;
    tip.style.left = Math.max(4, x) + "px"; tip.style.top = y + "px";
  }

  // ---- keys, buttons
  document.addEventListener("keydown", function (e) {
    if (!st || !active) return;
    var dl = el("seqdlg");
    if (dl && dl.open) return;
    var tg = e.target && e.target.tagName;
    if (tg === "INPUT" || tg === "SELECT" || tg === "TEXTAREA" || e.ctrlKey || e.metaKey) return;
    var v = st.view, dx = (v.x1 - v.x0) * 0.2, dy = (v.y1 - v.y0) * 0.2, c = centre();
    if (e.key === "0") setView(full);
    else if (e.key === "Backspace") { e.preventDefault(); back(); }
    else if (e.key === "+" || e.key === "=") zoomAt(c[0], c[1], 0.6, zoomAxis());
    else if (e.key === "-" || e.key === "_") zoomAt(c[0], c[1], 1.6, zoomAxis());
    else if (e.key === "z" || e.key === "Z") setTool("zoom");
    else if (e.key === "s" || e.key === "S") setTool("select");
    else if (e.key === "p" || e.key === "P") setTool("pan");
    else if (e.key === "Escape") closeSide();
    else if (e.key === "ArrowLeft") setView({ x0: v.x0 - dx, x1: v.x1 - dx, y0: v.y0, y1: v.y1 }, false);
    else if (e.key === "ArrowRight") setView({ x0: v.x0 + dx, x1: v.x1 + dx, y0: v.y0, y1: v.y1 }, false);
    else if (e.key === "ArrowUp") setView({ x0: v.x0, x1: v.x1, y0: v.y0 + dy, y1: v.y1 + dy }, false);
    else if (e.key === "ArrowDown") setView({ x0: v.x0, x1: v.x1, y0: v.y0 - dy, y1: v.y1 - dy }, false);
    else return;
    if (e.key.indexOf("Arrow") === 0) {        // keep the span at the edges
      var w = st.view;
      if (w.x1 - w.x0 < v.x1 - v.x0 - 1) setView(w.x0 === 0 ? { x0: 0, x1: v.x1 - v.x0, y0: w.y0, y1: w.y1 } : { x0: st.AX.total - (v.x1 - v.x0), x1: st.AX.total, y0: w.y0, y1: w.y1 }, false);
      w = st.view;
      if (w.y1 - w.y0 < v.y1 - v.y0 - 1) setView(w.y0 === 0 ? { x0: w.x0, x1: w.x1, y0: 0, y1: v.y1 - v.y0 } : { x0: w.x0, x1: w.x1, y0: st.AY.total - (v.y1 - v.y0), y1: st.AY.total }, false);
    }
  });
  function back() { if (hist.length) { st.view = hist.pop(); redraw(); } }
  el("reset").onclick = function () { setView(full); };
  el("back").onclick = back;
  el("zin").onclick = function () { var c = centre(); hist.push(st.view); zoomAt(c[0], c[1], 0.5, zoomAxis()); };
  el("zout").onclick = function () { var c = centre(); hist.push(st.view); zoomAt(c[0], c[1], 2, zoomAxis()); };
  el("color").onchange = function () { st.opts.mode = this.value; redraw(); };
  el("panel").onchange = function () { st.opts.panel = this.checked; size(); redraw(); };
  el("tracks").onchange = function () { st.opts.tracks = this.checked; size(); redraw(); };
  el("blocks").onchange = function () { st.opts.blocks = this.checked; redraw(); };
  el("minlen").onchange = function () { st.opts.minlen = Math.max(0, parseFloat(this.value) || 0); miniDirty = true; redraw(); refreshSide(); };
  el("minidy").onchange = function () { st.opts.minidy = Math.max(0, parseFloat(this.value) || 0); miniDirty = true; redraw(); refreshSide(); };
  el("lw").onchange = function () { st.opts.lw = Math.max(0.2, parseFloat(this.value) || 1.6); redraw(); };
  if (el("sesssave")) {
    el("sesssave").onclick = saveSession;
    el("sessload").onclick = function () { el("sessfile").value = ""; el("sessfile").click(); };
    el("sessfile").onchange = function () {
      var f = this.files && this.files[0];
      if (!f) return;
      f.text().then(function (t) { loadSession(JSON.parse(t)); flash("已载入会话：" + f.name); })
        .catch(function (e) { flash("无法载入会话：" + (e && e.message || e)); });
    };
  }
  function go() {
    var gx = DP.regionRange(st.AX, el("gox").value), gy = DP.regionRange(st.AY, el("goy").value), v = st.view;
    if (el("gox").value.trim() && !gx) { alert("Not found in " + st.AX.name + ": " + el("gox").value); return; }
    if (el("goy").value.trim() && !gy) { alert("Not found in " + st.AY.name + ": " + el("goy").value); return; }
    setView({ x0: gx ? gx[0] : v.x0, x1: gx ? gx[1] : v.x1, y0: gy ? gy[0] : v.y0, y1: gy ? gy[1] : v.y1 });
  }
  el("go").onclick = go;
  ["gox", "goy"].forEach(function (id) { el(id).addEventListener("keydown", function (e) { if (e.key === "Enter") go(); }); });
  function save(blob, name) {
    var a = document.createElement("a");
    a.href = URL.createObjectURL(blob); a.download = name;
    document.body.appendChild(a); a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); a.remove(); }, 2000);
  }
  function viewName(ext) { return (D.meta.file || "dotplot") + (st.zoomed() ? "_zoom" : "") + "." + ext; }
  el("pdf").onclick = function () {
    var b = this; b.disabled = true; b.textContent = "PDF…";
    DP.renderPdf(st, lay).then(function (bytes) {
      save(new Blob([bytes], { type: "application/pdf" }), viewName("pdf"));
    }).finally(function () { b.disabled = false; b.textContent = "导出 PDF"; });
  };
  el("svg").onclick = function () { save(new Blob([DP.renderSvg(st, lay)], { type: "image/svg+xml" }), viewName("svg")); };
  el("png").onclick = function () {
    var s = 4, c = document.createElement("canvas");
    c.width = lay.W * s; c.height = lay.H * s;
    var x = c.getContext("2d"); x.scale(s, s);
    DP.drawScene(new DP.CanvasRenderer(x), st, lay);
    c.toBlob(function (b) { save(b, viewName("png")); }, "image/png");
  };

  // ---- sequences: the GenoAstra interface (pages it serves), or FASTA files read in the browser
  function serverSrc(root, path) {
    return { kind: "server", label: base(path), get: function (name, s, e) {
      return fetch(root + "_mxg/seq?path=" + encodeURIComponent(path) + "&name=" + encodeURIComponent(name) + "&start=" + s + "&end=" + e)
        .then(function (r) { return r.text().then(function (t) { if (!r.ok) throw new Error(t || ("error " + r.status)); return t; }); });
    } };
  }
  function fileSrc(idx, name) {
    return { kind: "file", label: name, idx: idx, get: function (n, s, e) { return DP.readSeq(idx, n, s, e); } };
  }
  function probeServer() {
    if (typeof location === "undefined" || !/^https?:$/.test(location.protocol) || typeof fetch === "undefined") return;
    var m = /^(\/files\/[\w-]+\/[\w-]+\/)/.exec(location.pathname);
    var wins = st.capped && st.M.src && !prov;
    if (!m || !(FA.x || FA.y || wins)) return;
    var root = location.protocol + "//" + location.host + m[1];
    fetch(root + "_mxg/info").then(function (r) { return r.ok ? r.json() : null; }).then(function (j) {
      if (!j || !j.ok) return;
      server = root;
      if (FA.x && !srcs.x) srcs.x = serverSrc(root, FA.x);
      if (FA.y && !srcs.y) srcs.y = serverSrc(root, FA.y);
      if (wins && j.dotwin) { prov = serverWindows(root, jobPath(location.pathname.slice(m[1].length), st.M.src)); redraw(); }
      seqStatus(); refreshSide();
    }).catch(function () {});
  }
  function seqStatus() {
    var t;
    if (srcs.x && srcs.y) t = srcs.x.kind === "server" ? "序列：GenoAstra" : "序列：" + srcs.x.label + (srcs.y.label !== srcs.x.label ? "、" + srcs.y.label : "");
    else t = "序列…";
    el("seqs").textContent = t;
    el("seqs").className = srcs.x && srcs.y ? "on" : "";
  }
  function axisName(ax) { return ax === "x" ? st.AX.name : st.AY.name; }
  function openSeqDialog() {
    ["x", "y"].forEach(function (ax) {
      el("sd" + ax + "n").textContent = (ax === "x" ? "横轴 " : "纵轴 ") + axisName(ax);
      el("sd" + ax + "f").textContent = FA[ax] ? "比对时的文件：" + base(FA[ax]) : "";
      el("sd" + ax + "s").textContent = srcs[ax] ? "已读取：" + srcs[ax].label + (srcs[ax].kind === "server" ? "（GenoAstra）" : "") : "";
    });
    dlgOpen(el("seqdlg"));
  }
  // browsers without <dialog> (Safari before 15.4): the element shown above the page
  function dlgOpen(dlg) { if (dlg.showModal) dlg.showModal(); else { dlg.setAttribute("open", ""); dlg.classList.add("nodlg"); } }
  function dlgClose(dlg) { if (dlg.close) dlg.close(); else dlg.removeAttribute("open"); }
  el("seqs").onclick = openSeqDialog;
  el("seqclose").onclick = function () { dlgClose(el("seqdlg")); };
  ["x", "y"].forEach(function (ax) {
    el("f" + ax).addEventListener("change", function () {
      var f = this.files && this.files[0], out = el("sd" + ax + "s");
      if (!f) return;
      out.textContent = "正在读取 " + f.name + "…";
      DP.indexFasta(f, function (frac, bytes) {
        out.textContent = "正在读取 " + f.name + "：" + (frac === null ? DP.fmtBp(bytes).replace(" b", " B") : Math.round(frac * 100) + "%");
      }).then(function (idx) {
        var axis = ax === "x" ? st.AX : st.AY, missing = axis.items.filter(function (it) {
          var q = idx.seqs[it.seq]; return !q || q.len < it.end;
        });
        if (missing.length === axis.items.length) throw new Error("文件中没有" + axisName(ax) + "的序列（例如 " + axis.items[0].seq + "）");
        srcs[ax] = fileSrc(idx, f.name);
        if (same || (FA.x && FA.y && FA.x === FA.y)) srcs.x = srcs.y = srcs[ax];          // the same genome on both axes
        if (onFasta) onFasta(ax, idx, f);
        out.textContent = "已读取：" + f.name + "，" + idx.names.length + " 条序列" +
          (missing.length ? "；缺少 " + missing.length + " 条（如 " + missing[0].seq + "）或长度不符" : "");
        seqStatus(); refreshSide();
        if (srcs.x && srcs.y && pendingAction) {
          var act = pendingAction; pendingAction = null;
          dlgClose(el("seqdlg"));
          act();
        }
      }).catch(function (e) { out.textContent = "无法读取 " + f.name + "：" + e.message; });
    });
  });

  // ---- selection: a region (框选区域) or an alignment (click)
  function selectRegion(b) { sel = { kind: "region", box: b }; openSide(); }
  function selectAln(i) { sel = { kind: "aln", i: i }; openSide(); }
  function openSide() {
    var was = side.hidden;
    side.hidden = false;
    renderSide();
    if (was) size();
    redraw();
  }
  function closeSide() {
    if (side.hidden && !sel) return;
    sel = null; side.hidden = true; size(); redraw();
  }
  el("sideclose").onclick = closeSide;
  function refreshSide() { if (sel && !side.hidden) renderSide(); }
  function btn(text, fn, title) { return h("button", { type: "button", text: text, title: title || null, onclick: fn }); }
  function renderSide() {
    clear(sideBody);
    if (!sel) return;
    if (sel.kind === "region") regionPanel(sel.box); else alnPanel(sel.i);
    var srcLine = h("p", { class: "src" });
    if (srcs.x && srcs.y) srcLine.appendChild(document.createTextNode(srcs.x.kind === "server" ? "序列：比对时的 FASTA 文件" :
      "序列：" + srcs.x.label + (srcs.y !== srcs.x ? "、" + srcs.y.label : "")));
    else {
      srcLine.appendChild(document.createTextNode("提取序列需要 FASTA 文件 "));
      srcLine.appendChild(btn("加载 FASTA…", openSeqDialog));
    }
    sideBody.appendChild(srcLine);
    sideBody.appendChild(h("div", { id: "out" }));
  }
  function rangeList(ax, ranges) {
    var tot = 0;
    ranges.forEach(function (r) { tot += r.end - r.start + 1; });
    return h("div", { class: "rg" },
      h("div", { class: "rgh" }, (ax === "x" ? "横轴 " : "纵轴 ") + axisName(ax) + "：" + ranges.length + " 段，共 " + DP.fmtBp(tot)),
      ranges.slice(0, 12).map(function (r) { return h("div", { class: "loc" }, loc(r) + (r.flip ? "（反向显示）" : "")); }),
      ranges.length > 12 ? h("div", { class: "loc muted" }, "……另有 " + (ranges.length - 12) + " 段") : null);
  }
  function regionPanel(b) {
    var xr = DP.axisRanges(st.AX, b.x0, b.x1), yr = DP.axisRanges(st.AY, b.y0, b.y1);
    var parts = DP.alnsInBox(st, b).sort(function (p, q) { return (q.x.end - q.x.start) - (p.x.end - p.x.start); });
    var tot = 0, wid = 0;
    parts.forEach(function (p) { var l = p.x.end - p.x.start + 1; tot += l; wid += l * p.idy; });
    el("sidetitle").textContent = "选中的区域";
    var rc = h("input", { type: "checkbox", id: "rcopt", checked: true });
    sideBody.appendChild(h("div", null,
      rangeList("x", xr), rangeList("y", yr),
      h("p", { class: "sum" }, "区域内的比对：" + parts.length + " 个" + (parts.length ? "，横轴上共 " + DP.fmtBp(tot) + "，平均 identity " + (wid / tot).toFixed(2) + "%" : "")),
      h("div", { class: "acts" },
        btn("放大到这个区域", function () { setView(b); }),
        btn("复制坐标", function () { copyText(regionCoords(xr, yr)); }),
        parts.length ? btn("导出比对表", function () { save(new Blob([alnTable(parts)], { type: "text/tab-separated-values" }), (D.meta.file || "dotplot") + "_region_alignments.tsv"); }) : null),
      h("div", { class: "acts" },
        h("b", null, "提取序列："),
        btn("区域序列", function () { extractRegion(xr, yr); }),
        parts.length ? btn("比对上的部分", function () { extractParts(parts, rc.checked); }) : null),
      parts.length ? h("label", { class: "opt" }, rc, "反向的比对：纵轴序列取反向互补") : null,
      parts.length ? alnTableView(parts) : null));
  }
  function alnTableView(parts) {
    var rows = parts.slice(0, 100).map(function (p) {
      return h("tr", { onclick: function () { selectAln(p.i); } },
        h("td", null, loc(p.x)), h("td", null, loc(p.y)), h("td", null, p.same ? "+" : "−"),
        h("td", { class: "num" }, DP.fmtBp(p.x.end - p.x.start + 1)), h("td", { class: "num" }, p.idy.toFixed(1)));
    });
    return h("div", { class: "tbl" },
      h("table", null, h("thead", null, h("tr", null, h("th", null, st.AX.name), h("th", null, st.AY.name), h("th", null, "方向"),
        h("th", { class: "num" }, "长度"), h("th", { class: "num" }, "identity"))), h("tbody", null, rows)),
      parts.length > 100 ? h("p", { class: "muted" }, "显示最长的 100 个；导出比对表包含全部 " + parts.length + " 个") : null);
  }
  function regionCoords(xr, yr) {
    return xr.map(function (r) { return st.AX.name + "\t" + r.seq + "\t" + r.start + "\t" + r.end + "\t" + (r.flip ? "-" : "+"); })
      .concat(yr.map(function (r) { return st.AY.name + "\t" + r.seq + "\t" + r.start + "\t" + r.end + "\t" + (r.flip ? "-" : "+"); })).join("\n") + "\n";
  }
  function alnTable(parts) {
    var head = ["x_genome", "x_seq", "x_start", "x_end", "y_genome", "y_seq", "y_start", "y_end", "strand", "identity",
                "aln_x_start", "aln_x_end", "aln_y_start", "aln_y_end", "part"].join("\t");
    return head + "\n" + parts.map(function (p) {
      var r = DP.alnRec(st, p.i);
      return [st.AX.name, p.x.seq, p.x.start, p.x.end, st.AY.name, p.y.seq, p.y.start, p.y.end, p.same ? "+" : "-", p.idy.toFixed(2),
              r.x.start, r.x.end, r.y.start, r.y.end, p.whole ? "whole" : "clipped"].join("\t");
    }).join("\n") + "\n";
  }
  function alnPanel(i) {
    var r = DP.alnRec(st, i), xr = { seq: r.x.name, start: r.x.start, end: r.x.end }, yr = { seq: r.y.name, start: r.y.start, end: r.y.end };
    el("sidetitle").textContent = "比对（" + (r.same ? "同向" : "反向") + "）";
    var vis = visiblePart(i), rc = h("input", { type: "checkbox", id: "rcopt", checked: !r.same });
    rc.disabled = r.same;
    var canAlign = r.len <= BASE_MAX || (vis && vis.x.end - vis.x.start + 1 <= BASE_MAX);
    sideBody.appendChild(h("div", null,
      h("div", { class: "rg" }, h("div", { class: "rgh" }, "横轴 " + st.AX.name), h("div", { class: "loc" }, loc(xr) + "（" + DP.fmtBp(r.x.end - r.x.start + 1) + "）")),
      h("div", { class: "rg" }, h("div", { class: "rgh" }, "纵轴 " + st.AY.name), h("div", { class: "loc" }, loc(yr) + "（" + DP.fmtBp(r.y.end - r.y.start + 1) + "）")),
      h("p", { class: "sum" }, (r.same ? "同向" : "反向（纵轴为反向互补）") + "，identity " + r.idy.toFixed(2) + "%"),
      h("div", { class: "acts" },
        btn("放大到这个比对", function () {
          var s = r.seg, mx = Math.max(200, Math.abs(s[2] - s[0]) * 0.08), my = Math.max(200, Math.abs(s[3] - s[1]) * 0.08);
          setView({ x0: Math.min(s[0], s[2]) - mx, x1: Math.max(s[0], s[2]) + mx, y0: Math.min(s[1], s[3]) - my, y1: Math.max(s[1], s[3]) + my });
        }),
        btn("复制坐标", function () { copyText([st.AX.name, xr.seq, xr.start, xr.end, st.AY.name, yr.seq, yr.start, yr.end, r.same ? "+" : "-", r.idy.toFixed(2)].join("\t") + "\n"); })),
      h("div", { class: "acts" },
        h("b", null, "提取序列："),
        btn("两段序列", function () { extractAln(r, rc.checked); }),
        btn("碱基比对", function () { showBaseAlign(r, i); }, canAlign ? null : "长于 10 kb：显示视图中的部分")),
      h("label", { class: "opt" }, rc, "纵轴序列取反向互补"),
      r.len > BASE_MAX ? h("p", { class: "muted", id: "visnote" }) : null));
    visNote();
  }
  // the part of the selected alignment in the view, for the base alignment (updated with the view)
  function visNote() {
    var n = el("visnote");
    if (!n || !sel || sel.kind !== "aln" || side.hidden) return;
    var r = DP.alnRec(st, sel.i), vis = visiblePart(sel.i), l = vis ? vis.x.end - vis.x.start + 1 : 0;
    n.textContent = "比对长 " + DP.fmtBp(r.len) + "，碱基比对最多 10 kb：" + (l && l <= BASE_MAX ?
      "显示视图中的 " + DP.fmtBp(l) : "请放大（视图中 " + DP.fmtBp(l) + "）");
  }
  function visiblePart(i) {
    var A = st.A, o = i * 12, c = DP.clipSeg(A[o], A[o + 1], A[o + 2], A[o + 3], st.view);
    return c ? DP.alnPart(st, i, c[0], c[1]) : null;
  }

  // ---- extraction
  var pendingAction = null;                 // run when the FASTA files are read
  function need(action) {
    if (srcs.x && srcs.y) return true;
    pendingAction = action || null;
    openSeqDialog();
    return false;
  }
  function busy(text) {
    var o = el("out");
    if (o) { clear(o); o.appendChild(h("p", { class: "muted" }, text)); }
  }
  function fail(e) { var o = el("out"); if (o) { clear(o); o.appendChild(h("p", { class: "err" }, "出错：" + (e && e.message || e))); } }
  function getRange(ax, r, rc) {
    return srcs[ax].get(r.seq, r.start, r.end).then(function (s) {
      if (s.length !== r.end - r.start + 1) throw new Error(r.seq + ":" + r.start + "-" + r.end + "：只读到 " + s.length + " bp");
      return rc ? DP.revcomp(s) : s;
    });
  }
  function collectFasta(items, name) {
    var total = 0;
    items.forEach(function (t) { total += t.r.end - t.r.start + 1; });
    if (total > EXTRACT_MAX) { fail("序列总长 " + DP.fmtBp(total) + "，超过 200 Mb：请选择较小的区域"); return; }
    busy("正在读取 " + DP.fmtBp(total) + " 序列…");
    var out = [], k = 0;
    (function next() {
      if (k >= items.length) { showFasta(out.join(""), name, items.length, total); return; }
      var t = items[k++];
      getRange(t.ax, t.r, t.rc).then(function (s) { out.push(DP.fastaRecord(t.head, s)); next(); }).catch(fail);
    })();
  }
  function head(ax, r, rc, extra) {
    return axisName(ax) + "|" + r.seq + ":" + r.start + "-" + r.end + "(" + (rc ? "-" : "+") + ")" + (extra ? " " + extra : "");
  }
  function extractRegion(xr, yr) {
    if (!need(function () { extractRegion(xr, yr); })) return;
    var items = [];
    xr.forEach(function (r) { items.push({ ax: "x", r: r, rc: r.flip, head: head("x", r, r.flip) }); });
    yr.forEach(function (r) { items.push({ ax: "y", r: r, rc: r.flip, head: head("y", r, r.flip) }); });
    collectFasta(items, (D.meta.file || "dotplot") + "_region.fa");
  }
  function extractParts(parts, rcRev) {
    if (!need(function () { extractParts(parts, rcRev); })) return;
    var items = [];
    parts.forEach(function (p, n) {
      var tag = "aln" + (n + 1) + " identity=" + p.idy.toFixed(2) + " strand=" + (p.same ? "+" : "-");
      items.push({ ax: "x", r: p.x, rc: false, head: head("x", p.x, false, tag) });
      items.push({ ax: "y", r: p.y, rc: rcRev && !p.same, head: head("y", p.y, rcRev && !p.same, tag) });
    });
    collectFasta(items, (D.meta.file || "dotplot") + "_region_alignments.fa");
  }
  function extractAln(r, rcRev) {
    if (!need(function () { extractAln(r, rcRev); })) return;
    var xr = { seq: r.x.name, start: r.x.start, end: r.x.end }, yr = { seq: r.y.name, start: r.y.start, end: r.y.end };
    var tag = "identity=" + r.idy.toFixed(2) + " strand=" + (r.same ? "+" : "-");
    collectFasta([{ ax: "x", r: xr, rc: false, head: head("x", xr, false, tag) },
                  { ax: "y", r: yr, rc: rcRev && !r.same, head: head("y", yr, rcRev && !r.same, tag) }],
                 (D.meta.file || "dotplot") + "_" + xr.seq + "_" + xr.start + "-" + xr.end + ".fa");
  }
  function showFasta(text, name, n, total) {
    var o = el("out");
    if (!o) return;
    clear(o);
    var ta = h("textarea", { readonly: true, rows: 10, spellcheck: "false", wrap: "off" });
    ta.value = text.length > SHOW_MAX ? text.slice(0, SHOW_MAX) + "\n…（只显示前 " + Math.round(SHOW_MAX / 1000) + " kB）\n" : text;
    o.appendChild(h("div", { class: "acts" }, h("span", { class: "muted" }, n + " 条序列，共 " + DP.fmtBp(total)),
      btn("下载 FASTA", function () { save(new Blob([text], { type: "text/plain" }), name); }),
      btn("复制", function () { copyText(text, ta); })));
    o.appendChild(ta);
  }
  function copyText(text, ta) {
    var done = function () { flash("已复制"); };
    if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(text).then(done, fallback); else fallback();
    function fallback() {
      var t = ta || h("textarea", { style: "position:fixed;left:-9999px;top:0" });
      if (!ta) { t.value = text; document.body.appendChild(t); }
      t.focus(); t.select();
      var ok = false;
      try { ok = document.execCommand("copy"); } catch (e) { ok = false; }
      if (!ta) t.remove();
      flash(ok ? "已复制" : "请按 Ctrl+C（Mac：⌘C）复制所选内容");
    }
  }
  function flash(text) {
    var f = el("flash");
    f.textContent = text; f.style.display = "block";
    clearTimeout(flash.t); flash.t = setTimeout(function () { f.style.display = "none"; }, 1800);
  }

  // ---- base-level alignment of an alignment (or of its part in the view)
  function showBaseAlign(r, i) {
    if (!need(function () { showBaseAlign(r, i); })) return;
    var part = r.len <= BASE_MAX ? DP.alnPart(st, i, 0, 1) : visiblePart(i);
    if (!part || part.x.end - part.x.start + 1 > BASE_MAX) {
      fail("这个比对在当前视图中长 " + (part ? DP.fmtBp(part.x.end - part.x.start + 1) : "0 bp") + "：放大到 10 kb 以内再显示碱基比对");
      return;
    }
    var xr = part.x, yr = part.y;
    if (!part.whole) {                    // the query part is estimated from the drawn segment: a margin on both sides
      var pad = Math.round(0.02 * (yr.end - yr.start + 1)) + 30;
      yr = { seq: yr.seq, start: Math.max(1, yr.start - pad), end: yr.end + pad };
    }
    busy("正在读取序列并比对…");
    Promise.all([getRange("x", xr, false), srcs.y.get(yr.seq, yr.start, yr.end)]).then(function (v) {
      var xs = v[0], ys = r.same ? v[1] : DP.revcomp(v[1]);
      yr.end = yr.start + v[1].length - 1;
      var res = DP.alignBases(xs, ys, 64);
      if (!res) throw new Error("序列太长，无法在浏览器中比对");
      renderBaseAlign(res, xr, yr, r.same, xs.length < xr.end - xr.start + 1);
    }).catch(fail);
  }
  function renderBaseAlign(res, xr, yr, same) {
    var o = el("out");
    if (!o) return;
    clear(o);
    var pre = h("pre", { class: "bal" });
    var xp = xr.start + res.a0, yp = same ? yr.start + res.b0 : yr.end - res.b0;
    var short = function (n) { return n.length > 10 ? n.slice(0, 9) + "…" : n; };
    var xn = short(st.AX.name), yn = short(st.AY.name);
    var wn = Math.max(xn.length, yn.length), pad = function (s, n) { s = String(s); while (s.length < n) s = s + " "; return s; };
    var lpad = function (s, n) { s = String(s); while (s.length < n) s = " " + s; return s; };
    var nw = Math.max(xr.end, yr.end).toLocaleString("en-US").length;
    // columns: as many as the panel shows (multiple of 10)
    o.appendChild(pre);
    var probe = h("span", null, "0123456789");
    pre.appendChild(probe);
    var cw = probe.offsetWidth ? probe.offsetWidth / 10 : 0, avail = pre.clientWidth ? pre.clientWidth - 18 : 0;
    pre.removeChild(probe);
    var W = cw && avail ? Math.max(30, Math.min(100, Math.floor((avail / cw - wn - 2 * nw - 3) / 10) * 10)) : 60;
    for (var k = 0; k < res.a.length; k += W) {
      var sa = res.a.slice(k, k + W), sb = res.b.slice(k, k + W), na = sa.replace(/-/g, "").length, nb = sb.replace(/-/g, "").length;
      var midA = [], kinds = [];
      for (var c = 0; c < sa.length; c++) {
        var x = sa[c].toUpperCase(), y = sb[c].toUpperCase();
        kinds.push(x === "-" || y === "-" ? "g" : x === y && x !== "N" ? "m" : "x");
        midA.push(kinds[c] === "m" ? "|" : kinds[c] === "x" ? "." : " ");
      }
      var line = function (name, p0, s, p1) {
        var d = h("span");
        d.appendChild(document.createTextNode(pad(name, wn) + lpad(p0.toLocaleString("en-US"), nw + 1) + " "));
        var run = "", cls = null;
        for (var q = 0; q <= s.length; q++) {
          var kq = q < s.length ? kinds[q] : null;
          if (q === s.length || kq !== cls) {
            if (run) d.appendChild(cls === "m" ? document.createTextNode(run) : h("span", { class: cls === "x" ? "mm" : "gp" }, run));
            run = ""; cls = kq;
          }
          if (q < s.length) run += s[q];
        }
        d.appendChild(document.createTextNode(" " + p1.toLocaleString("en-US") + "\n"));
        return d;
      };
      var xe = xp + na - 1, ye = same ? yp + nb - 1 : yp - nb + 1;
      pre.appendChild(line(xn, xp, sa, na ? xe : xp - 1));
      pre.appendChild(document.createTextNode(pad("", wn) + lpad("", nw + 1) + " " + midA.join("") + "\n"));
      pre.appendChild(line(yn, yp, sb, nb ? ye : yp));
      pre.appendChild(document.createTextNode("\n"));
      xp += na; yp = same ? yp + nb : yp - nb;
    }
    var xa = xr.start + res.a0, xb = xr.start + res.a1 - 1, ya = same ? yr.start + res.b0 : yr.end - res.b0, yb = same ? yr.start + res.b1 - 1 : yr.end - res.b1 + 1;
    o.appendChild(h("p", { class: "sum" }, "碱基比对：" + st.AX.name + " " + xr.seq + ":" + xa.toLocaleString("en-US") + "-" + xb.toLocaleString("en-US") +
      " / " + st.AY.name + " " + yr.seq + ":" + Math.min(ya, yb).toLocaleString("en-US") + "-" + Math.max(ya, yb).toLocaleString("en-US") + (same ? "" : "（反向互补）")));
    o.appendChild(h("p", { class: "sum" }, res.columns + " 列：" + res.matches + " 个相同，" + res.mismatches + " 个错配，" +
      res.gaps + " 个空位（" + res.gapOpens + " 处），identity " + res.identity.toFixed(2) + "%"));
    o.appendChild(h("div", { class: "acts" }, btn("下载比对文本", function () {
      save(new Blob([pre.textContent], { type: "text/plain" }), (D.meta.file || "dotplot") + "_" + xr.seq + "_" + xa + "-" + xb + ".aln.txt");
    })));
    o.appendChild(pre);           // after the summary
  }

  // opened at a region, by the synteny region page of the interface: #r.GENOME=SEQ:START-END for each axis (the
  // genome names of the axes; the same name twice: x then y), or #x=SEQ:START-END&y=SEQ:START-END
  function hashView() {
    var p;
    try { p = new URLSearchParams((location.hash || "").replace(/^#/, "")); } catch (e) { return false; }
    var px = p.get("x"), py = p.get("y");
    if (px === null && py === null) {
      if (st.AX.name === st.AY.name) { var L = p.getAll("r." + st.AX.name); px = L[0] || null; py = L[1] || null; }
      else { px = p.get("r." + st.AX.name); py = p.get("r." + st.AY.name); }
    }
    var rx = px ? DP.regionRange(st.AX, px) : null, ry = py ? DP.regionRange(st.AY, py) : null;
    if (!rx && !ry) return false;
    var v = { x0: 0, x1: st.AX.total, y0: 0, y1: st.AY.total };
    function pad(r) { var m = Math.max(10, (r[1] - r[0]) * 0.06); return [r[0] - m, r[1] + m]; }
    if (rx) { rx = pad(rx); v.x0 = rx[0]; v.x1 = rx[1]; }
    if (ry) { ry = pad(ry); v.y0 = ry[0]; v.y1 = ry[1]; }
    setView(v, false);
    return true;
  }
  window.addEventListener("hashchange", function () { if (st && active && hashView()) hist = []; });

  window.addEventListener("resize", function () { if (st && active) { size(); redraw(); } });

  // show data D. options: x, y (sources of the sequences: {kind, label, get(name, start, end)}), same (one genome
  // on both axes), onFasta(axis, index, file) (a FASTA file read in the dialog), noHash, noServer, query(view,
  // filters) (the alignments of a view when D holds only some: {alns, names, approx, inView, kept}, or a promise)
  function mount(data, o) {
    o = o || {};
    D = data;
    st = DP.makeState(D);
    full = { x0: 0, x1: st.AX.total, y0: 0, y1: st.AY.total };
    FA = (D.meta && D.meta.fasta) || {};
    sel = null; hist = []; drag = null; hover = null; pendingAction = null; server = null;
    prov = o.query || null; clearTimeout(wq.timer); wq.seq++; wq.pending = false; wq.key = null;
    miniBase = null; miniDirty = true; miniDrag = false;
    srcs = { x: o.x || null, y: o.y || null };
    same = !!o.same; onFasta = o.onFasta || null;
    side.hidden = true; clear(sideBody);
    tip.style.display = "none";
    el("color").value = st.opts.mode;
    el("panel").checked = st.opts.panel;
    el("panel").parentNode.title = D.windows ? "" : "identity of each alignment";
    el("tracks").checked = st.opts.tracks; el("tracks").disabled = !(D.tracks && (D.tracks.x.length || D.tracks.y.length));
    el("blocks").checked = false; el("blocks").disabled = !(D.blocks && D.blocks.length);
    el("minlen").value = "0"; el("minidy").value = "0"; el("lw").value = String(st.opts.lw);
    el("gox").value = ""; el("goy").value = "";
    setTool("zoom");
    seqStatus();
    size();
    if (!o.noHash) hashView();
    draw();
    if (!o.noServer) probeServer();
  }
  // the dot plot shown (keys, resize) or not
  function setActive(on) {
    active = !!on;
    if (active && st) { size(); redraw(); }
    else { tip.style.display = "none"; }
  }
  // sequences read elsewhere (the viewer): the sources of the axes
  function setSources(x, y) {
    if (!st) return;
    if (x) srcs.x = x;
    if (y) srcs.y = y;
    seqStatus(); refreshSide();
  }
  var dd = document.getElementById("dotdata"), txt = dd && dd.textContent;
  if (txt && /^\s*\{/.test(txt)) mount(JSON.parse(txt));
  return { mount: mount, setActive: setActive, setSources: setSources, state: function () { return st; },
           session: function () { return st && sessionOf(); }, loadSession: function (s) { if (st) loadSession(s); },
           view: function () { return st && st.view; }, setView: function (v) { if (st) setView(v); } };
})();
