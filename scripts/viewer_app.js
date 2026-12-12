// GenoAstra viewer: the page. Alignment files and FASTA files read in the browser (viewer_core.js), the dot plot
// page of mumsyn dotplot (dotplot_view.js, DotPlotPage) for a pair of genomes, regions of one genome and their
// counterparts in the others (batch extraction).
(function () {
  "use strict";
  var DP = DotPlot, PG = DotPlotPage;
  function el(id) { return document.getElementById(id); }
  function h(tag, attrs) {
    var e = document.createElement(tag), kids = Array.prototype.slice.call(arguments, 2);
    for (var k in attrs || {}) {
      var v = attrs[k];
      if (v === null || v === undefined || v === false) continue;
      if (k === "text") e.textContent = v;
      else if (k === "class") e.className = v;
      else if (k.slice(0, 2) === "on") e.addEventListener(k.slice(2), v);
      else if (k === "value") e.value = v;
      else if (k === "checked") e.checked = !!v;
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
  var fmtBp = MXV.fmtBp;
  function num(n) { return Number(n).toLocaleString("en-US"); }
  function fmtSize(b) { return b >= 1e9 ? (b / 1e9).toFixed(2) + " GB" : b >= 1e6 ? (b / 1e6).toFixed(1) + " MB" : Math.max(1, Math.round(b / 1e3)) + " kB"; }
  function toast(msg, err) {
    var t = el("toast");
    t.textContent = msg; t.className = err ? "err" : ""; t.style.display = "block";
    clearTimeout(toast.t); toast.t = setTimeout(function () { t.style.display = "none"; }, err ? 6000 : 2600);
  }
  function save(blob, name) {
    var a = document.createElement("a");
    a.href = URL.createObjectURL(blob); a.download = name;
    document.body.appendChild(a); a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); a.remove(); }, 4000);
  }
  function safeName(s) { return String(s).replace(/[\\/:*?"<>|\s]+/g, "_").slice(0, 80) || "region"; }

  // ---------------------------------------------------------------- data
  var pairs = [];                 // {id, file, set, ref, qry, opts}
  var fastas = [];                // {id, file, idx, genome}
  var nextId = 1;
  function genomes() {            // name -> {name, lens, pairs, fasta}
    var g = new Map();
    function add(name, lens, p) {
      if (!g.has(name)) g.set(name, { name: name, lens: new Map(), pairs: [], fasta: null, conflicts: 0 });
      var x = g.get(name);
      lens.forEach(function (v, k) {
        if (x.lens.has(k) && x.lens.get(k) !== v) { x.conflicts++; if (v > x.lens.get(k)) x.lens.set(k, v); }
        else if (!x.lens.has(k)) x.lens.set(k, v);
      });
      if (x.pairs.indexOf(p) < 0) x.pairs.push(p);
    }
    pairs.forEach(function (p) { add(p.ref, p.set.rlens, p); add(p.qry, p.set.qlens, p); });
    fastas.forEach(function (f) { if (f.genome && g.has(f.genome)) g.get(f.genome).fasta = f; });
    return g;
  }
  function uniqueName(base, taken) {
    if (!taken.has(base)) return base;
    for (var k = 2; ; k++) if (!taken.has(base + k)) return base + k;
  }
  // how well a FASTA file fits the sequences of a genome: the share of its sequences found with their length
  function fit(idx, lens, estimated) {
    var have = 0;
    lens.forEach(function (v, k) { var s = idx.seqs[k]; if (s && (s.len === v || (estimated && s.len >= v))) have++; });
    return lens.size ? have / lens.size : 0;
  }
  function placeFasta(f) {         // the genome of a FASTA file read without one: the best fitting one
    var best = null, score = 0;
    genomes().forEach(function (g) {
      var est = g.pairs.some(function (p) { return p.set.estimated; }), s = fit(f.idx, g.lens, est);
      if (s > score + 1e-9 || (s === score && best && !best.fasta && g.fasta)) { best = g; score = s; }
    });
    if (best && score >= 0.5) {
      fastas.forEach(function (o) { if (o !== f && o.genome === best.name) o.genome = null; });
      f.genome = best.name;
      return true;
    }
    return false;
  }
  function srcOf(genome) {
    var f = null;
    fastas.forEach(function (o) { if (o.genome === genome) f = o; });
    if (!f) return null;
    if (f.remote) return { kind: "file", label: f.file.name, idx: f.idx, get: serverSeq(f.remote) };
    return { kind: "file", label: f.file.name, idx: f.idx, get: function (n, s, e) { return DP.readSeq(f.idx, n, s, e); } };
  }
  // bases of a FASTA file on the server, read by the GenoAstra interface
  function serverSeq(path) {
    return function (n, s, e) {
      return fetch("/api/seq?path=" + encodeURIComponent(path) + "&name=" + encodeURIComponent(n) + "&start=" + Math.floor(s) +
                   "&end=" + Math.floor(e), { credentials: "same-origin" }).then(function (r) {
        return r.text().then(function (t) { if (!r.ok) throw new Error(MXV.serverError(t, r.status)); return t; });
      }, function () { throw new Error("无法连接到 GenoAstra：图形界面已经停止，或者连接（ssh）断开了"); });
    };
  }

  // ---------------------------------------------------------------- views
  var view = "files", current = null;            // current: the pair shown in the dot plot
  function show(v) {
    view = v;
    el("v-files").classList.toggle("hidden", v !== "files");
    el("v-extract").classList.toggle("hidden", v !== "extract");
    el("v-dot").classList.toggle("hidden", v !== "dot");
    Array.prototype.forEach.call(document.querySelectorAll("#apphead nav button"), function (b) { b.classList.toggle("on", b.getAttribute("data-view") === v); });
    PG.setActive(v === "dot");
    if (v === "extract") extractForm();
    window.scrollTo(0, 0);
  }
  Array.prototype.forEach.call(document.querySelectorAll("#apphead nav button"), function (b) {
    b.onclick = function () { if (!b.disabled) show(b.getAttribute("data-view")); };
  });
  function navState() {
    var nav = document.querySelectorAll("#apphead nav button");
    nav[1].disabled = !current;
    nav[2].disabled = !pairs.some(function (p) { return p.ref !== p.qry; });
  }
  // the dot plot page: a way back and the name of the plot in its tool bar
  (function () {
    var bar = document.querySelector("#v-dot .bar");
    bar.insertBefore(h("span", { id: "dottitle" }), bar.firstChild);
    bar.insertBefore(h("button", { id: "dotback", type: "button", title: "回到文件列表", onclick: function () { show("files"); } }, "← 文件"), bar.firstChild);
  })();

  // ---------------------------------------------------------------- reading files
  var queue = Promise.resolve();
  function addFiles(list) {
    Array.prototype.forEach.call(list, function (f) { queue = queue.then(function () { return readOne(f); }); });
    return queue;
  }
  function job(name) {
    var bar = h("i"), txt = h("span", null, "正在读取 " + name + "…"), row = h("div", { class: "job" }, h("span", { class: "bar2" }, bar), txt);
    el("loading").appendChild(row);
    return {
      progress: function (f, bytes) {
        if (f === null || f === undefined) { bar.style.width = "100%"; bar.style.opacity = 0.35; if (bytes) txt.textContent = "正在读取 " + name + "：" + fmtSize(bytes); }
        else { bar.style.width = Math.round(f * 100) + "%"; txt.textContent = "正在读取 " + name + "：" + Math.round(f * 100) + "%"; }
      },
      done: function () { row.remove(); },
      text: function (t) { txt.textContent = t; },
      fail: function (msg) {
        row.className = "job err"; clear(row);
        row.appendChild(document.createTextNode("无法读取 " + name + "：" + msg));
        row.appendChild(h("button", { class: "btn small", title: "不再显示", onclick: function () { row.remove(); } }, "✕"));
      }
    };
  }
  function readOne(file) {
    var j = job(file.name), t0 = Date.now();
    return MXV.readAlignments(file, function (f) { j.progress(f, f === null ? null : file.size * f); }).then(function (set) {
      j.done();
      addPair(file, set);
      toast(file.name + "：" + num(set.store.n) + " 个比对（" + ((Date.now() - t0) / 1000).toFixed(1) + " 秒）");
    }, function (e) {
      if (e && e.fasta) return file.remote ? readServerFasta(file.info, null, j) : readFasta(file, null, j);
      j.fail(e && e.message || String(e));
    });
  }
  function readFasta(file, genome, j) {
    j = j || job(file.name);
    return DP.indexFasta(file, function (f, bytes) { j.progress(f, bytes); }).then(function (idx) {
      j.done();
      return addFasta({ id: nextId++, file: file, idx: idx, genome: null }, genome);
    }, function (e) { j.fail(e && e.message || String(e)); });
  }
  // a FASTA file on the server: its sequences and their lengths from the interface (which indexes it once)
  function readServerFasta(info, genome, j) {
    j = j || job(info.name);
    j.progress(null, 0);
    j.text("服务器正在读取 " + info.name + "…");
    return apiGet("/api/fasta?path=" + encodeURIComponent(info.path)).then(function (r) {
      j.done();
      var seqs = Object.create(null);
      r.names.forEach(function (n, k) { seqs[n] = { len: r.lens[k] }; });
      return addFasta({ id: nextId++, file: { name: r.name, size: r.size, path: r.path }, idx: { names: r.names, seqs: seqs }, genome: null,
                        remote: r.path }, genome);
    }, function (e) { j.fail(e && e.message || String(e)); });
  }
  function addFasta(f, genome) {
    fastas.push(f);
    if (genome) {
      fastas.forEach(function (o) { if (o !== f && o.genome === genome) o.genome = null; });
      f.genome = genome;
    } else placeFasta(f);
    cleanFastas();
    render();
    toast(f.file.name + "：" + f.idx.names.length + " 条序列" + (f.genome ? "，基因组 " + f.genome : "，没有对应的基因组"));
    PG.setSources(current ? srcOf(current.swap ? current.pair.qry : current.pair.ref) : null,
                  current ? srcOf(current.swap ? current.pair.ref : current.pair.qry) : null);
    return f;
  }
  function cleanFastas() {        // FASTA files not used by a genome and read again: only the last one is kept
    var seen = new Set();
    for (var k = fastas.length - 1; k >= 0; k--) {
      var f = fastas[k], key = f.file.name + "\t" + f.file.size;
      if (!f.genome && seen.has(key)) fastas.splice(k, 1); else seen.add(key);
    }
  }
  function addPair(file, set) {
    var taken = new Set(genomes().keys()), ref = null, qry = null;
    if (set.format === "delta" && set.files.length === 2) { ref = MXV.genomeLabel(set.files[0]); qry = MXV.genomeLabel(set.files[1]); }
    else { var nf = MXV.namesFromFile(file.name); ref = nf[0]; qry = nf[1]; }
    if (!ref) ref = uniqueName("参考", taken);
    if (!qry || qry === ref && set.format !== "delta") qry = uniqueName("查询", taken);
    var p = { id: nextId++, file: file, set: set, ref: ref, qry: qry, opts: { xaxis: "ref", sort: "auto", maxSeqs: 500, xr: "", yr: "", aspect: false } };
    pairs.push(p);
    fastas.forEach(function (f) { if (!f.genome) placeFasta(f); });
    render();
  }

  // ---------------------------------------------------------------- the list of pairs and genomes
  function render() {
    el("pairs-sec").classList.toggle("hidden", !pairs.length);
    el("genomes-sec").classList.toggle("hidden", !pairs.length && !fastas.length);
    var box = el("pairs");
    clear(box);
    pairs.forEach(function (p) { box.appendChild(pairCard(p)); });
    renderGenomes();
    navState();
  }
  function lensText(lens) {
    var tot = 0;
    lens.forEach(function (v) { tot += v; });
    return num(lens.size) + " 条序列，共 " + fmtBp(tot);
  }
  function pairCard(p) {
    var s = p.set, o = p.opts;
    var fmt = { paf: "PAF", delta: "delta", sam: "SAM", bam: "BAM", blast: "BLAST" }[s.format] + (s.gz ? " · gz" : "");
    var refIn = h("input", { value: p.ref, title: "同名即同一个基因组" });
    var qryIn = h("input", { value: p.qry });
    function rename() {
      var a = refIn.value.trim(), b = qryIn.value.trim();
      if (!a || !b) { toast("基因组名称不能是空的", true); refIn.value = p.ref; qryIn.value = p.qry; return; }
      renamePair(p, a, b);
    }
    refIn.onchange = rename; qryIn.onchange = rename;
    var xaxis = h("select", null, h("option", { value: "ref" }, "参考在横轴"), h("option", { value: "qry" }, "查询在横轴"));
    xaxis.value = o.xaxis;
    var sort = h("select", null,
      h("option", { value: "auto" }, "纵轴按比对排列"), h("option", { value: "name" }, "按名称"), h("option", { value: "length" }, "按长度"), h("option", { value: "file" }, "文件中的顺序"));
    sort.value = o.sort;
    var maxs = h("input", { type: "number", min: "1", step: "100", value: String(o.maxSeqs), style: "width:70px" });
    var xr = h("input", { placeholder: "全部，或 chr1,chr2:1-5M", value: o.xr, style: "width:190px" });
    var yr = h("input", { placeholder: "全部", value: o.yr, style: "width:150px" });
    var asp = h("input", { type: "checkbox", checked: o.aspect });
    function opts() {
      o.xaxis = xaxis.value; o.sort = sort.value; o.maxSeqs = Math.max(1, parseInt(maxs.value, 10) || 500);
      o.xr = xr.value.trim(); o.yr = yr.value.trim(); o.aspect = asp.checked;
    }
    [xaxis, sort, maxs, xr, yr, asp].forEach(function (x) { x.onchange = opts; });
    [xr, yr].forEach(function (x) { x.addEventListener("keydown", function (e) { if (e.key === "Enter") { opts(); openDot(p); } }); });
    return h("div", { class: "pair", "data-id": p.id },
      h("div", { class: "ph" }, h("b", null, p.file.name), h("span", { class: "tag" }, fmt),
        h("span", { class: "muted" }, num(s.store.n) + " 个比对 · " + fmtSize(p.file.size)),
        h("button", { class: "rm", title: "移除这个文件", onclick: function () { pairs.splice(pairs.indexOf(p), 1); if (current && current.pair === p) current = null; render(); } }, "✕")),
      h("div", { class: "names" }, "参考", refIn, h("button", { class: "btn small", title: "交换参考和查询的名称", onclick: function () {
        renamePair(p, p.qry, p.ref); } }, "⇄"), "查询", qryIn),
      h("div", { class: "stats" }, "参考 " + p.ref + "：" + lensText(s.rlens) + (s.estimated ? "（长度由坐标估计）" : "") + "　·　查询 " + p.qry + "：" + lensText(s.qlens)),
      s.notes.map(function (n) { return h("div", { class: "note" }, n); }),
      h("div", { class: "opts" }, xaxis, sort, h("label", null, "最多 ", maxs, " 条序列"),
        h("label", null, "横轴 ", xr), h("label", null, "纵轴 ", yr), h("label", null, asp, " 按长度比例"),
        h("span", { class: "grow" }),
        h("button", { class: "btn primary", onclick: function () { opts(); openDot(p); } }, "查看点图")));
  }
  function renderGenomes() {
    var tb = el("genomes"), gs = genomes();
    clear(tb);
    gs.forEach(function (g) {
      var tot = 0;
      g.lens.forEach(function (v) { tot += v; });
      var f = g.fasta, state;
      if (f) {
        var miss = 0, diff = 0, est = g.pairs.some(function (p) { return p.set.estimated; });
        g.lens.forEach(function (v, k) { var s = f.idx.seqs[k]; if (!s) miss++; else if (s.len !== v && !(est && s.len >= v)) diff++; });
        state = h("span", null, h("span", { class: miss || diff ? "warn" : "ok" }, (miss || diff ? "⚠ " : "✓ ") + f.file.name),
          h("span", { class: "muted" }, "（" + f.idx.names.length + " 条序列" + (miss ? "；缺少 " + miss + " 条" : "") + (diff ? "；" + diff + " 条长度不同" : "") + "）"), " ",
          h("button", { class: "btn small", onclick: function () { pickFasta(g.name); } }, "换一个…"));
      } else state = h("span", null, h("span", { class: "muted" }, "没有 "), h("button", { class: "btn small", onclick: function () { pickFasta(g.name); } }, "加载 FASTA…"));
      tb.appendChild(h("tr", null, h("td", null, h("b", null, g.name), g.conflicts ? h("div", { class: "warn", style: "font-size:11.5px" }, g.conflicts + " 条序列在不同文件中长度不同") : null),
        h("td", { class: "num" }, num(g.lens.size)), h("td", { class: "num" }, fmtBp(tot)),
        h("td", null, g.pairs.map(function (p) { return p.file.name; }).join("、")), h("td", null, state)));
    });
    var loose = el("loose");
    clear(loose);
    var free = fastas.filter(function (f) { return !f.genome; });
    if (free.length) {
      loose.appendChild(h("div", { class: "muted" }, "没有对应到基因组的 FASTA 文件："));
      free.forEach(function (f) {
        var sel = h("select", null, Array.from(gs.keys()).map(function (n) { return h("option", { value: n }, n); }));
        loose.appendChild(h("div", { style: "margin:6px 0" }, f.file.name + "（" + f.idx.names.length + " 条序列，如 " + f.idx.names.slice(0, 3).join("、") + "） ",
          gs.size ? h("span", null, "用于 ", sel, " ", h("button", { class: "btn small", onclick: function () {
            fastas.forEach(function (o) { if (o !== f && o.genome === sel.value) o.genome = null; });
            f.genome = sel.value; render(); } }, "确定")) : null,
          " ", h("button", { class: "btn small", onclick: function () { fastas.splice(fastas.indexOf(f), 1); render(); } }, "移除")));
      });
    }
  }
  // new names for the genomes of a pair: a FASTA file follows its genome when the old name is no longer used
  function renamePair(p, ref, qry) {
    var old = [p.ref, p.qry], neu = [ref, qry];
    p.ref = ref; p.qry = qry;
    var gs = genomes();
    for (var k = 0; k < 2; k++) {
      if (old[k] === neu[k] || gs.has(old[k])) continue;
      fastas.forEach(function (f) { if (f.genome === old[k] && !fastas.some(function (o) { return o.genome === neu[k]; })) f.genome = neu[k]; });
    }
    fastas.forEach(function (f) { if (!f.genome) placeFasta(f); });
    render();
  }
  function pickFasta(genome) {
    if (SRV) return pickServerFasta(genome);
    pickLocalFasta(genome);
  }
  function pickLocalFasta(genome) {
    var inp = el("onefile");
    inp.value = "";
    inp.onchange = function () { if (inp.files[0]) readFasta(inp.files[0], genome); };
    inp.click();
  }
  el("pick").onclick = function () { var i = el("files"); i.value = ""; i.click(); };
  el("files").onchange = function () { addFiles(this.files); };
  // dropped files: anywhere on the page
  var depth = 0;
  window.addEventListener("dragenter", function (e) { if (hasFiles(e)) { depth++; el("drop").classList.add("over"); } });
  window.addEventListener("dragleave", function () { if (--depth <= 0) { depth = 0; el("drop").classList.remove("over"); } });
  window.addEventListener("dragover", function (e) { if (hasFiles(e)) e.preventDefault(); });
  window.addEventListener("drop", function (e) {
    if (!hasFiles(e)) return;
    e.preventDefault(); depth = 0; el("drop").classList.remove("over");
    if (view !== "files") show("files");
    addFiles(e.dataTransfer.files);
  });
  function hasFiles(e) { var t = e.dataTransfer && e.dataTransfer.types; return !!t && Array.prototype.indexOf.call(t, "Files") >= 0; }

  // ---------------------------------------------------------------- the dot plot of a pair
  function dataPair(p) {          // lengths estimated from the coordinates: those of the FASTA files when read
    var s = p.set;
    if (!s.estimated) return p;
    function lens(m, genome) {
      var f = null;
      fastas.forEach(function (o) { if (o.genome === genome) f = o; });
      if (!f) return m;
      var n = new Map();
      m.forEach(function (v, k) { var q = f.idx.seqs[k]; n.set(k, q && q.len >= v ? q.len : v); });
      return n;
    }
    return { set: { store: s.store, rlens: lens(s.rlens, p.ref), qlens: lens(s.qlens, p.qry) }, ref: p.ref, qry: p.qry };
  }
  function openDot(p, region) {
    var o = p.opts, swap = o.xaxis === "qry", D;
    try {
      D = MXV.dotData(dataPair(p), { swap: swap, sort: o.sort === "auto" ? "name" : o.sort, layout: o.sort === "auto" ? "auto" : "none",
                                     maxSeqs: o.maxSeqs, xRegion: o.xr, yRegion: o.yr, aspect: o.aspect, version: "__VERSION__",
                                     file: safeName(p.file.name.replace(/\.(gz)$/i, "").replace(/\.[^.]+$/, "")) });
    } catch (e) { toast(e.message, true); return false; }
    if (!D.alns.length) toast("视图中没有比对：检查横轴和纵轴的范围", true);
    current = { pair: p, swap: swap };
    var xg = swap ? p.qry : p.ref, yg = swap ? p.ref : p.qry;
    show("dot");
    PG.mount(D, { x: srcOf(xg), y: srcOf(yg), same: p.ref === p.qry, noHash: true, noServer: true, query: D.query,
                  onFasta: function (ax, idx, file) {
                    var g = ax === "x" ? xg : yg;
                    fastas.forEach(function (f) { if (f.genome === g) f.genome = null; });
                    fastas.push({ id: nextId++, file: file, idx: idx, genome: g });
                    if (p.ref === p.qry) PG.setSources(srcOf(g), srcOf(g));
                    render();
                  } });
    el("dottitle").textContent = p.file.name + "：" + D.meta.title;
    el("dottitle").title = p.file.name + "：" + D.meta.title;
    if (D.meta.notes && D.meta.notes.length) toast(D.meta.notes.join("；"));
    if (region) {
      var st = PG.state(), gx = DP.regionRange(st.AX, region.x), gy = DP.regionRange(st.AY, region.y);
      var pad = function (r) { var m = Math.max(50, (r[1] - r[0]) * 0.15); return [r[0] - m, r[1] + m]; };
      if (gx || gy) {
        gx = gx ? pad(gx) : [0, st.AX.total]; gy = gy ? pad(gy) : [0, st.AY.total];
        PG.setView({ x0: gx[0], x1: gx[1], y0: gy[0], y1: gy[1] });
      }
    }
    navState();
    return true;
  }

  // ---------------------------------------------------------------- batch extraction
  var lastResult = null;
  function linked(gs, name) {     // genomes aligned with genome `name`, and the pairs of each
    var res = new Map();
    pairs.forEach(function (p) {
      if (p.ref === p.qry) return;
      var other = p.ref === name ? p.qry : p.qry === name ? p.ref : null;
      if (other === null) return;
      if (!res.has(other)) res.set(other, []);
      res.get(other).push({ pair: p, side: p.ref === name ? "r" : "q" });
    });
    return res;
  }
  function extractForm() {
    var gs = genomes(), sel = el("xg"), was = sel.value, names = [];
    gs.forEach(function (g) { if (linked(gs, g.name).size) names.push(g.name); });
    clear(sel);
    names.forEach(function (n) { sel.appendChild(h("option", { value: n }, n)); });
    if (names.indexOf(was) >= 0) sel.value = was;
    targets();
    regionCount();
  }
  function targets() {
    var box = el("xtargets"), gs = genomes(), L = linked(gs, el("xg").value), prev = {};
    Array.prototype.forEach.call(box.querySelectorAll("input"), function (i) { prev[i.value] = i.checked; });
    clear(box);
    L.forEach(function (ps, g) {
      box.appendChild(h("label", null, h("input", { type: "checkbox", value: g, checked: prev[g] !== false }), " " + g,
        h("span", { class: "muted" }, "（" + ps.map(function (x) { return x.pair.file.name; }).join("、") + "）")));
    });
    if (!L.size) box.appendChild(h("span", { class: "muted" }, "先导入这个基因组与其他基因组的比对"));
  }
  el("xg").onchange = function () { targets(); regionCount(); };
  function regionCount() {
    var g = genomes().get(el("xg").value), txt = el("xregions").value;
    if (!g || !txt.trim()) { el("xcount").textContent = ""; return null; }
    var r = MXV.parseRegionText(txt, g.lens);
    el("xcount").textContent = r.regions.length + " 个区域" + (r.errors.length ? "，" + (r.errors.length + (r.errors.more || 0)) + " 行有误" : "");
    return r;
  }
  el("xregions").addEventListener("input", function () { clearTimeout(regionCount.t); regionCount.t = setTimeout(regionCount, 300); });
  el("xload").onclick = function () {
    var inp = el("onefile");
    inp.value = "";
    inp.onchange = function () {
      var f = inp.files[0];
      if (!f) return;
      if (f.size > 50e6) { toast("区域文件太大（最多 50 MB）", true); return; }
      var parts = [];
      DP.readBlob(f, { data: function (b) { parts.push(b); } }).then(function () {
        var td = new TextDecoder(), t = "";
        parts.forEach(function (b) { t += td.decode(b, { stream: true }); });
        el("xregions").value = t + td.decode();
        regionCount();
      }).catch(function (e) { toast("无法读取 " + f.name + "：" + e.message, true); });
    };
    inp.click();
  };
  el("xrun").onclick = function () {
    var gs = genomes(), anchor = el("xg").value, g = gs.get(anchor), msg = el("xmsg");
    clear(msg); clear(el("xresult"));
    if (!g) { msg.appendChild(h("span", { class: "bad" }, "先导入比对文件")); return; }
    var r = MXV.parseRegionText(el("xregions").value, g.lens);
    if (r.errors.length) msg.appendChild(h("div", { class: "warn" }, r.errors.join("；") + (r.errors.more ? "；另有 " + r.errors.more + " 行有误" : "")));
    if (!r.regions.length) { msg.appendChild(h("div", { class: "bad" }, "没有区域：每行写一个区域，例如 " + (g.lens.keys().next().value || "chr1") + ":1000-5000")); return; }
    if (r.regions.length > 20000) { msg.appendChild(h("div", { class: "bad" }, "区域太多（" + r.regions.length + " 个，最多 20000 个）")); return; }
    var L = linked(gs, anchor), tg = [];
    Array.prototype.forEach.call(el("xtargets").querySelectorAll("input"), function (i) { if (i.checked) tg.push(i.value); });
    if (!tg.length) { msg.appendChild(h("div", { class: "bad" }, "选择要查找的基因组")); return; }
    var o = { gap: Math.max(0, +el("xgap").value || 0), minLen: Math.max(0, +el("xminlen").value || 0) };
    var mincov = Math.max(0, +el("xmincov").value || 0) / 100, mode = el("xmode").value;
    var res = r.regions.map(function (rg) {
      var hits = [];
      tg.forEach(function (t) {
        var loci = [];
        L.get(t).forEach(function (x) { MXV.counterparts(x.pair.set, x.side, rg.seq, rg.start, rg.end, o).forEach(function (l) { l.pair = x.pair; loci.push(l); }); });
        loci.sort(function (a, b) { return b.covered - a.covered || b.idy - a.idy; });
        var seen = new Set();          // the same alignments in two files (a delta and its SAM): each locus once
        loci = loci.filter(function (l) {
          var k = l.seq + "\t" + l.start + "\t" + l.end + "\t" + l.strand;
          if (seen.has(k)) return false;
          seen.add(k);
          return l.fraction >= mincov - 1e-12;
        });
        // unique, split (other loci), ambiguous (another locus with 90% of the bases of the first one)
        var status = !loci.length ? "unmapped" : loci.length === 1 ? "unique" :
          loci[1].covered >= 0.9 * loci[0].covered ? "ambiguous" : "split";
        if (mode === "best") loci = loci.slice(0, 1);
        hits.push({ genome: t, loci: loci, status: status });
      });
      return { region: rg, hits: hits };
    });
    lastResult = { anchor: anchor, targets: tg, res: res, flank: Math.max(0, Math.round(+el("xflank").value || 0)), orient: el("xorient").checked };
    renderResult(lastResult);
  };
  function locText(seq, s, e) { return seq + ":" + num(s) + "-" + num(e); }
  function renderResult(R) {
    var box = el("xresult"), nfound = 0, nloci = 0;
    clear(box);
    R.res.forEach(function (x) { x.hits.forEach(function (hh) { if (hh.loci.length) nfound++; nloci += hh.loci.length; }); });
    var need = [R.anchor].concat(R.targets).filter(function (g, i, a) { return a.indexOf(g) === i && !srcOf(g); });
    box.appendChild(h("div", { class: "acts" },
      h("b", null, R.res.length + " 个区域，在 " + R.targets.length + " 个基因组中找到 " + nloci + " 个对应位置"),
      h("button", { class: "btn primary", onclick: function () { extractFasta(R, false); } }, "下载 FASTA"),
      R.res.length > 1 ? h("button", { class: "btn", onclick: function () { extractFasta(R, true); } }, "每个区域一个文件（ZIP）") : null,
      h("button", { class: "btn", onclick: function () { save(new Blob([resultTable(R)], { type: "text/tab-separated-values" }), "counterparts_" + safeName(R.anchor) + ".tsv"); } }, "导出表格")));
    if (need.length) box.appendChild(h("div", { class: "note warn", style: "margin:0 0 10px;font-size:12.5px" }, "提取序列需要这些基因组的 FASTA 文件：",
      need.map(function (g) { return h("span", null, " ", h("button", { class: "btn small", onclick: function () { pickFasta(g); } }, g + "…")); })));
    var rows = [];
    R.res.slice(0, 500).forEach(function (x) {
      var rg = x.region;
      rows.push(h("tr", { class: "rgn" }, h("td", null, rg.name), h("td", null, R.anchor), h("td", { class: "loc" }, locText(rg.seq, rg.start, rg.end)),
        h("td", null, rg.strand), h("td", { class: "num" }, fmtBp(rg.end - rg.start + 1)), h("td"), h("td")));
      x.hits.forEach(function (hh) {
        if (!hh.loci.length) { rows.push(h("tr", null, h("td"), h("td", null, hh.genome), h("td", { class: "muted", colspan: 5 }, "没有找到"))); return; }
        hh.loci.forEach(function (l, k) {
          var tags = (l.approx ? " 近似" : "") + (k === 0 && hh.status === "ambiguous" ? " 并列" : "");
          rows.push(h("tr", null, h("td"), h("td", null, hh.genome), h("td", { class: "loc" }, locText(l.seq, l.start, l.end),
            tags ? h("span", { class: "muted" }, tags) : null), h("td", null, l.strand),
            h("td", { class: "num" }, (100 * l.fraction).toFixed(1) + "%"), h("td", { class: "num" }, l.idy.toFixed(2) + "%"),
            h("td", null, h("a", { onclick: function () { showInDot(R.anchor, rg, l); } }, "点图"))));
        });
      });
    });
    box.appendChild(h("table", { class: "list" }, h("thead", null, h("tr", null, h("th", null, "区域"), h("th", null, "基因组"), h("th", null, "位置"),
      h("th", null, "方向"), h("th", { class: "num" }, "长度 / 覆盖"), h("th", { class: "num" }, "identity"), h("th"))), h("tbody", null, rows)));
    if (R.res.length > 500) box.appendChild(h("p", { class: "muted" }, "表中显示前 500 个区域；下载的 FASTA 和表格包含全部 " + R.res.length + " 个"));
  }
  function showInDot(anchor, rg, l) {
    var p = l.pair;
    p.opts.xaxis = p.ref === anchor ? "ref" : "qry";
    p.opts.xr = ""; p.opts.yr = "";
    openDot(p, { x: rg.seq + ":" + rg.start + "-" + rg.end, y: l.seq + ":" + l.start + "-" + l.end });
  }
  function resultTable(R) {
    var out = ["region\tgenome\tseq\tstart\tend\tstrand\tcoverage\tidentity\tpieces\talignment_file\tprecision\tstatus"];
    R.res.forEach(function (x) {
      var rg = x.region;
      out.push([rg.name, R.anchor, rg.seq, rg.start, rg.end, rg.strand, "", "", "", "", "", ""].join("\t"));
      x.hits.forEach(function (hh) {
        if (!hh.loci.length) out.push([rg.name, hh.genome, "", "", "", "", "0", "", "0", "", "", "unmapped"].join("\t"));
        hh.loci.forEach(function (l) {
          out.push([rg.name, hh.genome, l.seq, l.start, l.end, l.strand, (100 * l.fraction).toFixed(2), l.idy.toFixed(2), l.pieces.length,
                    l.pair.file.name, l.approx ? "approximate" : "exact", hh.status].join("\t"));
        });
      });
    });
    return out.join("\n") + "\n";
  }
  // the sequences: the region (strand of a BED / GFF line), its counterparts in the same direction
  function extractFasta(R, perRegion) {
    var gs = genomes(), items = [], total = 0, missing = new Set();
    R.res.forEach(function (x, k) {
      var rg = x.region, flip = R.orient && rg.strand === "-";
      function add(genome, seq, s, e, rc, note) {
        var g = gs.get(genome), len = g && g.lens.get(seq);
        s = Math.max(1, s - R.flank); e = len ? Math.min(len, e + R.flank) : e + R.flank;
        if (!srcOf(genome)) { missing.add(genome); return; }
        items.push({ k: k, region: rg, genome: genome, seq: seq, s: s, e: e, rc: rc,
                     head: safeName(rg.name) + "|" + genome + "|" + seq + ":" + s + "-" + e + "(" + (rc ? "-" : "+") + ")" + (note ? " " + note : "") });
        total += e - s + 1;
      }
      add(R.anchor, rg.seq, rg.start, rg.end, flip, "query_region");
      x.hits.forEach(function (hh) {
        hh.loci.forEach(function (l) {
          add(hh.genome, l.seq, l.start, l.end, R.orient ? (l.strand === "-") !== flip : false,
              "coverage=" + (100 * l.fraction).toFixed(1) + "% identity=" + l.idy.toFixed(2) + "%");
        });
      });
    });
    if (missing.size) { toast("缺少这些基因组的 FASTA 文件：" + Array.from(missing).join("、") + "（在“文件”中加载）", true); return; }
    if (total > 500e6) { toast("序列总长 " + fmtBp(total) + "，超过 500 Mb：减少区域或延伸的长度", true); return; }
    var msg = el("xmsg"), done = 0, out = new Map();
    clear(msg); msg.appendChild(h("span", { class: "muted" }, "正在读取 " + fmtBp(total) + " 序列…"));
    (function next(i) {
      if (i >= items.length) {
        clear(msg);
        var name = "counterparts_" + safeName(R.anchor);
        if (perRegion) {
          var files = [];
          R.res.forEach(function (x, k) { if (out.has(k)) files.push({ name: String(k + 1).padStart(String(R.res.length).length, "0") + "_" + safeName(x.region.name) + ".fa", text: out.get(k).join("") }); });
          save(new Blob([MXV.zip(files)], { type: "application/zip" }), name + ".zip");
        } else {
          var all = [];
          out.forEach(function (v) { all.push(v.join("")); });
          save(new Blob(all, { type: "text/plain" }), name + ".fa");
        }
        msg.appendChild(h("span", { class: "ok" }, "已下载 " + items.length + " 条序列，共 " + fmtBp(total)));
        return;
      }
      var it = items[i];
      srcOf(it.genome).get(it.seq, it.s, it.e).then(function (s) {
        if (s.length !== it.e - it.s + 1) throw new Error(it.genome + " " + it.seq + ":" + it.s + "-" + it.e + "：只读到 " + s.length + " bp");
        if (!out.has(it.k)) out.set(it.k, []);
        out.get(it.k).push(DP.fastaRecord(it.head, it.rc ? DP.revcomp(s) : s));
        done += s.length;
        if (i % 20 === 19) { clear(msg); msg.appendChild(h("span", { class: "muted" }, "正在读取序列：" + Math.round(100 * done / total) + "%")); }
        next(i + 1);
      }).catch(function (e) { clear(msg); msg.appendChild(h("span", { class: "bad" }, "出错：" + (e && e.message || e))); });
    })(0);
  }

  // ---------------------------------------------------------------- example data: two small genomes made here
  function demo() {
    var x = 20240607;
    function rnd() { x = (x * 1103515245 + 12345) >>> 0; return x / 4294967296; }
    function bases(n) { var a = "ACGT", s = []; for (var i = 0; i < n; i++) s.push(a[Math.floor(rnd() * 4)]); return s.join(""); }
    var A = { chr1: bases(260000), chr2: bases(180000), chr3: bases(120000) };
    // a copy with SNPs (1.5%) and small indels (0.15%): the sequence and its CIGAR against the original
    function mutate(s) {
      var out = [], cig = [], run = 0, nm = 0, i = 0, match = 0;
      function flush() { if (run) { cig.push(run + "M"); run = 0; } }
      while (i < s.length) {
        var r = rnd();
        if (r < 0.0007) { var n = 1 + Math.floor(rnd() * 3); flush(); cig.push(n + "I"); out.push(bases(n)); nm += n; }
        else if (r < 0.0014 && i + 4 < s.length) { var d = 1 + Math.floor(rnd() * 3); flush(); cig.push(d + "D"); i += d; nm += d; }
        else if (r < 0.0164) { var c = "ACGT".replace(s[i], "")[Math.floor(rnd() * 3)]; out.push(c); run++; i++; nm++; }
        else { out.push(s[i]); run++; i++; match++; }
      }
      flush();
      return { seq: out.join(""), cigar: cig.join(""), nm: nm, match: match };
    }
    var COMP = { A: "T", C: "G", G: "C", T: "A" };
    function rc(s) { var o = []; for (var i = s.length - 1; i >= 0; i--) o.push(COMP[s[i]]); return o.join(""); }
    // B: chr1 with an inversion, chr2 and chr3 swapped parts (a translocation)
    var plan = { scaf1: [["chr1", 0, 90000, "+"], ["chr1", 90000, 150000, "-"], ["chr1", 150000, 260000, "+"]],
                 scaf2: [["chr2", 0, 110000, "+"], ["chr3", 60000, 120000, "+"]],
                 scaf3: [["chr3", 0, 60000, "+"], ["chr2", 110000, 180000, "-"]] };
    var Bs = {}, paf = [];
    Object.keys(plan).forEach(function (b) {
      var parts = [], pos = 0, rows = [];
      plan[b].forEach(function (p) {
        var m = mutate(A[p[0]].slice(p[1], p[2])), s = p[3] === "-" ? rc(m.seq) : m.seq;
        rows.push([pos, pos + s.length, p, m]);
        parts.push(s); pos += s.length;
      });
      Bs[b] = parts.join("");
      rows.forEach(function (t) {
        var p = t[2], m = t[3], al = 0;
        m.cigar.replace(/(\d+)([MID])/g, function (_, n) { al += +n; });
        paf.push([b, Bs[b].length, t[0], t[1], p[3], p[0], A[p[0]].length, p[1], p[2], m.match, al, 60, "NM:i:" + m.nm, "cg:Z:" + m.cigar].join("\t"));
      });
    });
    function fasta(o) { var t = []; Object.keys(o).forEach(function (k) { t.push(DP.fastaRecord(k, o[k], 60)); }); return t.join(""); }
    function file(text, name) { try { return new File([text], name); } catch (e) { var b = new Blob([text]); b.name = name; b.lastModified = 0; return b; } }
    return addFiles([file(paf.join("\n") + "\n", "示例A_vs_示例B.paf"), file(fasta(A), "示例A.fa"), file(fasta(Bs), "示例B.fa")]).then(function () {
      var p = pairs[pairs.length - 1];
      if (p && (p.ref !== "示例A" || p.qry !== "示例B")) renamePair(p, "示例A", "示例B");
      el("xregions").value = "chr1:80,000-100,000 跨越倒位的边界\nchr2:100,000-120,000 易位的断点\nchr3:10000-12000 一个短区域\n";
    });
  }
  el("demo").onclick = function () { this.disabled = true; demo().then(function () { el("demo").disabled = false; }); };

  // ---------------------------------------------------------------- files on the server
  // The page served by the GenoAstra interface (window.MX_SERVER): its folders listed by the interface, alignment
  // files read in pieces (MXV.RemoteFile), the sequences of FASTA files read by the interface when they are used.
  var FASTA_RE = /\.(fa|fasta|fna|fas|fsa|mfa|seq|ffn|frn)(\.b?gz)?$/i;
  var ALN_RE = /\.(delta|paf|sam|bam|m8|blast|blast6|blastn|outfmt6)(\.b?gz)?$/i;
  var VIEW_RE = /\.(html?|svg|png|jpe?g|gif|webp|pdf|txt|tsv|csv|log|json|nwk|tre|treefile|coords|bed|gff3?|gtf|md)$/i;
  function apiGet(url) {
    return fetch(url, { credentials: "same-origin" }).then(function (r) {
      return r.text().then(function (t) {
        if (!r.ok) throw new Error(MXV.serverError(t, r.status));
        return JSON.parse(t);
      });
    }, function () { throw new Error("无法连接到 GenoAstra：图形界面已经停止，或者连接（ssh）断开了"); });
  }
  var srvDir = null, srvSel = new Map(), pendingGenome = null;
  function fmtTime(t) {
    var d = new Date(t * 1000);
    function two(n) { return (n < 10 ? "0" : "") + n; }
    return d.getFullYear() + "-" + two(d.getMonth() + 1) + "-" + two(d.getDate()) + " " + two(d.getHours()) + ":" + two(d.getMinutes());
  }
  function browse(path) {
    return apiGet("/api/ls?path=" + encodeURIComponent(path || "") + (el("srvhidden").checked ? "&hidden=1" : "")).then(function (d) {
      srvDir = d; srvSel.clear();
      d.entries.forEach(function (e) {      // a file typed in the path: selected, unless it is open already
        if (d.select && e.name === d.select && kindOf(e) && !isOpen(e.path)) srvSel.set(e.path, e);
      });
      renderSrv();
      try { localStorage.setItem("mxv-dir", d.path); } catch (e) { /* no storage */ }
    }, function (e) { toast(e.message, true); });
  }
  function kindOf(e) { return e.dir ? "" : FASTA_RE.test(e.name) ? "fasta" : ALN_RE.test(e.name) ? "aln" : ""; }
  function isOpen(path) {
    return pairs.some(function (p) { return p.file.path === path; }) || fastas.some(function (f) { return f.remote === path; });
  }
  function renderSrv() {
    var d = srvDir, box = el("srvlist");
    el("srvpath").value = d.display || d.path;
    el("srvup").disabled = !d.parent;
    clear(box);
    var rows = d.entries.slice(0, 3000).map(function (e) {
      var k = kindOf(e), tr, cb = null;
      if (k === "aln" || k === "fasta") {
        cb = h("input", { type: "checkbox", checked: srvSel.has(e.path), "aria-label": "选择 " + e.name, onchange: function () {
          if (cb.checked) srvSel.set(e.path, e); else srvSel.delete(e.path);
          tr.classList.toggle("sel", cb.checked); selInfo();
        } });
      }
      var acts = h("span", { class: "racts" });
      if (!e.dir && VIEW_RE.test(e.name)) acts.appendChild(h("a", { href: "/api/raw?view=1&path=" + encodeURIComponent(e.path), target: "_blank", rel: "noopener" }, "查看"));
      if (!e.dir) acts.appendChild(h("a", { href: "/api/raw?dl=1&path=" + encodeURIComponent(e.path), download: e.name }, "下载"));
      tr = h("tr", { class: srvSel.has(e.path) ? "sel" : null, "data-path": e.path, ondblclick: function () {
          if (e.dir) browse(e.path); else if (cb) openServer([e]);
        } },
        h("td", { class: "ck" }, cb),
        h("td", { class: "nm" }, e.dir ? h("a", { class: "dir", onclick: function () { browse(e.path); } }, e.name + "/") : h("span", null, e.name),
          k === "aln" ? h("span", { class: "kind aln" }, "比对") : k === "fasta" ? h("span", { class: "kind fasta" }, "FASTA") : null),
        h("td", { class: "num" }, e.dir ? "" : fmtSize(e.size)), h("td", { class: "num" }, fmtTime(e.mtime)), h("td", null, acts));
      return tr;
    });
    if (rows.length) box.appendChild(h("table", null, h("tbody", null, rows)));
    else box.appendChild(h("div", { class: "empty" }, "这个文件夹是空的"));
    if (d.entries.length > rows.length) box.appendChild(h("div", { class: "empty" }, "只列出了前 " + rows.length + " 项（共 " + d.entries.length + " 项）：请输入文件的路径"));
    selInfo();
  }
  function selInfo() {
    el("srvopen").disabled = !srvSel.size;
    el("srvsel").textContent = srvSel.size ? "已选 " + srvSel.size + " 个文件" : "";
  }
  // open files of the server (entries of /api/ls or /api/stat): alignments, FASTA files (genome: for this genome)
  function openServer(list) {
    var g = pendingGenome, fa = list.filter(function (e) { return FASTA_RE.test(e.name); });
    pendingGenome = null;
    el("srvfor").classList.add("hidden");
    list.forEach(function (e) { queue = queue.then(function () { return readServer(e, fa.length === 1 ? g : null); }); });
    srvSel.clear();
    if (srvDir) renderSrv();
    return queue;
  }
  function readServer(e, genome) {
    return FASTA_RE.test(e.name) ? readServerFasta(e, genome) : readOne(new MXV.RemoteFile(e));
  }
  function pickServerFasta(genome) {
    pendingGenome = genome;
    var box = el("srvfor");
    clear(box);
    box.appendChild(document.createTextNode("为基因组 " + genome + " 选择 FASTA 文件，或"));
    box.appendChild(h("button", { class: "btn small", style: "margin-left:6px", onclick: function () {
      pendingGenome = null; box.classList.add("hidden"); pickLocalFasta(genome); } }, "从这台电脑选择…"));
    box.classList.remove("hidden");
    show("files");
    el("srv").scrollIntoView({ block: "start" });
  }
  function startServer() {
    el("srv").classList.remove("hidden");
    var pv = el("privacy");
    clear(pv);
    pv.appendChild(document.createTextNode("服务器 "));
    pv.appendChild(h("b", null, SRV.host));
    pv.appendChild(h("a", { href: "/" }, "GenoAstra 主界面"));
    document.querySelector("#drop h1").textContent = "这台电脑上的文件";
    el("srv").appendChild(el("loading"));
    var places = el("srvplaces");
    places.appendChild(h("option", { value: "" }, "常用位置…"));
    [{ label: "启动时的文件夹", path: SRV.start }].concat(SRV.places || []).forEach(function (p) {
      if (p.path) places.appendChild(h("option", { value: p.path }, p.label + "（" + p.path + "）"));
    });
    places.onchange = function () { if (places.value) browse(places.value); places.value = ""; };
    el("srvup").onclick = function () { if (srvDir && srvDir.parent) browse(srvDir.parent); };
    el("srvgo").onclick = function () { browse(el("srvpath").value.trim()); };
    el("srvpath").addEventListener("keydown", function (e) { if (e.key === "Enter") browse(el("srvpath").value.trim()); });
    el("srvhidden").onchange = function () { if (srvDir) browse(srvDir.path); };
    el("srvopen").onclick = function () { openServer(Array.from(srvSel.values())); };
    // the address: files to open (open=), the folder to show (dir=); the access token is not kept in it
    var q = new URLSearchParams(location.search), open = q.getAll("open"), dir = q.get("dir"), last = null;
    try { last = localStorage.getItem("mxv-dir"); } catch (e) { /* no storage */ }
    if (q.has("token")) {
      q.delete("token");
      try { history.replaceState(null, "", location.pathname + (q.toString() ? "?" + q.toString() : "") + location.hash); } catch (e) { /* kept */ }
    }
    var first = dir || (open.length ? open[0].replace(/\/[^\/]*$/, "") || "/" : null) || last || SRV.start;
    browse(first).then(function () { if (!srvDir && first !== SRV.start) return browse(SRV.start); });
    open.forEach(function (p) {
      queue = queue.then(function () {
        return apiGet("/api/stat?path=" + encodeURIComponent(p)).then(function (e) {
          return e.dir ? null : readServer(e, null);
        }, function (e) { job(p.split("/").pop()).fail(e.message); });
      });
    });
  }
  var SRV = window.MX_SERVER || null;
  if (SRV) startServer();

  window.MXApp = { addFiles: addFiles, pairs: pairs, fastas: fastas, genomes: genomes, openDot: openDot, show: show, demo: demo,
                   result: function () { return lastResult; }, server: SRV, browse: browse, openServer: openServer,
                   srvDir: function () { return srvDir; }, queue: function () { return queue; },
                   seq: function (g, n, s, e) { var x = srcOf(g); return x ? x.get(n, s, e) : Promise.reject(new Error("no FASTA for " + g)); } };
  render();
})();
