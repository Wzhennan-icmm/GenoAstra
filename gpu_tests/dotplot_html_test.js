// Test of an interactive dot plot page (mumsyn dotplot --dot-html) in Node:
// viewer code and data load, scene and exports of a zoomed view (SVG, vector
// PDF), then the page code with a stand-in DOM: zoom (wheel, box, buttons, one
// axis), pan, keys, tooltip, go to a region, region selection and its side
// panel, options, the three export buttons. (The page in a real browser:
// dotplot_view_e2e.js.)
// Usage: node dotplot_html_test.js PAGE.html OUT_PREFIX [X_REGION [Y_REGION]]
"use strict";
const fs = require("fs"), path = require("path");
const page = fs.readFileSync(process.argv[2], "utf8"), out = process.argv[3];
let fails = 0;
function check(c, what) { console.log((c ? "ok   " : "FAIL ") + what); if (!c) fails++; }
const data = page.match(/<script type="application\/json" id="dotdata">([\s\S]*?)<\/script>/)[1];
const js = page.match(/<script>\n([\s\S]*?)\n<\/script>/)[1];
fs.writeFileSync(out + ".viewer.js", js);
const DP = require(path.resolve(out + ".viewer.js"));
const D = JSON.parse(data), st = DP.makeState(D);
check(st.nA > 0 && st.AX.items.length > 0 && st.AY.items.length > 0, "page data: " + st.nA + " alignments, " + st.nW + " windows");
const gx = process.argv[4] ? DP.regionRange(st.AX, process.argv[4]) : null;
const gy = process.argv[5] ? DP.regionRange(st.AY, process.argv[5]) : null;
if (process.argv[4]) check(!!gx, "region " + process.argv[4] + " found");
if (gx) { st.view.x0 = gx[0]; st.view.x1 = gx[1]; }
if (gy) { st.view.y0 = gy[0]; st.view.y1 = gy[1]; }
const lay = DP.layout(st, 900);
const svg = DP.renderSvg(st, lay);
fs.writeFileSync(out + ".svg", svg);
check(svg.indexOf("<svg") >= 0 && svg.indexOf("<path") > 0 && svg.indexOf(D.meta.title) > 0, "SVG export of the view");
const k = DP.nearest(st, lay, lay.L + lay.PW / 2, lay.T + lay.PH / 2, 1e9);
check(k >= 0 && /identity/.test(DP.segInfo(st, k).join(" ")), "tooltip of the nearest alignment");
DP.renderPdf(st, lay).then(b => {
  fs.writeFileSync(out + ".pdf", Buffer.from(b));
  const head = Buffer.from(b.slice(0, 8)).toString("latin1"), tail = Buffer.from(b.slice(-6)).toString("latin1");
  check(head.indexOf("%PDF-1.4") === 0 && tail.indexOf("%%EOF") >= 0 && b.length > 1000, "vector PDF export of the view (" + b.length + " bytes)");
  ui();
});
function ui() {
  let downloads = [], errors = 0;
  const listeners = { window: {}, document: {} }, els = {};
  function ctx2d() {
    const c = {};
    ["save", "restore", "fillRect", "strokeRect", "beginPath", "moveTo", "lineTo", "stroke", "fill", "rect", "clip", "setLineDash",
     "translate", "rotate", "fillText", "clearRect", "setTransform", "quadraticCurveTo", "closePath", "scale", "drawImage"].forEach(n => { c[n] = () => {}; });
    c.measureText = s => ({ width: String(s).length * 6 });
    return c;
  }
  function elem(id) {
    const e = { id, value: "", checked: false, disabled: false, style: {}, textContent: "", children: [], parentNode: { title: "" }, handlers: {},
                hidden: id === "side", attrs: {}, className: "" };
    e.addEventListener = (t, f) => { (e.handlers[t] = e.handlers[t] || []).push(f); };
    e.appendChild = c => { e.children.push(c); return c; };
    e.removeChild = c => { e.children.splice(e.children.indexOf(c), 1); return c; };
    Object.defineProperty(e, "firstChild", { get: () => e.children[0] || null });
    e.setAttribute = (k, v) => { e.attrs[k] = v; if (k === "id") els[v] = e; };
    e.removeAttribute = k => { delete e.attrs[k]; };
    e.showModal = () => { e.open = true; }; e.close = () => { e.open = false; };
    e.getContext = () => ctx2d();
    e.getBoundingClientRect = () => ({ left: 0, top: 0, width: 168, height: 120 });
    e.toBlob = cb => cb({ size: 1 });
    e.click = () => downloads.push(e.download);
    e.remove = () => {};
    return e;
  }
  global.window = global;
  global.devicePixelRatio = 2; global.innerWidth = 1200;
  global.requestAnimationFrame = f => f();
  global.alert = () => { errors++; };
  global.addEventListener = (t, f) => { (listeners.window[t] = listeners.window[t] || []).push(f); };
  global.URL = { createObjectURL: () => "blob:x", revokeObjectURL: () => {} };
  global.document = {
    documentElement: { clientWidth: 1100 },
    getElementById: id => id === "dotdata" ? { textContent: data } : (els[id] || (els[id] = elem(id))),
    createElement: t => elem(t),
    createTextNode: t => ({ textContent: String(t) }),
    addEventListener: (t, f) => { (listeners.document[t] = listeners.document[t] || []).push(f); },
    body: { appendChild: () => {} }
  };
  function fire(target, type, ev) {
    const hs = target === "window" ? listeners.window[type] : target === "document" ? listeners.document[type] : els.cv.handlers[type];
    (hs || []).forEach(h => h(Object.assign({ preventDefault() {}, shiftKey: false, altKey: false, button: 0, target: {} }, ev)));
  }
  try {
    eval(js);
    const s0 = els.status.textContent;
    fire("cv", "wheel", { clientX: 500, clientY: 450, deltaY: -400 });
    const s1 = els.status.textContent;
    fire("cv", "mousedown", { clientX: 300, clientY: 300 });
    fire("window", "mousemove", { clientX: 420, clientY: 420 });
    fire("window", "mouseup", { clientX: 420, clientY: 420 });
    const s2 = els.status.textContent;
    fire("cv", "mousedown", { clientX: 400, clientY: 400, shiftKey: true });
    fire("window", "mousemove", { clientX: 450, clientY: 380, shiftKey: true });
    fire("window", "mouseup", { clientX: 450, clientY: 380 });
    fire("document", "keydown", { key: "Backspace" });
    fire("document", "keydown", { key: "ArrowRight" });
    fire("window", "mousemove", { clientX: 500, clientY: 500 });
    fire("cv", "dblclick", { clientX: 500, clientY: 450 });
    fire("document", "keydown", { key: "0" });
    const s3 = els.status.textContent;
    check(s0 && s1 !== s0 && s2 !== s1 && s3 === s0, "page: wheel and box zoom change the view, key 0 resets it");
    els.zax.value = "x"; els.zin.onclick();
    const s4 = els.status.textContent;
    const yOf = t => t.split("纵轴")[1].split("　·　")[0];
    check(s4.split("纵轴")[0] !== s3.split("纵轴")[0] && yOf(s4) === yOf(s3), "page: zoom button on the horizontal axis only");
    els.zax.value = ""; els.zout.onclick(); fire("document", "keydown", { key: "0" });
    els.tsel.onclick();
    fire("cv", "mousedown", { clientX: 300, clientY: 300 });
    fire("window", "mousemove", { clientX: 520, clientY: 520 });
    fire("window", "mouseup", { clientX: 520, clientY: 520 });
    check(els.side.hidden === false && els.sidetitle.textContent === "选中的区域" && els.sidebody.children.length > 0,
          "page: region selection opens the side panel");
    fire("document", "keydown", { key: "Escape" });
    check(els.side.hidden === true, "page: Esc closes the side panel");
    els.tzoom.onclick();
    els.gox.value = process.argv[4] || ""; els.goy.value = process.argv[5] || "";
    els.go.onclick();
    els.color.value = "strand"; els.color.onchange.call(els.color);
    els.minlen.value = "1000"; els.minlen.onchange.call(els.minlen);
    els.panel.checked = false; els.panel.onchange.call(els.panel);
    els.blocks.checked = true; els.blocks.onchange.call(els.blocks);
    els.svg.onclick(); els.png.onclick();
    els.pdf.onclick.call(els.pdf);
  } catch (e) { console.log(e.stack); errors++; }
  setTimeout(() => {
    check(errors === 0 && downloads.length === 3, "page: go to region, options, PDF / SVG / PNG buttons (" + downloads.join(", ") + ")");
    console.log(fails ? fails + " check(s) failed" : "all checks passed");
    process.exit(fails ? 1 : 0);
  }, 500);
}
