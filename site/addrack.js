// "+ Add rack" dialog: permutation group + conjugacy classes, connected quandle library,
// pasted rack table, or a raw spec.  Every route ends in openCustom(spec).
(function () {
  const MAX_GROUP = 8192;
  const pmul = (a, b) => a.map(i => b[i]);              // apply a then b (as racks.py)
  const pinv = a => { const r = []; a.forEach((v, i) => r[v] = i); return r; };
  const key = p => p.join(",");
  const cycles = p => {
    const seen = [], out = [];
    p.forEach((_, s) => {
      if (seen[s] || p[s] === s) return;
      const c = []; for (let x = s; !seen[x]; x = p[x]) { seen[x] = true; c.push(x); }
      out.push(`(${c.join(",")})`);
    });
    return out.join("") || "()";
  };
  function parsePerm(text, deg) {
    const p = [...Array(deg).keys()];
    for (const m of text.replace(/\s/g, "").matchAll(/\(([^()]*)\)/g)) {
      const c = m[1].split(",").filter(x => x !== "").map(Number);
      if (c.some(x => !(x >= 0 && x < deg) || !Number.isInteger(x))) throw new Error(`point out of range in ${m[0]}`);
      c.forEach((x, i) => p[x] = c[(i + 1) % c.length]);
    }
    return p;
  }
  const order = p => { let q = p, n = 1; const id = key([...p.keys()]); while (key(q) !== id) { q = pmul(q, p); n++; } return n; };

  const PRESETS = {
    "S4": [4, "(0,1);(0,1,2,3)"], "S5": [5, "(0,1);(0,1,2,3,4)"], "S6": [6, "(0,1);(0,1,2,3,4,5)"],
    "A4": [4, "(0,1,2);(1,2,3)"], "A5": [5, "(0,1,2);(0,1,2,3,4)"], "A6": [6, "(0,1,2);(1,2,3,4,5)"],
    "D5": [5, "(0,1,2,3,4);(1,4)(2,3)"], "D6": [6, "(0,1,2,3,4,5);(1,5)(2,4)"],
    "PSL(2,7)": [7, "(0,1,2,3,4,5,6);(1,2,4)(3,6,5);(1,6)(2,3)"],
    "C2 wr C2 (D4)": [4, "(0,1);(0,2)(1,3)"],
  };

  let classes = [];
  function computeClasses() {
    const msg = $("#ar-gmsg"); msg.textContent = ""; $("#ar-classes").innerHTML = ""; classes = [];
    try {
      const deg = +$("#ar-deg").value;
      if (!(deg >= 2 && deg <= 30)) throw new Error("degree must be 2..30");
      const gens = $("#ar-gens").value.split(";").map(s => s.trim()).filter(Boolean).map(s => parsePerm(s, deg));
      if (!gens.length) throw new Error("give at least one generator");
      const id = [...Array(deg).keys()], seen = new Map([[key(id), id]]), queue = [id];
      for (let i = 0; i < queue.length; i++) for (const g of gens) {
        const h = pmul(queue[i], g), k = key(h);
        if (!seen.has(k)) { seen.set(k, h); queue.push(h); if (queue.length > MAX_GROUP) throw new Error(`group order exceeds ${MAX_GROUP} (native limit)`); }
      }
      const done = new Set([key(id)]);
      for (const x of queue) {
        if (done.has(key(x))) continue;
        const cls = [x]; done.add(key(x));
        for (let i = 0; i < cls.length; i++) for (const g of gens) {
          const y = pmul(pmul(pinv(g), cls[i]), g), k = key(y);
          if (!done.has(k)) { done.add(k); cls.push(y); }
        }
        classes.push({rep: x, size: cls.length, order: order(x)});
      }
      classes.sort((a, b) => a.order - b.order || a.size - b.size);
      msg.textContent = `|G| = ${queue.length}, ${classes.length} non-trivial classes; tick one or more`;
      $("#ar-classes").innerHTML = "<tr><th></th><th>representative</th><th>order</th><th>size</th></tr>" + classes.map((c, i) =>
        `<tr><td><input type="checkbox" data-i="${i}"></td><td><code>${cycles(c.rep)}</code></td><td>${c.order}</td><td>${c.size}</td></tr>`).join("");
      $("#ar-classes").onchange = updateGroupSpec;
    } catch (e) { msg.textContent = e.message; }
    updateGroupSpec();
  }
  function updateGroupSpec() {
    const picked = [...document.querySelectorAll("#ar-classes input:checked")].map(el => classes[+el.dataset.i]);
    const gens = $("#ar-gens").value.split(";").map(s => s.trim()).filter(Boolean).join(";");
    $("#ar-gspec").value = picked.length ? `perm:${$("#ar-deg").value}:${gens}:${picked.map(c => cycles(c.rep)).join(";")}` : "";
    $("#ar-gsize").textContent = picked.length ? `|X| = ${picked.reduce((s, c) => s + c.size, 0)}` : "";
  }

  function checkTable(text) {
    const rows = text.trim().split(/[;\n]+/).map(r => r.trim().split(/[\s,]+/).map(Number));
    const m = rows.length;
    if (m < 1 || rows.some(r => r.length !== m || r.some(v => !(Number.isInteger(v) && v >= 0 && v < m))))
      throw new Error("need an m x m table with entries 0..m-1 (rows separated by newlines or ';')");
    for (let y = 0; y < m; y++) if (new Set(rows.map(r => r[y])).size !== m) throw new Error(`x -> x^${y} is not a bijection`);
    for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) for (let c = 0; c < m; c++)
      if (rows[rows[a][b]][c] !== rows[rows[a][c]][rows[b][c]]) throw new Error(`not self-distributive at (${a},${b},${c})`);
    if (rows.some((r, x) => r[x] !== x)) throw new Error("not a quandle (x^x != x): only faithful quandles are supported");
    const acts = new Set([...Array(m).keys()].map(x => rows.map(r => r[x]).join(",")));
    if (acts.size < m) throw new Error("not faithful (two elements act the same way): not supported");
    return "table:" + rows.map(r => r.join(" ")).join(";");
  }

  // Rack table x^y = y^-1 x y of a perm: or table: spec (null for other specs).
  function specTable(spec) {
    if (spec.startsWith("table:")) return spec.slice(6).split(";").map(r => r.trim().split(/\s+/).map(Number));
    if (!spec.startsWith("perm:")) return null;
    const [, d, g, r] = spec.split(":"), deg = +d;
    const gens = g.split(";").filter(Boolean).map(x => parsePerm(x, deg));
    const elems = [], idx = new Map();
    for (const rep of r.split(";").filter(Boolean).map(x => parsePerm(x, deg))) {
      if (idx.has(key(rep))) continue;
      idx.set(key(rep), elems.length); elems.push(rep);
      for (let i = elems.length - 1; i < elems.length; i++) for (const h of gens) {
        const y = pmul(pmul(pinv(h), elems[i]), h);
        if (!idx.has(key(y))) { idx.set(key(y), elems.length); elems.push(y); }
      }
    }
    return elems.map(x => elems.map(y => idx.get(key(pmul(pmul(pinv(y), x), y)))));
  }
  // A bijection f with f(a[x][y]) = b[f(x)][f(y)], or null.
  function findIso(a, b) {
    const m = a.length;
    if (b.length !== m) return null;
    const sig = t => t.map((_, y) => {
      const seen = [], c = [];
      for (let s = 0; s < m; s++) { if (seen[s]) continue; let l = 0; for (let x = s; !seen[x]; x = t[x][y]) { seen[x] = 1; l++; } c.push(l); }
      return c.sort((p, q) => p - q).join(".");
    });
    const sa = sig(a), sb = sig(b);
    if ([...sa].sort().join() !== [...sb].sort().join()) return null;
    const gens = [], inC = new Uint8Array(m), cl = [];
    for (let x0 = 0; x0 < m; x0++) {
      if (inC[x0]) continue;
      gens.push(x0); inC[x0] = 1; cl.push(x0);
      for (let i = 0; i < cl.length; i++) for (let j = 0; j <= i; j++)
        for (const z of [a[cl[i]][cl[j]], a[cl[j]][cl[i]]]) if (!inC[z]) { inC[z] = 1; cl.push(z); }
    }
    function extend(f, fi, list, x, w) {
      const q = [[x, w]];
      while (q.length) {
        const [u, v] = q.pop();
        if (f[u] >= 0) { if (f[u] !== v) return false; continue; }
        if (fi[v] >= 0 || sa[u] !== sb[v]) return false;
        f[u] = v; fi[v] = u; list.push(u);
        for (const y of list) { q.push([a[u][y], b[v][f[y]]]); q.push([a[y][u], b[f[y]][v]]); }
      }
      return true;
    }
    function bt(i, f, fi, list) {
      if (i === gens.length) return list.length === m ? f : null;
      if (f[gens[i]] >= 0) return bt(i + 1, f, fi, list);
      for (let v = 0; v < m; v++) {
        if (fi[v] >= 0 || sb[v] !== sa[gens[i]]) continue;
        const F = f.slice(), FI = fi.slice(), L = list.slice();
        if (extend(F, FI, L, gens[i], v)) { const r = bt(i + 1, F, FI, L); if (r) return r; }
      }
      return null;
    }
    return bt(0, Array(m).fill(-1), Array(m).fill(-1), []);
  }
  window.RackTools = {specTable, findIso};

  let library = null;
  async function loadLibrary() {
    if (!library) {
      $("#ar-lib").innerHTML = "<tr><td>loading…</td></tr>";
      library = await fetch("quandles.json").then(r => r.json()).catch(() => []);
      const orders = [...new Set(library.map(q => q.o))].sort((a, b) => a - b);
      $("#ar-lorder").innerHTML = orders.map(o => `<option>${o}</option>`).join("");
    }
    const o = +$("#ar-lorder").value;
    $("#ar-lib").innerHTML = "<tr><th>quandle</th><th>|X|</th><th>|Inn|</th><th></th></tr>" + library.filter(q => q.o === o).map(q =>
      `<tr><td>SmallQuandle(${q.o}, ${q.i})</td><td>${q.o}</td><td>${q.g || ""}</td><td><button type="button" data-t="${q.t}">open</button></td></tr>`).join("");
  }

  function show(tab) {
    document.querySelectorAll("#addrack .tab").forEach(b => b.classList.toggle("on", b.dataset.tab === tab));
    document.querySelectorAll("#addrack .pane").forEach(p => p.hidden = p.id !== `ar-${tab}`);
    if (tab === "library") loadLibrary();
  }
  function open(spec) { $("#addrack").close(); openCustom(spec); }

  window.addEventListener("DOMContentLoaded", () => {
    const dlg = $("#addrack");
    $("#addbtn").onclick = () => { dlg.showModal(); show("group"); };
    dlg.querySelectorAll(".tab").forEach(b => b.onclick = () => show(b.dataset.tab));
    $("#ar-close").onclick = () => dlg.close();
    $("#ar-preset").innerHTML = "<option value=''>preset…</option>" + Object.keys(PRESETS).map(k => `<option>${k}</option>`).join("");
    $("#ar-preset").onchange = e => { const p = PRESETS[e.target.value]; if (p) { $("#ar-deg").value = p[0]; $("#ar-gens").value = p[1]; computeClasses(); } };
    $("#ar-gcompute").onclick = computeClasses;
    $("#ar-gopen").onclick = () => { if ($("#ar-gspec").value) open($("#ar-gspec").value); };
    $("#ar-lorder").onchange = loadLibrary;
    $("#ar-lib").onclick = e => { const b = e.target.closest("button[data-t]"); if (b) open("table:" + b.dataset.t); };
    $("#ar-topen").onclick = () => { try { open(checkTable($("#ar-tabletext").value)); } catch (e) { $("#ar-tmsg").textContent = e.message; } };
    $("#ar-sopen").onclick = () => { if ($("#ar-spec").value.trim()) open($("#ar-spec").value); };
  });
})();
