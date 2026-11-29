// "+ Add rack" dialog: permutation group + conjugacy classes, connected quandle library,
// pasted rack table, or a raw spec.  Every route ends in openCustom(spec).
(function () {
  const MAX_GROUP = 8192, LIST_LIMIT = 100000;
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

  const range = n => [...Array(n).keys()];
  const cyc = a => `(${a.join(",")})`;
  const fromMap = (deg, f) => cycles(range(deg).map(f));
  const isPrime = p => p > 1 && range(Math.floor(Math.sqrt(p)) - 1).every(i => p % (i + 2));
  const primRoot = p => range(p).slice(2).find(g => { let x = 1; for (let e = 1; e < p - 1; e++) { x = x * g % p; if (x === 1) return false; } return true; }) || 1;
  const modInv = (a, p) => range(p).find(x => a * x % p === 1);
  function need(cond, msg) { if (!cond) throw new Error(msg); }
  // GL/SL(n,p) acting on the p^n - 1 non-zero vectors of F_p^n.
  function matrixGroup(n, p, special) {
    need(isPrime(p), "p must be prime"); need(n >= 1 && Math.pow(p, n) - 1 <= 255, "need p^n - 1 <= 255");
    need(!special || n >= 2, "SL needs n >= 2");
    const N = Math.pow(p, n), vec = v => range(n).map(i => Math.floor(v / Math.pow(p, i)) % p);
    const idx = w => w.reduce((s, x, i) => s + x * Math.pow(p, i), 0);
    const act = M => fromMap(N - 1, v => idx(M.map(row => row.reduce((s, m, j) => s + m * vec(v + 1)[j], 0) % p)) - 1);
    const I = () => range(n).map(i => range(n).map(j => +(i === j)));
    const mats = [];
    if (!special) { const D = I(); D[0][0] = primRoot(p); mats.push(D); }
    if (n >= 2) for (let i = 0; i < n; i++) { const E = I(); E[i][(i + 1) % n] = 1; mats.push(E); if (n === 2) break; }
    if (n === 2) { const E = I(); E[1][0] = 1; mats.push(E); }
    return [N - 1, mats.map(act).filter(c => c !== "()").join(";")];
  }
  function projective(p, special) {
    need(isPrime(p) && p > 2, "p must be an odd prime"); const g = primRoot(p), a = special ? g * g % p : g;
    const inf = p;
    return [p + 1, [fromMap(p + 1, x => x === inf ? inf : (x + 1) % p), fromMap(p + 1, x => x === inf ? inf : x * a % p),
                    fromMap(p + 1, x => x === inf ? 0 : x === 0 ? inf : (p - modInv(x, p)) % p)].join(";")];
  }
  const FAMILIES = {
    "S_n": [["n"], ([n]) => { need(n >= 2, "n >= 2"); return [n, `(0,1);${cyc(range(n))}`]; }],
    "A_n": [["n"], ([n]) => { need(n >= 3, "n >= 3"); return [n, `(0,1,2);${cyc(n % 2 ? range(n) : range(n).slice(1))}`]; }],
    "D_n (n-gon)": [["n"], ([n]) => { need(n >= 3, "n >= 3"); return [n, `${cyc(range(n))};${fromMap(n, i => (n - i) % n)}`]; }],
    "C_n": [["n"], ([n]) => { need(n >= 2, "n >= 2"); return [n, cyc(range(n))]; }],
    "AGL(1,p)": [["p"], ([p]) => { need(isPrime(p), "p must be prime"); return [p, `${fromMap(p, x => (x + 1) % p)};${fromMap(p, x => x * primRoot(p) % p)}`]; }],
    "PGL(2,p)": [["p"], ([p]) => projective(p, false)],
    "PSL(2,p)": [["p"], ([p]) => projective(p, true)],
    "GL(n,p)": [["n", "p"], ([n, p]) => matrixGroup(n, p, false)],
    "SL(n,p)": [["n", "p"], ([n, p]) => matrixGroup(n, p, true)],
    "C_m wr S_k": [["m", "k"], ([m, k]) => { need(m >= 2 && k >= 2, "m, k >= 2"); const d = m * k;
      return [d, [cyc(range(m)), fromMap(d, x => x < m ? x + m : x < 2 * m ? x - m : x),
                  ...(k > 2 ? [fromMap(d, x => ((Math.floor(x / m) + 1) % k) * m + x % m)] : [])].join(";")]; }],
    "M11 (Mathieu)": [[], () => [11, "(0,1,2,3,4,5,6,7,8,9,10);(2,6,10,7)(3,9,4,5)"]],
  };
  const FDEFAULT = {n: 4, p: 5, m: 2, k: 3};
  function showFamilyParams() {
    const [params] = FAMILIES[$("#ar-fam").value];
    $("#ar-fparams").innerHTML = params.map(q => `${q} <input data-q="${q}" type="number" min="1" value="${FDEFAULT[q]}">`).join(" ");
  }
  let timer = null;
  const later = f => { clearTimeout(timer); timer = setTimeout(f, 300); };
  function loadGroup(name, deg, gens) {
    $("#ar-gname").textContent = name; $("#ar-deg").value = deg; $("#ar-gens").value = gens; computeClasses();
  }
  function buildFamily() {
    const fam = $("#ar-fam").value, [params, build] = FAMILIES[fam];
    const vals = params.map(q => +document.querySelector(`#ar-fparams input[data-q="${q}"]`).value);
    try {
      const [deg, gens] = build(vals);
      loadGroup(fam.replace(/(?<![A-Za-z])([nmkp])(?![A-Za-z])/g, v => vals[params.indexOf(v)] ?? v), deg, gens);
    } catch (e) { $("#ar-gmsg").textContent = e.message; }
  }
  let smallGroups = null;
  async function searchSmallGroups() {
    if (!smallGroups) smallGroups = await fetch("smallgroups.json").then(r => r.json()).catch(() => []);
    const q = $("#ar-sgq").value.trim(), qn = q.toLowerCase().replace(/\s/g, "");
    const hits = !q ? [] : /^\d+$/.test(q) ? smallGroups.filter(g => g.o === +q)
      : smallGroups.filter(g => g.d.toLowerCase().replace(/\s/g, "").includes(qn));
    $("#ar-sglist").innerHTML = hits.slice(0, 200).map((g, j) =>
      `<tr data-j="${smallGroups.indexOf(g)}"><td>SmallGroup(${g.o},${g.i})</td><td>${esc(g.d)}</td><td class="meta">degree ${g.n}</td></tr>`).join("") +
      (hits.length > 200 ? `<tr><td colspan="3" class="meta">${hits.length - 200} more; refine the search</td></tr>` : "") +
      (q && !hits.length ? `<tr><td class="meta">no match</td></tr>` : "");
  }

  let classes = [], groupOrder = 0;
  function computeClasses() {
    const msg = $("#ar-gmsg"); msg.textContent = ""; $("#ar-classes").innerHTML = ""; classes = [];
    try {
      const deg = +$("#ar-deg").value;
      if (!(deg >= 2 && deg <= 255)) throw new Error("degree must be 2..255");
      const gens = $("#ar-gens").value.split(";").map(s => s.trim()).filter(Boolean).map(s => parsePerm(s, deg));
      if (!gens.length) throw new Error("give at least one generator");
      const id = [...Array(deg).keys()], seen = new Map([[key(id), id]]), queue = [id];
      for (let i = 0; i < queue.length; i++) for (const g of gens) {
        const h = pmul(queue[i], g), k = key(h);
        if (!seen.has(k)) { seen.set(k, h); queue.push(h); if (queue.length > LIST_LIMIT) throw new Error(`group order exceeds ${LIST_LIMIT}`); }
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
      groupOrder = queue.length;
      msg.textContent = `|G| = ${queue.length}, ${classes.length} non-trivial classes; tick one or more to build the rack`;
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
    $("#ar-gopen").disabled = !picked.length;
    $("#ar-grack").textContent = picked.length ? describeRack($("#ar-gspec").value) : "";
  }
  // Summary of a generated rack: components, and the catalogue rack it is isomorphic to (if any).
  function describeRack(spec) {
    try {
      const t = specTable(spec), m = t.length, comp = Array(m).fill(-1);
      let nc = 0;
      for (let s = 0; s < m; s++) if (comp[s] < 0) {
        const st = [s]; comp[s] = nc;
        while (st.length) { const x = st.pop(); for (let y = 0; y < m; y++) { const z = t[x][y]; if (comp[z] < 0) { comp[z] = nc; st.push(z); } } }
        nc++;
      }
      const list = typeof racks !== "undefined" ? racks : [];
      const twin = list.find(r => !r.same_as && r.size === m && r.rack_table &&
        findIso(t, r.rack_table.split(";").map(row => row.split(" ").map(Number))));
      const head = `rack: ${m} elements, ${nc} component${nc > 1 ? "s" : ""}`;
      if (twin) return `${head}; isomorphic to catalogue rack ${twin.name}, which Open shows`;
      if (groupOrder > MAX_GROUP) return `${head}; |G| = ${groupOrder} exceeds the generic solver's ${MAX_GROUP}, so it opens but cannot be run yet`;
      return `${head}; new rack, Open shows it and lets you run it`;
    } catch (e) { return e.message; }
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
    $("#addbtn").onclick = () => { dlg.showModal(); show("group"); if (!classes.length) buildFamily(); };
    dlg.querySelectorAll(".tab").forEach(b => b.onclick = () => show(b.dataset.tab));
    $("#ar-close").onclick = () => dlg.close();
    $("#ar-fam").innerHTML = Object.keys(FAMILIES).map(k => `<option>${k}</option>`).join("");
    $("#ar-fam").onchange = () => { showFamilyParams(); buildFamily(); };
    showFamilyParams();
    $("#ar-fparams").oninput = () => later(buildFamily);
    $("#ar-deg").oninput = $("#ar-gens").oninput = () => { $("#ar-gname").textContent = "custom"; later(computeClasses); };
    $("#ar-sgq").oninput = searchSmallGroups;
    $("#ar-sglist").onclick = e => { const tr = e.target.closest("tr[data-j]"); if (!tr) return;
      const g = smallGroups[+tr.dataset.j]; loadGroup(`SmallGroup(${g.o},${g.i}) = ${g.d}`, g.n, g.g); };
    $("#ar-gopen").onclick = () => { if ($("#ar-gspec").value) open($("#ar-gspec").value); };
    $("#ar-lorder").onchange = loadLibrary;
    $("#ar-lib").onclick = e => { const b = e.target.closest("button[data-t]"); if (b) open("table:" + b.dataset.t); };
    $("#ar-topen").onclick = () => { try { open(checkTable($("#ar-tabletext").value)); } catch (e) { $("#ar-tmsg").textContent = e.message; } };
    $("#ar-sopen").onclick = () => { if ($("#ar-spec").value.trim()) open($("#ar-spec").value); };
  });
})();
