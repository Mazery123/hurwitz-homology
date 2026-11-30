// "+ Add rack" dialog: permutation group + conjugacy classes, connected quandle library,
// pasted rack table, or a raw spec.  Every route ends in openCustom(spec).
(function () {
  const MAX_GROUP = 10000000, LIST_LIMIT = 200000, CLASS_LIMIT = 50000, SAMPLES = 4000;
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
    "C_n ⋊_a C_m": [["n", "a"], ([n, a]) => { need(n >= 2 && gcd(a, n) === 1 && a % n !== 1, "need gcd(a, n) = 1 and a ≠ 1 mod n");
      let m = 1; for (let x = a % n; x !== 1; x = x * a % n) m++;
      return [n, `${fromMap(n, x => (x + 1) % n)};${fromMap(n, x => x * a % n)}`, `C_${n} ⋊ C_${m} (x ↦ ${a}x)`]; }],
    "F_p^k ⋊ (matrices A)": [["p", "k", "A"], ([p, k, A]) => {
      need(isPrime(p) && k >= 1 && p ** k <= 255, "p prime, p^k <= 255");
      const mats = String(A).split("|").map(m => m.trim().split(";").map(r => r.trim().split(/[\s,]+/).map(v => ((+v % p) + p) % p)));
      need(mats.every(m => m.length === k && m.every(r => r.length === k && r.every(Number.isInteger))), `A: k x k matrices, rows split by ';', matrices by '|'`);
      const vec = x => range(k).map(i => Math.floor(x / p ** i) % p), num = v => v.reduce((s, c, i) => s + c * p ** i, 0);
      const gens = range(k).map(j => fromMap(p ** k, x => num(vec(x).map((c, i) => (c + (i === j)) % p))));
      gens.push(...mats.map(m => fromMap(p ** k, x => { const v = vec(x); return num(m.map(r => r.reduce((s, c, j) => s + c * v[j], 0) % p)); })));
      return [p ** k, gens.join(";")]; }],
    "M11 (Mathieu)": [[], () => [11, "(0,1,2,3,4,5,6,7,8,9,10);(2,6,10,7)(3,9,4,5)"]],
  };
  const FDEFAULT = {n: 4, p: 5, m: 2, k: 3, a: 2, A: "2 0;0 2"};
  const gcd = (x, y) => y ? gcd(y, x % y) : Math.abs(x);
  function showFamilyParams() {
    const [params] = FAMILIES[$("#ar-fam").value];
    const fam = $("#ar-fam").value, dflt = q => fam.startsWith("F_p") && q === "k" ? 2 : fam.startsWith("F_p") && q === "p" ? 3 : FDEFAULT[q];
    $("#ar-fparams").innerHTML = params.map(q => q === "A" ? `A <input data-q="A" value="${dflt(q)}" style="width:12em" title="k x k matrices mod p: rows split by ';', matrices by '|'">`
      : `${q} <input data-q="${q}" type="number" min="1" value="${dflt(q)}">`).join(" ");
  }
  let timer = null;
  const later = f => { clearTimeout(timer); timer = setTimeout(f, 300); };
  let pending = null;   // first factor of a direct product being built with "× another group"
  function loadGroup(name, deg, gens) {
    if (pending) {
      const first = pending; pending = null; $("#ar-pending").textContent = "";
      if (first.deg + deg > 255) { $("#ar-gmsg").textContent = `the product needs degree ${first.deg + deg} > 255`; return; }
      [name, deg, gens] = productOf([[first.name, first.deg, first.gens], [name, deg, gens]]);
    }
    $("#ar-gname").textContent = name; $("#ar-deg").value = deg; $("#ar-gens").value = gens; computeClasses();
  }
  function buildFamily() {
    const fam = $("#ar-fam").value, [params, build] = FAMILIES[fam];
    const vals = params.map(q => { const v = document.querySelector(`#ar-fparams input[data-q="${q}"]`).value; return q === "A" ? v : +v; });
    try {
      const [deg, gens, name] = build(vals);
      loadGroup(name || fam.replace(/(?<![A-Za-z])([nmkpa])(?![A-Za-z])/g, v => vals[params.indexOf(v)] ?? v), deg, gens);
    } catch (e) { $("#ar-gmsg").textContent = e.message; }
  }
  // Direct product of [name, degree, generators] factors, acting on disjoint blocks of points.
  function productOf(factors) {
    let off = 0; const gens = [];
    for (const [, d, g] of factors) {
      for (const x of g.split(";").map(t => t.trim()).filter(Boolean))
        gens.push(x.replace(/\d+/g, v => String(+v + off)));
      off += d;
    }
    const wrap = n => / [x×:.] /.test(n) ? `(${n})` : n;
    return [factors.map(f => wrap(f[0])).join(" × "), off, gens.filter(x => x !== "()").join(";")];
  }
  const norm = t => t.toLowerCase().replace(/[\s_]/g, "").replace(/×/g, "x");
  // One group from a name such as S5, A_6, D7, C12, Q8, AGL(1,7), PSL(2,11), GL(2,3), M11, or a SmallGroups name.
  function namedGroup(text) {
    const t = norm(text);
    let m;
    const fam = (k, args, label) => { const [deg, gens, name] = FAMILIES[k][1](args); return [label || name, deg, gens]; };
    try {
      if ((m = t.match(/^(?:s|sym)\(?(\d+)\)?$/))) return fam("S_n", [+m[1]], `S_${m[1]}`);
      if ((m = t.match(/^(?:a|alt)\(?(\d+)\)?$/))) return fam("A_n", [+m[1]], `A_${m[1]}`);
      if ((m = t.match(/^(?:c|z|z\/)(\d+)$/))) return fam("C_n", [+m[1]], `C_${m[1]}`);
      if ((m = t.match(/^d\(?(\d+)\)?$/))) return fam("D_n (n-gon)", [+m[1]], `D_${m[1]} (${m[1]}-gon)`);
      if ((m = t.match(/^agl\(1,(\d+)\)$/))) return fam("AGL(1,p)", [+m[1]], `AGL(1,${m[1]})`);
      if ((m = t.match(/^(psl|pgl|gl|sl)\((\d+),(\d+)\)$/))) {
        const [, k, n, q] = m, K = k.toUpperCase();
        if (k.startsWith("p")) { if (n !== "2") return null; return fam(`${K}(2,p)`, [+q], `${K}(2,${q})`); }
        if (!isPrime(+q) || (+q) ** (+n) - 1 > 255) return null;
        return fam(`${K}(n,p)`, [+n, +q], `${K}(${n},${q})`);
      }
      if (t === "m11") return fam("M11 (Mathieu)", [], "M11");
      if (t === "m12") return ["M12", 12, "(0,1,2,3,4,5,6,7,8,9,10);(2,6,10,7)(3,9,4,5);(0,11)(1,10)(2,5)(3,7)(4,8)(6,9)"];
    } catch (e) { return null; }
    const g = (smallGroups || []).find(g => norm(g.d) === t || (g.a && norm(g.a) === t));
    return g ? [g.d, g.n, g.g] : null;
  }
  // Split "A x B x C" at top level (not inside parentheses).
  function factorsOf(text) {
    const out = []; let depth = 0, cur = "";
    for (const ch of text) {
      if (ch === "(") depth++; if (ch === ")") depth--;
      if (!depth && (ch === "×" || ch === "x" || ch === "X") && /\s$|\d$|\)$/.test(cur) ) { out.push(cur); cur = ""; continue; }
      cur += ch;
    }
    out.push(cur);
    return out.map(f => f.trim()).filter(Boolean);
  }
  let smallGroups = null, gHits = [];
  async function searchGroups() {
    if (!smallGroups) smallGroups = await fetch("smallgroups.json").then(r => r.json()).catch(() => []);
    const q = $("#ar-gq").value.trim(), qn = norm(q);
    gHits = [];
    if (q) {
      const fs = factorsOf(q), parsed = fs.map(namedGroup);
      if (parsed.every(Boolean) && fs.length > 1) {
        const [name, deg, gens] = productOf(parsed);
        if (deg <= 255) gHits.push({name, deg, gens, note: "direct product"});
      } else if (fs.length === 1 && parsed[0] && (/^d\(?\d/.test(qn) || !smallGroups.some(g => norm(g.d) === qn || (g.a && norm(g.a) === qn))))
        gHits.push({name: parsed[0][0], deg: parsed[0][1], gens: parsed[0][2], note: "family"});
      for (const h of gHits) try { h.order = groupOrderOf(h.gens.split(";").filter(Boolean).map(x => parsePerm(x, h.deg)), h.deg); } catch (e) {}
      const sg = /^\d+$/.test(q) ? smallGroups.filter(g => g.o === +q)
        : smallGroups.filter(g => norm(g.d).includes(qn) || (g.a && norm(g.a).includes(qn)))
            .sort((x, y) => (norm(y.d) === qn || norm(y.a || "") === qn) - (norm(x.d) === qn || norm(x.a || "") === qn) || x.o - y.o);
      for (const g of sg) gHits.push({name: g.d, deg: g.n, gens: g.g, note: `SmallGroup(${g.o},${g.i})${g.a && g.a !== g.d ? ` = ${g.a}` : ""}`, order: g.o});
    }
    $("#ar-sglist").innerHTML = gHits.slice(0, 200).map((h, j) =>
      `<tr data-j="${j}"${j ? "" : ` class="best"`}><td>${esc(h.name)}</td><td class="meta">${h.order ? `order ${h.order}` : ""}</td><td class="meta">${esc(h.note)}</td></tr>`).join("") +
      (gHits.length > 200 ? `<tr><td colspan="3" class="meta">${gHits.length - 200} more; refine the search</td></tr>` : "") +
      (q && !gHits.length ? `<tr><td class="meta">no match: try a name like S5, D7, C3 x C5, PSL(2,7), or an order ≤ 200</td></tr>` : "");
  }
  function pickHit(j) { const h = gHits[j]; if (h) loadGroup(h.name, h.deg, h.gens); }

  let classes = [], groupOrder = 0, library = null;
  // |<gens>| by Schreier-Sims (no enumeration); permutations compose as pmul(a, b) = "a then b".
  function groupOrderOf(gens, deg) {
    const id = [...Array(deg).keys()], idk = key(id), levels = [];
    const orbit = L => { const t = new Map([[L.b, id]]), q = [L.b];
      for (let i = 0; i < q.length; i++) for (const s of L.gens) { const y = s[q[i]]; if (!t.has(y)) { t.set(y, pmul(t.get(q[i]), s)); q.push(y); } }
      L.t = t; };
    const strip = (h, from) => { for (let i = from; i < levels.length; i++) { const L = levels[i], x = h[L.b]; if (!L.t.has(x)) return h; h = pmul(h, pinv(L.t.get(x))); } return h; };
    const add = (g, i) => {
      if (i === levels.length) levels.push({b: g.findIndex((v, j) => v !== j), gens: [], t: null});
      const L = levels[i]; L.gens.push(g); orbit(L);
      for (const [x, u] of [...L.t]) for (const s of [...L.gens]) {
        const h = strip(pmul(pmul(u, s), pinv(L.t.get(s[x]))), i + 1);
        if (key(h) !== idk) add(h, i + 1);
      }
    };
    for (const g of gens) { const h = strip(g, 0); if (key(h) !== idk) add(h, 0); }
    return levels.reduce((n, L) => n * L.t.size, 1);
  }
  function computeClasses() {
    const msg = $("#ar-gmsg"); msg.textContent = ""; $("#ar-gorder").textContent = ""; $("#ar-classes").innerHTML = ""; classes = [];
    try {
      const deg = +$("#ar-deg").value;
      if (!(deg >= 2 && deg <= 255)) throw new Error("degree must be 2..255");
      const gens = $("#ar-gens").value.split(";").map(s => s.trim()).filter(Boolean).map(s => parsePerm(s, deg));
      if (!gens.length) throw new Error("give at least one generator");
      const id = [...Array(deg).keys()], total = groupOrderOf(gens, deg);
      if (total > MAX_GROUP) throw new Error(`|G| = ${total} exceeds the solver's maximum of ${MAX_GROUP}`);
      const large = total > LIST_LIMIT;
      let candidates;
      if (!large) {
        const seen = new Set([key(id)]); candidates = [id];
        for (let i = 0; i < candidates.length; i++) for (const g of gens) {
          const h = pmul(candidates[i], g), k = key(h);
          if (!seen.has(k)) { seen.add(k); candidates.push(h); }
        }
      } else {
        // Too many elements to list: take generators, their pairwise products, random elements and all their powers.
        const base = [...gens]; for (const a of gens) for (const b of gens) base.push(pmul(a, b));
        let x = id;
        for (let i = 0; i < SAMPLES; i++) { x = pmul(x, gens[Math.floor(Math.random() * gens.length)]); if (i % 3 === 2) base.push(x); }
        candidates = [];
        for (const b of base) { let y = b; for (let e = 0; e < 64 && key(y) !== key(id); e++) { candidates.push(y); y = pmul(y, b); } }
      }
      const done = new Set([key(id)]); let skipped = 0;
      for (const x of candidates) {
        if (done.has(key(x))) continue;
        const cls = [x], mine = new Set([key(x)]);
        for (let i = 0; i < cls.length && cls.length <= CLASS_LIMIT; i++) for (const g of gens) {
          const y = pmul(pmul(pinv(g), cls[i]), g), k = key(y);
          if (!mine.has(k)) { mine.add(k); cls.push(y); }
        }
        if (cls.length > CLASS_LIMIT) { skipped++; continue; }
        for (const k of mine) done.add(k);
        classes.push({rep: x, size: cls.length, order: order(x)});
      }
      classes.sort((a, b) => a.order - b.order || a.size - b.size);
      groupOrder = total; $("#ar-gorder").textContent = `order ${total}`;
      msg.textContent = large
        ? `|G| = ${total}: too large to list every class, so these are the classes (of size ≤ ${CLASS_LIMIT}) of generators, their products, random elements and their powers${skipped ? `; ${skipped} larger classes hidden` : ""}. Tick one or more to build the rack`
        : `|G| = ${total}, ${classes.length} non-trivial classes; tick one or more to build the rack`;
      $("#ar-classes").innerHTML = "<tr><th></th><th>representative</th><th>order</th><th>size</th><th>names</th></tr>" + classes.map((c, i) =>
        `<tr><td><input type="checkbox" data-i="${i}"></td><td><code>${cycles(c.rep)}</code></td><td>${c.order}</td><td>${c.size}</td>` +
        `<td class="cname" data-i="${i}">${esc(classLabel(c.rep, deg))}</td></tr>`).join("");
      nameClasses(deg, $("#ar-gens").value.split(";").map(s => s.trim()).filter(Boolean).join(";"));
      $("#ar-classes").onchange = updateGroupSpec;
    } catch (e) { msg.textContent = e.message; }
    updateGroupSpec();
  }
  // Descriptive name of a class from its representative (family-aware for D_n and AGL(1,p)).
  function classLabel(rep, deg) {
    const g = $("#ar-gname").textContent;
    if (classes.find(c => c.rep === rep)?.size === 1) return "central element (trivial rack)";
    if (g.includes("×")) return cycleType(rep, deg);
    if (g.startsWith("D_")) {
      const sh = rep[0];
      return rep.every((v, i) => v === (i + sh) % deg) ? `rotations by ±${Math.min(sh, deg - sh)}` : "reflections";
    }
    if (g.startsWith("AGL(1,") || /^C_\d+ ⋊/.test(g)) {
      const m = (rep[1] - rep[0] + deg) % deg, size = classes.find(c => c.rep === rep)?.size;
      return m === 1 ? "translations" : `x ↦ ${m}x + b` + (size === deg ? `, ≅ Aff(Z/${deg}, ${m}) (affine:${deg}:${m})` : "");
    }
    return cycleType(rep, deg);
  }
  function cycleType(rep, deg) {
    const lens = []; const seen = [];
    for (let s = 0; s < deg; s++) { if (seen[s]) continue; let l = 0; for (let x = s; !seen[x]; x = rep[x]) { seen[x] = 1; l++; } if (l > 1) lens.push(l); }
    lens.sort((a, b) => b - a);
    if (lens.every(l => l === 2)) return lens.length === 1 ? "transpositions" : lens.length === 2 ? "double transpositions" : `products of ${lens.length} disjoint transpositions`;
    if (lens.length === 1) return `${lens[0]}-cycles`;
    return `cycle type ${lens.join("·")}`;
  }
  async function ensureLibrary() {
    if (!library) library = await fetch("quandles.json").then(r => r.json()).catch(() => []);
    return library;
  }
  // Append names of isomorphic catalogue racks and library quandles to each class row.
  async function nameClasses(deg, gens) {
    const lib = await ensureLibrary(), snapshot = classes;
    const list = typeof racks !== "undefined" ? racks : [];
    for (let i = 0; i < snapshot.length; i++) {
      await new Promise(r => setTimeout(r, 0));
      if (classes !== snapshot) return;
      const c = snapshot[i];
      if (c.size > 400) continue;
      const t = specTable(`perm:${deg}:${gens}:${cycles(c.rep)}`), names = [];
      for (const r of list) if (!r.same_as && r.size === t.length && r.rack_table &&
                               findIso(t, r.rack_table.split(";").map(row => row.split(" ").map(Number)))) names.push(r.name, ...(r.also || []));
      if (t.length <= 47) for (const q of lib) if (q.o === t.length && findIso(t, q.t.split(";").map(row => row.split(" ").map(Number))))
        names.push(`SmallQuandle(${q.o},${q.i})`, ...(q.a || []));
      const cell = document.querySelector(`#ar-classes .cname[data-i="${i}"]`);
      if (!cell) return;
      const own = cell.textContent, extra = [...new Set(names.filter(n => !n.startsWith("table rack") && !own.includes(n)))];
      if (cell && extra.length) cell.innerHTML = `${esc(own)}<br><span class="meta">≅ ${extra.map(esc).join(", ")}</span>`;
    }
  }
  function updateGroupSpec() {
    const picked = [...document.querySelectorAll("#ar-classes input:checked")].map(el => classes[+el.dataset.i]);
    const gens = $("#ar-gens").value.split(";").map(s => s.trim()).filter(Boolean).join(";");
    $("#ar-gspec").value = picked.length ? `perm:${$("#ar-deg").value}:${gens}:${picked.map(c => cycles(c.rep)).join(";")}` : "";
    $("#ar-gsize").textContent = picked.length ? `|X| = ${picked.reduce((s, c) => s + c.size, 0)}` : "";
    $("#ar-gopen").disabled = !picked.length;
    $("#ar-grack").textContent = picked.length ? describeRack($("#ar-gspec").value) : "tick at least one class";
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
      const head = `rack: ${m} element${m > 1 ? "s" : ""}, ${nc} component${nc > 1 ? "s" : ""}`;
      if (twin) return `${head}; isomorphic to catalogue rack ${twin.name}, which Open shows`;
      if (groupOrder > MAX_GROUP) return `${head}; |G| = ${groupOrder} exceeds the solver's maximum of ${MAX_GROUP}, so it opens but cannot be run`;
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
    return "table:" + rows.map(r => r.join(" ")).join(";");
  }

  // Rack table x^y = y^-1 x y of a perm: or table: spec (null for other specs).
  function specTable(spec) {
    if (spec.startsWith("table:")) return spec.slice(6).split(";").map(r => r.trim().split(/[\s,]+/).map(Number));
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

  const qnames = q => [...(q.a || []), ...(q.aff ? [`affine over ${q.aff}`] : []),
                       ...(q.inn ? [q.c ? `not faithful: covers a class of ${q.c} elements of ${q.inn}`
                                        : `class of ${q.o} elements of order ${q.r} in ${q.inn}`] : [])];
  async function loadLibrary() {
    if (!$("#ar-lorder").options.length) {
      $("#ar-lib").innerHTML = "<tr><td>loading…</td></tr>";
      await ensureLibrary();
      const orders = [...new Set(library.map(q => q.o))].sort((a, b) => a - b);
      $("#ar-lorder").innerHTML = `<option value="">all</option>` + orders.map(o => `<option>${o}</option>`).join("");
      $("#ar-lorder").value = "3";
    }
    const o = +$("#ar-lorder").value, q = $("#ar-lq").value.trim().toLowerCase().replace(/\s/g, "");
    const hits = library.filter(x => (!o || x.o === o) &&
      (!q || [`smallquandle(${x.o},${x.i})`, ...qnames(x)].some(n => n.toLowerCase().replace(/\s/g, "").includes(q))));
    $("#ar-lib").innerHTML = "<tr><th>quandle</th><th>|X|</th><th>names</th><th>|Inn|</th><th></th></tr>" + hits.slice(0, 300).map(x =>
      `<tr><td>SmallQuandle(${x.o}, ${x.i})</td><td>${x.o}</td><td>${qnames(x).map(esc).join("<br>")}</td><td>${x.g || ""}</td>` +
      `<td><button type="button" data-t="${x.t}"${x.c ? ` title="not faithful: Hur only (no CHur)"` : ""}>open</button></td></tr>`).join("") +
      (hits.length > 300 ? `<tr><td colspan="5" class="meta">${hits.length - 300} more; refine the search</td></tr>` : "") +
      (!hits.length ? `<tr><td colspan="5" class="meta">no match</td></tr>` : "");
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
    $("#ar-gq").oninput = () => later(searchGroups);
    $("#ar-gq").onkeydown = async e => { if (e.key === "Enter") { await searchGroups(); pickHit(0); } };
    $("#ar-sglist").onclick = e => { const tr = e.target.closest("tr[data-j]"); if (tr) pickHit(+tr.dataset.j); };
    $("#ar-times").onclick = () => {
      pending = {name: $("#ar-gname").textContent, deg: +$("#ar-deg").value, gens: $("#ar-gens").value};
      $("#ar-pending").textContent = `now choose the second factor: ${pending.name} × ?`; $("#ar-gq").value = ""; $("#ar-gq").focus(); searchGroups(); };
    $("#ar-gopen").onclick = () => { if ($("#ar-gspec").value) open($("#ar-gspec").value); };
    $("#ar-lorder").onchange = loadLibrary;
    $("#ar-lq").oninput = () => later(loadLibrary);
    $("#ar-lib").onclick = e => { const b = e.target.closest("button[data-t]"); if (b) open("table:" + b.dataset.t); };
    $("#ar-topen").onclick = () => { try { open(checkTable($("#ar-tabletext").value)); } catch (e) { $("#ar-tmsg").textContent = e.message; } };
    $("#ar-sopen").onclick = () => { if ($("#ar-specinput").value.trim()) open($("#ar-specinput").value); };
  });
})();
