"use strict";
const REPO = "Mazery123/hurwitz-homology", DATA_REF = "data", WORKFLOW = "compute.yml";
const $ = s => document.querySelector(s);
let racks = [], summary = {}, current = null, pollTimer = null;
let variant = {space: "whole", field: "F31"};
const VLABEL = (s, f) => `${s === "full" ? "CHur" : s === "multi" ? "Hur by (n₁,…,n_k)" : "Hur"}, ${f === "Q" ? "Q" : "F31"}`;
const vkey = (id, v = variant) => {
  const tags = [...(v.space === "full" ? ["chur"] : v.space === "multi" ? ["mg"] : []), ...(v.field === "Q" ? ["q"] : [])];
  return tags.length ? `${id}--${tags.join("-")}` : id;
};
const churOK = r => r.faithful !== false && (r.speed === "tuned" || !!r.instance || !!r.spec);
const mgOK = r => (r.components || 1) > 1 && !!r.spec;

// raw.githubusercontent caches branch names for ~5 min, so read files at the branch's current commit.
// The ref is polled with If-None-Match; GitHub does not count 304 replies against the API rate limit.
let dataSha = DATA_REF, refEtag = null, refAt = 0;
async function dataRef() {
  if (Date.now() - refAt < 10000) return dataSha;
  refAt = Date.now();
  try {
    const r = await fetch(`https://api.github.com/repos/${REPO}/git/ref/heads/${DATA_REF}`,
                          {headers: refEtag ? {"If-None-Match": refEtag} : {}, cache: "no-store"});
    if (r.status === 200) { refEtag = r.headers.get("ETag"); dataSha = (await r.json()).object.sha; }
  } catch (e) {}
  return dataSha;
}

async function getJSON(path, fallback) {
  try {
    const r = await fetch(`https://raw.githubusercontent.com/${REPO}/${await dataRef()}/${path}`, {cache: "no-store"});
    return r.ok ? await r.json() : fallback;
  } catch (e) { return fallback; }
}

async function sha1hex(s) {
  const b = await crypto.subtle.digest("SHA-1", new TextEncoder().encode(s));
  return [...new Uint8Array(b)].map(x => x.toString(16).padStart(2, "0")).join("");
}

const speedBadge = s => `<span class="badge ${s}">${{tuned: "fast", native: "generic", none: "unsupported"}[s] || s}</span>`;
const stateBadge = s => s ? `<span class="state ${s}">${s}</span>` : "";
const esc = s => String(s).replace(/[&<>"]/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c]));
const fmtTime = s => s < 90 ? `${s.toFixed(0)} s` : s < 5400 ? `${(s / 60).toFixed(1)} min` : `${(s / 3600).toFixed(2)} h`;
const fmtMem = m => m >= 1024 ? `${(m / 1024).toFixed(2)} GiB` : `${m.toFixed(0)} MiB`;

let famFilter = "all";
const famsOf = r => (r.families || [r.family]).map(f => f === "custom" ? "community" : f);
function renderChips() {
  const fams = ["all", ...new Set(racks.filter(r => !r.same_as).flatMap(famsOf))];
  $("#famchips").innerHTML = fams.map(f => `<button type="button" class="chip${f === famFilter ? " on" : ""}" aria-pressed="${f === famFilter}" data-f="${esc(f)}">${esc(f)}</button>`).join("");
}
function renderList() {
  const q = $("#filter").value.trim().toLowerCase(), fast = $("#fastonly").checked;
  renderChips();
  const visible = racks.filter(r => !r.same_as &&
      (!fast || r.speed === "tuned") && (famFilter === "all" || famsOf(r).includes(famFilter)) &&
      [r.id, r.name, r.spec || r.instance, r.family, ...(r.also || [])].join(" ").toLowerCase().includes(q));
  $("#rackcount").textContent = `${visible.length} of ${racks.filter(r => !r.same_as).length} racks`;
  $("#clearfilters").hidden = !q && !fast && famFilter === "all";
  $("#racks tbody").innerHTML = visible.map(r => {
      const s = summary[vkey(r.id)] || {};
      const comp = s.max_n ? `n≤${s.max_n}, j≤${s.max_j}` : "Not yet";
      return `<tr data-id="${esc(r.id)}" class="${current && current.id === r.id ? "sel" : ""}">
        <td><button type="button" class="rack-link"${current && current.id === r.id ? ' aria-current="true"' : ''}>${esc(r.name)}</button><br><span class="spec">${esc(r.spec || r.instance)}</span>${r.also ? `<br><span class="also">≅ ${esc(r.also.join(", "))}</span>` : ""}</td>
        <td class="num">${r.size}</td><td class="num">${r.group_order}</td><td>${speedBadge(r.speed)}</td>
        <td class="num">${comp}</td><td>${stateBadge(s.state)}</td></tr>`;
    }).join("") || `<tr><td colspan="6" class="empty-state">${racks.length ? "No racks match these filters. Try a shorter search or clear filters." : "The rack catalogue could not be loaded. Check your connection and reload the page."}</td></tr>`;
}

function resetFilters() {
  $("#filter").value = ""; $("#fastonly").checked = false; famFilter = "all";
  renderList(); $("#filter").focus();
}

function renderMulti(table) {
  const mg = table.multigrade || {}, ns = Object.keys(mg).map(Number).sort((a, b) => a - b), sel = $("#mgn");
  $("#mgbar").hidden = !ns.length;
  if (!ns.length) { $("#betti").innerHTML = "<tr><td>no data yet: press Request run</td></tr>"; $("#tupdated").textContent = ""; return; }
  const cell = v => v === undefined ? `<td class="na">?</td>` : `<td class="${v === 0 ? "z" : ""}">${v}</td>`;
  const jcols = top => Array.from({length: top + 1}, (_, j) => `<th>j=${j}</th>`).join("");
  const slice = $("#mgview").value === "slice";
  $("#mgnwrap").hidden = slice; $("#mgslice").hidden = !slice;
  let h;
  if (slice) {
    const N = ns[ns.length - 1], k = Object.keys(mg[N])[0].split("_").length;
    const box = $("#mgslice"), prev = [...box.querySelectorAll("select")].map(x => x.value);
    if (box.dataset.k !== String(k) || box.dataset.n !== String(N)) {
      const opts = Array.from({length: N + 1}, (_, v) => `<option>${v}</option>`).join("");
      box.innerHTML = `free <select data-free>${Array.from({length: k}, (_, i) => `<option value="${i}">n<sub>${i + 1}</sub></option>`).join("")}</select>` +
        Array.from({length: k}, (_, i) => `<span data-i="${i}"> n<sub>${i + 1}</sub> = <select data-fix="${i}">${opts}</select></span>`).join("");
      box.dataset.k = k; box.dataset.n = N;
      box.querySelectorAll("select").forEach((x, i) => { if (prev[i] !== undefined && [...x.options].some(o => o.value === prev[i])) x.value = prev[i]; x.onchange = () => refreshDetail(); });
    }
    const free = Number(box.querySelector("[data-free]").value);
    const fix = [...box.querySelectorAll("[data-fix]")].map(x => Number(x.value));
    box.querySelectorAll("[data-i]").forEach(x => x.hidden = Number(x.dataset.i) === free);
    const rest = fix.reduce((s, v, i) => s + (i === free ? 0 : v), 0), rows = [];
    for (let v = 0; v + rest <= N; v++) {
      if (v + rest === 0) continue;
      const d = fix.map((x, i) => i === free ? v : x);
      rows.push([v, d, (mg[v + rest] || {})[d.join("_")] || (mg[v + rest] ? [] : undefined)]);
    }
    const top = Math.max(0, ...rows.map(r => (r[2] || []).length - 1));
    h = `<tr><th>n<sub>${free + 1}</sub></th><th>(n<sub>1</sub>,…,n<sub>k</sub>)</th>${jcols(top)}</tr>`;
    for (const [v, d, row] of rows) h += `<tr><th>${v}</th><th>(${d.join(", ")})</th>${Array.from({length: top + 1}, (_, j) => j >= v + rest ? "<td></td>" : row === undefined ? cell(undefined) : cell(row[j] === undefined && row.length === 0 ? 0 : row[j])).join("")}</tr>`;
    if (!rows.length) h = "<tr><td>the fixed n<sub>i</sub> already exceed the largest computed n</td></tr>";
    $("#mghelp").innerHTML = `rows are n<sub>${free + 1}</sub> with the other n<sub>i</sub> fixed (components in the rack's order), columns are j; filled up to total n = ${N}`;
  } else {
    const keep = Number(sel.value);
    sel.innerHTML = ns.map(n => `<option>${n}</option>`).join("");
    sel.value = ns.includes(keep) ? keep : ns[ns.length - 1];
    const n = Number(sel.value), part = mg[n], degs = Object.keys(part).sort((a, b) => {
      const x = a.split("_").map(Number), y = b.split("_").map(Number);
      for (let i = 0; i < x.length; i++) if (x[i] !== y[i]) return y[i] - x[i];
      return 0;
    });
    const top = Math.max(0, ...degs.map(d => part[d].length - 1));
    h = `<tr><th>(n<sub>1</sub>,…,n<sub>k</sub>)</th>${jcols(top)}</tr>`;
    for (const d of degs) h += `<tr><th>(${d.split("_").join(", ")})</th>${Array.from({length: top + 1}, (_, j) => cell(part[d][j])).join("")}</tr>`;
    const tot = (table.rows || {})[n] || [];
    h += `<tr class="total"><th>total</th>${Array.from({length: top + 1}, (_, j) => cell(tot[j])).join("")}</tr>`;
    $("#mghelp").innerHTML = "rows are multidegrees (n<sub>1</sub>,…,n<sub>k</sub>) (letters from each component, in the order of the rack's components), columns are j";
  }
  const cn = (current && current.component_names) || [], cr = (current && current.component_reps) || [];
  if (cn.length) $("#mghelp").innerHTML += "<br>" + cn.map((c, i) =>
      `n<sub>${i + 1}</sub> counts ${esc(c)}${cr[i] ? `, e.g. ${esc(cr[i])}` : ""}`).join(" · ");
  $("#betti").innerHTML = h;
  $("#tupdated").textContent = table.updated ? `updated ${new Date(table.updated).toLocaleString()}` : "";
}

function renderTable(table, status) {
  $("#mgbar").hidden = true;
  if (variant.space === "multi") return renderMulti(table);
  const rows = table.rows || {}, ns = Object.keys(rows).map(Number).sort((a, b) => a - b);
  if (!ns.length) { $("#betti").innerHTML = "<tr><td>no data yet: press Request run</td></tr>"; $("#tupdated").textContent = ""; return; }
  const maxN = ns[ns.length - 1], maxJ = Math.max(...ns.map(n => rows[n].length - 1));
  const fresh = status && status.state === "running" ? status.completed_n : -1;
  let h = "";
  for (let j = maxJ; j >= 0; j--) {
    h += `<tr><th>j=${j}</th>`;
    for (let n = 1; n <= maxN; n++) {
      const r = rows[n], v = r ? r[j] : undefined;
      if (j > n - 1) h += `<td class="z na">0</td>`;
      else if (v === undefined) h += `<td class="na">?</td>`;
      else h += `<td class="${v === 0 ? "z" : ""}${n === fresh ? " fresh" : ""}">${v}</td>`;
    }
    h += "</tr>";
  }
  h += `<tr><th>n</th>${Array.from({length: maxN}, (_, i) => `<th>${i + 1}</th>`).join("")}</tr>`;
  $("#betti").innerHTML = h;
  $("#tupdated").textContent = table.updated ? `updated ${new Date(table.updated).toLocaleString()} · rows are j (bottom = H_0), columns are n` : "";
}

function renderStatus(st) {
  const box = $("#progress");
  if (!st || !st.state) { box.hidden = true; return; }
  box.hidden = false;
  $("#pbadge").className = `state ${st.state}`; $("#pbadge").textContent = st.state;
  const parts = [];
  if (st.k !== undefined) parts.push(`j≤${st.k}, target n=${st.target_n}`);
  if (st.completed_n !== undefined) parts.push(`completed n=${st.completed_n}`);
  if (st.state === "running" && st.current_n) parts.push(`computing n=${st.current_n}`);
  if (st.elapsed_s) parts.push(`elapsed ${fmtTime(st.elapsed_s)}`);
  if (st.mem_mib) parts.push(`memory ${fmtMem(st.mem_mib)} (peak ${fmtMem(st.peak_mib || st.mem_mib)})`);
  if (st.attempt > 1) parts.push(`job ${st.attempt}`);
  if (st.auto_resume) parts.push("auto-resume on");
  if (st.updated) parts.push(`status ${new Date(st.updated).toLocaleTimeString()}`);
  $("#ptext").textContent = parts.join(" · ");
  $("#plink").hidden = !st.run_url; $("#plink").href = st.run_url || "#";
  let frac = st.target_n ? (st.completed_n || 0) / st.target_n : 0;
  let sec = "";
  if (st.state === "running" && st.sectors) {
    const [a, b] = st.sectors.split("/").map(Number);
    if (b) { frac += (a / b) / st.target_n; sec = `weight ${st.current_n}: ${a}/${b} sectors`; }
  }
  $("#pbar").style.width = `${Math.min(100, 100 * frac)}%`;
  $("#psector").textContent = [sec, st.message].filter(Boolean).join(" · ") +
    (st.state === "running" ? " (status may lag a few minutes)" : "");
  const w = st.weights || {}, ns = Object.keys(w).map(Number).sort((a, b) => a - b);
  const mx = Math.max(1, ...ns.map(n => w[n].seconds));
  $("#pweights").innerHTML = ns.map(n =>
    `<div style="height:${Math.max(4, 100 * w[n].seconds / mx)}%" title="n=${n}: ${fmtTime(w[n].seconds)}, peak ${fmtMem(w[n].peak_mib)}"></div>`).join("") +
    (st.state === "running" && st.current_n ? `<div class="cur" style="height:100%" title="n=${st.current_n} running"></div>` : "");
}

async function refreshDetail() {
  if (!current) return;
  loadHistory(current);
  const key = vkey(current.id), skey = vkey(current.id, {space: variant.space === "multi" ? "multi" : "whole", field: variant.field});
  const unsupported = (variant.space === "full" && !churOK(current)) || (variant.space === "multi" && !mgOK(current));
  const [table, st] = await Promise.all([getJSON(`tables/${key}.json`, {rows: {}}), getJSON(`status/${skey}.json`, null)]);
  if (key !== vkey(current.id)) return;
  if (unsupported) { table.rows = {}; table.multigrade = {}; }
  if (current.pending && (!st || st.updated < current.pending)) {
    renderStatus({state: "queued", message: "waiting for the job to start (submit the issue or the Actions form)"});
  } else {
    if (current.pending) current.pending = null;
    renderStatus(st);
  }
  renderTable(table, st);
  const active = current.pending || (st && (st.state === "running" || st.state === "queued"));
  if (current.active && !active) summary = await getJSON("summary.json", summary);
  current.active = !!active;
  clearTimeout(pollTimer);
  if (active) pollTimer = setTimeout(refreshDetail, 20000);
  if (st) { summary[skey] = Object.assign(summary[skey] || {}, {state: st.state}); renderList(); }
  if (unsupported) $("#betti").innerHTML = variant.space === "multi"
    ? "<tr><td>multidegrees need a rack with several components (with one component the multidegree is just n)</td></tr>"
    : (current.faithful === false ? "<tr><td>CHur is not defined here: the rack is not faithful (Hur only)</td></tr>" : "<tr><td>CHur needs a rack the runner can rebuild (catalogue or spec)</td></tr>");
}

function openRack(r) {
  current = r; location.hash = encodeURIComponent(vkey(r.id));
  $("#detail").hidden = false;
  $("#dtitle").textContent = `${r.name} · H_j(${VLABEL(variant.space, variant.field)})`;
  $("#dmeta").innerHTML = `<code>${esc(r.spec || r.instance)}</code>` + (r.size != null ? ` · |X|=${r.size}` : "") +
    (r.group_order != null ? ` · |G|=${r.group_order}` : "") +
    (r.components ? ` · ${r.components} component${r.components > 1 ? "s" : ""}` : "") + ` · ${speedBadge(r.speed || "native")}` +
    ((r.component_reps || []).length ? "<br>class representatives: " + r.component_reps.map((c, i) =>
      `${esc((r.component_names || [])[i] || "")} <code>${esc(c)}</code>`).join(" · ") : "");
  $("#rmsg").textContent = "";
  renderAliases(r); histSha = null;
  renderList(); refreshDetail();
}

function renderAliases(r) {
  const al = racks.filter(x => x.same_as === r.id), box = $("#aliases");
  box.hidden = !al.length;
  if (!al.length) return;
  box.querySelector("summary").textContent = `${al.length} isomorphic alias${al.length > 1 ? "es" : ""}: ${al.map(x => x.name).join(", ")}`;
  box.querySelector("table").innerHTML = al.map(x => `<tr><td>${esc(x.name)}</td><td><code>${esc(x.spec || x.instance)}</code></td><td>${esc(x.family)}</td></tr>`).join("");
}

const dur = s => s == null ? "" : s < 90 ? `${Math.round(s)} s` : s < 5400 ? `${Math.round(s / 60)} min` : `${Math.floor(s / 3600)} h ${String(Math.round(s % 3600 / 60)).padStart(2, "0")} min`;
let histSha = null;
async function loadHistory(r) {
  const sha = await dataRef();
  if (sha === histSha) return;
  histSha = sha;
  const h = await getJSON(`history/${r.id}.json`, []);
  if (current !== r) return;
  $("#hcount").textContent = h.length ? `(${h.length})` : "(none yet)";
  $("#history tbody").innerHTML = h.map(x => histRow(x, false)).join("");
}

const histRow = (x, rackCell) => `<tr${rackCell ? ` data-id="${esc(x.rack)}" data-v="${(x.spaces || []).includes("multi") ? "multi" : "whole"}/${esc(x.field || "F31")}"` : ""}><td>${esc(new Date(x.updated).toLocaleString())}</td>` +
  (rackCell ? `<td><code>${esc((racks.find(r => r.id === x.rack) || {}).name || x.rack)}</code></td>` : "") + `<td>${esc(x.field || "F31")}</td>` +
  `<td>${(x.spaces || ["whole"]).map(s => s === "full" ? "CHur" : s === "multi" ? "Hur by (n_1..n_k)" : "Hur").join("+")}</td><td>≤${x.k}</td>` +
  `<td>${x.completed_n != null ? `${x.completed_n}/${x.target_n}` : `≤${x.target_n}`}</td><td>${esc(x.state)}</td>` +
  `<td>${dur(x.elapsed_s)}</td><td>${x.peak_mib ? `${Math.round(x.peak_mib)} MiB` : ""}</td>` +
  `<td>${x.run_url ? `<a href="${esc(x.run_url)}" target="_blank" rel="noopener">log</a>` : "local"}${x.by ? ` · @${esc(x.by)}` : ""}</td></tr>`;
let allSha = null;
async function loadAllHistory() {
  const sha = await dataRef();
  if (sha === allSha) return;
  allSha = sha;
  const h = await getJSON("history/_all.json", []);
  $("#alljobs tbody").innerHTML = h.map(x => histRow(x, true)).join("") || `<tr><td colspan="10" class="muted">no finished jobs yet</td></tr>`;
  $("#allnote").textContent = `${h.length} finished job${h.length === 1 ? "" : "s"}, newest first · click a row to open its rack`;
}
function showJobTab(t) {
  document.querySelectorAll("#jobtabs .tab").forEach(b => b.classList.toggle("on", b.dataset.jt === t));
  $("#jt-live").hidden = t !== "live"; $("#jt-hist").hidden = t !== "hist";
  if (t === "hist") loadAllHistory();
}

async function openCustom(spec) {
  spec = spec.trim(); if (!spec) return;
  const known = racks.find(r => r.spec === spec || r.instance === spec || r.id === spec);
  if (known) return openRack(racks.find(r => r.id === known.same_as) || known);
  let t = null;
  try { t = window.RackTools && RackTools.specTable(spec); } catch (e) {}
  if (t) {
    const twin = racks.find(r => !r.same_as && r.size === t.length && r.rack_table &&
      RackTools.findIso(t, r.rack_table.split(";").map(row => row.split(" ").map(Number))));
    if (twin) { await openRack(twin); $("#rmsg").textContent = `${spec} is isomorphic to this rack, so it uses these tables.`; return; }
  }
  const id = "custom-" + (await sha1hex(spec)).slice(0, 10), extra = {};
  const trivial = spec.match(/^trivial:([1-9]\d*)$/);
  if (trivial) {
    extra.size = extra.components = Number(trivial[1]);
    extra.faithful = extra.size === 1;
  }
  if (t) {
    const m = t.length, comp = Array(m).fill(-1);
    extra.size = m;
    let nc = 0;
    for (let s0 = 0; s0 < m; s0++) if (comp[s0] < 0) {
      const st = [s0]; comp[s0] = nc;
      while (st.length) { const x = st.pop(); for (let y = 0; y < m; y++) { const z = t[x][y]; if (comp[z] < 0) { comp[z] = nc; st.push(z); } } }
      nc++;
    }
    extra.components = nc;
    const acts = new Set(t[0].map((_, x) => t.map(r => r[x]).join(",")));
    if (acts.size < m || t.some((r, x) => r[x] !== x)) extra.faithful = false;
  }
  openRack({id, spec, name: spec, speed: "native", family: "custom", ...extra});
}

function runViaActions() {
  if (!current) return;
  const rack = racks.find(r => r.id === current.id) ? current.id : (current.spec || current.instance);
  window.open(`https://github.com/${REPO}/actions/workflows/${WORKFLOW}`, "_blank", "noopener");
  current.pending = new Date(Date.now() - 5000).toISOString().replace(/\.\d+Z$/, "Z");
  $("#rmsg").innerHTML = `on GitHub click <b>Run workflow</b> and enter: rack <code>${esc(rack)}</code>, j <b>${esc($("#rk").value)}</b>, ` +
    `n <b>${esc($("#rn").value)}</b>, field <b>${variant.space === "multi" ? "mg/" : ""}${variant.field}</b>, budget <b>${esc($("#rb").value)}</b>, auto-resume <b>${$("#ra").checked ? "on" : "off"}</b> ` +
    `<button type="button" id="copyrack" class="secondary">copy rack</button>`;
  $("#copyrack").onclick = () => navigator.clipboard.writeText(rack);
  refreshDetail();
}

function dispatch(ev) {
  ev.preventDefault();
  if (!current) return;
  const rack = racks.find(r => r.id === current.id) ? current.id : (current.spec || current.instance);
  const k = $("#rk").value, n = $("#rn").value;
  const mg = variant.space === "multi";
  if (mg && !mgOK(current)) { $("#rmsg").textContent = "multidegrees need a rack with several components"; return; }
  const body = [`rack: ${rack}`, `j: ${k}`, `n: ${n}`, `field: ${variant.field}`, ...(mg ? ["grading: multi"] : []), `budget_minutes: ${$("#rb").value}`,
                `auto_resume: ${$("#ra").checked}`, "",
                `<!-- Submit to start the job. Progress: https://mazery123.github.io/hurwitz-homology/#${encodeURIComponent(current.id)} -->`].join("\n");
  const url = `https://github.com/${REPO}/issues/new?title=${encodeURIComponent(`run ${rack} ${mg ? "mg/" : ""}${variant.field} j<=${k} n<=${n}`)}&body=${encodeURIComponent(body)}`;
  window.open(url, "_blank", "noopener");
  current.pending = new Date(Date.now() - 5000).toISOString().replace(/\.\d+Z$/, "Z");
  $("#rmsg").innerHTML = `submit the issue on GitHub to start (<a href="${url}" target="_blank">reopen it</a>)`;
  refreshDetail();
}

async function refreshUsage() {
  const u = await getJSON("usage/_recent.json", null);
  if (!u) { $("#usagetext").textContent = "compute usage: unavailable"; return; }
  const cap = u.limits?.public_minutes_all_users_24h || 1440, now = Date.now() / 1000;
  // A running job's file holds its reserved budget; count the time it has actually run so far.
  const mins = r => r.state === "running" ? Math.min(r.minutes || 0, Math.max(0, (now - r.start) / 60)) : (r.minutes || 0);
  const day = u.runs.filter(r => now - r.start <= 86400);
  const pub = day.filter(r => !r.privileged).reduce((s, r) => s + mins(r), 0);
  const priv = day.filter(r => r.privileged).reduce((s, r) => s + mins(r), 0);
  const failed = day.filter(r => r.state === "failure" || r.state === "cancelled").length;
  const pct = Math.min(100, 100 * pub / cap), pctPriv = Math.min(100 - pct, 100 * priv / cap);
  $("#usagefill").style.width = pct + "%";
  $("#usagefill").className = pct >= 90 ? "hot" : pct >= 60 ? "warm" : "";
  $("#usagepriv").style.width = pctPriv + "%";
  $("#usagetext").textContent = `GitHub compute, last 24 h: public ${Math.round(pub)} / ${cap} min (${Math.round(pct)}%) · collaborators ${Math.round(priv)} min · ${day.length} job${day.length === 1 ? "" : "s"}${failed ? ` (${failed} failed or cancelled)` : ""}`;
}

function cancelLinks(run, issue, rack, user) {
  const tip = "Opens this job's issue on GitHub: comment /cancel there, or close the issue, to stop it (requester or collaborators)";
  const url = issue ? `https://github.com/${REPO}/issues/${issue}#new_comment_field`
    : user ? `https://github.com/${REPO}/issues?q=${encodeURIComponent(`is:issue author:${user} "run ${rack}"`)}` : "";
  const act = `<a class="cancel" href="${run.html_url}" target="_blank" title="Collaborators: opens the job on GitHub; click &quot;Cancel workflow&quot; there">actions</a>`;
  return (url ? `<a class="cancel" href="${url}" target="_blank" title="${tip}">cancel</a> · ` : "") + act;
}

async function refreshJobs() {
  let runs;
  try {
    const r = await fetch(`https://api.github.com/repos/${REPO}/actions/workflows/${WORKFLOW}/runs?per_page=50`);
    if (!r.ok) throw new Error(r.status);
    runs = (await r.json()).workflow_runs.filter(x => x.status !== "completed");
  } catch (e) {
    $("#jobnote").textContent = "Live jobs are temporarily unavailable. GitHub may be rate limiting requests. Existing results are still available; refresh jobs or view them on GitHub.";
    return;
  }
  const now = Date.now();
  const rows = runs.reverse().map(x => {
    const m = x.display_title.match(/^compute (\S+) (?:(?:(\w+)\/)?(F31|Q) )?j<=(\d+) n<=(\d+) \(attempt (\d+)\)(?: by @(\S+))?(?: issue #(\d+))?/) || [];
    m.splice(2, 1, ...[]); const multi = /^compute \S+ mg\//.test(x.display_title);
    const sp = multi ? "multi" : "whole", fl = m[2] || "F31";
    const run = x.status === "in_progress";
    const since = new Date(run ? x.run_started_at : x.created_at).getTime();
    return `<tr data-id="${esc(m[1] || "")}" data-v="${sp}/${fl}"><td>${stateBadge(run ? "running" : "queued")}</td><td><code>${esc(m[1] || x.display_title)}</code></td>` +
      `<td>${m[1] ? fl + (multi ? " (n<sub>i</sub>)" : "") : ""}</td><td>${m[3] || ""}</td><td>${m[4] || ""}</td><td><a href="${x.html_url}" target="_blank">#${m[5] || 1}</a></td>` +
      `<td>${m[6] ? esc(m[6]) : x.actor ? esc(x.actor.login) : ""}</td><td>${fmtTime((now - since) / 1000)}${run ? "" : " waiting"}</td><td>${cancelLinks(x, m[7], m[1], m[6])}</td></tr>`;
  });
  $("#livejobs tbody").innerHTML = rows.join("") || `<tr><td colspan="9" class="muted">no queued or running jobs</td></tr>`;
  $("#usagejobs").textContent = `${runs.filter(x => x.status === "in_progress").length} running · ${runs.filter(x => x.status !== "in_progress").length} queued`;
  $("#jobcount").textContent = runs.length ? `(${runs.filter(x => x.status === "in_progress").length} running, ${runs.filter(x => x.status !== "in_progress").length} queued)` : "(none)";
  $("#jobnote").textContent = `updated ${new Date().toLocaleTimeString()} · up to 20 jobs run at once; same rack and j run one at a time`;
}

function setVariant(v) {
  const [space, field] = (v || "whole/F31").split("/");
  variant = {space, field};
  document.querySelectorAll("input[name=vspace]").forEach(el => el.checked = el.value === space);
  document.querySelectorAll("input[name=vfield]").forEach(el => el.checked = el.value === field);
}

async function init() {
  $("#filter").oninput = renderList; $("#fastonly").onchange = renderList;
  $("#clearfilters").onclick = resetFilters;
  $("#retryjobs").onclick = refreshJobs;
  $("#racks tbody").onclick = e => {
    const tr = e.target.closest("tr[data-id]");
    if (tr) {
      openRack(racks.find(r => r.id === tr.dataset.id));
      if (matchMedia("(max-width: 1000px)").matches) $("#detail").scrollIntoView({block: "start"});
    }
  };
  $("#famchips").onclick = e => { const b = e.target.closest(".chip"); if (b) { famFilter = b.dataset.f; renderList(); } };
  $("#runform").onsubmit = dispatch;
  $("#ract").onclick = runViaActions;
  $("#mgn").onchange = $("#mgview").onchange = () => refreshDetail();
  [racks, summary] = await Promise.all([getJSON("racks.json", []), getJSON("summary.json", {})]);
  renderList();
  let h = location.hash === "#list" ? "" : decodeURIComponent(location.hash.slice(1));
  const vm = h.match(/^(.*?)--(chur-q|chur|mg-q|mg|q)$/);
  if (vm) { h = vm[1]; setVariant(`${vm[2].includes("chur") ? "full" : vm[2].startsWith("mg") ? "multi" : "whole"}/${vm[2].endsWith("q") ? "Q" : "F31"}`); }
  if (h) await openCustom(h); else if (racks.length) openRack(racks[0]);
  refreshUsage(); setInterval(refreshUsage, 120000);
  setInterval(async () => { summary = await getJSON("summary.json", summary); renderList(); }, 120000);
  $("#livejobs tbody").onclick = $("#alljobs tbody").onclick = e => { const tr = e.target.closest("tr"); if (tr && tr.dataset.id && !e.target.closest("a")) { setVariant(tr.dataset.v); openCustom(tr.dataset.id); } };
  $("#jobtabs").onclick = e => { const b = e.target.closest(".tab"); if (b) showJobTab(b.dataset.jt); };
  setInterval(() => { if (!$("#jt-hist").hidden) loadAllHistory(); }, 120000);
  document.querySelectorAll("input[name=vfield],input[name=vspace]").forEach(el => el.onchange = () => {
    setVariant(`${document.querySelector("input[name=vspace]:checked").value}/${document.querySelector("input[name=vfield]:checked").value}`);
    if (current) openRack(current); else renderList();
  });
  refreshJobs(); setInterval(() => { if (!document.hidden) refreshJobs(); }, 90000);
}
init();
