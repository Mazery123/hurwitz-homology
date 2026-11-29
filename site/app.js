"use strict";
const REPO = "Mazery123/hurwitz-homology", DATA_REF = "data", WORKFLOW = "compute.yml";
const $ = s => document.querySelector(s);
const token = () => localStorage.getItem("gh_token") || "";
let racks = [], summary = {}, current = null, pollTimer = null;

async function getJSON(path, fallback) {
  const t = token();
  try {
    const r = t
      ? await fetch(`https://api.github.com/repos/${REPO}/contents/${path}?ref=${DATA_REF}`,
          {headers: {Authorization: `Bearer ${t}`, Accept: "application/vnd.github.raw+json"}, cache: "no-store"})
      : await fetch(`https://raw.githubusercontent.com/${REPO}/${DATA_REF}/${path}?t=${Date.now()}`, {cache: "no-store"});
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

function renderList() {
  const q = $("#filter").value.toLowerCase(), fast = $("#fastonly").checked;
  $("#racks tbody").innerHTML = racks.filter(r =>
      (!fast || r.speed === "tuned") &&
      [r.id, r.name, r.spec || r.instance, r.family].join(" ").toLowerCase().includes(q))
    .map(r => {
      const s = summary[r.id] || {};
      const comp = s.max_n ? `n≤${s.max_n}, j≤${s.max_j}` : "";
      return `<tr data-id="${esc(r.id)}" class="${current && current.id === r.id ? "sel" : ""}">
        <td>${esc(r.name)}<br><span class="spec">${esc(r.spec || r.instance)}</span></td>
        <td class="num">${r.size}</td><td class="num">${r.group_order}</td><td>${speedBadge(r.speed)}</td>
        <td class="num">${comp}</td><td>${stateBadge(s.state)}</td></tr>`;
    }).join("");
}

function renderTable(table, status) {
  const rows = table.rows || {}, ns = Object.keys(rows).map(Number).sort((a, b) => a - b);
  if (!ns.length) { $("#betti").innerHTML = "<tr><td>no data yet: press Run</td></tr>"; $("#tupdated").textContent = ""; return; }
  const maxN = ns[ns.length - 1], maxJ = Math.max(...ns.map(n => rows[n].length - 1));
  const fresh = status && status.state === "running" ? status.completed_n : -1;
  let h = "";
  for (let j = maxJ; j >= 0; j--) {
    h += `<tr><th>j=${j}</th>`;
    for (let n = 1; n <= maxN; n++) {
      const r = rows[n], v = r ? r[j] : undefined;
      if (j > n - 1) h += `<td class="na"></td>`;
      else if (v === undefined) h += `<td class="na">?</td>`;
      else h += `<td class="${v === 0 ? "z" : ""}${n === fresh ? " fresh" : ""}">${v === 0 ? "·" : v}</td>`;
    }
    h += "</tr>";
  }
  h += `<tr><th>n</th>${Array.from({length: maxN}, (_, i) => `<th>${i + 1}</th>`).join("")}</tr>`;
  $("#betti").innerHTML = h;
  $("#tupdated").textContent = table.updated ? `updated ${new Date(table.updated).toLocaleString()} · rows are j (bottom = H_0), columns are n · "·" = 0` : "";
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
    (!token() && st.state === "running" ? " (public view may lag ~5 min; add a token for live status)" : "");
  const w = st.weights || {}, ns = Object.keys(w).map(Number).sort((a, b) => a - b);
  const mx = Math.max(1, ...ns.map(n => w[n].seconds));
  $("#pweights").innerHTML = ns.map(n =>
    `<div style="height:${Math.max(4, 100 * w[n].seconds / mx)}%" title="n=${n}: ${fmtTime(w[n].seconds)}, peak ${fmtMem(w[n].peak_mib)}"></div>`).join("") +
    (st.state === "running" && st.current_n ? `<div class="cur" style="height:100%" title="n=${st.current_n} running"></div>` : "");
}

async function refreshDetail() {
  if (!current) return;
  const [table, st] = await Promise.all([getJSON(`tables/${current.id}.json`, {rows: {}}), getJSON(`status/${current.id}.json`, null)]);
  if (current.pending && (!st || st.updated < current.pending)) {
    renderStatus({state: "queued", message: "waiting for the Actions job to start", run_url: current.runUrl});
  } else {
    if (current.pending) current.pending = null;
    renderStatus(st);
  }
  renderTable(table, st);
  const active = current.pending || (st && (st.state === "running" || st.state === "queued"));
  clearTimeout(pollTimer);
  if (active) pollTimer = setTimeout(refreshDetail, token() ? 10000 : 30000);
  if (st) { summary[current.id] = Object.assign(summary[current.id] || {}, {state: st.state}); renderList(); }
}

function openRack(r) {
  current = r; location.hash = encodeURIComponent(r.id);
  $("#detail").hidden = false;
  $("#dtitle").textContent = r.name;
  $("#dmeta").innerHTML = `<code>${esc(r.spec || r.instance)}</code> · |X|=${r.size ?? "?"} · |G|=${r.group_order ?? "?"}` +
    (r.components ? ` · ${r.components} component${r.components > 1 ? "s" : ""}` : "") + ` · ${speedBadge(r.speed || "native")}`;
  $("#rmsg").textContent = "";
  renderList(); refreshDetail();
}

async function openCustom(spec) {
  spec = spec.trim(); if (!spec) return;
  const known = racks.find(r => r.spec === spec || r.instance === spec || r.id === spec);
  if (known) return openRack(known);
  const id = "custom-" + (await sha1hex(spec)).slice(0, 10);
  openRack({id, spec, name: spec, speed: "native", family: "custom"});
}

async function dispatch(ev) {
  ev.preventDefault();
  if (!current) return;
  if (!token()) { $("#rmsg").textContent = "add a token first (Run computations, at the top)"; $("#tokenbox").open = true; return; }
  const inputs = {rack: current.spec || current.instance, k: $("#rk").value, n: $("#rn").value,
                  budget_minutes: $("#rb").value, auto_resume: String($("#ra").checked), attempt: "1"};
  if (racks.find(r => r.id === current.id)) inputs.rack = current.id;
  $("#rgo").disabled = true; $("#rmsg").textContent = "dispatching…";
  const t0 = new Date(Date.now() - 5000).toISOString();
  try {
    const r = await fetch(`https://api.github.com/repos/${REPO}/actions/workflows/${WORKFLOW}/dispatches`, {
      method: "POST", headers: {Authorization: `Bearer ${token()}`, Accept: "application/vnd.github+json"},
      body: JSON.stringify({ref: "main", inputs})});
    if (r.status !== 204) throw new Error(`${r.status} ${(await r.json().catch(() => ({}))).message || ""}`);
    current.pending = t0.replace(/\.\d+Z$/, "Z");
    $("#rmsg").textContent = `started: ${inputs.rack}, j≤${inputs.k}, n≤${inputs.n}`;
    setTimeout(() => findRun(t0), 4000);
    refreshDetail();
  } catch (e) { $("#rmsg").textContent = `failed: ${e.message}`; }
  finally { $("#rgo").disabled = false; }
}

async function findRun(since) {
  const r = await fetch(`https://api.github.com/repos/${REPO}/actions/workflows/${WORKFLOW}/runs?event=workflow_dispatch&created=>=${since}&per_page=5`,
                        {headers: {Authorization: `Bearer ${token()}`}}).catch(() => null);
  const run = r && r.ok ? (await r.json()).workflow_runs[0] : null;
  if (run && current) { current.runUrl = run.html_url; $("#rmsg").innerHTML = `started: <a href="${run.html_url}" target="_blank">job ${run.run_number}</a>`; }
}

function tokenUI() {
  $("#tokenstate").textContent = token() ? "(token saved)" : "(token needed)";
  $("#token").value = "";
}

async function init() {
  $("#filter").oninput = renderList; $("#fastonly").onchange = renderList;
  $("#racks tbody").onclick = e => { const tr = e.target.closest("tr"); if (tr) openRack(racks.find(r => r.id === tr.dataset.id)); };
  $("#customgo").onclick = () => openCustom($("#customspec").value);
  $("#runform").onsubmit = dispatch;
  $("#savetoken").onclick = () => { const v = $("#token").value.trim(); if (v) localStorage.setItem("gh_token", v); tokenUI(); };
  $("#forgettoken").onclick = () => { localStorage.removeItem("gh_token"); tokenUI(); };
  tokenUI();
  [racks, summary] = await Promise.all([getJSON("racks.json", []), getJSON("summary.json", {})]);
  renderList();
  const h = decodeURIComponent(location.hash.slice(1));
  if (h) await openCustom(h); else if (racks.length) openRack(racks[0]);
  setInterval(async () => { summary = await getJSON("summary.json", summary); renderList(); }, 120000);
}
init();
