// Run with: node --test tests/site.test.cjs (no npm dependencies).
const {test} = require('node:test');
const assert = require('node:assert/strict');
const {readFileSync} = require('node:fs');
const {join} = require('node:path');
const vm = require('node:vm');
const {webcrypto} = require('node:crypto');
const site = file => readFileSync(join(__dirname, '..', 'site', file), 'utf8');

function app() {
  const elements = new Map();
  const node = selector => {
    if (!elements.has(selector)) elements.set(selector, {
      value: '', checked: false, hidden: false, innerHTML: '', textContent: '',
      focus() { this.focused = true; },
    });
    return elements.get(selector);
  };
  const context = vm.createContext({
    document: {querySelector: node, querySelectorAll: () => []}, crypto: webcrypto, TextEncoder,
    location: {hash: ''}, setInterval() {},
    addEventListener() {}, fetch: async () => ({ok: false, status: 403}),
  });
  context.window = context;
  vm.runInContext(site('app.js').replace(/\ninit\(\);\s*$/, '\n'), context);
  vm.runInContext(site('addrack.js'), context);
  return {node, run: code => vm.runInContext(code, context)};
}

test('custom rack tables retain size and components without inventing a group order', async () => {
  const {run} = app();
  run('openRack = r => { globalThis.opened = r; }');
  await run('openCustom("table:0 0;1 1")');
  assert.equal(run('opened.size'), 2);
  assert.equal(run('opened.components'), 2);
  assert.equal(run('opened.faithful'), false);
  assert.equal(run('opened.group_order'), undefined);
});

test('comma-separated table specs resolve catalogue isomorphisms', async () => {
  const {run} = app();
  run(`racks = [{id: 'trivial-2', size: 2, rack_table: '0 0;1 1'}];
    openRack = r => { globalThis.opened = r; };`);
  await run('openCustom("table:0,0;1,1")');
  assert.equal(run('opened.id'), 'trivial-2');
});

test('raw trivial racks expose all components for multidegree requests', async () => {
  const {run} = app();
  run('openRack = r => { globalThis.opened = r; }');
  await run('openCustom("trivial:5")');
  assert.equal(run('opened.size'), 5);
  assert.equal(run('opened.components'), 5);
  assert.equal(run('opened.faithful'), false);
  assert.equal(run('mgOK(opened)'), true);
});

test('empty rack search is recoverable and filters reset together', () => {
  const {node, run} = app();
  run(`racks = [{id: 'd3', name: 'D3', spec: 'dihedral:3', family: 'dihedral', size: 3, group_order: 6, speed: 'tuned'}]`);
  node('#filter').value = 'missing rack';
  node('#fastonly').checked = true;
  run('famFilter = "dihedral"; renderList()');
  assert.equal(node('#rackcount').textContent, '0 of 1 racks');
  assert.match(node('#racks tbody').innerHTML, /No racks match/);
  assert.equal(node('#clearfilters').hidden, false);
  run('resetFilters()');
  assert.equal(node('#rackcount').textContent, '1 of 1 racks');
  assert.equal(node('#fastonly').checked, false);
  assert.equal(node('#clearfilters').hidden, true);
  assert.equal(node('#filter').focused, true);
  assert.match(node('#racks tbody').innerHTML, /class="rack-link"/);
});

test('GitHub rate limiting keeps existing jobs and offers actionable feedback', async () => {
  const {node, run} = app();
  node('#livejobs tbody').innerHTML = '<tr><td>Existing job</td></tr>';
  await run('refreshJobs()');
  assert.match(node('#jobnote').textContent, /rate limiting/);
  assert.match(node('#jobnote').textContent, /refresh jobs/);
  assert.match(node('#livejobs tbody').innerHTML, /Existing job/);
});

test('dialog controls have unique IDs, including the specification input', () => {
  const html = site('index.html');
  const ids = [...html.matchAll(/\bid="([^"]+)"/g)].map(x => x[1]);
  assert.equal(new Set(ids).size, ids.length);
  assert.match(html, /<input id="ar-specinput"/);
});

test('reloading the browse-racks anchor opens a real catalogue rack', async () => {
  const {run} = app();
  run(`
    location.hash = '#list';
    getJSON = async path => path === 'racks.json' ? [{id: 'd3'}] : {};
    renderList = refreshUsage = refreshJobs = () => {};
    openRack = r => { globalThis.opened = r.id; };
    openCustom = spec => { throw new Error('Unexpected custom rack: ' + spec); };
  `);
  await run('init()');
  assert.equal(run('opened'), 'd3');
});
