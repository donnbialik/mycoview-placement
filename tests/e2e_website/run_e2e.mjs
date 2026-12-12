// End-to-end test: the real website code (mycoview-website, run locally by `wrangler pages dev` with a fresh
// local D1 and R2) and the real worker (`mycoview-placement worker --once`), with a small stand-in for
// Cloudflare Access in between. The stand-in does what Access does for a service token: it checks
// CF-Access-Client-Id / CF-Access-Client-Secret and forwards the request with a signed token whose
// common_name is the Client ID (test keys, as in the website's own e2e tests).
//
// Needs: a checkout of mycoview-website with `npm ci` done (WEBSITE_DIR), the programs on PATH or in
// MYCOVIEW_BIN, and MYCOVIEW_ASAP. Takes about two minutes.
//   WEBSITE_DIR=../mycoview-website MYCOVIEW_BIN=... MYCOVIEW_ASAP=... node tests/e2e_website/run_e2e.mjs
import { spawn } from 'node:child_process';
import crypto from 'node:crypto';
import fs from 'node:fs'; import http from 'node:http'; import os from 'node:os'; import path from 'node:path';
import assert from 'node:assert/strict';

const WEB = path.resolve(process.env.WEBSITE_DIR || '../mycoview-website');
const ENGINE = path.resolve(path.dirname(new URL(import.meta.url).pathname), '../..');
const { makeKeys, AUD } = await import(path.join(WEB, 'explorer/tests/keys.mjs'));
const keys = await makeKeys();
const OWNER = 'owner@example.org';
const CLIENT_ID = 'e2e-client.access'; const SECRET = crypto.randomBytes(16).toString('hex');
const PORT = 8800 + Math.floor(Math.random() * 100); const ACCESS_PORT = PORT + 100;
const state = fs.mkdtempSync(path.join(os.tmpdir(), 'mv-e2e-'));
const site = path.join(state, 'dist'); fs.mkdirSync(site); fs.writeFileSync(path.join(site, 'index.html'), '<!doctype html><title>e2e</title>');

// ---- the website
const vars = { ACCESS_AUD: AUD, ALLOW_TEST_KEYS: '1', ACCESS_TEST_JWKS: keys.jwks, OWNER_EMAIL: OWNER, WORKER_CLIENT_ID: CLIENT_ID };
const args = ['pages', 'dev', site, '--port', String(PORT), '--d1', 'DB', '--r2', 'FILES', '--persist-to', path.join(state, 'wrangler'),
  '--compatibility-date', '2026-01-01', ...Object.entries(vars).flatMap(([k, v]) => ['--binding', `${k}=${v}`])];
const proc = spawn(path.join(WEB, 'node_modules/.bin/wrangler'), args, { cwd: WEB, detached: true, stdio: ['ignore', 'pipe', 'pipe'],
  env: { ...process.env, NO_PROXY: 'localhost,127.0.0.1', no_proxy: 'localhost,127.0.0.1', WRANGLER_SEND_METRICS: 'false' } });
let wlog = ''; proc.stdout.on('data', d => wlog += d); proc.stderr.on('data', d => wlog += d);
const BASE = `http://127.0.0.1:${PORT}`;
const stopAll = () => { try { process.kill(-proc.pid, 'SIGTERM'); } catch {} };
process.on('exit', stopAll);
for (let i = 0; ; i++) { try { await fetch(BASE + '/'); break; } catch { if (i > 120) { console.error(wlog); process.exit(1); } await new Promise(r => setTimeout(r, 500)); } }

// ---- the stand-in for Cloudflare Access (service tokens only, worker path only)
const access = http.createServer(async (rq, rs) => {
  const id = rq.headers['cf-access-client-id'], secret = rq.headers['cf-access-client-secret'];
  if (id !== CLIENT_ID || secret !== SECRET) { rs.writeHead(403, { 'content-type': 'text/html' }); return rs.end('<html>Forbidden</html>'); }
  const chunks = []; for await (const c of rq) chunks.push(c);
  const headers = { 'Cf-Access-Jwt-Assertion': keys.sign(undefined, { common_name: id }) };
  if (rq.headers['content-type']) headers['content-type'] = rq.headers['content-type'];
  const r = await fetch(BASE + rq.url, { method: rq.method, headers, body: chunks.length ? Buffer.concat(chunks) : undefined });
  const out = Buffer.from(await r.arrayBuffer());
  const h = {}; r.headers.forEach((v, k) => { if (!['content-encoding', 'transfer-encoding', 'content-length'].includes(k)) h[k] = v; });
  rs.writeHead(r.status, h); rs.end(out);
});
await new Promise(r => access.listen(ACCESS_PORT, '127.0.0.1', r));

// ---- a person (the owner) using the website
const as = async (method, p, body, extra = {}) => {
  const headers = { 'Cf-Access-Jwt-Assertion': keys.sign(OWNER), ...(extra.headers || {}) };
  if (method !== 'GET') { headers.Origin = BASE; headers['content-type'] = extra.contentType || 'application/json'; }
  const r = await fetch(`${BASE}/api/explorer/${p}`, { method, headers, body: extra.raw ?? (body === undefined ? undefined : JSON.stringify(body)) });
  const t = await r.text(); let b = null; try { b = JSON.parse(t); } catch {}
  return { status: r.status, body: b, text: t };
};
// async, so the Access stand-in in this same process keeps answering while the worker runs
const worker = (extraArgs = [], env = {}) => new Promise(resolve => {
  const p = spawn(process.env.PYTHON || 'python3', ['-m', 'mycoview_placement.cli', 'worker', ...extraArgs], { cwd: ENGINE, env: { ...process.env, PYTHONPATH: path.join(ENGINE, 'src'), MYCOVIEW_HOME: state,
    MYCOVIEW_URL: `http://127.0.0.1:${ACCESS_PORT}`, CF_ACCESS_CLIENT_ID: CLIENT_ID, CF_ACCESS_CLIENT_SECRET: SECRET,
    MYCOVIEW_JOBS: path.join(state, 'jobs'), MYCOVIEW_NO_FETCH: process.env.MYCOVIEW_NO_FETCH ?? '1', NO_PROXY: '127.0.0.1', no_proxy: '127.0.0.1', ...env } });
  let stdout = '', stderr = ''; p.stdout.on('data', d => stdout += d); p.stderr.on('data', d => stderr += d);
  p.on('close', status => resolve({ status, stdout, stderr }));
});
const results = [];
const step = async (name, fn) => { try { await fn(); results.push(`ok    ${name}`); } catch (e) { results.push(`FAIL  ${name}\n      ${e.message}`); } };

try {
  assert.equal((await as('POST', 'admin/migrate', {})).status, 200);

  await step('worker --check: a wrong secret is reported as Access refusing the token', async () => {
    const r = await worker(['--check'], { CF_ACCESS_CLIENT_SECRET: 'wrong' });
    assert.equal(r.status, 1, r.stdout + r.stderr); assert.match(r.stdout, /did not let the service token through/);
  });
  await step('worker --check: the right token gets through and the website accepts it', async () => {
    const r = await worker(['--check']);
    assert.equal(r.status, 0, r.stdout + r.stderr); assert.match(r.stdout, /ok: the service token gets through/);
  });
  await step('worker with nothing waiting asks once and stops', async () => {
    const r = await worker(['--once']); assert.equal(r.status, 0, r.stdout + r.stderr);
  });

  // a paper file in the library, and a job of three sequences from the engine's own demo set
  const tree = fs.readFileSync(path.join(ENGINE, 'reference-data/clitocybula/tree/tree.named.treefile'));
  const meta = { kind: 'tree', genus: 'Clitocybula', citation: 'E2E test file (MycoView reference tree)', filename: 'tree.nwk',
    sha256: crypto.createHash('sha256').update(tree).digest('hex') };
  const up = await as('PUT', 'sources', undefined, { raw: tree, contentType: 'application/octet-stream',
    headers: { 'X-Source-Meta': Buffer.from(JSON.stringify(meta)).toString('base64') } });
  assert.equal(up.status, 201, up.text);
  const demo = fs.readFileSync(path.join(ENGINE, 'examples/find_genus_demo/test_sequences.fasta'), 'utf8').trim().split(/\n(?=>)/);
  const pick = demo.filter(b => /MZ410748|LT854058|EU623639/.test(b)).join('\n');
  const sub = await as('POST', 'placement/jobs', { genus: 'Clitocybula', title: 'e2e', sequences_text: pick, options: { learn_mode: true } });
  assert.equal(sub.status, 201, sub.text);
  const bad = await as('POST', 'placement/jobs', { genus: 'Pluteus', title: 'no tree yet', sequences_text: pick });
  assert.equal(bad.status, 201, bad.text);

  await step('worker runs the job and the website stores the result', async () => {
    const r = await worker(['--once']);
    assert.equal(r.status, 0, r.stdout + r.stderr);
    const j = await as('GET', `placement/jobs/${sub.body.id}`);
    assert.equal(j.body.status, 'done', JSON.stringify(j.body.events));
    const v = Object.fromEntries(j.body.result.queries.map(q => [q.label, q.verdict]));
    assert.deepEqual(v, { 'MZ410748.1__Clitocybula_lacerata': 'matches_known', 'LT854058.1__Clitocybula_flavoaurantia': 'matches_known',
      'EU623639.1__Gerronema_strombodes': 'unresolved' });
    assert.ok(j.body.events.some(e => e.status === 'running' && /placing on the Clitocybula tree/.test(e.detail?.note || '')));
    assert.equal(j.body.result.paper_files[0].sha256, meta.sha256);
    assert.equal(j.body.result.paper_files[0].used, false);
    assert.ok(j.body.result.queries.every(q => q.walkthrough?.length >= 5), 'learn mode adds a walk-through');
    fs.writeFileSync(path.join(process.env.RESULT_OUT || state, 'last_result.json'), JSON.stringify(j.body.result, null, 1) + '\n');
  });
  await step('a genus with no tree fails the job with a plain reason', async () => {
    const r = await worker(['--once']);
    assert.equal(r.status, 0, r.stdout + r.stderr);
    const j = await as('GET', `placement/jobs/${bad.body.id}`);
    assert.equal(j.body.status, 'failed');
    assert.match(j.body.events.at(-1).detail.reason, /no reference tree for Pluteus/);
  });
  await step('automatic genus: each sequence goes to the tree that fits, or none, with where it belongs', async () => {
    // three public iNaturalist sequences: a Hydropus (no tree, NCBI names only the order), a short Clitocybula
    // oculus (the Clitocybula tree) and a Gerronema (no tree; Gerronema logged as wanted)
    const seqs = fs.readFileSync(path.join(ENGINE, 'tests/data/auto_demo.fasta'), 'utf8');
    const a = await as('POST', 'placement/jobs', { genus: '', title: 'e2e automatic', sequences_text: seqs });
    assert.equal(a.status, 201, a.text);
    const r = await worker(['--once']);
    assert.equal(r.status, 0, r.stdout + r.stderr);
    const j = await as('GET', `placement/jobs/${a.body.id}`);
    assert.equal(j.body.job.genus, 'Auto');
    assert.equal(j.body.status, 'done', JSON.stringify(j.body.events));
    const by = Object.fromEntries(j.body.result.queries.map(q => [q.label.split('_')[0], q]));
    assert.equal(by.iNat254321161.tree, 'Clitocybula'); assert.equal(by.iNat254321161.verdict, 'matches_known');
    assert.equal(by.iNat401480266.tree, null); assert.match(by.iNat401480266.verdict_reason, /order Agaricales/);
    assert.equal(by.iNat329886497.tree, null); assert.equal(by.iNat329886497.wanted_genus, 'Gerronema');
    assert.ok(j.body.result.queries.every(q => /Finding the group/.test(q.evidence[0].method)));
    assert.equal(j.body.result.reference_set.mode, 'automatic');
    assert.match(fs.readFileSync(path.join(state, 'wanted_genera.tsv'), 'utf8'), /\tGerronema\t1/);
  });
  await step('a restart in the middle of a job reports it as failed instead of leaving it running', async () => {
    const again = await as('POST', 'placement/jobs', { genus: 'Clitocybula', sequences_text: pick });
    const c = await fetch(`http://127.0.0.1:${ACCESS_PORT}/api/explorer/worker/jobs/claim`, { method: 'POST',
      headers: { 'CF-Access-Client-Id': CLIENT_ID, 'CF-Access-Client-Secret': SECRET, 'content-type': 'application/json' }, body: '{}' });
    assert.equal((await c.json()).id, again.body.id);
    fs.mkdirSync(path.join(state, 'jobs'), { recursive: true });
    fs.writeFileSync(path.join(state, 'jobs/current.json'), JSON.stringify({ id: again.body.id }));
    const r = await worker(['--once']); assert.equal(r.status, 0, r.stdout + r.stderr);
    const j = await as('GET', `placement/jobs/${again.body.id}`);
    assert.equal(j.body.status, 'failed'); assert.match(j.body.events.at(-1).detail.reason, /restarted/);
  });
} finally {
  console.log(results.join('\n'));
  access.close(); stopAll();
  if (!process.env.KEEP_STATE) fs.rmSync(state, { recursive: true, force: true }); else console.log('state', state);
  process.exit(results.some(r => r.startsWith('FAIL')) ? 1 : 0);
}
