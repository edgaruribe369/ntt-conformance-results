'use strict';
// Edgar Uribe. Local policy compatibility example. No remote host parameter.
const assert = require('node:assert/strict');
const https = require('node:https');
const { execFileSync } = require('node:child_process');

const HOST = '127.0.0.1';
const H = 'X25519MLKEM768';
const X = 'X25519';
const TLS = { minVersion: 'TLSv1.3', maxVersion: 'TLSv1.3' };
const plan = Array.from({ length: 100 }, (_, i) => i % 5 === 4 ? 'classical_only' : 'hybrid_capable');
const empty = () => ({ planned: 0, hybrid: 0, classical: 0, no_common_group: 0 });

function listener(pair, groups) {
  const counts = { hybrid_capable: empty(), classical_only: empty() };
  const receipts = new Set();
  let accepted = 0, incompatible = 0;
  const server = https.createServer({ ...TLS, ...pair, ecdhCurve: groups }, (req, res) => {
    assert.equal(req.method, 'GET');
    assert.equal(req.url, '/check');
    const tag = req.headers['x-study-index'];
    assert(!receipts.has(tag));
    receipts.add(tag);
    res.end('ok-' + tag);
  });
  server.on('secureConnection', socket => {
    assert.equal(socket.getProtocol(), 'TLSv1.3');
    assert.equal(socket.isSessionReused(), false);
    accepted++;
  });
  server.on('tlsClientError', err => {
    assert.equal(err.code, 'ERR_SSL_NO_SUITABLE_KEY_SHARE');
    incompatible++;
  });
  return {
    server, counts,
    report() {
      const total = Object.values(counts).reduce((n, r) => n + r.hybrid + r.classical, 0);
      assert.equal(accepted, total);
      assert.equal(receipts.size, total);
      assert.equal(incompatible, counts.hybrid_capable.no_common_group + counts.classical_only.no_common_group);
      assert.equal(accepted + incompatible, plan.length);
      return {counts, accepted, incompatible, receipts: receipts.size};
    }
  };
}

function request(target, cert, i) {
  const kind = plan[i], tally = target.counts[kind];
  tally.planned++;
  return new Promise((resolve, reject) => {
    const req = https.get({
      ...TLS, host: HOST, port: target.server.address().port, path: '/check',
      servername: 'localhost', ca: cert, rejectUnauthorized: true, agent: false,
      ecdhCurve: kind === 'hybrid_capable' ? H + ':' + X : X,
      headers: {'X-Study-Index': String(i), 'Connection': 'close'},
      signal: AbortSignal.timeout(5000)
    }, res => {
      assert.equal(res.statusCode, 200);
      assert.equal(res.socket.authorized, true);
      assert.equal(res.socket.getProtocol(), 'TLSv1.3');
      assert.equal(res.socket.isSessionReused(), false);
      const actual = res.socket.getEphemeralKeyInfo()?.name;
      assert(actual === H || actual === X);
      let body = '';
      res.setEncoding('utf8');
      res.on('error', reject);
      res.on('data', text => { body += text; });
      res.on('end', () => {
        assert.equal(body, 'ok-' + i);
        tally[actual === H ? 'hybrid' : 'classical']++;
        resolve();
      });
    });
    req.on('error', err => {
      if (err.code !== 'EPROTO' || !/alert handshake failure.*alert number 40/i.test(err.message)) {
        reject(new Error('Unexpected HTTPS error ' + err.code));
        return;
      }
      // Reconcile every such alert against the server's exact reason.
      tally.no_common_group++;
      resolve();
    });
  });
}

async function main() {
  assert.equal(process.argv.length, 2);
  assert(!process.env.SSLKEYLOGFILE && !process.env.NODE_DEBUG && !process.env.NODE_OPTIONS && !process.execArgv.length);
  const pem = execFileSync('openssl', [
    'req', '-x509', '-newkey', 'ec', '-pkeyopt', 'ec_paramgen_curve:prime256v1',
    '-noenc', '-keyout', '-', '-out', '-', '-days', '1', '-subj', '/CN=localhost',
    '-addext', 'subjectAltName=DNS:localhost'
  ], { stdio: ['ignore','pipe','ignore'] });
  const pos = pem.indexOf('-----BEGIN CERTIFICATE-----');
  assert(pos > 0);
  const cert = Buffer.from(pem.subarray(pos)), pair = { key: pem.subarray(0, pos), cert };
  const mixed = listener(pair, H + ':' + X), required = listener(pair, H);
  pem.fill(0);
  try {
    for (const t of [mixed, required]) {
      await new Promise((resolve, reject) => {
        t.server.once('error', reject);
        t.server.listen(0, HOST, resolve);
      });
    }
    for (const i of plan.keys()) {
      const order = i % 2 ? [required, mixed] : [mixed, required];
      for (const t of order) await request(t, cert, i);
    }
    console.log(JSON.stringify({
      node: process.version, openssl: process.versions.openssl,
      mixed: mixed.report(), hybrid_required: required.report()
    }, null, 2));
  } finally {
    mixed.server.close();
    required.server.close();
  }
}

main().catch(err => {console.error(err.message);process.exitCode = 1;});
