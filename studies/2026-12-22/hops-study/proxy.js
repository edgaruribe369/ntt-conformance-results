'use strict';
// Edgar Uribe. Two independent HTTPS connections on loopback.
const https = require('node:https');
const assert = require('node:assert/strict');
const { execFileSync } = require('node:child_process');

const HOST = '127.0.0.1';
const GROUPS = ['X25519', 'X25519MLKEM768'];
const ROUNDS = 8;
const TLS = { minVersion: 'TLSv1.3', maxVersion: 'TLSv1.3' };
const accepted = { front: 0, back: 0 };

function endpoint(hop, handler) {
  // A separate, explicitly trusted localhost certificate for each endpoint.
  // Both PEM blocks travel through a private pipe. No credential files.
  const pem = execFileSync('openssl', [
    'req', '-x509', '-newkey', 'ec', '-pkeyopt', 'ec_paramgen_curve:prime256v1',
    '-noenc', '-keyout', '-', '-out', '-', '-days', '1', '-subj', '/CN=localhost',
    '-addext', 'subjectAltName=DNS:localhost'
  ], {stdio: ['ignore', 'pipe', 'ignore']});
  const boundary = pem.indexOf('-----BEGIN CERTIFICATE-----');
  assert(boundary > 0);
  const cert = Buffer.from(pem.subarray(boundary));
  const server = https.createServer({
    ...TLS, cert, key: pem.subarray(0, boundary), ecdhCurve: GROUPS.join(':')
  }, handler);
  pem.fill(0);
  server.on('secureConnection', socket => {
    assert.equal(socket.getProtocol(), 'TLSv1.3');
    assert.equal(socket.isSessionReused(), false);
    accepted[hop]++;
  });
  return {server, cert};
}

function listen({server}) {
  return new Promise((resolve, reject) => {
    server.once('error', reject);
    server.listen(0, HOST, resolve);
  });
}

function fetchLocal({server, cert}, group, path) {
  // The address and trust anchor come only from the locally constructed endpoint.
  return new Promise((resolve, reject) => {
    const req = https.get({
      ...TLS, host: HOST, port: server.address().port, servername: 'localhost',
      path, agent: false, ca: cert, rejectUnauthorized: true, ecdhCurve: group,
      headers: { Connection: 'close' }, signal: AbortSignal.timeout(5000)
    }, res => {
      const socket = res.socket;
      const name = socket.getEphemeralKeyInfo()?.name;
      assert.equal(socket.authorized, true);
      assert.equal(socket.isSessionReused(), false);
      assert.equal(socket.getProtocol(), 'TLSv1.3');
      assert.equal(res.statusCode, 200);
      assert.equal(name, group, 'Missing or unexpected observed TLS group');
      const cipher = socket.getCipher().standardName;
      let body = '';
      res.setEncoding('utf8');
      res.on('data', chunk => { body += chunk; });
      res.on('error', reject);
      res.on('end', () => resolve({name, cipher, body}));
    });
    req.on('error', reject);
  });
}

async function main() {
  assert(!process.env.SSLKEYLOGFILE && !process.env.NODE_DEBUG &&
         !process.env.NODE_OPTIONS && !process.execArgv.length,
         'Run with plain node and no diagnostic or key logging settings');
  let current;
  const origin = endpoint('back', (req, res) => {
    assert.equal(req.method, 'GET');
    assert.equal(req.url, current.path);
    res.end('receipt ' + req.url);
  });
  const proxy = endpoint('front', async (req, res) => {
    assert.equal(req.method, 'GET');
    assert.equal(req.url, current.path);
    assert.equal(current.back, undefined);
    current.back = await fetchLocal(origin, current.target, req.url);
    res.end(current.back.body);
  });
  const rows = [];
  try {
    await listen(origin);
    await listen(proxy);
    for (let round = 1; round <= ROUNDS; round++) {
      for (const front of GROUPS) {
        for (const target of GROUPS) {
          const id = rows.length + 1;
          current = {path: '/check/' + id, target};
          const response = await fetchLocal(proxy, front, current.path);
          assert.equal(response.body, 'receipt ' + current.path);
          rows.push({id, front: response.name, back: current.back.name,
                     frontCipher: response.cipher, backCipher: current.back.cipher});
        }
      }
    }
    assert.deepEqual(accepted, {front: rows.length, back: rows.length});
  } finally {
    for (const {server} of [origin, proxy]) {
      server.close();
      server.closeAllConnections();
    }
  }
  const runtime = {node: process.version, openssl: process.versions.openssl};
  console.log(JSON.stringify({runtime, accepted, rows}));
}

main().catch(error => {
  console.error('Local experiment incomplete:', error.code || 'unexpected result');
  process.exitCode = 1;
});
