'use strict';
// Edgar Uribe. Two independent HTTPS connections on loopback.
const https = require('node:https');
const assert = require('node:assert/strict');
const { execFileSync } = require('node:child_process');

const HOST = '127.0.0.1';
const GROUPS = ['X25519', 'X25519MLKEM768'];
const N = 1000, H = GROUPS[1], X = GROUPS[0];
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

function fetchLocal({server, cert}, group, path, pool) {
  // The address and trust anchor come only from the locally constructed endpoint.
  return new Promise((resolve, reject) => {
    const req = https.get({
      ...TLS, host: HOST, port: server.address().port, servername: 'localhost',
      path, agent: pool.agent, ca: cert, rejectUnauthorized: true, ecdhCurve: group,
      headers: { Connection: 'keep-alive' }, signal: AbortSignal.timeout(5000)
    }, res => {
      const socket = res.socket;
      if (!pool.socket) pool.socket = socket;
      assert.equal(socket, pool.socket, 'unexpected socket replacement');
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


// One connection per contiguous pool. The application selects the weight of
// each connection. The data reported below always come from the actual socket.
function schedule(hybridCount, reverse) {
  const waves = Array.from({length: N}, (_, i) =>
    i < hybridCount ? 1 + Math.floor(99 * i / hybridCount) : 100);
  assert.equal(new Set(waves).size, 100);
  return reverse ? waves.reverse() : waves;
}

class Hop {
  constructor(schedule) {
    this.schedule = schedule;
    this.used = new Set();
    this.hybrid = new Set();
    this.map = new Map();
  }
  async exchange(service, i, path) {
    const index = this.schedule[i];
    if (this.index !== index) {
      this.close();
      this.index = index;
      this.pool = {agent: new https.Agent({keepAlive:true, maxSockets:1, maxCachedSessions:0})};
    }
    const reply = await fetchLocal(service, index === 100 ? X : H, path, this.pool);
    const s = this.pool.socket;
    this.used.add(s);
    if (reply.name === H) this.hybrid.add(s);
    if (!this.map.has(s)) this.map.set(s, this.map.size + 1);
    return {socket:this.map.get(s), group:reply.name, body:reply.body};
  }
  close() {
    if (this.pool) this.pool.agent.destroy();
  }
}

async function run(name, amount, reversed) {
  const before = {...accepted};
  const front = new Hop(schedule(amount, false));
  const back = new Hop(schedule(amount, reversed));
  let request;
  const origin = endpoint('back', (req, res) => {
    assert.equal(req.url, request.path);
    res.end('receipt '+req.url);
  });
  const proxy = endpoint('front', async (req, res) => {
    assert.equal(req.url, request.path);
    assert.equal(request.response, undefined);
    request.response = await back.exchange(origin, request.i, request.path);
    res.end(request.response.body);
  });
  const rows = [];
  try {
    await listen(origin);
    await listen(proxy);
    for(let i=0;i<N;i++) {
      request = {i, path:'/receipt/'+i};
      const f = await front.exchange(proxy, i, request.path);
      const b = request.response;
      assert.equal(f.body, 'receipt '+request.path);
      rows.push([i+1, f.socket, f.group===H?'H':'X', b.socket, b.group===H?'H':'X']);
    }
    for (const hop of [front,back]) {
      assert.equal(hop.used.size,100);
      assert.equal(hop.hybrid.size,99);
    }
    assert.equal(accepted.front-before.front,100);
    assert.equal(accepted.back-before.back,100);
  } finally {
    front.close();back.close();
    for (const {server} of [origin,proxy]) {server.close();server.closeAllConnections();}
  }
  for(const row of rows) process.stdout.write([name,...row].join(',')+'\n');
}

async function main() {
  assert(!process.env.SSLKEYLOGFILE && !process.env.NODE_DEBUG &&
         !process.env.NODE_OPTIONS && !process.execArgv.length);
  console.log('schedule,request,front_socket,front_group,back_socket,back_group');
  for (const config of [['light',999,false],['aligned',950,false],
                        ['separated',950,true],['split',500,true]]) await run(...config);
}
main().catch(err=>{console.error('Local run incomplete:',err.message);process.exitCode=1;});
