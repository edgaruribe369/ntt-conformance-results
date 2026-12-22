'use strict';
// Edgar Uribe | MIT | Local-only HTTP/2 migration measurement
const assert = require('node:assert/strict');
const h2 = require('node:http2');
const {once} = require('node:events');
const {execFileSync} = require('node:child_process');
const X = 'X25519', H = 'X25519MLKEM768';
const host = '127.0.0.1';
const options = {minVersion: 'TLSv1.3', maxVersion: 'TLSv1.3'};
const payload = Buffer.alloc(64, 65);
assert(!process.env.SSLKEYLOGFILE && !process.env.NODE_DEBUG &&
       !process.env.NODE_OPTIONS && !process.execArgv.length,
       'Run plain node without logging options.');
const timer = setTimeout(() => { throw Error('Local trial timed out'); }, 30000);

async function trial(oldLoad) {
  const pem = execFileSync('openssl', ['req','-x509','-newkey','ec','-pkeyopt',
    'ec_paramgen_curve:prime256v1','-noenc','-keyout','-','-out','-','-days','1',
    '-subj','/CN=localhost','-addext','subjectAltName=DNS:localhost'],
    {stdio:['ignore','pipe','ignore']});
  const cut = pem.indexOf('-----BEGIN CERTIFICATE-----');
  assert(cut > 0);
  const cert = Buffer.from(pem.subarray(cut));
  const server = h2.createSecureServer({...options, cert, key:pem.subarray(0,cut),
                                        ecdhCurve:H+':'+X, allowHTTP1:false});
  pem.fill(0);
  const active = new Map(), ids = new Map(), results = [];
  let accepted = 0, phase = 'before', counts = [0,0], opens = [];
  server.on('session', session => {
    assert.equal(session.socket.alpnProtocol, 'h2');
    assert.equal(session.socket.getProtocol(), 'TLSv1.3');
    assert.equal(session.socket.isSessionReused(), false);
    ids.set(session, ++accepted);
  });
  server.on('stream', (stream,headers) => {
    const id = ids.get(stream.session);
    assert(id === 1 || id === 2);
    assert.equal(headers[':path'], '/measure');
    counts[id-1]++;
    stream.respond({':status':200,'x-local-session':String(id)});
    stream.end(payload);
  });
  server.listen(0,host);
  await once(server,'listening');
  async function connect(id, group) {
    const client = h2.connect('https://'+host+':'+server.address().port, {
      ...options, ca:cert, rejectUnauthorized:true, servername:'localhost',
      ecdhCurve:group
    });
    await once(client,'connect');
    const socket = client.socket;
    assert.equal(socket.authorized,true);
    assert.equal(socket.getProtocol(),'TLSv1.3');
    assert.equal(socket.alpnProtocol,'h2');
    assert.equal(socket.isSessionReused(),false);
    const observed = socket.getEphemeralKeyInfo()?.name;
    assert.equal(observed,group);
    active.set(id,{client,group:observed});
    opens.push(id);
  }
  async function request(id) {
    const stream = active.get(id).client.request({':path':'/measure'});
    const response = once(stream,'response');
    stream.end();
    const [headers] = await response;
    assert.equal(headers[':status'],200);
    assert.equal(headers['x-local-session'],String(id));
    const chunks = [];
    for await (const chunk of stream) chunks.push(chunk);
    assert.deepEqual(Buffer.concat(chunks),payload);
  }
  async function drain(id) {
    const {client} = active.get(id);
    const done = once(client,'close');
    client.close();
    await done;
    active.delete(id);
  }
  function start(label) { phase=label; counts=[0,0]; opens=[]; }
  async function window(nOld) {
    // Each cohort gets exactly 100 confirmed responses. Interleave equal-length paths.
    for (let i=0;i<100;i++) await request((i*37)%100<nOld ? 1 : 2);
    assert.deepEqual(counts,[nOld,100-nOld]);
    assert.equal(accepted,2);
    results.push({phase,opened:opens,active:[...active].map(([id,s]) =>
      ({id,group:s.group,requests:counts[id-1]}))});
  }
  await connect(1,X);
  await request(1); // One pre-cutoff warmup per trial, excluded from the windows.
  assert.equal(accepted,1);
  start('cutover');
  await connect(2,H);
  await window(oldLoad);
  start('reuse');
  await window(oldLoad);
  await drain(1);
  start('drained');
  await window(0);
  await drain(2);
  server.close();
  await once(server,'close');
  return {oldLoad,accepted,windows:results};
}

(async () => {
  const trials = [await trial(90),await trial(10)];
  clearTimeout(timer);
  console.log(JSON.stringify({node:process.version,openssl:process.versions.openssl,trials},null,2));
})().catch(e=>{ console.error(e.message); process.exit(1); });
