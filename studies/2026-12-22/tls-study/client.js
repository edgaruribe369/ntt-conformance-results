'use strict';
// Edgar Uribe. Loopback-only TLS 1.3 interoperability test.
const fs = require('node:fs');
const tls = require('node:tls');

const runtime = 'Node.js ' + process.version + ' / OpenSSL ' + process.versions.openssl;
const pong = Buffer.from('pong\n');

function check(ok, reason) {
  if (!ok) throw new Error(reason);
}

function connect(options, pair, session) {
  return new Promise((resolve, reject) => {
    const socket = tls.connect(session ? { ...options, session } : options);
    let observation;
    let ticket;
    let received = Buffer.alloc(0);
    const deadline = setTimeout(() => socket.destroy(new Error('Connection timed out')), 10000);
    function endIfDone() {
      if (received.length === pong.length && (session || ticket) && !socket.writableEnded) {
        socket.end();
      }
    }
    // TLS 1.3 tickets arrive after the handshake. Keep only the first cold ticket.
    if (!session) socket.once('session', data => {
      ticket = data;
      endIfDone();
    });
    socket.once('secureConnect', () => {
      const protocol = socket.getProtocol();
      if (!socket.authorized || protocol !== 'TLSv1.3') {
        socket.destroy(new Error('Unexpected TLS verification or version'));
        return;
      }
      observation = {
        pair,
        resumed: socket.isSessionReused(),
        protocol,
        cipher: socket.getCipher().standardName,
        verified: socket.authorized,
        group: socket.getEphemeralKeyInfo()?.name ?? null,
        runtime,
      };
      socket.write('ping\n');
    });
    socket.on('data', chunk => {
      if (received.length + chunk.length > pong.length) {
        socket.destroy(new Error('Unexpected response length'));
        return;
      }
      received = Buffer.concat([received, chunk]);
      endIfDone();
    });
    socket.once('error', reject);
    socket.once('close', () => {
      clearTimeout(deadline);
      if (!observation) return reject(new Error('No authenticated connection'));
      observation.echo = received.equals(pong);
      process.stdout.write(JSON.stringify(observation) + '\n');
      if (!observation.echo) return reject(new Error('Unexpected echo'));
      if (!session && !ticket?.length) return reject(new Error('No TLS 1.3 ticket'));
      if (observation.resumed !== Boolean(session)) process.exitCode = 1;
      resolve(ticket);
    });
  });
}

async function main() {
  const [port, pem, group, count, second] = process.argv.slice(2);
  check(process.argv.length === 7 && /^[1-9]\d{0,4}$/.test(port) && Number(port) <= 65535 &&
        pem && ['X25519', 'X25519MLKEM768'].includes(group) && ['X25519','X25519MLKEM768'].includes(second) &&
        /^[1-9]\d{0,2}$/.test(count) && Number(count) <= 100,
        'Usage: node client.js PORT CA.pem X25519|X25519MLKEM768 PAIRS SECOND_GROUP');
  const options = {
    host: '127.0.0.1', port: Number(port), servername: 'localhost',
    ca: fs.readFileSync(pem), rejectUnauthorized: true,
    minVersion: 'TLSv1.3', maxVersion: 'TLSv1.3', ecdhCurve: group,
  };
  for (let pair = 1; pair <= Number(count); pair++) {
    const ticket = await connect(options, pair);
    try {
      await connect({ ...options, ecdhCurve: second }, pair, ticket);
    } finally {
      ticket.fill(0);
    }
  }
}

main().catch(error => {
  console.error('TLS client error:', error.code || error.message);
  process.exitCode = 1;
});
