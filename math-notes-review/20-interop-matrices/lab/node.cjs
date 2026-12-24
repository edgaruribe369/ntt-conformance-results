'use strict';
// Only synthetic test records are supplied, through the runner's unnamed pipes.
const fs = require('node:fs');
const {createCipheriv, createDecipheriv, webcrypto} = require('node:crypto');
const [api, operation] = process.argv.slice(2);

function classic(key, nonce, aad, data) {
  if (operation === 'seal') {
    const c = createCipheriv('aes-256-gcm', key, nonce, {authTagLength: 16});
    c.setAAD(aad);
    return Buffer.concat([c.update(data), c.final(), c.getAuthTag()]);
  }
  const c = createDecipheriv('aes-256-gcm', key, nonce, {authTagLength: 16});
  c.setAAD(aad);
  c.setAuthTag(data.subarray(-16));
  const body = c.update(data.subarray(0, -16));
  // Return nothing to the parent until authentication has completed.
  const tail = c.final();
  return Buffer.concat([body, tail]);
}

async function browserAPI(key, nonce, aad, data) {
  const op = operation === 'seal' ? 'encrypt' : 'decrypt';
  const alg = {name: 'AES-GCM', iv: nonce, additionalData: aad, tagLength: 128};
  const k = await webcrypto.subtle.importKey('raw', key, 'AES-GCM', false, [op]);
  return Buffer.from(await webcrypto.subtle[op](alg, k, data));
}

async function main() {
  if (!['seal','open'].includes(operation) || !['classic','web'].includes(api))
    throw Error('invalid options');
  const lines = fs.readFileSync(0, 'ascii').split('\n');
  if (lines.pop() !== '') throw Error('truncated input');
  for (const line of lines) {
    const [key, nonce, aad, data] = line.split('\t').map(x => Buffer.from(x,'base64'));
    if (key.length !== 32 || nonce.length !== 12) throw Error('fixture format');
    const result = api === 'classic' ? classic(key, nonce, aad, data) :
      await browserAPI(key, nonce, aad, data);
    process.stdout.write(result.toString('base64') + '\n');
  }
}
main().catch(() => { process.exitCode = 1; });
