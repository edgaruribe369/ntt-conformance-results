// Only fresh, in-memory key material and a fixed, synthetic document.
// Node API reference https://nodejs.org/api/crypto.html
import { randomBytes, createCipheriv, createDecipheriv, sign, verify,
         constants, generateKeyPairSync } from 'node:crypto';
import assert from 'node:assert/strict';

const name = process.argv[2];
const data = Buffer.from("release=2026.12.1\n");
const other = Buffer.from("release=2026.12.2\n");
if (['aes-256-gcm','chacha20-poly1305'].includes(name)) {
  const key = randomBytes(32);
  const iv = randomBytes(12);
  const header = Buffer.from("channel=preview");
  const opts = {authTagLength:16};
  const enc = createCipheriv(name,key,iv,opts);
  enc.setAAD(header);
  const ciphertext = Buffer.concat([enc.update(data),enc.final()]);
  const tag = enc.getAuthTag();
  assert.equal(tag.length,16);
  function read(aad) {
    const dec = createDecipheriv(name,key,iv,opts);
    dec.setAuthTag(tag);
    dec.setAAD(aad);
    return Buffer.concat([dec.update(ciphertext), dec.final()]);
  }
  assert.deepEqual(read(header),data);
  assert.throws(()=>read(Buffer.from("channel=stable")), err =>
    err.code === 'ERR_OSSL_BAD_DECRYPT' || /unable to authenticate data/i.test(err.message));
} else {
  assert.ok(['rsa','ed25519'].includes(name));
  const rsa = name === 'rsa';
  const {privateKey,publicKey} = rsa ? generateKeyPairSync('rsa',{modulusLength:3072})
                                     : generateKeyPairSync('ed25519');
  const digest = rsa ? 'sha256' : null;
  const opts = key => rsa ? {key,padding:constants.RSA_PKCS1_PSS_PADDING,saltLength:32} : key;
  const signature = sign(digest,data,opts(privateKey));
  assert.equal(signature.length,rsa ? 384 : 64);
  assert.ok(verify(digest,data,opts(publicKey),signature));
  assert.equal(verify(digest,other,opts(publicKey),signature),false);
}
