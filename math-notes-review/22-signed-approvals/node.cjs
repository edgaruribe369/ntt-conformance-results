// Synthetic Ed25519 receipts. The new epoch keys stay in this process.
"use strict";
const crypto = require("node:crypto");
const fs = require("node:fs");
const {old, batch} = JSON.parse(fs.readFileSync(0,"utf8"));
const oldKeys = old.map(k=>crypto.createPublicKey(k));
const fresh = old.map(()=>crypto.generateKeyPairSync("ed25519"));
const checked = batch.map(([id,epoch,msg,oldSig])=>{
    const data = Buffer.from(msg,"ascii");
    const key = epoch ? fresh[id].publicKey : oldKeys[id];
    const sig = epoch ? crypto.sign(null,data,fresh[id].privateKey)
                      : Buffer.from(oldSig,"base64");
    if(!crypto.verify(null,data,key,sig)) throw Error("verification failed");
    return sig.toString("base64");
});
const pub = fresh.map(k=>k.publicKey.export({type:"spki",format:"pem"}).toString());
process.stdout.write(JSON.stringify({checked,pub,node:process.versions.node,
                                    openssl:process.versions.openssl}));

