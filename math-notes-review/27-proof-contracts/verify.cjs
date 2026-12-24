// Independent receipt verifier for the fixed local fixture. The ephemeral test
// public key and the array of public records are supplied by the lab driver.
'use strict';
const {createHash, verify} = require('node:crypto');
const assert = require('node:assert/strict');
const {readFileSync} = require('node:fs');
const job = JSON.parse(readFileSync(0,'utf8'));
function hash(tag, ...buffers) {
  const h = createHash('sha256').update(Buffer.from([tag]));
  for (const b of buffers) h.update(b);
  return h.digest();
}
function hex(s) {
  assert.match(s,/^[0-9a-f]{64}$/);
  return Buffer.from(s,'hex');
}
const n = job.records.length;
assert.equal(n,441);
const root = hex(job.root);
const size = Buffer.alloc(8);
size.writeBigUInt64BE(BigInt(n));
const msg = Buffer.concat([Buffer.from('ArchiveLab-v1\x00'),size,root]);
assert(verify('sha256',msg,job.public,Buffer.from(job.signature,'hex')));
function cut(w) {
  let a = 1;
  while (a*2 < w) a *= 2;
  return a;
}
for (const layout of job.layouts) {
  let start = 0;
  const cells = layout.widths.map((w,i) => {
    assert(Number.isSafeInteger(w) && w > 0);
    const cell = {start, w, value:hex(layout.anchors[i])};
    start += w;
    return cell;
  });
  assert.equal(start,n);
  assert.equal(layout.anchors.length,cells.length);
  let pos = 0;
  function anchor(i,w) {
    const cur = cells[pos];
    assert(cur.start === i && cur.w <= w);
    if (cur.w === w) {
      pos++;
      return cur.value;
    }
    const a = cut(w);
    return hash(1,anchor(i,a),anchor(i+a,w-a));
  }
  assert.deepEqual(anchor(0,n),root);
  assert.equal(pos,cells.length);
  for (const [ids,proof] of layout.cases) {
    let next = 0, j = 0;
    assert(ids.length > 0);
    for (let i=0; i<ids.length; i++) {
      assert(Number.isSafeInteger(ids[i]) && ids[i] >= 0 && ids[i] < n);
      if (i) assert(ids[i-1] < ids[i]);
    }
    function read(i,w) {
      if (next === ids.length || ids[next] >= i+w) return hex(proof[j++]);
      if (w === 1) {
        assert.equal(ids[next++],i);
        return hash(0,Buffer.from(job.records[i],'hex'));
      }
      const a = cut(w);
      return hash(1,read(i,a),read(i+a,w-a));
    }
    for (const c of cells) {
      if (next < ids.length && ids[next] < c.start+c.w)
        assert.deepEqual(read(c.start,c.w),c.value);
    }
    assert.equal(next,ids.length);
    assert.equal(j,proof.length);
    process.stdout.write(String(32*j)+'\n');
  }
}
