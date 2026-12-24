"""Live lab. Private POSIX socket pairs, three concurrent SQLite readers, one collector."""
import csv
from contextlib import closing, ExitStack
from multiprocessing import get_context
import os
from pathlib import Path
import platform
import select
import socket
import sqlite3
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns as now, sleep
from model import (W,CAP,CASES,SEEDS,FRAME,HEAD,workload,schedule,payload,accept,policies)


def send(ch,data):
    if ch.send(data)!=len(data):
        raise OSError('partial frame')


def worker(ch,folder,seed,w):
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    ch.settimeout(45)
    db=folder/f'shard{w}.sqlite'
    key=AESGCM.generate_key(bit_length=256)
    aead=AESGCM(key)
    plan=workload(seed)
    with closing(sqlite3.connect(db)) as writer, writer:
        writer.execute('create table objects(id blob primary key, payload blob)')
        for n,(_,case,_) in enumerate(plan):
            for i,c in enumerate(CAP[w]):
                for j in range(c):
                    name=n.to_bytes(2,'big')+bytes((w,i,j))
                    version=2 if j<CASES[case][w][i] else 1
                    plain=name+bytes([version])+bytes([i+1])*4090
                    cipher=aead.encrypt(name.rjust(12,b'\0'),plain,name)
                    writer.execute('insert into objects values(?,?)',(name,cipher))
    with closing(sqlite3.connect(db.as_uri()+'?mode=ro',uri=True)) as reader:
        send(ch,b'ready')
        for n,(scene,case,_) in enumerate(plan):
            assert ch.recv(32)==n.to_bytes(2,'big')
            hits=[0]*3
            for i,c in enumerate(CAP[w]):
                for j in range(c):
                    name=n.to_bytes(2,'big')+bytes((w,i,j))
                    enc=reader.execute('select payload from objects where id=?',(name,)).fetchone()[0]
                    plain=aead.decrypt(name.rjust(12,b'\0'),enc,name)
                    assert plain[:5]==name and plain[5] in (1,2) and plain[6:]==bytes([i+1])*4090
                    hits[i]+=int(plain[5]==2)
            valid_at=now()
            x=tuple(hits)
            assert x==CASES[case][w]
            for due,kind in schedule(seed,n,w,scene):
                target=valid_at+1000*due
                while (dt:=target-now())>0:
                    sleep(dt*1e-9)
                send(ch,FRAME.pack(n,w,kind.encode(),*payload(kind,x)))
            send(ch,b'done')
        assert ch.recv(32)==b'close'
    ch.close()


def run(folder,seed,confirm=False):
    if confirm:
        from lift import reduced
    procs=[]
    with ExitStack() as stack:
        scratch=Path(stack.enter_context(TemporaryDirectory(dir=folder))).resolve()
        out=stack.enter_context((folder/f'events-{seed}.csv').open('x',newline=''))
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(HEAD+(['lift','lift_deficit','extra_ns'] if confirm else []))
        sockets={}
        try:
            for w in W:
                a,b=socket.socketpair(socket.AF_UNIX,socket.SOCK_DGRAM)
                stack.callback(a.close)
                stack.callback(b.close)
                a.settimeout(45)
                p=get_context('spawn').Process(target=worker,args=(b,scratch,seed,w))
                p.start()
                b.close()
                procs.append(p)
                sockets[a]=w
            for ch in sockets:
                assert ch.recv(32)==b'ready'
            for n,(scene,case,rep) in enumerate(workload(seed)):
                events={ch:schedule(seed,n,w,scene) for ch,w in sockets.items()}
                store={}
                seen=set()
                step=0
                start=now()
                for ch in sockets:
                    send(ch,n.to_bytes(2,'big'))
                while len(seen)<len(W):
                    ready,_,_=select.select(list(sockets),[],[],15)
                    if not ready:
                        raise TimeoutError('no worker response')
                    for ch in ready:
                        packet=ch.recv(32)
                        if packet==b'done':
                            assert not events[ch] and ch not in seen
                            seen.add(ch)
                            continue
                        cohort,w,tag,*v=FRAME.unpack(packet)
                        due,kind=events[ch].pop(0)
                        assert cohort==n and sockets[ch]==w and kind==tag.decode()
                        t=now()
                        accept(store,w,kind,tuple(v))
                        answers=policies(store)
                        extra=()
                        if confirm:
                            begin=now()
                            answer=tuple(reduced(store))
                            extra=(*answer,now()-begin)
                        end=now()
                        writer.writerow([seed,n,scene,case,rep,step,w,kind,*v,due,end-start,
                                         end-t,*answers,*extra])
                        step+=1
                assert step>0
            for ch in sockets:
                send(ch,b'close')
            for p in procs:
                p.join(10)
                if p.exitcode!=0:
                    raise RuntimeError('worker exit '+str(p.exitcode))
        finally:
            for p in procs:
                if p.is_alive():
                    p.terminate()
                    p.join()


if __name__=='__main__':
    if os.name!='posix' or not __debug__ or (len(sys.argv)!=2 and sys.argv[2:]!=['--confirm']):
        raise SystemExit('use python3 -B service.py NEW_FOLDER [--confirm] on POSIX with assertions enabled')
    import cryptography
    print(platform.system(),platform.release(),platform.machine(),sys.version.split()[0],
          sqlite3.sqlite_version,cryptography.__version__,flush=True)
    folder=Path(sys.argv[1])
    folder.mkdir(exist_ok=False)
    confirm=len(sys.argv)==3
    for seed in ((31109,) if confirm else SEEDS):
        run(folder,seed,confirm)
        print('Finished',seed,len(workload(seed)),flush=True)
