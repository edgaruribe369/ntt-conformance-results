# SPDX-License-Identifier: MIT
"""Synthetic interoperability check with Cisco hash-sigs demo. No real keys."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys
from collections import Counter

def run():
    demo=Path(sys.argv[1]).resolve()
    with TemporaryDirectory(dir='.') as td:
        folder=Path(td)
        def cmd(*items):
            return subprocess.run([str(demo),*items],cwd=folder,check=True,
                                  stdout=subprocess.PIPE,stderr=subprocess.STDOUT).stdout
        cmd('genkey','fixture','5/4,5/4:2000')
        names=[]
        for i in range(70):
            name=f'm{i:03}.bin'
            (folder/name).write_bytes(b'local HSS capacity fixture '+str(i).encode())
            names.append(name)
        cmd('sign','fixture',*names)
        out=cmd('verify','fixture',*names).decode(errors='replace')
        # HSS level count minus 1, then top LMS signature, child LMS public key,
        # then bottom LMS signature. LMOTS_SHA256_N32_W4 has p=67, n=32.
        length=4+4+32*68+4+32*5 # q + LMOTS type and values + LMS type + path
        # RFC 8554 LMS size: q=4, LMOTS type=4, C=32, y=67*32, LMS type=4, path=160.
        assert length==2348
        counts=Counter()
        for i,name in enumerate(names):
            sig=(folder/(name+'.sig')).read_bytes()
            assert len(sig)==4+2*length+56
            assert int.from_bytes(sig[:4],'big')==1
            top=int.from_bytes(sig[4:8],'big')
            bottom=int.from_bytes(sig[4+length+56:8+length+56],'big')
            assert (top,bottom)==divmod(i,32)
            counts[top]+=1
        # Verify CLI prints success for each message.
        assert all(f'Verifying {name}\n    Signature verified' in out for name in names)
        assert 'Signature NOT verified' not in out
        print('HSS height 5/5, Winternitz 4, signed and verified',len(names),'synthetic messages')
        print('raw signature bytes',len(sig),'root index counts',sorted(counts.items()))
if __name__=='__main__':run()
