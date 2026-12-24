# SPDX-License-Identifier: MIT
"""Run on graphml directory of pinned Internet Topology Zoo checkout."""
import xml.etree.ElementTree as ET
import json, sys, hashlib
from pathlib import Path
for name in 'Abilene Nsfnet Geant2012 Rediris Belnet Esnet Surfnet Dfn Cernet'.split():
    buf=(Path(sys.argv[1])/(name+'.graphml')).read_bytes()
    root=ET.fromstring(buf)
    nodes=sorted(int(n.get('id')) for n in root.findall('.//{*}node'))
    edges={tuple(sorted([int(e.get('source')),int(e.get('target'))]))
           for e in root.findall('.//{*}edge') if e.get('source')!=e.get('target')}
    packed=dict(source_sha256=hashlib.sha256(buf).hexdigest(),nodes=nodes,edges=sorted(edges))
    print(name,len(nodes),len(edges))
    Path(f'data/{name}.json').write_text(json.dumps(packed)+'\n')
