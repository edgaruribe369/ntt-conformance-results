# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""A held-out section routing benchmark for finite checklist harnesses.

Usage: python3 -B routing.py [path/to/public-disclosure] > routing-results.json
The input folder contains first/main.tex, second/main.tex, third/main.tex.
A local tool answers one word-presence question about a held-out section.
No remote calls, neural inference, or timing estimates.
"""
from collections import Counter
from itertools import combinations
import hashlib
import json
from pathlib import Path
import re
import sys

from checklists import bits, choose, run, score

STOP = set("""that this with from when each have given every which their using
give into other either same these there then more still also whose section
where write only they them under both over here next such thus between
since used elsewhere always case also any then instead while must small
does after than before question figure paper""".split())


def sections(text):
    parts = re.split(r"\\(?:secstart|section|np)\{",text.split(r"\begin{document}")[-1])[1:]
    for raw in parts:
        segment = raw.split(r"\refstart")[0]
        segment = re.sub(r"\\begin\{(align\*?|equation|tabularx?|center)\}.*?\\end\{\1\}",
                         " ", segment, flags=re.S)
        segment = re.sub(r"\$[^$]*\$|\\\[.*?\\\]", " ",segment,flags=re.S)
        segment = re.sub(r"\\(?:cite|ref|label|eqref|texttt)\{[^}]*\}|\\[a-zA-Z]+"," ",segment)
        words = re.findall("[a-z]{4,}",segment.lower())
        yield set(words)-STOP


def load(root):
    keys = {}
    data = []
    for c, name in enumerate(("first","second","third")):
        source = root/name/"main.tex"
        keys[name] = hashlib.sha256(source.read_bytes()).hexdigest()
        for j,doc in enumerate(sections(source.read_text(encoding="utf8"))):
            data.append((c, j, doc))
    if Counter(c for c,_,_ in data) != {0:14,1:18,2:19}:
        raise ValueError("unexpected source sections")
    return data,keys


def train(rows,n,degree):
    # Fit a positive voting rule with one weight per observed itemset.
    class_sizes=Counter(c for c,_,_ in rows)
    frequencies=[Counter() for _ in range(3)]
    for c,_,words in rows:
        frequencies[c].update(words)
    def key(w):
        support=[frequencies[c][w]/class_sizes[c] for c in range(3)]
        return min(support)-max(support),w
    vocabulary=sorted(set().union(*frequencies),key=key)[:n]
    terms=[Counter() for _ in range(3)]
    for c,_,words in rows:
        active=[1<<j for j,w in enumerate(vocabulary) if w in words]
        for size in range(1,degree+1):
            for subset in combinations(active,size):
                terms[c][sum(subset)] += 1
    scale=class_sizes[0]*class_sizes[1]*class_sizes[2]
    for c,a in enumerate(terms):
        for t in a:
            a[t] *= scale//class_sizes[c]
    inc=Counter()
    for a in terms:
        for t,m in a.items():
            for b in bits(t):
                inc[b] += m
    order=sorted(inc,key=lambda b:(-inc[b],b))
    return vocabulary,terms,order


def benchmark(data,n,degree,seed=None):
    totals=Counter()
    outputs=[]
    correct=0
    count=0
    for fold in range(4):
        vocab,terms,order=train([r for r in data if r[1]%4!=fold],n,degree)
        if seed is not None:
            order=sorted(order,key=lambda i:hashlib.sha256(f"{seed}/{fold}/{i}".encode()).digest())
        for c,j,doc in data:
            if j%4!=fold:
                continue
            def tool(i):
                return vocab[i.bit_length()-1] in doc
            full=sum(i for i in order if tool(i))
            target=choose([score(a,full) for a in terms])
            correct += int(target==c)
            totals["full"] += len(order)
            costs=[]
            for m in ("interval","cancel","flow","literal"):
                label,calls=run(terms,tool,order,m)
                if label!=target:
                    raise AssertionError((fold,j,label,target,m))
                totals[m] += calls
                costs.append(calls)
            if not all(x>=y for x,y in zip(costs,costs[1:])):
                raise AssertionError(costs)
            count+=1
            outputs.append([c,j+1,target,*costs])
    return dict(width=n,degree=degree,examples=count,correct_by_source=correct,
                total_calls=totals,rows=outputs)


def compile_fixture(root):
    data,sha=load(root)
    vocabulary=set()
    for fold in range(4):
        vocabulary.update(train([r for r in data if r[1]%4!=fold],12,2)[0])
    return {"source_sha256":sha,"vocabulary":sorted(vocabulary),
            "sections":[[c,j,sorted(words & vocabulary)] for c,j,words in data]}


if __name__=="__main__":
    fixture=json.loads(Path(__file__).with_name("word-facts.json").read_text())
    if len(sys.argv)>1:
        full=Path(sys.argv[1])
        if fixture!=compile_fixture(full):
            raise ArithmeticError("fixture differs from original paper sources")
        data,sha=load(full)
    else:
        data=[(c,j,set(words)) for c,j,words in fixture['sections']]
        sha=fixture["source_sha256"]
    reports=[benchmark(data,n,d) for n,d in [(8,2),(12,2),(12,3)]]
    shuffled=[benchmark(data,12,3,seed)["total_calls"] for seed in range(12)]
    print(json.dumps({"source_sha256":sha,"order_sensitivity":shuffled,
                      "row_fields":["paper_index","section","route","interval","cancel","flow","literal"],
                      "results":reports},indent=2))
