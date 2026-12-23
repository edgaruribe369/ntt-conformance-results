# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Local, positive-path TLS 1.3 test on public certificate payloads.

The caller supplies the companion record-order project's pinned public data.
Certificates are application data only. No network, trust-store installation,
or use of the corpus to authenticate the in-memory TLS connections.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from math import comb, prod, sqrt
from pathlib import Path
from random import Random
import ssl
from statistics import variance
import sys

import cryptography
from cryptography import x509
from cryptography.hazmat.primitives.asymmetric import ec, rsa

import alloc
import ordered

HERE = Path(__file__).resolve().parent
N = 3
SMALL, CAP, H = 1024, 2048, 22
REPS = 1024
SEED = 20261222
POLICIES = ('ordered', 'repacked', 'pooled')
PATTERNS = tuple(product(range(2), repeat=N))


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def as_float(x):
    return round(float(x), 12)


def capacity(k):
    return (N-k)*CAP + k*SMALL


def records(k):
    return (capacity(k)+CAP-1)//CAP


def load_groups(source, folder):
    raw, inventory = source.corpus(folder)
    payloads = raw['certifi']
    keys = [[], []]
    eras = [[], []]
    for der in payloads:
        cert = x509.load_der_x509_certificate(der)
        pub = cert.public_key()
        require(isinstance(pub, (rsa.RSAPublicKey, ec.EllipticCurvePublicKey)), 'key type')
        frame = len(der).to_bytes(4,'big') + der
        require(4 < len(frame) <= CAP, 'frame bound')
        keys[int(isinstance(pub,ec.EllipticCurvePublicKey))].append(frame)
        eras[int(cert.not_valid_before_utc.year >= 2016)].append(frame)
    for groups, expected in [(keys,[(74,15),(39,39)]), (eras,[(49,23),(64,31)])]:
        require([(len(g),sum(len(x)<=SMALL for x in g)) for g in groups]==expected,
                'pinned inventory')
    return (keys,eras),inventory['legacy_included_unchecked']


@lru_cache(None)
def laws(totals):
    """Exact conditional laws, including a variance-reducing shared coupling."""
    ordered_q = ordered.law(N, totals)
    require(ordered_q == balanced.law(N, totals), 'ordered controller target')
    denominator, tails = alloc.laws(N, totals)
    floor = [F(min(row[k] for row in tails.values()), denominator) for k in range(N+1)]
    pooled_q = tuple(x-y for x,y in zip(floor, floor[1:]+[F(0)]))
    require(pooled_q == ordered.aggregate(N, totals), 'pooled controller target')
    promotion = {}
    for a,v in tails.items():
        if totals == (2,2):
            # Only this state has a gap. K=1 is mandatory at X=1. Every
            # other K=1 is eligible to be raised to 2 without truncation.
            require(ordered_q == (0,F(1,3),F(2,3),0) and
                    pooled_q == (0,F(2,9),F(7,9),0) and v[1]==denominator, 'gap law')
            mandatory = F(v[1]-v[2],denominator)
            eligible = ordered_q[1]-mandatory
            chance = (ordered_q[1]-pooled_q[1])/eligible
            require(0 <= chance <= 1 and
                    mandatory+eligible*(1-chance)==pooled_q[1], 'promotion law')
            promotion[a] = chance
        else:
            require(ordered_q == pooled_q, 'equal conditional targets')
            promotion[a] = F(0)
    return ordered_q, pooled_q, promotion


def predict(groups):
    """Average the exact conditional laws over independent binomial totals."""
    p = [F(sum(len(x)<=SMALL for x in g),len(g)) for g in groups]
    by_policy = {'ordered':[F(0)]*(N+1), 'pooled':[F(0)]*(N+1)}
    for totals in product(range(N+1),repeat=2):
        weight = prod(comb(N,i)*u**i*(1-u)**(N-i) for i,u in zip(totals,p))
        oq,pq,_ = laws(totals)
        for rule,q in [('ordered',oq),('pooled',pq)]:
            for k,r in enumerate(q):
                by_policy[rule][k] += weight*r
    oq,pq = by_policy.values()
    require(sum(oq)==sum(pq)==1, 'integrated masses')
    gap = prod(u*u*(1-u) for u in p)
    require(sum(k*(v-u) for k,(u,v) in enumerate(zip(oq,pq)))==gap, 'mean gain')
    pack = H*sum(oq[2:])
    dummy = (CAP-SMALL)*gap
    extra = H*gap
    total = pack+dummy+extra
    expected = sum(u*(capacity(k)+N*H) for k,u in enumerate(oq))
    require(expected-total==sum(v*(capacity(k)+H*records(k)) for k,v in enumerate(pq)),
            'byte decomposition')
    return dict(ordered_count_mass=list(map(str,oq)), pooled_count_mass=list(map(str,pq)),
                short_count_gain=str(gap),
                mean_record_bytes_per_block=dict(ordered=as_float(expected),
                    repacked=as_float(expected-pack),pooled=as_float(expected-total)),
                packing_only=as_float(pack), suppressed_padding=as_float(dummy),
                fewer_headers_and_tags_from_promotion=as_float(extra),
                distribution_only=as_float(dummy+extra), total=as_float(total),
                expected_percent=as_float(100*total/expected))


def decode(frame, slots):
    """Decode an entire test block. At most one extra 1024-byte pad per slot."""
    out = []
    pos = 0
    for i in range(N):
        size = int.from_bytes(frame[pos:pos+4],'big')
        require(0 < size <= CAP-4, 'DER size')
        end = pos+4+size
        require(end<=len(frame), 'complete DER')
        out.append(frame[pos:end])
        if slots:
            boundary = pos+(SMALL if 4+size<=SMALL else CAP)
            if boundary==pos+SMALL and boundary<len(frame):
                # The next DER length is strictly positive. Four zeros at
                # this candidate boundary denote a padded-out long slot.
                if frame[boundary:boundary+4]==bytes(4):
                    boundary += CAP-SMALL
            require(boundary<=len(frame) and not any(frame[end:boundary]), 'slot zeros')
            pos = boundary
        else:
            pos = end
    require((not slots or pos==len(frame)) and not any(frame[pos:]), 'end padding')
    return tuple(out)


def trial(groups, group_names, seed):
    data, draws, promotes = (Random(seed+i) for i in range(3))
    sockets = {rule:wire.connection() for rule in POLICIES}
    suites = {c for c,transfer in sockets.values()}
    require(len(suites)==1, 'same cipher for comparable expansion')
    totals = {name:Counter() for name in POLICIES}
    differences = {name:[] for name in ('packing_only','distribution_only','total')}
    theory = predict(groups)
    details = []
    profiles = []
    covered = set()
    for name,g in zip(group_names,groups):
        lengths = list(map(len,g))
        short = sum(s<=SMALL for s in lengths)
        profiles.append(dict(group=name,objects=len(g),short=short,rate=str(F(short,len(g))),
                             frame_min=min(lengths),frame_max=max(lengths)))
    for labels in PATTERNS:
        a = tuple(labels.count(i) for i in range(2))
        diff = {name:[] for name in differences}
        opportunities = eligible = promotions = 0
        for _ in range(REPS):
            # Each column has the live object in its own group and one
            # reference from the other group. Three fresh references total.
            table = [[data.choice(g) for _ in range(N)] for g in groups]
            objects = tuple(table[g][j] for j,g in enumerate(labels))
            covered.update(objects)
            bits = [[int(len(x)<=SMALL) for x in row] for row in table]
            live = tuple(bits[g][j] for j,g in enumerate(labels))
            bank = tuple(map(sum,bits))
            mask = balanced.release(labels,live,bits,draws)
            require(all(y<=x for y,x in zip(mask,live)), 'ordered mask')
            k = sum(mask)
            pooled = k
            chance = laws(bank)[2][a]
            opportunities += int(bank==(2,2))
            if chance and k==1 and sum(live)>=2:
                eligible += 1
                pooled += int(promotes.randrange(chance.denominator)<chance.numerator)
            promotions += pooled-k
            require(k<=pooled<=sum(live), 'pooled count')
            individual = tuple(x.ljust(SMALL if y else CAP,b'\0') for x,y in zip(objects,mask))
            raw = b''.join(objects)
            repacked = b''.join(individual)
            stream = raw.ljust(capacity(pooled),b'\0')
            require(len(repacked)==capacity(k) and len(stream)==capacity(pooled), 'capacity')
            costs = []
            for name,payload in zip(POLICIES,(repacked,repacked,stream)):
                chunks = individual if name=='ordered' else tuple(
                    payload[j:j+CAP] for j in range(0,len(payload),CAP))
                transfer = sockets[name][1]
                parts = [transfer(x) for x in chunks]
                recovered = b''.join(x for size,x in parts)
                cost = sum(size for size,x in parts)
                require(recovered==payload and decode(recovered,name!='pooled')==objects,
                        'payload reconstruction')
                require(cost==len(payload)+H*len(parts), 'TLS bytes')
                totals[name].update(records=len(parts),record_bytes=cost,
                                    content_bytes=len(raw),padding=len(payload)-len(raw),
                                    objects=N,blocks=1)
                costs.append(cost)
            first,second,third = costs
            require(first-second==H*(N-records(k)) and
                    second-third==(CAP-SMALL+H)*(pooled-k), 'paired comparison')
            diff['packing_only'].append(first-second)
            diff['distribution_only'].append(second-third)
            diff['total'].append(first-third)
        for name in differences:
            differences[name].append(diff[name])
        details.append(dict(labels=''.join(map(str,labels)),two_by_two=opportunities,
                            eligible=eligible,promotions=promotions,bytes_saved=sum(diff['total'])))
    require(len(covered)==sum(map(len,groups)), 'all objects sampled as live')
    estimates = {}
    for key,strata in differences.items():
        gain = sum(map(sum,strata))
        mean = gain/(len(strata)*REPS)
        se = sqrt(sum(variance(v) for v in strata)/(REPS*len(strata)**2))
        estimates[key] = dict(bytes=gain,mean=as_float(mean),standard_error=as_float(se))
    return dict(seed=seed,groups=profiles,cipher=next(iter(suites)),unique_live=len(covered),
                distinct_response_slots=len(PATTERNS)*REPS*N,theory=theory,
                measurements=totals,paired_gain_per_block=estimates,
                observed_percent=as_float(100*estimates['total']['bytes']/totals['ordered']['record_bytes']),
                by_pattern=details)


def main():
    global balanced,wire
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--framing',type=Path,default=HERE.parent/'record-order')
    parser.add_argument('--data',type=Path,help='default: data subdirectory of --framing')
    parser.add_argument('--controllers',type=Path,default=HERE.parent/'multigroup-routing')
    parser.add_argument('--tls',type=Path,default=HERE.parent/'tls-padding')
    opt = parser.parse_args()
    sys.path[:0] = [str(p.resolve()) for p in (opt.framing,opt.controllers,opt.tls)]
    import corpus,balanced,wire
    (keys,eras),skipped = load_groups(corpus,opt.data or opt.framing/'data')
    return dict(scope='Pinned public Certifi DERs as application payloads on local TLS 1.3. '
                      'No trust decisions. Fresh sampling with replacement within group. '
                      'All eight label triples have equal weight. One ordered, one byte-identical '
                      'repacked, and one pooled transfer per block. Block ends known to receiver. '
                      'No timings, connection setup, packet headers or reference costs.',
                design='Subject public key type first. Since every EC frame is short, the '
                       'exploratory second split uses the certificate notBefore calendar year. '
                       'Both designs reuse all 113 objects. The unit for paired standard errors '
                       'is one triple, stratified by its labels. These quantify simulation noise.',
                sampler='Shared counts when the laws coincide. For totals (2,2), promote '
                        'eligible one-short outcomes to two with probability (1/9) divided '
                        'by the conditional mass of eligible outcomes.',
                tls=ssl.OPENSSL_VERSION,cryptography=cryptography.__version__,
                legacy_sha1_self_checks_skipped=skipped,blocks_per_pattern=REPS,
                short_bytes=SMALL,long_bytes=CAP,max_application_chunk=CAP,record_overhead=H,
                subject_key=trial(keys,['RSA','EC'],SEED),
                calendar=trial(eras,['before 2016','2016 or later'],SEED+10))


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
