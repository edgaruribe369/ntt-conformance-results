"""Predeclared synthetic workload and deterministic process-exit placements."""
from planner import design

N = 1027
CAPS = (18,160,160,32) + (240,)*8
A = (0,0,0)
B = (0,16,32,48,64)
C = (0,)*5
FIELDS = ('plan', 'trial', 'slot', 'start', 'limit', 'after', 'matches',
          'payload_bytes', 'process_code', 'reopened_at')


def plans():
    return {'fixed128': tuple(min(v,128) for v in CAPS),
            'three': tuple(design(N, CAPS, [A])['grants']),
            'mixed': tuple(design(N, CAPS, [A,B])['grants']),
            'five': tuple(design(N, CAPS, [C])['grants']),
            'full': CAPS}


def trials(grants):
    largest = sorted(range(len(grants)), key=lambda j: -grants[j])
    for label, floors, where in [
            ('complete', (), largest), ('three_zero', A, largest),
            ('mixed_floor', B, largest), ('mixed_shift', B, [0,3,11,10,9]),
            ('five_zero', C, largest)]:
        after = list(grants)
        for j, m in zip(where, floors):
            after[j] = min(grants[j], m)
        yield label, after


def size(index):
    return (0,1,15,16,17,255,256,257,1024,4096)[index % 10]

