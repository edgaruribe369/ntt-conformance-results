"""Independent adversarial waits and retained fleet checks."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from fleet_oracle import replay


def wait_check(R, T, V, J):
    """Construct the full graph and remove transient nodes by indegree peeling."""
    edges = []
    indegree = [0]*R
    for phase in range(R):
        expiry = min(phase+T, V)
        outgoing = [divmod(expiry+w, R) for w in range(J+1)]
        for periods, target in outgoing:
            indegree[target] += 1
        edges.append(outgoing)
    stack = [i for i, degree in enumerate(indegree) if degree == 0]
    while stack:
        i = stack.pop()
        for _, target in edges[i]:
            indegree[target] -= 1
            if indegree[target] == 0:
                stack.append(target)
    # Every surviving vertex can be visited at arbitrarily late times.
    return all(i+T > V and all(k == 1 for k, _ in edges[i])
               for i in range(R) if indegree[i])


def checks():
    n = 0
    for R in range(2, 26):
        for T in range(R+1, 2*R+1):
            for V in range(T, 2*R+1):
                for J in range(R+1):
                    assert wait_check(R,T,V,J) == (V+J < 2*R)
                    n += 1
    print(n, "wait graphs passed")
    n = 0
    for m in range(4, 41):
        for a in range(1,33):
            T = m*a
            R = T-a
            V = 2*R-a
            assert replay(R,T,[(0,V)]) == (R,T)
            assert replay(R,R,[(0,V)],range(T)) == (R,max(a,2))
            n += 1
    print(n, "paired original and capped fleet replays passed")


if __name__ == "__main__":
    checks()
