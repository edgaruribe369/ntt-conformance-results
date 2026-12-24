"""246-vector cover for nine lanes and six completions, one unit per first grant."""
from itertools import combinations
from functools import cache


def masks(k):
    for s in combinations(range(9),k):
        yield sum(1 << i for i in s)


@cache
def code():
    # Each adjacent pair absorbs a distinct singleton report.
    vectors = []
    for p in masks(2):
        row = [4*((p>>i)&1) for i in range(9)]
        for i in range(9):
            if (1<<i)+(1<<((i+1)%9)) == p:
                row[i] += 1
        vectors.append(tuple(row))
    for p in masks(3):
        vectors.append(tuple(3*((p>>i)&1) for i in range(9)))
    # Match fours into containing fives using augmenting paths.
    right = {}
    def place(p,seen):
        for i in range(9):
            q = p | (1 << i)
            if p == q or q in seen:
                continue
            seen.add(q)
            if q not in right or place(right[q],seen):
                right[q] = p
                return True
        return False
    for p in masks(4):
        if not place(p,set()):
            raise ArithmeticError('no matching')
    for q in masks(5):
        p = right[q]
        vectors.append(tuple(((p>>i)&1)+((q>>i)&1) for i in range(9)))
    return tuple(vectors)


def encode(success):
    if type(success) is not int or not 1 <= success < 512:
        raise ValueError('use a nonempty nine-bit success mask')
    if success.bit_count() >= 6:
        return 0
    for label,row in enumerate(code()):
        if all(x >= 6-success.bit_count() for i,x in enumerate(row) if (success>>i)&1):
            return label
    raise ArithmeticError('no valid response')


if __name__ == '__main__':
    print('labels',len(code()))
    print('mask 7, response',encode(7),code()[encode(7)])
