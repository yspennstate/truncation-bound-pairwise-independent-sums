from fractions import Fraction as Q
from itertools import product

n = 4
rows = []
for i in range(n):
    for j in range(n):
        if i != j:
            rows.append(tuple(int(k == i) - int(k == j)
                              for k in range(n)))
        elif i == 0:
            rows.append((1,) * n)
        elif i == 1:
            rows.append((-1,) * n)
        else:
            rows.append((0,) * n)

assert len(rows) == 16
for i in range(n):
    for j in range(i):
        for a, b in product((-1, 0, 1), repeat=2):
            count = sum(z[i] == a and z[j] == b for z in rows)
            assert count == (2 if a == 0 else 1) * (2 if b == 0 else 1)

functions = [(2*a, -a-b, 2*b)
             for a, b in product((-1, 0, 1), repeat=2)]
cases = 0
for f in product(functions, repeat=n):
    y = [sum(f[i][z[i]+1] for i in range(n)) for z in rows]
    assert sum(y) == 0
    s2 = sum(v*v for v in y)
    s4 = sum(v**4 for v in y)
    d2 = sum(x[0]**2 + 2*x[1]**2 + x[2]**2 for x in f)
    d4 = sum(x[0]**4 + 2*x[1]**4 + x[2]**4 for x in f)
    assert s2 == 4*d2
    assert s4 <= s2*s2
    assert s4 <= 4*(3*n)**2*d4
    cases += 1
assert cases == 6561
print("Centered ternary function choices", cases)

q = 4096
atoms = [((q-1)*(q-2), (0, 0, 0)),
         (q-1, (1, 0, 0)), (q-1, (0, 1, 0)),
         (q-1, (0, 0, 1)), (1, (1, 1, 1))]
assert sum(w for w, z in atoms) == q*q
for i, j in ((0, 1), (0, 2), (1, 2)):
    for a, b in product((0, 1), repeat=2):
        weight = sum(w for w, z in atoms if z[i] == a and z[j] == b)
        assert weight == (1 if a else q-1)*(1 if b else q-1)

def check(a):
    data = [(w, tuple(c*(q*x-1) for c, x in zip(a, z)))
            for w, z in atoms]

    def avg(f):
        return sum(Q(w, q*q)*f(h) for w, h in data)

    assert all(avg(lambda h: h[i]) == 0 for i in range(3))
    V = avg(lambda h: abs(sum(h)))
    M = 14
    T = 16*M*V

    def tail(x):
        return x if abs(x) > T else 0

    mu = [avg(lambda h: tail(h[i])) for i in range(3)]

    def g(h):
        return sum(x-tail(x)+mu[i] for i, x in enumerate(h))

    def count(h):
        return sum(abs(x) > T for x in h)

    p = avg(count)
    B = avg(lambda h: sum(abs(tail(x)) for x in h))
    R = avg(lambda h: sum(abs(tail(x)-mu[i])
                          for i, x in enumerate(h)))
    x2 = avg(lambda h: g(h)**2)
    x4 = avg(lambda h: g(h)**4)
    clipped = avg(lambda h: sum(min(x*x, T*T) for x in h))
    assert avg(g) == 0
    assert 16*clipped <= T*T
    assert 16*p <= 1
    assert p*T <= B
    assert x2 == clipped-p*T*T-sum(m*m for m in mu)
    assert avg(lambda h: max(count(h)-1, 0)**2) <= p*p
    assert max(Q(0), (1-2*p)*B-V)**2 <= p*p*x2
    assert 3*B <= 4*V and 3*R <= 8*V
    assert 3*avg(lambda h: abs(g(h))) <= 11*V
    assert x2 <= 11*V*T
    assert x2 <= 16*M*M*V*V
    assert x4 <= 256*M**6*V**4

    if a == (16, -16, 1):
        assert q-1 < T < 16*(q-1)
        assert V == Q((q-1)*(34*q-2), q*q)
        assert B == Q(32*(q-1), q)
        assert R == Q(64*(q-1)**2, q*q)
        assert x2 == (q-1)*(1+Q(512, q*q))
        assert x4 == Q((q-1)*(q-2)+(q-1)*(15**4+17**4)
                       +q*(q-1)**4, q*q)

    removed = [abs(c)*(q-1) > T for c in a if c]
    return any(removed) and not all(removed)

tests = 0
mixed = 0
for a in product((-16, -1, 0, 1, 16), repeat=3):
    mixed += int(check(a))
    tests += 1

assert tests == 125
assert mixed == 72
print("Rare-event coefficient choices", tests)
print("Mixed retention choices", mixed)
print("Explicit threshold and moment checks passed")
