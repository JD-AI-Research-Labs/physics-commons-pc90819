"""Finite diagnostics for the proof, with Python's standard library only.

Use explicit Pauli products, without the occupation hopping formula, to
construct the finite Hamiltonian action on the inserted words. The tests
are not extrapolations to the infinite chain.
"""

import cmath
import math
from collections import defaultdict


def require(condition):
    if not condition:
        raise ArithmeticError("diagnostic failed")


def product(a, b):
    """phase times unsigned Pauli word, ordinary site ordering"""
    phase = 1
    out = []
    require(len(a) == len(b))
    for u, v in zip(a, b):
        if u == "i":
            out.append(v)
        elif v == "i":
            out.append(u)
        elif v == u:
            out.append("i")
        else:
            out.append(next(w for w in "xyz" if w not in u + v))
            phase *= 1j if u + v in ("xy", "yz", "zx") else -1j
    return phase, "".join(out)


def word(part, l, b):
    """Signed Majorana product from l+1 through b inclusive."""
    occ = [1 - j + (part[j - 1] if j <= len(part) else 0)
           for j in range(1, -2*l + 1)]
    s = "i" * (b-l)
    sign = (-1j)**(-l)
    for a in reversed(occ):
        j = (a + 1)//2
        require(l < j <= b)
        site = "y" if a % 2 else "z"
        inc, s = product(s, "i"*(j-l-1) + site + "x"*(b-j))
        sign *= inc
    require(sign in (-1, 1))
    return int(sign.real), s


def add(part):
    for i, size in enumerate(part + (0,)):
        if not i or size < part[i-1]:
            yield part[:i] + (size + 1,) + part[i+1:]


def remove(part):
    for i, size in enumerate(part):
        if i+1 == len(part) or size > part[i+1]:
            yield (part[:i] + (size-1,) + part[i+1:]
                   if size > 1 else part[:-1])


def rectangle(w, height):
    yield ()
    if height:
        for i in range(1, w + 1):
            for rest in rectangle(i, height - 1):
                yield (i,) + rest


def action(s, terms):
    for term in terms:
        a, t = product(term, s)
        if a.imag:
            yield int(a.imag), t


def check_paulis(w):
    k = w+8
    relations = 0
    count = 0
    seen = set()
    for part in rectangle(w+1, w+1):
        j = (part[0]+1)//2 if part else 0
        l = j-k-1
        b = j+2
        sign, s = word(part, l, b)
        short = s.rstrip("i")
        require(len(short) == k+1)
        require(short not in seen)
        seen.add(short)
        require(short[-1] == "x" or short[:-1] != "x"*k)
        if part and (len(part) > w or part[0] > w):
            continue
        count += 1
        n = len(s)
        terms = ["i"*a + "x" + "i"*(n-a-1) for a in range(n)]
        terms += ["i"*a + "zz" + "i"*(n-a-2) for a in range(n-1)]
        actual = defaultdict(int)
        for coeff, t in action(s, terms):
            actual[t] += sign * coeff
        expected = {}
        for direction, neighbours in [(1, add(part)), (-1, remove(part))]:
            for target in neighbours:
                ph, t = word(target, l, b)
                expected[t] = ph * direction
                newj = l + len(t.rstrip("i"))
                require(abs(newj-j) <= 1)
                newl = newj-k-1
                newph, newt = word(target, newl, b)
                require(ph == newph and "x"*(l-min(l,newl)) + t ==
                        "x"*(newl-min(l,newl)) + newt)
                relations += 1
        require({t:a for t,a in actual.items() if a} == expected)

        # The longitudinal source comes with a minus in the adjoint.
        terms = ["i"*a + "z" + "i"*(n-a-1) for a in range(n)]
        for sigma in (-1, 1):
            q = 1.04
            contribution = 0j
            for coeff, t in action(s, terms):
                r = t.rstrip("i")
                if r[:-1] == "x"*k and r[-1] in "yz":
                    incoming = 1 if r[-1] == "y" else 1j*sigma*math.sqrt(q)
                    contribution -= sign*coeff*(-1)**j*q**(-j)*incoming
            expected_source = -(1j*sigma/math.sqrt(q))**sum(part) if len(part) <= 1 else 0
            require(abs(contribution-expected_source) < 1e-13)
    return count, relations


def check_levels(N):
    level = {(): 1}
    cases = 0
    for m in range(N+1):
        require(sum(n*n for n in level.values()) == math.factorial(m))
        require(level.get((m,) if m else ()) == 1)
        next_level = defaultdict(int)
        for part, mult in level.items():
            cases += 1
            for target in add(part):
                next_level[target] += mult
        check = defaultdict(int)
        for part, mult in next_level.items():
            for target in remove(part):
                check[target] += mult
        require(check == {p: (m+1)*n for p, n in level.items()})
        level = next_level
    return cases


def check_resonance(N):
    largest = 0
    for q in (1.00001, 1.02, 1.25, 1.5):
        for sigma in (-1, 1):
            omega = sigma * math.sqrt((1+q)*(1+1/q))
            zeta = 1j * sigma / math.sqrt(q)
            # Impose the oscillator equation directly.
            v = [1, 1j*omega]
            for m in range(1, N):
                v.append((math.sqrt(m)*v[m-1] + 1j*omega*v[m])/math.sqrt(m+1))
            pairing = sum(u.conjugate() * zeta**m / math.sqrt(math.factorial(m))
                          for m,u in enumerate(v))
            exact = cmath.exp(-1j*omega*zeta + zeta*zeta/2)
            largest = max(largest, abs(pairing-exact))
    require(largest < 1e-12)
    return largest


def determinant(a):
    if not a:
        return 1.0
    return sum((-1)**k * x * determinant([r[:k] + r[k+1:] for r in a[1:]])
               for k, x in enumerate(a[0]))


def exp_action(op, u, t):
    # Sparse application of the exponential series at bounded times.
    total = u.copy()
    for k in range(1, 70):
        u = {j: t*x/k for j,x in op(u).items()}
        for j, x in u.items():
            total[j] = total.get(j, 0) + x
    return total


def check_exterior(n, g, t):
    # Compare (D4)-(D6) inputs by two routes, exterior product of the
    # one-body evolution and ordinary weighted Young diagram hopping.
    base = list(range(1-2*n, 2*n+1))
    def one_body(u):
        out = defaultdict(float)
        for j, x in u.items():
            if j < 2*n:
                out[j+1] += x * (g if j % 2 else 1.0)
            if j > 1-2*n:
                out[j-1] -= x * (1.0 if j % 2 else g)
        return out

    def many_body(u):
        out = defaultdict(float)
        for p, x in u.items():
            for new in add(p):
                if len(new) > 2*n or new[0] > 2*n:
                    continue
                # A box at row r, column c moves from Majorana c-r.
                row = next(j+1 for j, a in enumerate(new) if j==len(p) or a!=p[j])
                out[new] += x * (g if (new[row-1]-row) % 2 else 1.0)
            for new in remove(p):
                row = next(j+1 for j, a in enumerate(p) if j==len(new) or a!=new[j])
                out[new] -= x * (g if (p[row-1]-row) % 2 else 1.0)
        return out

    orbitals = [exp_action(one_body, {j:1.0}, t) for j in base[:2*n]]
    state = exp_action(many_body, {():1.0}, t)
    diffs = []
    laplace = 0.0
    mean = 0.0
    for p in rectangle(2*n,2*n):
        occ = sorted(-j + (p[j] if j<len(p) else 0) for j in range(2*n))
        exact = determinant([[v[j] for v in orbitals] for j in occ])
        diffs.append(abs(state[p]-exact))
        count = sum(j>0 for j in occ)
        laplace += state[p]**2 * math.exp(-count)
        mean += state[p]**2 * count
    gram = [[sum(v[j]*w[j] for j in range(1,2*n+1))
             for w in orbitals] for v in orbitals]
    rhs = determinant([[float(i==j) - (1-math.exp(-1))*x
                        for j,x in enumerate(row)] for i,row in enumerate(gram)])
    diffs.extend([abs(rhs-laplace), abs(mean-sum(row[i] for i,row in enumerate(gram)))])
    require(max(diffs) < 1e-12)
    return max(diffs)


def check_dyadic():
    # An unweighted test of the finite summation by parts with unrelated
    # values of the defect projections on three successive scales.
    parts = sorted(rectangle(8,8), key=sum)
    omega = -2.01
    v = [1, 1j*omega]
    for m in range(1,64):
        v.append((math.sqrt(m)*v[m-1]+1j*omega*v[m])/math.sqrt(m+1))
    f = {}
    V = {}
    for p in parts:
        m = sum(p)
        f[p] = sum(f[r] for r in remove(p)) if p else 1
        V[p] = f[p]*v[m]/math.sqrt(math.factorial(m))
    def cut(p, L):
        scale = max(len(p), p[0] if p else 0)
        return min(1.0, max(0.0, 2 - scale/L)) if L else 0
    def hop(p, d):
        return sum(d(r) for r in remove(p)) - sum(d(r) for r in add(p))
    def d(p, L):
        if not L or len(p) > 8 or (p and p[0]>8):
            return 0
        return cmath.exp(1j*(sum(p)*L + len(p)))
    left, right = 0j, 0j
    for L in (1,2,4):
        for p in parts:
            phi = cut(p,L)
            left += ((phi-cut(p,L//2))*V[p]).conjugate() * (
                hop(p, lambda r: d(r,L)) + 1j*omega*d(p,L))
            comm = hop(p,lambda r:(cut(r,L)-phi)*V.get(r,0))
            right -= comm.conjugate() * (d(p,L)-d(p,2*L if L<4 else 0))
    require(abs(left-right)<1e-11)
    return abs(left-right)


if __name__ == "__main__":
    count, moves = check_paulis(5)
    print("Pauli words and sources checked:", count)
    print("Directed free moves checked:", moves)
    print("Partitions checked through level 18:", check_levels(18))
    print("Oscillator overlap, maximum absolute error: %.3g" % check_resonance(40))
    print("Finite exterior products, maximum absolute error: %.3g" %
          max(check_exterior(2, g, t) for g in (0.65, 1.0, 1.35) for t in (0.25, 1.5, -2.1)))
    print("Dyadic summation, absolute error: %.3g" % check_dyadic())
