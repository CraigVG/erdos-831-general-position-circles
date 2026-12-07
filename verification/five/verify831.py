"""Exact finite case proof for Erdős 831 at n=5. Run with Python 3 and SymPy.

All variables in the direction calculation are nonzero. Rows represent equations
sign * product(x_i**row_i) = 1. The geometry and the proof of the exceptional
real case are in RESULTS_laneA.md. No numerical roots or finite fields are used.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
import json
import sympy as sp

POINTS = tuple(range(5))
TRIPLES = tuple(combinations(POINTS, 3))
EDGES = tuple(combinations(POINTS, 2))
QUADS = tuple(combinations(POINTS, 4))
VARIABLES = sp.symbols('a:j')


def rename(labels):
    names = {}
    return tuple(names.setdefault(label, len(names)) for label in labels)


RELABEL = tuple(tuple(TRIPLES.index(tuple(sorted(p[i] for i in triple)))
                      for triple in TRIPLES) for p in permutations(POINTS))
CHORDS = tuple(tuple(i for i, triple in enumerate(TRIPLES) if set(e) <= set(triple))
               for e in EDGES)


def orbit(labels):
    return {rename(labels[i] for i in permutation) for permutation in RELABEL}


def patterns():
    seen = set()
    representatives = []
    for tail in product(range(3), repeat=9):
        lab = (0,) + tail
        if lab != rename(lab) or lab in seen:
            continue
        if any(len({lab[i] for i in indices}) == 1 for indices in CHORDS):
            continue
        images = orbit(lab)
        assert lab == min(images) and images.isdisjoint(seen)
        seen.update(images)
        representatives.append(lab)
    return representatives, len(seen)


def edge(i, j):
    return tuple(sorted((i, j)))


def chord_relations(lab):
    parents = list(range(len(TRIPLES)))

    def root(i):
        while i != parents[i]:
            i = parents[i]
        return i

    rows = []
    joins = []
    same = [(i, j) for i, j in combinations(range(10), 2) if lab[i] == lab[j]]
    for i, j in same:
        t, u = set(TRIPLES[i]), set(TRIPLES[j])
        chord = sorted(t & u)
        if len(chord) == 2:
            p, q = chord
            r, = t - u
            s, = u - t
            row = [0] * len(EDGES)
            for v in (r, s):
                row[EDGES.index(edge(p, v))] += 1
                row[EDGES.index(edge(q, v))] -= 1
            rows.append((1, tuple(row[1:])))  # normalize slope 01 to one
            parents[root(i)] = root(j)
    for i, j in same:
        if root(i) != root(j):
            joins.append((i, j))
            parents[root(i)] = root(j)
    return rows, joins


def slope_branches(slopes, rows):
    """Unit pivots are invertible Laurent substitutions. A square equal to one gives two signs."""
    if any(sign == -1 and not any(row) for sign, row in rows):
        return
    rows = [(sign, row) for sign, row in rows if any(row)]
    pivots = [(sum(map(abs, row)), abs(sum(row)), i, j)
              for i, (_, row) in enumerate(rows) for j, c in enumerate(row) if abs(c) == 1]
    if pivots:
        _, _, i, j = min(pivots)
        pivot_sign, pivot = rows[i]

        def substitute(item):
            sign, row = item
            power = row[j] * pivot[j]
            return (sign * pivot_sign ** (power % 2),
                    tuple(a - power * b for k, (a, b) in enumerate(zip(row, pivot)) if k != j))

        yield from slope_branches([substitute(item) for item in slopes],
                                  [substitute(item) for k, item in enumerate(rows) if k != i])
        return
    for i, (sign, row) in enumerate(rows):
        if sign == 1 and all(a % 2 == 0 for a in row):
            half = tuple(a // 2 for a in row)
            for root_sign in (1, -1):
                yield from slope_branches(slopes, rows[:i] + [(root_sign, half)] + rows[i+1:])
            return
    yield slopes, rows


@lru_cache(maxsize=None)
def factors(expr):
    numerator = sp.cancel(expr).as_numer_denom()[0]
    coefficient, items = sp.factor_list(numerator)
    assert sp.expand(coefficient * sp.prod(f ** e for f, e in items) - numerator) == 0
    if coefficient == 0:
        return None
    return tuple(f for f, _ in items)


def equations(slopes, rows, joins):
    variables = VARIABLES[:len(slopes[0][1])]

    def monomial(item):
        sign, powers = item
        return sign * sp.prod(v ** p for v, p in zip(variables, powers))

    by_edge = dict(zip(EDGES, map(monomial, slopes)))

    def t(i, j):
        return by_edge[edge(i, j)]

    guards = set(variables)
    for i, j, k in TRIPLES:
        for a, b, c in [(i, j, k), (j, i, k), (k, i, j)]:
            f = factors(t(a, b) - t(a, c))
            if f is None:
                return 'collinear'
            guards.update(f)
    for i, j, k, l in QUADS:
        f = factors(t(i, k) * t(j, l) - t(i, l) * t(j, k))
        if f is None:
            return 'concyclic'
        guards.update(f)
    equalities = [monomial(r) - 1 for r in rows]
    for i, j, k, l in QUADS:
        left = (t(i,k)-t(k,l)) * (t(i,j)-t(j,k)) * (t(i,l)-t(j,l))
        right = (t(i,l)-t(k,l)) * (t(i,j)-t(j,l)) * (t(i,k)-t(j,k))
        equalities.append(left - right)
    z = [0, 1] + [(1-t(1,i))/(t(0,i)-t(1,i)) for i in (2, 3, 4)]

    def radius_squared(triple):
        i, j, k = triple
        return -t(i,j)*t(i,k)*t(j,k)*(z[i]-z[j])**2 / (t(i,k)-t(j,k))**2

    for i, j in joins:
        equalities.append(radius_squared(TRIPLES[i]) - radius_squared(TRIPLES[j]))
    return equalities, guards


def contradiction(equations, guards, depth=0):
    """Return only on a demonstrated contradiction. Raise for an undecided system."""
    assert depth < 12
    nonzero = set()
    for item in guards:
        pieces = factors(item)
        if pieces is None:
            return {'reason': 'zero required nonzero'}
        nonzero.update(pieces)
    reduced = []
    for equation in equations:
        pieces = factors(equation)
        if pieces is None:
            continue
        left = tuple(f for f in pieces if f not in nonzero)
        if not left:
            return {'reason': 'nonzero product required zero', 'factors': list(map(str, pieces))}
        if left not in reduced:
            reduced.append(left)
    polys = [sp.prod(factors_left) for factors_left in reduced]
    pivots = []
    for i, terms in enumerate(reduced):
        if len(terms) != 1:
            continue
        p = terms[0]
        for x in sorted(p.free_symbols, key=str):
            if sp.degree(p, x) != 1:
                continue
            a, b = p.coeff(x), p.subs(x, 0)
            assert sp.expand(p-a*x-b) == 0
            a_factors, b_factors = factors(a), factors(b)
            must_pivot = set(a_factors) <= nonzero or (b_factors is not None and set(b_factors) <= nonzero)
            pivots.append((not must_pivot, sp.count_ops(a)+sp.count_ops(b), len(p.free_symbols),
                           i, str(x), x, a, b))
    if pivots:
        can_vanish, _, _, i, _, x, a, b = min(pivots, key=lambda p: p[:5])
        rest = polys[:i] + polys[i+1:]
        proof = {'equation': str(polys[i]), 'variable': str(x)}
        if can_vanish:
            proof['coefficient_zero'] = contradiction(rest+[a,b], nonzero, depth+1)
        val = -b/a
        proof['coefficient_nonzero'] = contradiction([p.subs(x, val) for p in rest],
                                                     {f.subs(x, val) for f in nonzero} | {a}, depth+1)
        return proof
    # In the last case two consequences P,Q have (P+Q) +/- x(P-Q) a nonzero monomial.
    for p, q in combinations(polys, 2):
        for x in sorted(p.free_symbols | q.free_symbols, key=str):
            for sign in (1, -1):
                value = sp.expand(p+q+sign*x*(p-q))
                pieces = factors(value)
                if pieces is not None and set(pieces) <= nonzero:
                    return {'p': str(p), 'q': str(q), 'coefficient': str(sign*x), 'nonzero': str(value)}
    raise ArithmeticError(f'Unclosed system: {polys}')


def exceptional_pattern():
    groups = [{(0,1,2),(0,1,3),(0,2,4),(0,3,4)},
              {(0,1,4),(1,2,3),(2,3,4)}, {(0,2,3),(1,2,4),(1,3,4)}]
    return min(orbit(tuple(next(i for i, g in enumerate(groups) if t in g) for t in TRIPLES)))


def verify():
    from real831 import real_case, witness_and_controls
    representatives, labelled = patterns()
    singular_case = exceptional_pattern()
    assert singular_case in representatives
    detail = {}
    starting = [(1, tuple(int(i == j) for j in range(9))) for i in range(-1, 9)]
    for lab in representatives:
        key = ''.join(map(str, lab))
        if lab == singular_case:
            detail[key] = real_case()
            continue
        rows, joins = chord_relations(lab)
        outcomes = []
        for slopes, remainder in slope_branches(starting, rows):
            result = equations(slopes, remainder, joins)
            outcomes.append(result if isinstance(result, str) else contradiction(*result))
        detail[key] = outcomes
    return {'orbits': len(representatives), 'labelled_unordered_colours': labelled,
            'patterns': detail, 'controls': witness_and_controls(representatives)}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
