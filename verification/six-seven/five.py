"""Necessary exact five-point colour types for extension. All colour names and S5 quotiented."""
from itertools import combinations, permutations
from collections import Counter
import json
import sys

T=list(combinations(range(5),3))
Q=list(combinations(range(5),4))
E=list(combinations(range(5),2))
quads=[[T.index(t) for t in combinations(q,3)] for q in Q]
chords=[[i for i,t in enumerate(T) if set(e)<=set(t)] for e in E]
relab=[[T.index(tuple(sorted(p[i] for i in t))) for t in T] for p in permutations(range(5))]
def norm(w):
    names={}
    return tuple(names.setdefault(i,len(names)) for i in w)
def key(w):
    return ''.join(map(str,w))
def words(n,k):
    def visit(w,m):
        if len(w)==n:
            if m==k:
                yield tuple(w)
            return
        for d in range(min(k,m+1)):
            yield from visit(w+[d],max(m,d+1))
    yield from visit([],0)

def filters(w):
    if max(Counter(w).values())>4: # Harborth-Mengersen f(5)=4
        return False
    if any(len({w[i] for i in ix})<2 for ix in chords):
        return False
    if any(3 in Counter(w[i] for i in ix).values() for ix in quads):
        return False
    # Four same-colour triples through a point force opposite-side
    # congruences in the remaining parallelogram (sallerk's lemmas 5,6).
    for v in range(5):
        for c in set(w):
            ring=[set(t)-{v} for t,col in zip(T,w) if v in t and col==c]
            if len(ring)!=4:
                continue
            diagonal=[e for e in E if v not in e and set(e) not in ring]
            for p,q in diagonal:
                ins=[w[i] for i,t in enumerate(T) if v not in t and p in t and q in t]
                if len(ins)!=2 or ins[0]!=ins[1]:
                    return False
    return True

def types(k):
    seen=set()
    keep=[]
    for w in words(10,k):
        if w in seen or not filters(w):
            continue
        orb={norm(w[j] for j in p) for p in relab}
        assert w==min(orb)
        seen.update(orb)
        keep.append(key(w))
    return keep

if __name__=='__main__':
    print(json.dumps(types(int(sys.argv[1]))))
