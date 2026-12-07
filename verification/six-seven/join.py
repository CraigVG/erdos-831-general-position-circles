"""Independently glue two ordered five-point words over four common vertices."""
from collections import defaultdict
from itertools import combinations,permutations,product
import json,sys

def join(words):
    t5=list(combinations(range(5),3))
    named=set()
    for perm in permutations(range(5)):
        idx=[t5.index(tuple(sorted(perm[i] for i in t))) for t in t5]
        for w in words:named.add(''.join(w[i] for i in idx))
    shared=[t5.index(t) for t in combinations(range(4),3)]
    groups=defaultdict(list)
    for w in sorted(named):
        groups[''.join(w[i] for i in shared)].append(w)
    # On (i,j,k,4,5), first store the entries without both new vertices,
    # then the three unknown entries (i,4,5), (j,4,5), (k,4,5).
    known=[i for i,t in enumerate(t5) if not {3,4}<=set(t)]
    absent=[i for i,t in enumerate(t5) if {3,4}<=set(t)]
    lookup=defaultdict(set)
    for w in named:lookup[''.join(w[i] for i in known)].add(''.join(w[i] for i in absent))
    # 256 assignments to the four triples (s,4,5). Each mask keeps precisely
    # the assignments compatible with the deletion of one common vertex.
    masks=[]
    selects=[]
    for drop in range(4):
        retained=[i for i in range(4) if i!=drop]
        tests={}
        for labs in product('0123',repeat=4):
            word=''.join(labs[i] for i in retained)
            tests[word]=tests.get(word,0) | (1<<int(''.join(labs),4))
        masks.append({k:sum(tests[w] for w in v) for k,v in lookup.items()})
        v=retained+[4,5]
        sources=[]
        for j in known:
            tri=[v[i] for i in t5[j]]
            side=int(5 in tri)
            sources.append((side,t5.index(tuple(4 if i==5 else i for i in tri))))
        selects.append(sources)
    stages=[0]*5;completions=0
    for group in groups.values():
        for a in group:
            for b in group:
                stages[0]+=1
                pair=(a,b);keep=(1<<256)-1
                for k,(look,sel) in enumerate(zip(masks,selects)):
                    key=''.join(pair[side][i] for side,i in sel)
                    keep&=look.get(key,0)
                    if keep==0:break
                    stages[k+1]+=1
                completions+=keep.bit_count()
    return dict(ordered_inputs=len(words),ordered_labelled_five_words=len(named),
                base_pairs_and_survivors=stages,labelled_six_completions=completions)
if __name__=='__main__':print(json.dumps(join(open(sys.argv[1]).read().split()),indent=2))
