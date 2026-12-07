"""Combine ordered five-point spectra for an ambient palette, preserving its order when labels are missing."""
from itertools import combinations
import json,sys
from five import types
def main(ambient,files):
    out=set()
    for k,source in enumerate(files,4):
        with open(source) as f: rows=list(map(json.loads,f))
        assert {r['word'] for r in rows}==set(types(k)) and len(rows)==len(types(k))
        for row in rows:
            for seq in row['orders']:
                assert len(seq)==k and set(seq)==set(row['word'])
                for used in combinations('0123456789'[:ambient],k):
                    out.add(''.join(used[seq.index(c)] for c in row['word']))
    return sorted(out)
if __name__=='__main__': print(*main(int(sys.argv[1]),sys.argv[2:]),sep='\n')
