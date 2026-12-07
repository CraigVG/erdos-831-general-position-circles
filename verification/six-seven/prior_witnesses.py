"""Check the sallerk post 9068 point sets exactly, in the original integer coordinates."""
from itertools import combinations
import json
from audit_geometry import orient,power
from controls import radius
def check():
    five=[(0,0),(0,7),(2,6),(4,3),(6,9)]
    sets=[[(0,0),(0,3),(1,1),(2,1)],five,five+[(6,2)],
          [(0,0),(0,9),(2,3),(3,5),(6,7),(7,9),(9,12)],
          [(0,0),(2,3),(3,5),(3,6),(6,6),(6,7),(7,9),(9,12)]]
    out=[]
    for pts in sets:
        n=len(pts)
        assert len(set(pts))==n and all(orient(*t) for t in combinations(pts,3)) and all(power(*t) for t in combinations(pts,4))
        bins={radius(pts,t) for t in combinations(range(n),3)}
        out.append(dict(n=n,points=pts,distinct_radii=len(bins),squared_radii=[str(v) for v in sorted(bins)]))
    assert [r["distinct_radii"] for r in out]==[1,4,6,12,16]
    return {"source":"https://www.erdosproblems.com/forum/thread/831#post-9068","sets":out}
if __name__=="__main__":print(json.dumps(check(),indent=2))
