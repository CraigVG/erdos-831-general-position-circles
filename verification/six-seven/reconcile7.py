"""Require coverage of all projected words before combining the two fixed-orientation tests."""
from hashlib import sha256
from pathlib import Path
import json,sys
def rows(f):
    data=list(map(json.loads,open(f)))
    result={x['word']:x for x in data}
    assert len(result)==len(data)
    return result
def main(root,primary,secondary,remaining,details):
    a,b=rows(primary),rows(secondary);seen=set()
    shards=[];reasons={}
    for part in range(16):
        f=Path(root)/f'words-{part}.txt.masks'
        content=f.read_bytes()
        words=[line.split(b' ',1)[0].decode() for line in content.splitlines()]
        assert len(set(words))==len(words) and seen.isdisjoint(words)
        seen.update(words);shards.append(dict(shard=part,count=len(words),sha256=sha256(content).hexdigest()))
    assert set(a)==set(b)==seen
    keep=[]
    for w in sorted(seen):
        if a[w]['result']!='EXCLUDED' or b[w]['result']!='EXCLUDED':
            keep.append(w)
        for label,table in [('z3',a),('cvc5',b)]:
            rr=reasons.setdefault(label,{})
            for r in table[w]['reasons']:rr[r]=rr.get(r,0)+1
    with open(remaining,'w') as f:
        for w in keep:print(json.dumps({'word':w,'result':'KEEP'}),file=f)
    meta={'oriented_words':len(seen),'remain_after_both':len(keep),'method_counts':reasons,
          'disagreements':sum(a[w]['result']!=b[w]['result'] for w in seen),'masks':shards}
    Path(details).write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__':main(*sys.argv[1:])
