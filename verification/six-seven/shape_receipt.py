"""Check every shard's completion count and hash its replayable words in enumeration order."""
from hashlib import sha256
from pathlib import Path
import argparse,json
def main(root,shards):
    total=0;out=[];summary={k:0 for k in ('rooted_six','canonical_six','reached_seven','canonical_seven')};seed_counts=set()
    for i in range(shards):
        msg=(root/f'count-{i}.txt').read_text().split()
        fields={k:int(v) for k,v in zip(msg[::2],msg[1::2])}
        assert fields['cap']==0
        body=(root/f'words-{i}.txt').read_bytes()
        count=body.count(b'\n')
        assert count==fields['canonical_seven'] and len(body)==36*count
        total+=count;seed_counts.add(fields['seed_orbits'])
        for k in summary:summary[k]+=fields[k]
        out.append({'shard':i,'count':count,'rooted_six':fields['rooted_six'],'sha256':sha256(body).hexdigest()})
    assert len(seed_counts)==1 and summary['canonical_seven']==total
    return {'shards':shards,'seed_orbits':seed_counts.pop(),'totals':summary,'total_seven_words':total,'detail':out}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('shards',type=int);a=p.parse_args()
    print(json.dumps(main(a.root,a.shards),indent=2))
