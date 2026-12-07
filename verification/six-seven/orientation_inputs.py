"""Turn the signed five-point receipts into the orientation joiner's ranked input."""
import argparse,gzip,json
def read(path):
    return gzip.open(path,'rt') if str(path).endswith('.gz') else open(path)
def write(source,dest,tables):
    found=set()
    with open(dest,'w') as out,read(source) as rows:
        for line in rows:
            row=json.loads(line)
            w,s=row['word'],row['order'];assert (w,s) not in found;found.add((w,s))
            word=''.join(str(s.index(v)) for v in w)
            masks=row['masks']
            assert len(set(masks))==len(masks) and all(0<=i<32768 for i in masks)
            print(word,len(masks) if row['complete'] else -1,*masks,file=out)
    if tables:
        expected={(r['word'],s) for table in tables for r in map(json.loads,open(table)) for s in r['orders']}
        assert found==expected
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('source');a.add_argument('dest');a.add_argument('tables',nargs='*');p=a.parse_args()
    write(p.source,p.dest,p.tables)
