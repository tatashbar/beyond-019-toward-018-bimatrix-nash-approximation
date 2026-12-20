"""Check all four successful row logs for each implementation. Run by runfast."""
from pathlib import Path
n=len(Path('bands.txt').read_text().strip().splitlines())
if n!=128:raise ArithmeticError('table size')
for kind,filename in [('a','certify.log'),('b','independent.log')]:
    rows={}
    for rank in range(4):
        src=Path('logs',kind+str(rank)).read_text().splitlines()
        if not any(line.startswith('SHARD ') for line in src):raise ArithmeticError('worker did not finish')
        for line in src:
            if line and line[0].isdigit():
                i,p,b,d,h=map(int,line.split())
                if i in rows or (i-1)%4!=rank or p<=0 or b<=0 or h> -1000:raise ArithmeticError((rank,line))
                rows[i]=p,b,d,h
    if sorted(rows)!=list(range(1,n+1)):raise ArithmeticError('missing rows')
    p,b,d,h=zip(*rows.values())
    result=f'PASS {n} bands, {sum(p)} price leaves, {sum(b)} boxes, depth {max(d)}, upper in billionths {max(h)}'
    print(kind,result)
    Path(filename).write_text('\n'.join([' '.join(map(str,(i,*rows[i]))) for i in sorted(rows)]+[result])+'\n')

