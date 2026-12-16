"""Verify the Wang--Wang exclusions through order 1170 with Python 3 integers."""
from collections import Counter
from functools import lru_cache
from itertools import accumulate, product
from math import gcd
from pathlib import Path
import json


def require(condition, message):
    if not condition:
        raise ValueError(message)


def path_table(r, s, max_i, max_j):
    q = [[0]*(max_j+1) for _ in range(max_i+1)]
    for i, row in enumerate(q):
        for j in range(max_j+1):
            row[j] = int(i+j <= 1)
            if i:
                row[j] += (r-1)*q[i-1][j]
            if j:
                row[j] += (s-1)*row[j-1]
    return q


def cut_sums(n, r, i, s, j, q):
    # D[t] = [e_r^i e_s^j] Q_t Q_{n-t} for 0<t<n.
    d = [0]*n
    for v in range(j+1):
        start = 1 if v==0 else 0
        stop = min(i, (n//2-s*v)//r)
        for u in range(start, stop+1):
            t = r*u+s*v
            d[t] += q[u][v]*q[i-u][j-v]
    for t in range(1,(n+1)//2):
        d[n-t] = d[t]
    whole = q[i][j]
    # A common positive divisor shortens the integers without changing any sign.
    divisor = gcd(whole,*d) or 1
    h = list(accumulate(v//divisor for v in d))
    return h, h[-1]-whole//divisor


def check_all(data):
    records = {}
    bounds = {}
    for n, rows in data:
        require(10<=n<=1170 and n not in records, ('order',n))
        for r,i,s,j in rows:
            require(r!=s and min(r,s,i)>=1 and j>=0 and r*i+s*j==n,
                    ('partition',n,r,i,s,j))
            x,y = bounds.get((r,s),(0,0))
            bounds[r,s] = max(x,i), max(y,j)
        records[n] = rows
    require(set(records)==set(range(10,1171)), 'missing orders')
    tables = {key:path_table(*key,*size) for key,size in bounds.items()}
    total = Counter()
    kept = []
    for n,rows in sorted(records.items()):
        # Middle leg first; every ordered-by-size triple occurs exactly once.
        live = [(n-1-b-c,b,c) for b in range(3,(n-4)//2+1)
                for c in range(3,min(b,n-1-2*b)+1)]
        total[n] = len(live)
        for r,i,s,j in rows:
            h,threshold = cut_sums(n,r,i,s,j,tables[r,s])
            live = [(a,b,c) for a,b,c in live if h[a]+h[b]+h[c]>=threshold]
        kept.extend(live)
    require(kept==[(8,5,3),(14,9,5),(590,576,3)], ('survivors',kept))
    return total, kept


def partitions(n, lower=1):
    if n==0:
        yield ()
    for v in range(lower,n+1):
        for tail in partitions(n-v,v):
            yield (v,)+tail


@lru_cache(None)
def path_general(parts):
    value = int(len(parts)<=1)
    for v in set(parts):
        if v>=2:
            u = parts.index(v)
            value += (v-1)*path_general(parts[:u]+parts[u+1:])
    return value


def check_positive(a,b,c):
    n = 1+a+b+c
    counts = Counter()
    for parts in partitions(n):
        inventory = sorted(Counter(parts).items())
        d = [0]*(n+1)
        for chosen in product(*(range(k+1) for _,k in inventory)):
            left = tuple(v for (v,k),m in zip(inventory,chosen) for _ in range(m))
            right = tuple(v for (v,k),m in zip(inventory,chosen) for _ in range(k-m))
            d[sum(left)] += path_general(left)*path_general(right)
        coeff = path_general(parts)+sum(d[1:c+1])-sum(d[b+1:b+c+1])
        require(coeff>=0, ('negative at small positive graph', (a,b,c), parts, coeff))
        counts['positive' if coeff else 'zero'] += 1
    return dict(counts)


if __name__=='__main__':
    with Path(__file__).with_name('witnesses.jsonl').open(encoding='ascii') as data:
        total, kept = check_all(map(json.loads,data))
    print('Orders below 1170:',sum(total.values())-total[1170],'candidates;',sum(total.values())-total[1170]-2,'excluded')
    print('Order 1170:',total[1170],'candidates;',total[1170]-1,'excluded')
    print('Surviving ordered triples:',kept)
    for graph in kept[:2]:
        print(graph,check_positive(*graph))
    print('For (590,576,3), use the separate positive proof and certificate.')
