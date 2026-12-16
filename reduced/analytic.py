"""Generate the residual domain for the fixed-rank and rectangular obstructions."""
from math import comb, isqrt

MAX_SHORT = 10  # Larger values follow from the Farey argument.


def interval_mask(lower, upper):
    if lower > upper:
        return 0
    return ((1 << (upper - lower + 1)) - 1) << lower


def survivors(n, shortest=3):
    # Each bit in row b is a possible c.  All intervals are closed.
    rows = [0] * ((n - 1 - shortest) // 2 + 1)
    for b in range(shortest, len(rows)):
        rows[b] = interval_mask(shortest, min(MAX_SHORT, b, n - 1 - 2*b))
    total = sum(row.bit_count() for row in rows)
    for q in range(2, n // (shortest + 1) + 1):
        p, s = divmod(n, q)
        for k in range(1, q):
            lo = k*p + max(0, k+s-q)
            hi = k*p + min(k, s)
            if hi - p + 1 >= len(rows):
                break
            for b in range(max(shortest, hi-p+1, hi-MAX_SHORT), min(lo, len(rows))):
                rows[b] &= ~interval_mask(max(shortest, hi-b), min(MAX_SHORT,p-1))
    after_rank = sum(row.bit_count() for row in rows)
    divisors = set()
    for d in range(2, isqrt(n)+1):
        if n % d == 0:
            divisors.update((d, n//d))
    residual = []
    for b, row in enumerate(rows):
        while row:
            low = row & -row
            c = low.bit_length() - 1
            a = n-1-b-c
            if all(a%d+b%d+c%d < 2*d-1 for d in divisors):
                residual.append((a,b,c))
            row ^= low
    return total, after_rank, residual


def single_exception(n, triples, max_size=32):
    """Closed floor sums for (r^m,s), with the three largest possible m."""
    for r in range(2, min(n, max_size+1)):
        m0 = (n-1)//r
        for m in range(m0, max(0,m0-3), -1):
            s = n-r*m
            if s == r or not triples:
                continue
            a0 = r-1
            slope = r*(s-1)
            fm = s*a0 + m*slope
            def prefix(j):
                return j*fm-slope*j*(j+1)//2
            g = prefix(m)
            threshold = 2*r*g-a0*fm
            def cut(x):
                return r*(prefix(min(m,x//r))+g-prefix(min(m,(n-1-x)//r)))
            values = {x:cut(x) for triple in triples for x in triple}
            triples = [(a,b,c) for a,b,c in triples
                       if values[a]+values[b]+values[c] >= threshold]
        if not triples:
            break
    return triples


def likely_rank(n, triples):
    """A likely balanced prefix already pays more than the full path."""
    for q in range(2, min(64, n//4)+1):
        if not triples:
            break
        p,s = divmod(n,q)
        den = comb(q,s)
        if s == 0:
            continue
        next_round = []
        for a,b,c in triples:
            rejected = False
            if p>c:
                first = (2*b+c+1)*q//(2*n)
                for k in (first,first+1):
                    if not 1<=k<q:
                        continue
                    start = max(0, k+s-q, b+1-k*p)
                    end = min(k, s, b+c-k*p)
                    hits = sum(comb(k,j)*comb(q-k,s-j) for j in range(start,end+1))
                    if (p+1)*hits > p*den:
                        rejected = True
                        break
            if not rejected:
                next_round.append((a,b,c))
        triples = next_round
    return triples

