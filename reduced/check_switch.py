"""Small independent enumerations for the switch bound in the manuscript."""
from itertools import combinations, product
from fractions import Fraction
from math import comb
from roots import score


def direct(n,r):
    # Place the two types in n positions, recording hits of the fixed pairs.
    counts={(0,0,0):1}
    for slots in [2]*r+[1]*(n-2*r):
        new={}
        for (a,b,k),c in counts.items():
            for word in product((0,1,2),repeat=slots):
                t=(a+word.count(1), b+word.count(2), k+int(set(word)=={1,2}))
                new[t]=new.get(t,0)+c
        counts=new
    return counts


def check_moments():
    cases=0
    for n in range(2,14):
        for r in range(1,n//2+1):
            counts=direct(n,r)
            for p,w in [(2,3),(3,2),(4,3),(5,2),(7,3)]:
                for a in range(1,n):
                    for b in range(1,n-a+1):
                        total=0
                        for k in range(min(a,b,r)+1):
                            masses=[sum(comb(k,i) for i in range(j,k+1,p)) for j in range(p)]
                            # Consider every choice of the residues.
                            best=max(sum(c) for c in combinations(masses,min(p,w)))
                            if p<w:
                                best+=max(masses)
                            total+=Fraction(best*counts.get((a,b,k),0),2**k)
                        den=comb(n,a)*comb(n-a,b)
                        assert total/den==score(n,a,b,r,p,w)
                        cases+=1
    print(cases,"switching moment checks")


def check_packing():
    cases=0
    for m in range(12):
        for p in range(2,9):
            for w in [2,3]:
                if p<w:
                    continue
                masses=[sum(comb(m,i) for i in range(j,m+1,p)) for j in range(p)]
                best=sum(sorted(masses,reverse=True)[:w])
                for mask in range(1<<(m+1)):
                    if any(((mask>>i) % (1<<p)).bit_count()>w for i in range(m+1)):
                        continue
                    assert sum(comb(m,i) for i in range(m+1) if mask>>i&1)<=best
                    cases+=1
    print(cases,"unimodal packing checks")


if __name__=="__main__":
    check_moments()
    check_packing()
