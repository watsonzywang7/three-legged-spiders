"""Count disjoint S(590,576,3) root cells handled by explicit inequalities."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from math import comb, perm


def label(u, ell, a, d):
    L = a+d
    W = 1170-u-ell*a
    if L == 1 or (d and W > 593*d):
        return "large part"
    if ell == 3:
        if u == 0 and 3*a*(2*L+a-3) >= (L-1)*(2*L+a):
            return "threes"
        if u == 1 and 2*a >= L:
            return "threes"
    if 9 <= ell <= 16:
        if ell <= 11:
            M = d
            if ell < 11:
                M = min(M, (W-(ell+1)*d)//(11-ell))
        elif ell == 16:
            M = a
        else:
            M = L-int(W>16*d)
        if ell*M <= (ell-2)*L+u*a:
            return "bridge"
    if u and ell == 3 and 3*a>=L:
        return "overlap"
    if u and ell == 2:
        denom = max(1,W-d)
        lo = (L+a-2)*denom+d*d
        threes = max(0,4*d-W)
        if 2*a*lo+3*threes*(L-1)*denom >= 2*L*(L-1)*denom:
            return "overlap"
    if d == 1:
        return "one exception"
    if endpoint(u, ell, a, d):
        return "endpoint"
    if paired(u, ell, a, d):
        return "paired ends"
    if d == 2 and ell >= 4:
        return "two exceptions"
    if bridge_miss(u, ell, a, d):
        return "short overshoot"
    return None


def endpoint(u, ell, a, d):
    if ell not in (2, 3):
        return False
    L = a+d
    W = 1170-u-ell*a
    twos = a if ell == 2 else 0
    threes = max(0, 4*d-W) if ell == 2 else a
    large = L-twos-threes
    if L < 3:
        return False
    if u:
        n = L-1
        # Upper bound for half the mean absolute endpoint difference
        # after deleting a two, with the integral split at height 3/2.
        den = 2*n*(n-1)
        num = (n*n//4+(twos-1)*(L-twos)) if twos else 0
        return 3*twos*(den-num)+3*threes*den >= large*den
    # Divide by H-3/2 and use r(H-1-r) <= (H-4/3)/3 for r <= 1/3.
    den = 6*(L-1)
    return (6*den*(L-2)*threes >=
            2*(den+1)*(L-2)*large +
            twos*den*(6*(twos-1)+3*threes+2*large))


@lru_cache(None)
def differences(period, width, limit):
    # Return 2^j times the jth forward difference at zero.
    row = []
    for m in range(limit+1):
        weights = [0]*period
        for j in range(m+1):
            weights[j % period] += comb(m,j)
        if period<width:
            assert (period,width)==(2,3)
            row.append((1<<m)+max(weights))
        else:
            row.append(sum(sorted(weights,reverse=True)[:width]))
    values = []
    while row:
        values.append(row[0])
        row = [b-2*a for a,b in zip(row,row[1:])]
    return values


def score(n,A,B,r,period,width):
    m = min(A,B,r)
    delta = differences(period,width,1 << (m-1).bit_length())
    # Evaluate the binomial moments by nested multiplication.
    num,den=delta[m],1
    for j in reversed(range(m)):
        num *= (r-j)*(A-j)*(B-j)
        den *= (j+1)*(n-2*j)*(n-2*j-1)
        num += den*delta[j]
    return Fraction(num,den)


def paired(u, ell, a, d):
    if ell == 3 and u == 0:
        return False
    L = a+d
    excess = 1170-u-ell*L-d
    n = L-2
    A = a-2
    r = min(n//2, (575-excess)//(ell+1)-1)
    if min(A+2,r+1) <= 0:
        return False
    t=max(0,d-excess)
    if ell == 2:
        if u:
            allowed_num = 3*L+a+2*L+6*a+3*t
            allowed_den = 2*(3*L+a)
        else:
            allowed_num = 4*L*(L-1)+8*a*(L-2)+3*t*(2*L-3)
            allowed_den = 2*(3*L+a)*(L-1)
    else:
        factor = L*ell*(ell-1)
        upper_head = factor+ell*a+(ell-1)*d
        allowed_num, allowed_den = ((upper_head+factor,2*upper_head) if u
                                    else (factor,upper_head))
    for width in ((3,2) if u and ell>=3 else (3,)):
        if width==2:
            min_head = 1 + Fraction((a+t)*(a+t-1),ell*L*(L-1)) + Fraction(
                a*(a-1), ell*(ell-1)*L*(L-1))
            threshold = 1-Fraction(ell*a+(ell-1)*d,L*ell*(ell-1))/min_head
        else:
            threshold = Fraction(allowed_num,allowed_den)
        for g in range(1,max(1,ell-width)+1):
            B=d-excess//g-2
            period=width+(ell-width)//g
            if min(A,B,r)>0 and score(n,A,B,r,period,width) <= threshold:
                return True
            if min(A+2,B+2,r+1)>0 and ell>=3:
                eta=score(n+2,A+2,B+2,r+1,period,width)
                if width==3 and (not u and eta*ell<=ell-1 or
                                 u and 2*eta*ell*L<=2*L*(ell-1)+a):
                    return True
                if width==2 and (1-eta)*L*ell*(ell-1)>=ell*a+(ell-1)*d:
                    return True
    return False


def overshoot(ell, a, d, W, low, high):
    L = a+d
    t = max(0, (ell+2)*d-W)
    k = min(L,(low-1)//ell+1)
    den = perm(L,k)
    num = 0
    for i in range(min(a,k-1)+1):
        for j in range(min(t,k-1-i)+1):
            s = ell*i+(ell+1)*j
            if s >= low:
                break
            if s+ell > high:
                choices = L-i-j
            elif s+ell+1 > high:
                choices = d-j
            else:
                choices = int(W-j*(ell+1) > (high-s)*(d-j))
            if choices:
                num += (comb(i+j,j)*perm(a,i)*perm(t,j)*choices*
                        perm(L-i-j-1,k-i-j-1))
    return num, den


def bridge_miss(u, ell, a, d):
    if ell < (3 if u else 5):
        return False
    L = a+d
    W = 1170-u-ell*a
    if u:
        num, den = overshoot(ell,a,d,W,13,15)
        if num*L*ell*(ell-1) >= 2*den*(ell*a+(ell-1)*d):
            return True
    if ell < 5:
        return False
    num, den = overshoot(ell,a,d,W,12,16)
    if not u:
        factor = L*ell*(ell-1)
        add = ell*a+(ell-1)*d
        return (ell*num >= 2*den or
                num*factor*factor >= 2*den*(factor+add)*add)
    # 1+mu >= 2 + (a/(ell-1)+d^2/(W-d))/L.
    mass = max(1,W-d)
    return ((2*den-num)*ell*L*mass <=
            den*(2*(ell-1)*L*mass+a*mass+(ell-1)*d*d))


def count():
    out = Counter()
    for u in (0,1):
        for ell in range(2,17):
            for a in range(1,(1170-u)//ell+1):
                W = 1170-u-ell*a
                for d in range(int(W!=0),W//(ell+1)+1):
                    out[u,label(u,ell,a,d) or "residual"] += 1
    assert sum(out.values()) == 598892
    for u,previous in enumerate((238383,168402)):
        assert sum(out[u,k] for k in ("residual","endpoint","paired ends","two exceptions","short overshoot")) == previous
    columns = ("endpoint","paired ends","two exceptions","short overshoot","residual")
    assert tuple(out[0,k] for k in columns) == (15463,23705,1398,1817,196000)
    assert tuple(out[1,k] for k in columns) == (32023,35674,1357,19097,80251)
    print(sorted(out.items()))
    return out


if __name__ == "__main__":
    count()
