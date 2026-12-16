"""Optional exact arithmetic checks for the two uniform exclusions."""
from fractions import Fraction as F
from math import factorial, comb


def check_fourier():
    def lower_exp(x):
        return sum(F(x)**i/factorial(i) for i in range(9))
    assert F("1.74") * (2/F(".69"))**2 / lower_exp("1.655") < F("2.82")
    assert F("1.5")*F("7.55")*5/7/lower_exp(".65") < F("4.25")
    lost = ((F("6.25")+2*F(20,7)**2/lower_exp("1.3"))/(3*F(".997")**2)
            +(F("2.5")/F(".997"))**4/1994)
    assert lost < F("3.62")
    weight = F("1.5")/F("1.498")*F("2.5")/F(".997")*(
             F(2,3)+F(".502")**2/(2*F(".498")))
    assert weight < F("2.32")
    assert 80*(707+150*F("3.62")+232) < 1203*100


def tail(q,v):
    v = F(v)
    u = F(q,4)
    t = (u+v+1)**2/((2*v+1)*(2*u+1))
    s, prod = 0, 1
    for i in range(int(v)):
        prod *= ((u+v-i)/(u+1-v+i))**2
        s += prod
    return t/s


def check_ratio():
    # Direct integer check of every feasible four-cell table, with total <= 97.
    # For A,D>0 and AD-BC >= q the smaller-count atom always exists.
    cases=0
    for q in range(2,98):
        for A in range(1,q):
            for B in range(q-A):
                for C in range(q-A-B):
                    D=q-A-B-C
                    delta=A*D-B*C
                    if delta>=q:
                        assert A*D*(q*q+4*q-4*delta)**2 >= (B+1)*(C+1)*(q*q+4*delta)**2
                        cases+=1
    print(cases,"adjacent probability ratios")
    for q,v,b1,b2 in [(23,4,3,0),(71,5,29,8),(97,F(16,3),52,23)]:
        assert tail(q,v)<F(b1,1000)
        if b2:
            assert tail(q,6)<F(b2,1000)
        assert (1170+q)*(b1+b2)<1000*q


def check_tails():
    # Sum the actual hypergeometric tails independently. Either side suffices
    # by complementation. The two one-sided bounds apply to different cutoffs.
    tests=0
    for q in range(20,98):
        Dq=min(F(q,4), F(11,2)-F(12,q))
        for k in range(1,q):
            den=comb(q,k)
            for s in range(q):
                start=max(0,k+s-q)
                end=min(k,s)
                near=(k*s + int(q*Dq))//q+1
                far=(k*s+6*q+q-1)//q
                for j,bound in [(near, (3 if q<24 else 29 if q<72 else 52)),
                                (far, (0 if q<24 else 8 if q<72 else 23))]:
                    count=sum(comb(s,i)*comb(q-s,k-i) for i in range(max(start,j),end+1))
                    qstar=23 if q<24 else 71 if q<72 else 97
                    assert count*(1170+q)*1000*qstar <= bound*den*(1170+qstar)*q
                    tests+=1
    print(tests,"hypergeometric tail comparisons")


if __name__=="__main__":
    check_fourier()
    check_ratio()
    check_tails()
