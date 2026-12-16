"""Check the single-exception floor formula against independent path integers."""
from coefficients import path_table

def check():
    samples = 0
    for n in range(5,55):
        for r in range(2,n):
            for m in range(1,(n-1)//r+1):
                s = n-m*r
                if s == r:
                    continue
                tab = path_table(r,s,m,1)
                A = r-1
                C = r*(s-1)
                fm = s*A+m*C
                def G(j):
                    return j*fm-C*j*(j+1)//2
                d = [0]*n
                for k in range(1,m+1):
                    t = k*r
                    d[t] += tab[k][0]*tab[m-k][1]
                    d[n-t] += tab[k][0]*tab[m-k][1]
                prefix = 0
                # Multiply both sides by A^2 to avoid negative powers at m=1.
                assert A*A*tab[m][1] == A**m * A*fm
                for x in range(n):
                    prefix += d[x]
                    h = r*(G(min(m,x//r))+G(m)-G(min(m,(n-1-x)//r)))
                    assert A*A*prefix == A**m*h
                samples += 1
    print(samples, "single-exception shapes with all cut masses checked")


if __name__ == "__main__":
    check()
