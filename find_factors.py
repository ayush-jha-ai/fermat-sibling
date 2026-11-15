"""
Find small prime factors of a(x) = (3F^2 - 4F + 3) / 2, where F = 2^(2^x) + 1.
 
Works modulo each candidate prime p, so the huge terms are never built.
Only tests primes that are 1, 3, 7 or 9 mod 20.
 
Usage:
    python find_factors.py                      # x = 4..17, primes up to 10 million
    python find_factors.py --xmin 13 --xmax 13 --limit 1000000000
"""
import argparse
import time
 
import gmpy2
 
 
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xmin", type=int, default=4)
    ap.add_argument("--xmax", type=int, default=17)
    ap.add_argument("--limit", type=int, default=10**7, help="search primes below this")
    args = ap.parse_args()
 
    xs = range(args.xmin, args.xmax + 1)
    found = {x: [] for x in xs}
    start = time.time()
    next_report = 10**6
 
    p = gmpy2.mpz(3)
    while p < args.limit:
        q = int(p)
        if q % 20 in (1, 3, 7, 9):
            inv2 = pow(2, -1, q)
            for x in xs:
                F = (pow(2, 2**x, q) + 1) % q
                if (3 * F * F - 4 * F + 3) * inv2 % q == 0:
                    found[x].append(q)
                    print(f"x={x}: factor {q}  ({q} mod 20 = {q % 20})", flush=True)
        if q > next_report:
            print(f"  ...checked primes up to {next_report:,} ({time.time() - start:.0f}s)", flush=True)
            next_report *= 10
        p = gmpy2.next_prime(p)
 
    print(f"\nDone in {time.time() - start:.1f}s, primes below {args.limit:,}\n")
    for x in xs:
        print(f"x={x}: {found[x] if found[x] else 'no factor found'}")
 
 
if __name__ == "__main__":
    main()