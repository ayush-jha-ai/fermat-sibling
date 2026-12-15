"""
Check whether a covering set could exist for a(x) = (3F^2 - 4F + 3) / 2, where F = 2^(2^x) + 1.

A covering set is a finite set of primes where every term a(x) is divisible by at least one
of them. Finding one would prove every term is composite, the way {3, 5, 7, 13, 19, 37, 73}
proves every 78557 * 2^n + 1 is composite.

For each prime p, a(x) mod p repeats as x grows, so p only ever divides a(x) for a few
residue classes of x. This script finds those classes and measures how much of x they
can cover between them. It also proves a lower bound on how many terms are composite,
and prints the list of primes used so the bound can be checked by hand.

Usage:
    python covering_check.py                    # primes below 200,000
    python covering_check.py --limit 1000000
"""
# argparse reads options like --limit from the command line
import argparse
# lcm gives the lowest common multiple of two whole numbers
from math import lcm

# gmpy2 is a fast library for big-number maths; here we only use it to step through primes
import gmpy2


def main():
    # set up the command-line options and read them; args.limit and args.max_modulus hold the values
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=200_000, help="check primes below this")
    ap.add_argument("--max-modulus", type=int, default=720, help="largest modulus for the exact coverage check")
    ap.add_argument("--proof-modulus", type=int, default=720_720, help="modulus M for the proven lower bound")
    args = ap.parse_args()

    # go through every prime below the limit and keep the ones that divide at least one term
    hitters = []
    # gmpy2.next_prime(n) returns the first prime bigger than n, so this starts at 5
    p = gmpy2.next_prime(4)
    while p < args.limit:
        # turn gmpy2's number type into a normal Python int so the rest of the code is plain Python
        q = int(p)
        # find_classes works out exactly when q divides a(x); returns the start point,
        # the period, the residue classes it divides, and any early x values it divides
        start, period, classes, early_hits = find_classes(q)
        if classes or early_hits:
            hitters.append((q, start, period, classes, early_hits))
        p = gmpy2.next_prime(p)

    print(f"Primes below {args.limit:,} that divide at least one term: {len(hitters)}\n")

    # show the first few primes and the rule for when each one divides a(x)
    print("First 15 (prime: x ≡ class mod period):")
    # [:15] takes just the first 15 items; each item unpacks into its five parts
    for q, start, period, classes, early_hits in hitters[:15]:
        # join the rules into one line, or say "none" if the prime only divides early terms
        rule = ", ".join(f"x ≡ {c} (mod {period})" for c in classes) or "none for large x"
        extra = f"  (also x = {early_hits})" if early_hits else ""
        print(f"  {q}: {rule}{extra}")

    # density = the fraction of all x that a prime knocks out (number of classes / period)
    # _ is a name for parts of each item we don't need here
    total_density = sum(len(classes) / period for _, _, period, classes, _ in hitters)

    # if the primes acted independently, the fraction of x left uncovered would be
    # the product of (1 - density) over every prime
    uncovered = 1.0
    for _, _, period, classes, _ in hitters:
        uncovered *= 1 - len(classes) / period
    print(f"\nSum of densities: {total_density:.3f}")
    print(f"Rough fraction of x covered: {1 - uncovered:.1%}\n")

    # exact check: pick a modulus M, use every prime whose period divides M,
    # and count how many of the M residues of x they cover between them
    print("Exact coverage using primes whose period divides M:")
    for modulus in [12, 24, 36, 60, 120, 180, 360, args.max_modulus]:
        # a set only keeps one copy of each value, so overlapping classes aren't counted twice
        covered = set()
        for _, _, period, classes, _ in hitters:
            # a prime only fits this modulus if its pattern repeats neatly inside it
            if classes and modulus % period == 0:
                for c in classes:
                    # x ≡ c (mod period) means the residues c, c + period, c + 2*period, ... below M
                    covered.update(range(c, modulus, period))
        print(f"  M = {modulus:>4}: {len(covered):>4} / {modulus} residues covered")

    # proven_bound counts the share of x that are certainly composite; returns the fraction,
    # the primes it used, and the x from which the bound holds
    fraction, used, valid_from = proven_bound(hitters, args.proof_modulus)

    print(f"\nProven lower bound with M = {args.proof_modulus:,}:")
    print(f"  {len(used)} primes have a period dividing M")
    print(f"  at least {fraction:.2%} of terms are composite, for every x >= {valid_from}\n")
    print("Primes used (the certificate for the proof):")
    for q, start, period, classes in used:
        rule = ", ".join(f"x ≡ {c} (mod {period})" for c in classes)
        print(f"  {q}: {rule}  (pattern holds from x = {start})")


# prove a lower bound on the share of composite terms using only primes whose period divides M
# returns (fraction covered, list of primes used, smallest x the bound is guaranteed from)
def proven_bound(hitters, modulus):
    # MIN_X = 4 because a(4) is already far bigger than any prime we test,
    # so from there on "p divides a(x)" really does mean a(x) is composite
    MIN_X = 4

    # one byte per residue of x mod M: 1 means some prime is known to divide that term
    covered = bytearray(modulus)
    used = []
    for q, start, period, classes, _ in hitters:
        if classes and modulus % period == 0:
            used.append((q, start, period, classes))
            for c in classes:
                # slice assignment marks residues c, c + period, c + 2*period, ... in one go;
                # len(range(...)) is how many residues that is
                covered[c::period] = b"\x01" * len(range(c, modulus, period))

    # each prime's pattern only kicks in from its own start, so the bound holds from the latest one
    valid_from = max([MIN_X] + [start for _, start, _, _ in used])
    # .count(1) counts how many residues are marked
    fraction = covered.count(1) / modulus
    return fraction, used, valid_from


# split n into its prime factors by trial division; returns a dict like {2: 3, 5: 1} for 40
def factorise(n):
    factors = {}
    d = 2
    # only need to try divisors up to the square root of n; whatever is left over is prime
    while d * d <= n:
        while n % d == 0:
            # .get(d, 0) gives the current count for d, or 0 if d isn't in the dict yet
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


# find the order of 2 mod n: the smallest k > 0 with 2^k ≡ 1 (mod n), for odd n; returns k
def order_of_two(n):
    if n == 1:
        return 1

    # Carmichael's lambda(n) is a number where a^lambda ≡ 1 (mod n) for every a coprime to n,
    # so the order of 2 must divide it; build it from n's prime factors
    lam = 1
    # .items() gives each prime factor together with its power
    for prime, power in factorise(n).items():
        lam = lcm(lam, (prime - 1) * prime ** (power - 1))

    # start from lambda and divide out each prime factor while 2 raised to the smaller
    # power still gives 1; what's left is the smallest power that works
    order = lam
    for prime in factorise(lam):
        # pow(2, k, n) works out 2^k mod n quickly without building 2^k
        while order % prime == 0 and pow(2, order // prime, n) == 1:
            order //= prime
    return order


# work out exactly which x make prime q divide a(x)
# returns (start, period, classes, early_hits): for every x >= start, q divides a(x) exactly
# when x mod period is in classes; early_hits lists any x below start where q divides a(x)
def find_classes(q):
    # Fermat's little theorem means 2^(2^x) mod q only depends on 2^x mod ord_q,
    # where ord_q is the order of 2 mod q
    ord_q = order_of_two(q)

    # split ord_q into 2^start * odd_part; once x >= start, 2^x mod ord_q repeats
    # with a period equal to the order of 2 mod odd_part
    start, odd_part = 0, ord_q
    while odd_part % 2 == 0:
        odd_part //= 2
        start += 1
    period = order_of_two(odd_part)

    # dividing by 2 mod q means multiplying by the inverse of 2; pow(2, -1, q) gives that inverse
    inv2 = pow(2, -1, q)

    # a small helper defined inside find_classes so it can use q, ord_q and inv2 directly;
    # returns a(x) mod q without ever building the huge number a(x)
    def a_mod_q(x):
        # F = 2^(2^x) + 1, worked out mod q by reducing the exponent mod ord_q first
        F = (pow(2, pow(2, x, ord_q), q) + 1) % q
        return (3 * F * F - 4 * F + 3) * inv2 % q

    # check one full period of x (from start onwards) and record which residues give 0;
    # the {...} is a set comprehension, which builds a set of x % period for every x that hits
    classes = sorted({x % period for x in range(start, start + period) if a_mod_q(x) == 0})
    # x values before start don't follow the repeating pattern, so check them one by one
    early_hits = [x for x in range(start) if a_mod_q(x) == 0]
    return start, period, classes, early_hits


if __name__ == "__main__":
    main()
