"""
Prove a lower bound on how many terms of a(x) = (3F^2 - 4F + 3) / 2, F = 2^(2^x) + 1, are composite.

Each line of classes_below_1e9.txt is a claim "p divides a(x) for every x >= 64 with
x = c (mod L)". This script first checks every claim from scratch, then counts what
fraction of all x is covered by at least one claim. Every covered x gives a composite term.

Usage:
    python density_bound.py                       # M = 367,567,200, needs about 400 MB of memory
    python density_bound.py --modulus 720720      # smaller and faster
"""
import argparse

# every claim in the file is only made for x from here upwards
START_X = 64


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", default="classes_below_1e9.txt")
    ap.add_argument("--modulus", type=int, default=367_567_200, help="M: only primes whose period divides M are used")
    args = ap.parse_args()

    # read_claims loads the file; returns a list of (p, L, c) tuples
    claims = read_claims(args.file)

    # check every claim independently before trusting any of them
    for p, period, c in claims:
        # claim_is_true re-derives the claim with modular arithmetic; returns True or False
        if not claim_is_true(p, period, c):
            print(f"claim failed: p={p}, L={period}, c={c}")
            return
    print(f"All {len(claims)} claims verified.")

    # one byte per residue of x mod M: 1 means some prime is known to divide that term
    covered = bytearray(args.modulus)
    primes_used = set()
    for p, period, c in claims:
        # a claim only fits if its pattern repeats a whole number of times inside M
        if args.modulus % period == 0:
            primes_used.add(p)
            # slice assignment marks residues c, c + L, c + 2L, ... all at once
            covered[c::period] = b"\x01" * len(range(c, args.modulus, period))

    fraction = covered.count(1) / args.modulus
    print(f"M = {args.modulus:,}: {len(primes_used)} primes used")
    print(f"At least {fraction:.4%} of terms are composite, for every x >= {START_X}.")


# read the claims file, skipping comment lines; returns a list of (p, L, c) tuples
def read_claims(path):
    claims = []
    # "with open" closes the file automatically when the block ends
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            # split the line into its three numbers and turn each into an int
            p, period, c = map(int, line.split())
            claims.append((p, period, c))
    return claims


# work out 2^(2^x) mod p; returns a number from 0 to p - 1
def y_mod_p(x, p):
    # by Fermat's little theorem the exponent 2^x only matters mod p - 1
    return pow(2, pow(2, x, p - 1), p)


# check the claim "p divides a(x) for every x >= START_X with x = c (mod L)"; returns True or False
def claim_is_true(p, period, c):
    # step 1: the values 2^(2^x) mod p must repeat every L steps from START_X onwards.
    # each value is the square of the one before, so if two values L apart are equal,
    # everything after them repeats too
    if y_mod_p(START_X + period, p) != y_mod_p(START_X, p):
        return False

    # step 2: find the first x >= START_X in the class and check p really divides a(x) there
    x = START_X + (c - START_X) % period
    y = y_mod_p(x, p)
    # with y = 2^(2^x), a(x) = (3y^2 + 2y + 2) / 2, so p divides a(x) when this is 0 mod p
    return (3 * y * y + 2 * y + 2) % p == 0


if __name__ == "__main__":
    main()
