"""
Primality test for a(x) = (3F^2 - 4F + 3) / 2, where F = 2^(2^x) + 1.

Writing t = 2^(2^x - 1), the term is a(x) = 6t^2 + 2t + 1, and for x >= 1:

    a(x) is prime  if and only if  3^((a(x) - 1) / 2) = -1  (mod a(x))

This is the same idea as Pepin's test for Fermat numbers. If the result is not -1,
a(x) is definitely composite (that direction only needs Euler's criterion).

Usage:
    python pepin_test.py                 # x = 1..14, a few seconds
    python pepin_test.py --xmin 18 --xmax 18     # about 26 minutes, 157,827 digits
"""
import argparse
import time

# gmpy2 is a fast library for huge whole numbers; mpz is its big-integer type
import gmpy2
from gmpy2 import mpz


def main():
    # read which x values to test from the command line
    ap = argparse.ArgumentParser()
    ap.add_argument("--xmin", type=int, default=1)
    ap.add_argument("--xmax", type=int, default=14)
    ap.add_argument("--check", action="store_true", help="also run an ordinary primality test to compare")
    args = ap.parse_args()

    for x in range(args.xmin, args.xmax + 1):
        # build_term makes the actual number a(x); it doubles in length every time x goes up by 1
        a = build_term(x)
        start = time.time()
        # pepin_says_prime runs the test; returns True for prime, False for composite
        is_prime = pepin_says_prime(a)
        seconds = time.time() - start

        verdict = "PRIME" if is_prime else "composite"
        line = f"x={x}: {a.num_digits(10):>7} digits  {verdict}  ({seconds:.1f}s)"

        if args.check:
            # gmpy2.is_prime is a standard probable-prime test, used here only as a cross-check
            agrees = bool(gmpy2.is_prime(a, 25)) == is_prime
            line += "  matches ordinary test" if agrees else "  DOES NOT MATCH ordinary test"
        print(line, flush=True)


# build a(x) = 6t^2 + 2t + 1 with t = 2^(2^x - 1); returns it as a gmpy2 big integer
def build_term(x):
    t = mpz(2) ** (2 ** x - 1)
    return 6 * t * t + 2 * t + 1


# run the Pepin-style test on a; returns True if a is prime, False if it is composite
def pepin_says_prime(a):
    # pow(base, exponent, modulus) works out base^exponent mod modulus without building the huge power
    residue = pow(mpz(3), (a - 1) // 2, a)
    # -1 mod a is the same as a - 1
    return residue == a - 1


if __name__ == "__main__":
    main()
