# fermat-sibling

Small scripts for studying the sequence

```
a(x) = (3F² − 4F + 3) / 2,   where F = 2^(2^x) + 1 is the x-th Fermat number.
```

## Requirements

- Python 3.8+
- [gmpy2](https://pypi.org/project/gmpy2/)

```sh
pip install gmpy2
```

## Scripts

### `check_terms.py`

Builds a(x) directly for x = 1..20 and prints its digit count and a probable-prime test result.

```sh
python check_terms.py
```

### `find_factors.py`

Searches for small prime factors of a(x) without ever building the huge terms: for each candidate prime p it computes F mod p and checks whether a(x) ≡ 0 (mod p). Only primes that are 1, 3, 7 or 9 mod 20 are tested.

```sh
python find_factors.py                                      # x = 4..17, primes below 10 million
python find_factors.py --xmin 13 --xmax 13 --limit 1000000000
```

| Option   | Default    | Meaning                     |
|----------|------------|-----------------------------|
| `--xmin` | 4          | smallest x to test          |
| `--xmax` | 17         | largest x to test           |
| `--limit`| 10,000,000 | search primes below this    |

Factors are printed as they are found, followed by a summary per x.

### `covering_check.py`

Tests whether a covering set could exist, i.e. a finite set of primes that divides every term. For each prime p, a(x) mod p repeats in x, so the script finds which residue classes of x each prime knocks out and how much of x they cover together.

```sh
python covering_check.py                    # primes below 200,000
python covering_check.py --limit 1000000
```

Below 200,000 each prime only kills about one residue class with a long period (47 divides a(x) only when x ≡ 6 mod 11), and together they cover roughly 61% of x, so a covering set looks very unlikely.

It also prints a proven lower bound. Using the 51 primes whose period divides M = 720,720, at least 41.03% of terms are composite for every x ≥ 6. The script lists each prime with its residue classes, so the bound can be checked independently. Change M with `--proof-modulus`.

### `pepin_test.py`

An exact primality test for the sequence, the same idea as Pépin's test for Fermat numbers. With t = 2^(2^x − 1), a(x) = 6t² + 2t + 1, and for x ≥ 1:

```
a(x) is prime  if and only if  3^((a(x) − 1) / 2) ≡ −1 (mod a(x))
```

```sh
python pepin_test.py --check                 # x = 1..14, compared with an ordinary primality test
python pepin_test.py --xmin 18 --xmax 18     # about 26 minutes, 157,827 digits
```

Results so far: a(1), a(2), a(3) are prime and a(4) to a(18) are composite.

### `density_bound.py` and `classes_below_1e9.txt`

Proves that more than half of all terms are composite. Each line of `classes_below_1e9.txt` is a claim "p divides a(x) for every x ≥ 64 with x ≡ c (mod L)". The script checks every claim from scratch, then counts the fraction of x covered.

```sh
python density_bound.py                      # M = 367,567,200, about 400 MB of memory
python density_bound.py --modulus 720720     # smaller and faster
```

With M = 367,567,200 it uses 567 primes below 10^9 and proves at least 50.82% of terms are composite.

`find_classes.c` is the program that generated the claims file.

### `factor_sieve.c` and `factors_below_1e11.txt`

A fast C search for prime factors of a(x), testing every x from 0 to XMAX in one pass per prime.

```sh
gcc -O3 -march=native -o factor_sieve factor_sieve.c -lm
./factor_sieve 0 100000000 60                # primes below 10^8, x = 0..60
```

`factors_below_1e11.txt` lists every prime factor below 10^11 for x = 4 to 60. 43 of those 57 terms have one. a(13) and a(18) have none but are composite by `pepin_test.py`. Still open: x = 20, 25, 31, 34, 38, 42, 43, 45, 48, 52, 54, 55.
