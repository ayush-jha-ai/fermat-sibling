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
