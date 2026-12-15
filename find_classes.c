/*
 * Generates classes_below_1e9.txt, the list of claims that density_bound.py checks.
 *
 * For a(x) = (3F^2 - 4F + 3) / 2 with F = 2^(2^x) + 1, the values 2^(2^x) mod p eventually
 * repeat with some period L. This program finds every prime p below LIMIT whose period
 * divides MBIG (and is at most LCAP), and prints the residue classes c where p divides
 * a(x) for every x >= 64 with x = c (mod L).
 *
 * Build:  gcc -O3 -march=native -o find_classes find_classes.c
 * Usage:  ./find_classes LIMIT MBIG LCAP
 *         ./find_classes 1000000000 13967553600 1000000     (about 9 minutes, 1 GB of memory)
 * Output: one line "p L c" per class.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;

/* base^exponent mod n by repeated squaring */
static u64 power_mod(u64 base, u64 exponent, u64 n) {
    u64 result = 1 % n;
    base %= n;
    while (exponent) {
        if (exponent & 1) result = (u128)result * base % n;
        base = (u128)base * base % n;
        exponent >>= 1;
    }
    return result;
}

/* 2^(2^x) mod p; by Fermat's little theorem the exponent 2^x only matters mod p - 1 */
static u64 y_mod_p(u64 x, u64 p) {
    return power_mod(2, power_mod(2, x, p - 1), p);
}

int main(int argc, char **argv) {
    if (argc < 4) { printf("usage: %s LIMIT MBIG LCAP\n", argv[0]); return 1; }
    u64 limit = strtoull(argv[1], 0, 10), mbig = strtoull(argv[2], 0, 10), lcap = strtoull(argv[3], 0, 10);

    /* the prime factors MBIG is allowed to have; MBIG = 2^6 * 3^3 * 5^2 * 7 * 11 * 13 * 17 * 19 */
    u64 factors[] = {2, 3, 5, 7, 11, 13, 17, 19};
    /* every claim is made for x >= 64, which is past the point where the pattern starts repeating */
    const u64 START_X = 64;

    /* simple sieve: is_composite[n] is 1 when n is not prime */
    char *is_composite = calloc(limit + 1, 1);
    for (u64 i = 2; i * i <= limit; i++)
        if (!is_composite[i])
            for (u64 j = i * i; j <= limit; j += i) is_composite[j] = 1;

    for (u64 p = 7; p < limit; p++) {
        if (is_composite[p]) continue;
        int r = p % 20;
        if (r != 1 && r != 3 && r != 7 && r != 9) continue;

        /* the period divides MBIG exactly when the value MBIG steps later is the same */
        u64 y0 = y_mod_p(START_X, p);
        if (y_mod_p(START_X + mbig, p) != y0) continue;

        /* shrink MBIG down to the true period by dividing out factors while it still repeats */
        u64 period = mbig;
        for (int k = 0; k < 8; k++) {
            u64 q = factors[k];
            while (period % q == 0 && y_mod_p(START_X + period / q, p) == y0) period /= q;
        }
        if (period > lcap) continue;

        /* walk through one full period and print every x where p divides a(x) */
        u64 y = y0;
        for (u64 i = 0; i < period; i++) {
            if (((u128)3 * y % p * y + 2 * (u128)y + 2) % p == 0)
                printf("%llu %llu %llu\n", (unsigned long long)p, (unsigned long long)period,
                       (unsigned long long)((START_X + i) % period));
            y = (u128)y * y % p;
        }
    }
    return 0;
}
