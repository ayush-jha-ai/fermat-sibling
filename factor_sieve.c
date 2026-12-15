/*
 * Fast search for prime factors of a(x) = (3F^2 - 4F + 3) / 2, where F = 2^(2^x) + 1.
 *
 * With y = 2^(2^x), a(x) = (3y^2 + 2y + 2) / 2, so a prime p divides a(x) exactly when
 * 3y^2 + 2y + 2 = 0 (mod p). Going from x to x + 1 just squares y, so one pass of
 * squarings mod p tests every x from 0 to XMAX. The huge terms are never built.
 * Only primes that are 1, 3, 7 or 9 mod 20 can divide a term, so the rest are skipped.
 *
 * Build:  gcc -O3 -march=native -o factor_sieve factor_sieve.c -lm
 * Usage:  ./factor_sieve LOW HIGH XMAX        prints "x p" for every factor found
 *         ./factor_sieve 0 100000000 60       primes below 10^8, x = 0..60 (about 2 seconds)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

/* u64 holds numbers up to about 1.8 * 10^19; u128 is used so products mod p never overflow */
typedef unsigned __int128 u128;
typedef uint64_t u64;

int main(int argc, char **argv) {
    if (argc < 4) { printf("usage: %s LOW HIGH XMAX\n", argv[0]); return 1; }
    u64 low = strtoull(argv[1], 0, 10), high = strtoull(argv[2], 0, 10);
    int xmax = atoi(argv[3]);

    /* step 1: list the small primes up to sqrt(HIGH); they are used to sieve each block */
    u64 root = (u64)sqrt((double)high) + 2;
    char *is_composite = calloc(root + 1, 1);
    u64 *small_primes = malloc(sizeof(u64) * (root / 2 + 10));
    size_t count = 0;
    for (u64 i = 2; i <= root; i++) {
        if (!is_composite[i]) {
            small_primes[count++] = i;
            for (u64 j = i * i; j <= root; j += i) is_composite[j] = 1;
        }
    }

    /* step 2: work through [LOW, HIGH) one block at a time so memory stays small */
    const u64 BLOCK = 1 << 22;
    char *block = malloc(BLOCK);
    for (u64 base = low; base < high; base += BLOCK) {
        u64 top = base + BLOCK;
        if (top > high) top = high;
        memset(block, 0, BLOCK);

        /* cross out every multiple of each small prime inside this block */
        for (size_t k = 0; k < count; k++) {
            u64 p = small_primes[k];
            if (p * p >= top) break;
            u64 first = (base + p - 1) / p * p;
            if (first < p * p) first = p * p;
            for (u64 j = first; j < top; j += p) block[j - base] = 1;
        }

        /* whatever is left in the block is prime */
        for (u64 p = base; p < top; p++) {
            if (block[p - base] || p < 7) continue;
            int r = p % 20;
            if (r != 1 && r != 3 && r != 7 && r != 9) continue;

            /* y starts as 2^(2^0) = 2 and is squared once per step, so it is 2^(2^x) mod p */
            u64 y = 2 % p;
            for (int x = 0; x <= xmax; x++) {
                u64 value = ((u128)3 * y % p * y + 2 * (u128)y + 2) % p;
                if (value == 0) printf("%d %llu\n", x, (unsigned long long)p);
                y = (u128)y * y % p;
            }
        }
    }
    return 0;
}
