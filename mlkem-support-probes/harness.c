/* SPDX-License-Identifier: MIT
 * Copyright (c) 2026 Edgar Uribe
 * Offline wrapper and independent reduction controls only.
 * The included upstream extracts retain their Apache-2.0 terms.
 */
#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
_Static_assert(UINT16_MAX == 65535u, "uint16_t must be exactly 16 bits");
_Static_assert(UINT32_MAX == 4294967295u, "uint32_t must be exactly 32 bits");
_Static_assert(UINT_MAX == UINT32_MAX && INT_MAX == 2147483647,
               "this fixture requires 32-bit int and unsigned int promotions");
_Static_assert(INT_MIN == -2147483647 - 1, "two's complement required here");
_Static_assert(SIZE_MAX >= UINT32_MAX, "size_t must be at least 32 bits");
/* __owur is an OpenSSL unused-result warning annotation, omitted here.
 * This is a standalone extraction, not the full linked OpenSSL module.
 */
#ifndef __owur
#define __owur
#endif
#include "upstream/ml_kem_constants.inc"
#include "upstream/ml_kem_scalar_mult.inc"
_Static_assert(DEGREE == 256, "expected FIPS 203 degree");
_Static_assert(ML_KEM_PRIME == 3329, "expected FIPS 203 prime");
_Static_assert(sizeof(kModRoots) / sizeof(kModRoots[0]) == 128,
               "expected 128 quadratic roots");
/* Copy into three distinct scalar objects; no aliasing with inputs. */
int fixture_mul(uint16_t *out, const uint16_t *lhs, const uint16_t *rhs) {
    scalar a, b, c;
    unsigned int i;
    for (i = 0; i < DEGREE; ++i) {
        if (lhs[i] >= ML_KEM_PRIME || rhs[i] >= ML_KEM_PRIME)
            return 0;
    }
    memcpy(a.c, lhs, sizeof(a.c));
    memcpy(b.c, rhs, sizeof(b.c));
    scalar_mult(&c, &a, &b);
    memcpy(out, c.c, sizeof(c.c));
    return 1;
}
uint16_t fixture_root(unsigned int i) {
    return i < sizeof(kModRoots)/sizeof(kModRoots[0]) ? kModRoots[i] : 0;
}
/* Exhaustive helper control over exactly the argument domain in the proof.
 * Return UINT32_MAX if every canonical result equals independent C modulus.
 */
uint32_t fixture_check_reduce_once(void) {
    uint32_t x;
    for (x = 0; x < 2u * ML_KEM_PRIME; ++x)
        if (reduce_once((uint16_t)x) != x % ML_KEM_PRIME)
            return x;
    return UINT32_MAX;
}
uint32_t fixture_check_reduce(void) {
    uint32_t x;
    const uint32_t upper = 2u * (ML_KEM_PRIME - 1u) * (ML_KEM_PRIME - 1u);
    for (x = 0; x <= upper; ++x)
        if (reduce(x) != x % ML_KEM_PRIME)
            return x;
    return UINT32_MAX;
}
