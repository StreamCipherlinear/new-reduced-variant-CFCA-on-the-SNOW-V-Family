/* =====================================================================
 * cor_traverse_xi.cpp
 *
 * Computes c(N), the classical correlation of the approximation: the product cor(N2)*cor(N3) summed over every value of the intermediate mask xi, times cor(N1).
 *
 * Object: the reduced SNOW 5G of Section 5.1 with the S-box replaced and the
 * mask constants re-searched. The construction and the expected numbers are
 * in ../RESULTS.md; the output of every program is in ../results/.
 *
 * Paper: Conditional Fast Correlation Attacks with Applications to the
 * SNOW-V Family, Eurocrypt 2027 submission 367. Section numbers refer to
 * the submitted version.
 *
 * Build: build.bat in this directory (MSVC, C++17). The two Q1 programs need
 * /openmp:llvm.
 * ===================================================================== */

/* ==== dsh-MSVC portable parity shim (e12 build; MSVC has no __builtin_parity) ==== */
#ifndef DSH_PORTABLE_PARITY
#define DSH_PORTABLE_PARITY 1
static inline int dsh_parity8(unsigned int x) {
    x ^= x >> 4; x &= 0xFu;
    return (int)((0x6996u >> x) & 1u);
}
static inline int dsh_parity64(unsigned long long v) {
    v ^= v >> 32; v ^= v >> 16; v ^= v >> 8; v ^= v >> 4;
    return (int)((0x6996ull >> (v & 0xFull)) & 1ull);
}
#endif
#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>
#include <stdbool.h>

/* ========== From cn1cn2.cpp ========== */

static inline int dot(uint8_t a, uint8_t b) {
    return dsh_parity8((unsigned int)(a & b));
}

static uint8_t gf4_mul(uint8_t a, uint8_t b) {
    uint8_t p = 0;
    while (b) {
        if (b & 1) p ^= a;
        a <<= 1;
        if (a & 0x10) a ^= 0x13;
        b >>= 1;
    }
    return p & 0xF;
}

static const uint8_t SBOX[16] = {
        0x1, 0x6, 0xB, 0xD,
        0x8, 0xC, 0x0, 0x2,
        0x3, 0x7, 0x5, 0x4,
        0x9, 0xA, 0xE, 0xF
};

static inline uint8_t sr(uint8_t x) { return SBOX[x & 0xF]; }

static uint8_t S8_transform(uint8_t x) {
    uint8_t x0 = x & 0xF, x1 = (x >> 4) & 0xF;
    uint8_t y0 = sr(x0), y1 = sr(x1);
    uint8_t z0 = y0 ^ gf4_mul(4, y1);
    uint8_t z1 = gf4_mul(4, y0) ^ y1;
    return (z0 & 0xF) | ((z1 & 0xF) << 4);
}

/* N1 is the first sub-approximation, a 4-bit modular addition.
 * beta masks the sum, m the added word and gamma the S-box output.
 * Its correlation is the mean sign over all 256 input pairs. */
static double compute_N1_correlation(uint8_t beta, uint8_t m, uint8_t gamma) {
    int cnt = 0;
    for (int x = 0; x < 16; x++) {
        for (int y = 0; y < 16; y++) {
            int z = (x + y) & 0xf;
            if ((dot(beta, z) ^ dot(m, x) ^ dot(gamma, S8_transform(y))) == 0)
                cnt++;
            else
                cnt--;
        }
    }
    return cnt / 256.0;
}

/* N2 is the S-box term times the addition term. The two are independent given
 * x, so the correlation is the product of the two 4-bit correlations. */
static double compute_N2_correlation(uint8_t alpha, uint8_t h, uint8_t xi, uint8_t l) {
    int s1 = 0;
    for (int x = 0; x < 16; x++) {
        if ((dot(alpha, x) ^ dot(h, S8_transform(x))) == 0)
            s1++;
        else
            s1--;
    }
    double cor1 = s1 / 16.0;

    int s2 = 0;
    for (int x = 0; x < 16; x++) {
        uint8_t R2 = S8_transform(x);
        for (int y = 0; y < 16; y++) {
            uint8_t z = (x + y) & 0xF;
            if ((dot(alpha, z) ^ dot(xi, R2) ^ dot(l, y)) == 0)
                s2++;
            else
                s2--;
        }
    }
    double cor2 = s2 / 256.0;
    return cor1 * cor2;
}

/* ========== From cn3.cpp ========== */

/* Correlation of one 8-bit modular addition, computed with the carry automaton.
 * The three arguments are the masks on the two operands and on the sum. The walk
 * runs over the eight bit positions, the carry state is kept in e, and every
 * position past the first non-zero one contributes a factor 2^-1 to the result.
 * A mask pattern that cannot be realised by a carry sequence gets correlation 0,
 * which is returned as the sentinel -100.0. */
static double automaton8(int input1, int input2, int output) {
    double k = 0;
    int e = 0;
    int t, flag;
    double sign = 1.0;

    for (t = 0; t < 8; t++) {
        flag = ((output >> (7 - t)) & 0x1) * 4 +
               ((input1 >> (7 - t)) & 0x1) * 2 +
               ((input2 >> (7 - t)) & 0x1);

        if (e == 0) {
            if (flag == 7)      e = 1;
            else if (flag == 0) e = 0;
            else                return -100.0;
        } else {
            if (flag == 0 || flag == 3 || flag == 5 || flag == 6) {
                e = 1; k++;
            } else {
                e = 0; k++;
            }
            if (flag == 3 || flag == 4) sign = -sign;
        }
    }
    return sign * pow(2.0, -k);
}

/* N3 is the second addition, contracted with the middle mask theta. */
static double compute_N3_correlation(uint8_t beta, uint8_t gamma, uint8_t h, uint8_t n, uint8_t xi) {
    double sum = 0.0;
    for (int theta = 0; theta < 256; theta++) {
        double aval = automaton8(theta, n, gamma);
        if (aval == -100.0) continue;
        double bval = automaton8(beta ^ xi, h, theta);
        if (bval == -100.0) continue;
        sum += aval * bval;
    }
    return sum;
}

/* ========== Main ========== */
int main() {
    const uint8_t BETA  = 0x08;
    const uint8_t M     = 0x08;
    const uint8_t GAMMA = 0x41;
    const uint8_t H     = 0x41;
    const uint8_t N     = 0x61;
    const uint8_t ALPHA = 0x04;
    const uint8_t L     = 0x04;

    double cor_N1 = compute_N1_correlation(BETA, M, GAMMA);
    double sum_over_xi = 0.0;

    /* Sum cor(N2)*cor(N3) over the 256 values of the intermediate mask xi, then
     * multiply by cor(N1). The result is c(N), the classical correlation of the
     * whole approximation, printed both as a value and as a base-two logarithm. */
    for (int xi = 0; xi < 256; xi++) {
        double cor_N2 = compute_N2_correlation(ALPHA, H, (uint8_t)xi, L);
        double cor_N3 = compute_N3_correlation(BETA, GAMMA, H, N, (uint8_t)xi);
        sum_over_xi += cor_N2 * cor_N3;
    }

    double cN = cor_N1 * sum_over_xi;
    double abs_cN = fabs(cN);
    double log2_abs = (abs_cN > 0.0) ? log2(abs_cN) : -INFINITY;

    printf("c(N) = %+.9f\n", cN);
    printf("log2(|c(N)|) = %.6f\n", log2_abs);

    return 0;
}