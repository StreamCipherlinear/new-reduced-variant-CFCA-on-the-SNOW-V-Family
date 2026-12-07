/* =====================================================================
 * cn1cn2.cpp
 *
 * Searches the masks of the first two sub-approximations: the mask m for N1, and the pair (alpha, l) for N2.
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

// ========== Dot product  ==========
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

// Compute the linear correlation (bias) of N1
// Formula: N1 = beta*x ^ m*S8(x) ^ gamma*x
double compute_N1_correlation(uint8_t beta, uint8_t m, uint8_t gamma) {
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

int main() {
    // ========== Search for the optimal m that maximizes |cor(N1)|, with beta=0x8, gamma=0x41 ==========
    uint8_t fixed_beta = 0x8;
    uint8_t fixed_gamma = 0x41;   
    uint8_t best_m = 0;
    double best_abs_cor_N1 = 0.0;
    double best_cor_N1 = 0.0;          

    printf("===== Searching best m for N1 (beta=0x%X, gamma=0x%X) =====\n",
           fixed_beta, fixed_gamma);
    for (int m = 0; m < 16; m++) {
        double cor = compute_N1_correlation(fixed_beta, (uint8_t)m, fixed_gamma);
        double abs_cor = fabs(cor);
        if (abs_cor > best_abs_cor_N1) {
            best_abs_cor_N1 = abs_cor;
            best_cor_N1 = cor;         
            best_m = m;
        }
    }
    
    printf("Optimal m = 0x%02X, |cor(N1)| = %.6f, cor(N1) = %+.6f\n\n",
           best_m, best_abs_cor_N1, best_cor_N1);

    // ========== Search for the optimal (alpha, l) for N2 ==========
    uint8_t h  = 0x41;   
    uint8_t xi = 0x69;   

    int best_alpha = 0, best_l = 0;
    double best_abs_cor = 0.0;
    double best_cor = 0.0;            // save the actual total correlation

    printf("Search for best (alpha, l) maximizing |cor(N2)|\n");
    printf("Fixed masks: h=0x%02X, xi=0x%02X\n\n", h, xi);

    for (int alpha = 0; alpha < 16; alpha++) {
        // ---------- Part 1: depends only on invR3 ----------
        int s1 = 0;
        for (int x = 0; x < 16; x++) {
            if ((dot(alpha, x) ^ dot(h, S8_transform(x))) == 0)
                s1++;
            else
                s1--;
        }
        double cor1 = s1 / 16.0;

        // ---------- Part 2: depends on invR2 and T1_prev ----------
        for (int l = 0; l < 16; l++) {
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
            double cor_total = cor1 * cor2;
            double abs_cor = fabs(cor_total);

            if (abs_cor > best_abs_cor) {
                best_abs_cor = abs_cor;
                best_cor = cor_total;       
                best_alpha = alpha;
                best_l = l;
            }
        }
    }

    printf("Optimal combination found:\n");
    printf("  alpha = 0x%X, l = 0x%X\n", best_alpha, best_l);
    printf("  |cor(N2)| = %.6f, cor(N2) = %+.6f\n", best_abs_cor, best_cor);

    return 0;
}