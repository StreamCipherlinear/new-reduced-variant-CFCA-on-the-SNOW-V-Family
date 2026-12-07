# Correlation computation and the four validations on the wider-spread variant

This directory contains what the response to Reviewer C needs about the modified reduced variant: how
its classical and conditional correlations are computed, and the outcome of repeating on it the four
validations of Section 5.2.

## 1. The variant

It is the reduced SNOW 5G of Section 5.1 with a different 4-bit S-box and the mask constants of the
search program re-searched.

* S-box, all 16 entries replaced:
  `0x1,0x6,0xB,0xD,0x8,0xC,0x0,0x2,0x3,0x7,0x5,0x4,0x9,0xA,0xE,0xF`
* MixColumn coefficient: 4 (unchanged)
* mask constants of `cor_traverse_xi`: `ALPHA = 0x04`, `L = 0x04`, `M = 0x08`
  (published build: `ALPHA = 0x0C`, `L = 0x08`)

The S-box was chosen on the mask spectrum, before any attack was run, by the ratio of the conditional
to the classical correlation reported by the search program. Both correlations are then obtained from
the same program, so the comparison is not tuned afterwards.

## 2. The two correlations

**Classical.** `cor_traverse_xi` enumerates the mask space of the approximation and prints the
correlation of the linear approximation, `c(N)`:

```
c(N) = -0.012531281
log2(|c(N)|) = -6.318322
```

**Conditional.** The adaptive table of the variant is computed inside `Q3` and `Q4`; all 16 entries of
the table have the same magnitude, and the program prints their mean square:

```
aver_rho_sq = 0.000782285        hence  rms |cor| = 0.027969360 = 2^-5.160009
```

**Gain.** `2^-6.318` to `2^-5.160`, i.e. **1.16 bit** instead of the 0.12 bit of the published
variant (`2^-6.211` to `2^-6.0924`).

Supporting component checks, whose outputs are in `results\`:

* `cn1cn2` — searches the component masks: `m = 0x08`, then `(alpha, l) = (0x4, 0x6)`, with
  `|cor(N1)| = 0.250000` and `|cor(N2)| = 0.187500`;
* `cn3` — the third component: `c = +0.333008`, masks `beta = 0x08`, `gamma = 0x41`, `xi = 0x69`,
  `h = 0x41`, `n = 0x61`;
* `cor_con` — the per-value adaptive table of that component and its rms over the 16 values
  (`0.312500`, `log2 = -1.678072`). This is a component-level check with 4-bit arithmetic, not the
  final correlation of the variant; the final value is the `aver_rho_sq` above.

## 3. The four validations of Section 5.2, on this variant

| check | published variant | this variant |
|---|---|---|
| independence of the two sub-noises, classical case | largest KL divergence 1.39e-3 | **7.07e-4** (at `xi = 0x41`) |
| the same, conditional case | average KL divergence 1.29e-4 | **0** for all 15 values of `xi` |
| Proposition 1 (WHT relation) | holds | **holds** (`True`), for every `xi` |
| conditional correlation estimated from parity-check equations | 99 % to 100 % of sequences within three standard deviations | **195/200** and **192/200** within two, **199/200** and **200/200** within three |
| recovery of the initial state | correct state ranks first | **100/100** rank 1 at `M = 104098` |

Remarks.

* A conditional KL divergence of exactly 0 is not a failed check. It says that the joint law of the
  two sub-noises factorises exactly on this variant, so the piling-up step is exact there; the
  published variant gives an average of 1.29e-4.
* The empirical correlations in the two modes are `0.028006110` and `0.000774668` against the
  theoretical `0.027969360` and `0.000782285`, i.e. +0.13 % and -0.97 %.
* The published variant's same runs give 188/200 and 190/200 within two standard deviations and
  100/100 rank 1 at `M = 379173`.
* Rebuilding the programs does not reproduce the counts bit for bit: `Q3` runs under OpenMP, so with
  200 repetitions the pass counts move by a few runs (a rebuild from this source gave 192/200 instead
  of 195/200 in the direct mode, and 192/200 and 200/200 in the collision mode). The conclusions are
  unchanged; the logs stored here are from the build used for the paper.

## 4. Reproducing

```
code\build.bat                                    :: builds the nine programs into code\bin\
code\bin\vG2_cor_traverse_xi.exe                  :: classical correlation
code\bin\vG2_cn1cn2.exe
code\bin\vG2_cn3.exe
code\bin\vG2_cor_con.exe
code\bin\vG2_Q1_classical.exe                     :: KL divergence, classical case
code\bin\vG2_Q1_conditional.exe                   :: KL divergence, conditional case
code\bin\vG2_Q2.exe                               :: Proposition 1
code\bin\vG2_Q3.exe --symbols 20000 --repetitions 200 --seed 1
code\bin\vG2_Q4.exe --mode direct --repetitions 100 --seed 1
```

The outputs stored under `results\` were produced by exactly these commands. `VARIANT_VERBATIM.txt` is a
full transcript of one run of all nine programs.

## 5. Files

```
code\                             the nine programs of the variant
code\build.bat                    builds all nine into code\bin\
results\vG2_cor_traverse_xi.txt   classical correlation, 2^-6.318
results\vG2_cn1cn2.txt            component-mask search
results\vG2_cn3.txt               third component
results\vG2_cor_con.txt           per-value table of a component and its rms
results\vG2_Q1_classical.txt      KL divergence, classical case
results\vG2_Q1_conditional.txt    KL divergence, conditional case
results\vG2_Q2.txt                Proposition 1
results\vG2_Q3_rep200.txt         correlation check, both modes, 200 repetitions
results\vG2_Q4_rep100.txt         state recovery, 100 repetitions (prints aver_rho_sq)
results\ref_Q3_rep200.txt         the same checks on the published variant
results\ref_Q4_rep100.txt
results\VARIANT_VERBATIM.txt      full transcript of one run of all nine programs
```
