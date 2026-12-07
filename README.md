# A modified reduced variant with a larger conditional gain

This repository accompanies *Conditional Fast Correlation Attacks with Applications to the SNOW-V
Family*, Eurocrypt 2027, submission 367.

## What this repository contains

The response to Reviewer C needs two things from a reduced variant of SNOW 5G. The first is a larger
gap between the classical and the conditional correlation than the reduced variant of Section 5.1
offers. The second is the four validations of Section 5.2, repeated on that variant. This repository
holds the code that produces both, together with the output of every program that was run.

The variant changes one ingredient of the reduced variant in Section 5.1. All sixteen entries of the
4-bit S-box are replaced, and the mask constants of the search are re-searched. `RESULTS.md` gives the
exact values, the two correlations, and the reasoning behind the choice.

## Headline numbers

| quantity | published variant | this variant |
|---|---|---|
| classical correlation | 2^-6.211 | 2^-6.318 |
| conditional correlation | 2^-6.0924 | 2^-5.160 |
| gain | 0.12 bit | 1.16 bit |

All four validations of Section 5.2 were repeated on this variant.

| validation | result |
|---|---|
| independence of the two sub-noises | largest divergence 7.07e-4 in the classical case and exactly 0 in the conditional case |
| Proposition 1, the Walsh-Hadamard relation | holds for every xi and every linear mask |
| correlation of the parity-check equations, 200 runs | 195/200 and 192/200 fall within two sigma |
| recovery of the initial state at M = 104098 | 100 of 100 runs rank the correct state first |

## Layout

```
README.md     this file
RESULTS.md    the construction, both correlations, and the validation numbers
code/         the nine programs and the build script
results/      the output of every program, as stored when the numbers above were produced
```

## How to run

```
cd code
build.bat
bin/vG2_cor_traverse_xi.exe
bin/vG2_Q3_Verify_conditional_correlation_two_mode.exe --symbols 20000 --repetitions 200 --seed 1
bin/vG2_Q4_Recover_initial_state.exe --mode direct --repetitions 100 --seed 1
```

The first program prints the classical correlation. The other two print `aver_rho_sq`, whose square
root is the conditional correlation of the adaptive table. `RESULTS.md` lists the remaining programs
and the exact commands whose output is stored under `results/`.

Every source file opens with a header that states what the program computes and where its output is
stored. The computational steps carry comments as well, so a block of code can be matched to the
definition it implements without reading the whole file.

## The nine programs

| program | what it computes |
|---|---|
| `cn1cn2.cpp` | masks of the first two sub-approximations |
| `cn3.cpp` | masks of the third sub-approximation |
| `cor_traverse_xi.cpp` | the classical correlation, summed over xi |
| `cor_con.cpp` | per-value adaptive table of one component, and its rms |
| `Q1_KL_n2n3_classical.cpp` | divergence of the joint law from the product, classical case |
| `Q1_KL_n2n3_conditional.cpp` | the same in the conditional case, for every xi |
| `Q2_Verify_proposition1.cpp` | the Walsh-Hadamard relation of Proposition 1 |
| `Q3_Verify_conditional_correlation_two_mode.cpp` | empirical against theoretical correlation, both modes |
| `Q4_Recover_initial_state.cpp` | the attack end to end, and the rank of the correct state |

Each file is a self-contained program with no shared header, so any one of them can be compiled and run
on its own.

## Notes

* The S-box was chosen on the mask spectrum before any attack was run. Both correlations then come from
  the same search program, so neither side is favoured after the fact.
* A conditional divergence of exactly 0 means that the joint law of the two sub-noises factorises
  exactly on this variant. It is an exact result, not a failed check.
* All runs use the direct mode, so no two parity-check equations share an equation.
* No binary is shipped. Rebuilding reproduces the aggregate result but not the counts bit for bit,
  because `Q3` runs under OpenMP and its pass counts move by a few runs. The output stored here comes
  from the build that produced the numbers above.
