# Additional experiment for the author response

Paper: *Conditional Fast Correlation Attacks with Applications to the SNOW-V Family*
(Eurocrypt 2027, submission #367)

This directory holds the code and the measured output of one additional experiment, prepared for the
point raised by Reviewer C:

> On the small variant, the gain from conditioning is very small (2^-6.211 classical vs. 2^-6.0924
> conditional). ... a toy variant with a larger conditional gain ... would make the experimental
> section more convincing.

Two things are documented here, and they are the two claims made in the response:

1. **the conditional gain on a variant built to have a larger one** — classical `2^-6.318`,
   conditional `2^-5.160`, i.e. **1.16 bit** instead of 0.12;
2. **the four validations of Section 5.2 repeated on that variant** — sub-noise independence,
   Proposition 1, the correlation check in both modes, and recovery of the initial state. All of them
   hold there.

`RESULTS.md` gives the construction, both correlations, and the validation numbers; `results\` holds the
verbatim output of every program.

## Layout

```
README.md       this file
RESULTS.md      the construction, both correlations, the four validations
code\           nine sources, build.bat, and the binaries it produces in code\bin\
results\        the output of every program, as stored when the numbers above were produced
```

## Headline numbers

| quantity | published variant | this variant |
|---|---|---|
| classical correlation | 2^-6.211 | **2^-6.318** |
| conditional correlation | 2^-6.0924 | **2^-5.160** |
| gain | 0.12 bit | **1.16 bit** |
| largest KL divergence, classical case | 1.39e-3 | 7.07e-4 |
| largest KL divergence, conditional case | 1.29e-4 | 0 |
| Proposition 1 | holds | holds |
| correlation check, two modes, 200 runs | — | 195/200 and 192/200 within 2 sigma |
| state recovery at `M = 104098` | 100/100 at `M = 379173` | **100/100** |

## How to run

```
code\build.bat                      :: MSVC, builds the nine programs into code\bin\
code\bin\vG2_cor_traverse_xi.exe    :: prints c(N), the classical correlation
code\bin\vG2_Q3.exe --symbols 20000 --repetitions 200 --seed 1
code\bin\vG2_Q4.exe --mode direct --repetitions 100 --seed 1
```

`code\bin\vG2_Q3.exe` and `code\bin\vG2_Q4.exe` print `aver_rho_sq`, whose square root is the conditional
correlation of the adaptive table. `RESULTS.md` lists the remaining programs and the exact commands
whose output is stored under `results\`.

Every source file opens with a header that states what the program computes, which objects of the
variant it uses, and where its output is stored. The computational steps are commented as well, so a
reader can follow the correspondence between a block of code and the definition it implements without
reading the whole file.

## The sources

```
code\cn1cn2.cpp              masks of the first two sub-approximations
code\cn3.cpp                 masks of the third sub-approximation
code\cor_traverse_xi.cpp     c(N), the classical correlation, summed over xi
code\cor_con.cpp             per-value adaptive table of a component and its rms
code\Q1_KL_n2n3_classical.cpp      divergence of the joint law from the product, classical case
code\Q1_KL_n2n3_conditional.cpp    the same in the conditional case, for every xi
code\Q2_Verify_proposition1.cpp    the Walsh-Hadamard relation of Proposition 1
code\Q3_..._two_mode.cpp           empirical against theoretical correlation, both modes
code\Q4_Recover_initial_state.cpp  the attack end to end, rank of the correct state
```

The nine files are self-contained single-translation-unit programs with no shared headers, so each
can be compiled and run on its own.

## Notes

* The S-box was selected on the mask spectrum before any attack was run, and both correlations come
  from the same search program, so neither arm is favoured after the fact.
* A conditional KL divergence of exactly 0 means the joint law of the two sub-noises factorises
  exactly on this variant; it is not a failed check.
* All runs are direct mode (no collisions between parity-check equations).
* A prebuilt binary is not shipped; `code\build.bat` reproduces it. The programs are deterministic in
  their aggregate result but not bit for bit across builds: `Q3` runs under OpenMP, so its pass
  counts move by a few runs when rebuilt. The logs stored here come from the build used for the
  paper.
