# Changes with respect to the thesis listings

Source: R. Alonso, PhD thesis (UBA, 2018), Appendix 2, listings of sections 6.7.1-6.7.4, extracted
from the PDF text. The code in the folder `integral+PAM+fit-vS` of the author's computer was **not**
used: it contains earlier versions (different parameters, no `vtb` unit, no `fona_*` programs).

Only these edits were made to the executable code:

1. `integral_p0.c`, `integral_p2.c`: a comment line broken in two by the page layout
   (`... DIRECTO EN LAS ECUACIONES`) was re-joined; otherwise it does not compile.
2. `integral_p1.c`: added a missing `;` after `ptr2=fopen("neuronas-p1_down.dat","w")`.
3. `fona_p0.c`, `fona_p2.c`: added `#include "rk4.c"` (absent in the printed listings, which then
   fail to link; `fona_p1.c` and `fona_pulsatile.c` already include it).
5. **Random-number generator removed.** The `fona_*.c` listings contained `ran1()` (the
   Numerical Recipes generator) and assigned its output to `aa.noise`. `aa.noise` is never read by
   any equation (it is only assigned), so the call had no effect. `ran1()`, `idum` and the constants
   it used were deleted, and each assignment became `aa.noise=0.;`. Unused copies of those constants
   were also deleted from the `integral_*.c` files.
6. **`rk4.c` rewritten** as a plain textbook 4th-order Runge-Kutta step (same function signature,
   same order of floating-point operations), replacing the author's older file that derived from
   Numerical Recipes. The thesis does not print it.
7. File names were made uniform (see the table in `README.md`); a provenance header comment was
   added at the top of every file; trailing whitespace was removed.

Page headers/footers of the PDF were removed. All four stage-1/stage-2 pairs were compiled
(gcc -O2) and run end to end, and their output was checked to be finite and to give the expected
spectral structure (`figures/`).

## Verification of items 5 and 6

All 16 output files of the four syllable types (`neuronas-*`, `presion-tension-*`, `salida-*` and the
four sound files) were generated with the listings as transcribed (items 1-3, original `ran1` and
original `rk4.c`) and again with the final code. The two sets are **byte-for-byte identical**
(`cmp`; gcc 13.3, `-O2`). The same SHA-256 values are in `checksums.sha256`.
