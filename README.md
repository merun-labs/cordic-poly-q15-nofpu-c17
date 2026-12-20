# cordic-poly-q15-nofpu-c17 (`ZND-14`)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Standard: ISO C17](https://img.shields.io/badge/Standard-ISO%20C17-informational.svg)]()
[![Z3: 5.5.0](https://img.shields.io/badge/Z3-2%20SAT%20%2B%204%20UNSAT-brightgreen.svg)]()
[![ORCID](https://img.shields.io/badge/ORCID-0009--0009--8291--4263-A6CE39.svg)](https://orcid.org/0009-0009-8291-4263)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25451759.svg)](https://doi.org/10.5281/zenodo.25451759)

Zero-dependency ISO C17 library and Z3 5.5.0 formal verification artifact accompanying **ZND-14**:

- **English Preprint (`CC BY 4.0`):** [`paper/ZND-14_CORDIC_Poly_Q15_NoFPU_Z3_EN.pdf`](paper/ZND-14_CORDIC_Poly_Q15_NoFPU_Z3_EN.pdf)
- **Versão em Português (`CC BY 4.0`):** [`paper/ZND-14_CORDIC_Polinomios_Q15_SemFPU_Z3_PT-BR.pdf`](paper/ZND-14_CORDIC_Polinomios_Q15_SemFPU_Z3_PT-BR.pdf)

## Scientific Findings (Accuracy–Footprint–Latency Pareto Frontier)

1. **100% Exhaustive 65,536-Angle Verification (Zero Sampling Error, `0` Symmetry Violations):**
   - `CORDIC-16` (branchless 16-stage shift-add, `0` loop multipliers, `64 B` ROM): **`max 1 ULP`**, `0.4980 LSB` RMS, `93.35 dB` SQNR, best circle error `4.25e-5`.
   - `Poly-5` (Chebyshev-economized odd deg-5 Horner, `0 B` ROM, `3` MUL): `max 4 ULP`, `1.7599 LSB` RMS, `82.39 dB` SQNR.
   - **`Poly-7` (Chebyshev-economized odd deg-7 Horner, `0 B` ROM, `4` MUL):** **`max 1 ULP`**, `0.4722 LSB` RMS, `93.82 dB` SQNR, smallest total footprint (`180 B` GCC `.text` + `0 B` ROM).
   - **`Q15-LUT` (quarter-wave linear interpolation, `514 B` ROM, `1` MUL):** **`max 1 ULP`**, `0.3878 LSB` RMS, **`95.53 dB` SQNR**.
2. **Formal Verification (`Z3 5.5.0`, `2 SAT + 4 UNSAT` in `653.5 ms`):**
   - `SAT` witnesses for naive `int16` CORDIC wraparound and naive `int32` cubic polynomial overflow.
   - `UNSAT` proofs of quadrant-fold range `[0, 16384]`, 16-stage inductive $L_\infty$ CORDIC non-overflow envelope (`M_16 = 1,554,502,140 < INT32_MAX`), `Poly-7` `int64` Horner non-overflow, and `Q15-LUT` indexing/interpolation bounds.
3. **Static `ISA Gate v1.2 --strict`:** **`8/8 PASS`** (MSVC 19.50) and **`7/7 PASS`** (GCC 15.2.0), **`0 FP / 0 FMA / 0 DIV / 0 CHK / 0 ABI / 0 EVEX`**.
4. **Dual-Silicon Bare-Metal ABBA Latency (Debunking the "Always Use CORDIC" Myth):**
   - **100% Cross-OS Bit-Identity:** All 4 exhaustive 65,536-angle FNV-64 hashes and benchmark `SINK=0xffffffffa542e800` match bit-for-bit across Windows MSVC and Linux GCC.
   - **`CORDIC-16` is slower than `FP64 libm`** on CPUs with multipliers: `0.584×` Zen 2 (`28.02` vs. `16.54 ns`) and `0.301×` Arrow Lake (`19.68` vs. `5.94 ns`).
   - **`Poly-7` (`0 B` ROM, `<= 1 ULP`)** crushes `CORDIC-16` by **`3.523×`** (Zen 2, `rIQR=0.41%`) and **`5.667×`** (Arrow Lake, `rIQR=2.61%`), beating `FP64 libm` by **`2.036×`** Zen 2 (`8.15 ns`, `122.6 M/s`) and **`1.592×`** Arrow Lake (`3.48 ns`, `287.1 M/s`).
   - **`Q15-LUT` (`514 B` ROM, `<= 1 ULP`)** peaks at **`2.584×`** Zen 2 (`6.69 ns`, `149.6 M/s`) and **`2.612×`** Arrow Lake (`2.59 ns`, **`385.9 M sincos/s`**).

## Reproduction

```bash
python3 verify_cordic_z3.py
make run          # Linux / GCC
build_msvc.bat    # Windows / MSVC x64 Native Tools
```

---

*Note: AI-assisted tooling was used for editorial drafting and verification scaffolding; all Z3 proofs, exhaustive 65,536-angle audits, C17 kernels, and bare-metal benchmarks were independently executed and verified by the author.*
