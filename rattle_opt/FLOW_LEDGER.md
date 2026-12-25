<!-- SPDX-License-Identifier: GPL-2.0-only -->

# SPARTA Rattlecage Flow Ledger (`sparta/rattle_opt/FLOW_LEDGER.md`)

> **LOCAL-PRIVATE-ORACLE-ONLY (`GPL-2.0-only`).**
> This fork branch (`rattle-opt`) MUST NOT be pushed to any public remote and MUST NOT be distributed combined with Apache-2.0 `@rattle` / `@rattle//library/std`.
> No code, specs, constants, or test vectors from this fork may be copied into `$RATTLE_DSP/proofs/dsp_core/` or permissive Zokkos.

## 1. Summary & Proof Scope
- **Target Repo:** `sparta/sparta` (base `8bf2f8d`, local branch `rattle-opt`)
- **Effective License:** `GPL-2.0-only` (`local-private-oracle-only`)
- **Proved Crate:** `//sparta_kernels:sparta_kernels` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, **0 axioms**, **0 `unsafe`**, **0 duplicates**)
- **Upstream One-Way Dependency:** MIT `@rattle_dsp_proofs//dsp_core` (`2bf953f98` at `/home/offlineartisan/rattle/proofs`)
- **Shared Library:** `//:libsparta_rattle.so` (`o3 = True`, `whole_program = True`)
- **Formal Proof Coverage:** x86-64 Linux Rattle kernels in `sparta_kernels/` only.

## 2. Formal Proof Inventory (`//sparta_kernels:all` — 0 Axioms)
- **One-way `dsp_core` reuse (deduplicated):**
  - `src/lib.rt`: imports `dsp_core::{load_f64x4, store_f64x4, sqrt64_total}` (local `sqrt64`, `load_f64x4`, and `store_f64x4` removed).
  - `specs/Lib.antt`: re-exports `Rattle.dsp_core.specs.Lanes.zero64` (local `zero64` removed).
  - `proofs/Lib.antt`: imports `Rattle.dsp_core.specs.Lemmas.Canon.{lt_canon_l, le_canon_r}` and `Rattle.dsp_core.specs.Lemmas.SimdLanes64.elem_lane_f64_rec` (local `lt_canon_l`, `le_canon_r`, and `elem_eq_lane` removed).
- `vhs_scatter_scalar` / `vhs_scatter_f64x4`: exact IEEE-754 binary64 equal-mass elastic VHS binary collision scattering (`alpha = 1.0`, `m1 = m2 = 1.0`, `mr = divisor = 0.5`, `TWO_PI = 0x401921fb54442d18`) using `@rattle//library/core`'s proved correctly-rounded (`<= 0.5 ULP`) `f64::sin_cos` and 4-lane AVX2 `core::simd::StdFloat::{sqrt, sin, cos}`. Proved lane-for-lane bit-exact against `vhs_v1{x,y,z}_spec` / `vhs_v2{x,y,z}_spec` (via `trig_sin_canon`, `trig_cos_canon`, and `Rattle.dsp_core.specs.Lemmas.SimdLanes64`).
- `vhs_scatter_f64_batch_base` / `vhs_scatter_f64_batch_opt`: `#![total]` termination, memory safety, exact output-slice length preservation, and **proved lane-for-lane 0-ULP IEEE-754 equivalence** across all 6 output arrays (`v1x_out .. v2z_out`) through both the `f64x4` main loop (`vhs_opt_main`) and scalar tail (`vhs_opt_tail`).
- `push_axis_scalar` / `push_axis_f64x4`: exact IEEE-754 binary64 single-axis ballistic push with specular reflection on `[0, box_len)`. `push_axis_f64x4` is completely branchless (`simd_lt`, `simd_ge`, `bitor`, `select`) and formally proved lane-for-lane bit-exact (`clane_f64` for position, exact `lane_f64` for velocity) with scalar `if/else if` for all IEEE-754 inputs.
- `ballistic_push_f64_batch_base` / `ballistic_push_f64_batch_opt`: `#![total]` termination, memory safety, exact output-slice length preservation, and **proved lane-for-lane 0-ULP IEEE-754 equivalence** across all 6 output arrays (`x_out .. vz_out`) through both the `f64x4` main loop (`push_opt_main`) and scalar tail (`push_opt_tail`).
- `test_sparta_smoke`: `rattle_test` (`//sparta_kernels:sparta_kernels_test`) PASSED.
- **Exact `ℚ` Physics Conservation & Box-Bounds Theorems (`sparta_kernels/specs/Lib.antt`, `sparta_kernels/proofs/Lib.antt`, 0 axioms):**
  - `vhs_momentum_conserved_q`: exact `ℚ` momentum conservation for all `v1, v2, u ∈ ℚ³` (`v1' + v2' ≡ v1 + v2` on all 3 axes, via `two_mul_half_q` and `vhs_momentum_axis_q`).
  - `vhs_energy_conserved_q`: exact `ℚ` kinetic energy conservation for all `v1, v2, u ∈ ℚ³` with `‖u‖² ≡ ‖v1 - v2‖²` (`‖v1'‖² + ‖v2'‖² ≡ ‖v1‖² + ‖v2‖²`).
  - `vhs_rel_speed_sq_preserved_q`: exact `ℚ` spherical parameterization identity (`cx² + sx² ≡ 1 ∧ ce² + se² ≡ 1 → (vr·cx)² + (vr·sx·ce)² + (vr·sx·se)² ≡ vr²`).
  - `push_axis_speed_sq_q`: exact `ℚ` kinetic energy / speed-squared conservation under single-bounce specular reflection (`push_v_q xp v L ^ 2 ≡ v ^ 2`).
  - `push_axis_bounds_q`: exact `ℚ` single-bounce confinement invariant (`0 < L ∧ -L ≤ xp ∧ xp ≤ 2L → 0 ≤ push_x_q xp L ≤ L`).
- **Regime C `ℝ` Forward Error Bounds (`sparta_kernels/proofs/Lib.antt`, `Near`/`Estimate` + `linear`, 0 axioms):**
  - `push_xp_step_near`: on `push_xp x v dt` (`add binary64 x (mul binary64 dt v)`), 2 roundings give `Near (s_x + s_dt * s_v) (ulp binary64 * (s_x + 2 * (s_dt * s_v)))`.
  - `vhs_cm_step_near`: on `mul binary64 half (add binary64 v1 v2)`, 2 roundings give `Near (s_half * (s_v1 + s_v2)) (2 * ulp binary64 * (s_half * (s_v1 + s_v2)))`.

## 3. Exported C ABI Symbols & Binary Audit (`build/libsparta_rattle.so`)
- **4 exported `T` symbols (`nm -D`):**
  - `sparta_rattle_vhs_scatter_f64_base`
  - `sparta_rattle_vhs_scatter_f64_opt`
  - `sparta_rattle_ballistic_push_f64_base`
  - `sparta_rattle_ballistic_push_f64_opt`
- **`ud2` trap count:** **0** across all 4 exported C ABI wrappers, all 4 `sparta_bridge::*` bodies, and both `sparta_kernels::*_opt` bodies (only the unreachable `_overflow` and `_panic` runtime stubs contain `ud2`).
- **`%ymm` AVX2 SIMD instruction count:**
  - `sparta_kernels::vhs_scatter_f64_batch_opt`: **420** `%ymm` instructions
  - `sparta_kernels::ballistic_push_f64_batch_opt`: **83** `%ymm` instructions
  - Total across the two `opt` kernel bodies: **503** `%ymm` instructions
- **Duplicate lemma scan (`dup_scan.py --min 2 --extra "$PWD"`):** **0** `DUPLICATE`
- **Axioms / postulates / `sorry` / `unproved` / `proved = False`:** **0**
- **`unsafe` in `sparta_kernels/src/`:** **0**

## 4. Planted-Bug Verification
- **Mutation 1 (SIMD branchless reflection):** Temporarily flipped `let xp_hi = vbox - (xp - vbox);` to `let xp_hi = vbox + (xp - vbox);` in `push_axis_f64x4` (`sparta_kernels/src/lib.rt`).
  - **Verdict:** **CAUGHT RED** by `bazel test --nocache_test_results //sparta_kernels:all` (exit 1; `RattleTheorem` rejected `push_axis_f64x4-returns`).
- **Mutation 2 (semantic constant corruption):** Temporarily changed `let ucmf = mul64(add64(v1x, v2x), 0.5);` to `0.25` in `vhs_scatter_scalar` (`sparta_kernels/src/lib.rt`).
  - **Verdict:** **CAUGHT RED** by `bazel test --nocache_test_results //sparta_kernels:all` (exit 1; `RattleTheorem` rejected `vhs_scatter_scalar-returns`).
- **Mutation 3 (exact `ℚ` conservation sign corruption):** Temporarily flipped `vhs_v2_q a b u = vhs_cm_q a b -ℚ half_q *ℚ u` to `vhs_cm_q a b +ℚ half_q *ℚ u` in `sparta_kernels/specs/Lib.antt`.
  - **Verdict:** **CAUGHT RED** by `bazel test --nocache_test_results //sparta_kernels:all` (exit 1; `RattleTheorem` rejected both `vhs_momentum_axis_q` (`SidesDifferBy (plus 1 1 (2 ∷ []) end)`) and `vhs_energy_conserved_q` (`SidesDifferBy` on all 6 cross-terms)).
- **Mutation 4 (`push_xp_step_near` Regime C bound):** Temporarily tightened error coefficient from `whole 2` to `whole 1` on `push_xp_step_near` (`sparta_kernels/proofs/Lib.antt`).
  - **Verdict:** **CAUGHT RED** by `bazel test --nocache_test_results //sparta_kernels:all` (exit 1; `RattleTheorem`: `NotByTheseFacts` on `linear` at `sparta_kernels/proofs/Lib.antt:774`).
- Reverted cleanly → **GREEN** (`scripts/check.sh` exit 0, `//sparta_kernels:sparta_kernels_test` PASSED).

## 5. Direct C++ FFI Parity & Pinned CPU-0 Benchmarks
Hardware: AMD Ryzen 9 7900X3D (Zen 4), pinned `taskset -c 0`, GCC 16.2.1 (`-O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off`), 3 warmup + 25 timed rounds against frozen oracle (`oracle/`, `N = 65,536`).

| Kernel | `N` | `base == opt` | vs Frozen Oracle | Conservation / Bounds | Shipped C++ Baseline (med) | Rattle `base` (med) | Rattle `opt` (med) | `base / opt` | `C++ / opt` |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|
| `vhs_scatter_f64` (`alpha=1.0`) | `65,536` pairs | **0 ULP** (`bit_mm=0`) | `v1x,v2x`: **0 ULP**; `v1y..v2z`: `199/393216` 1-ULP CR-trig diffs (`max_abs=2.274e-13`, `max_rel=2.842e-14`, `max_ulp=512`)* | `max_rel_dp=1.640e-16`, `max_rel_dE=8.861e-16` (`< 1e-13`) | `1785.78 us` (`27.25 ns/e`) | `1108.36 us` (`16.91 ns/e`) | **`544.86 us`** (`8.31 ns/e`) | **2.034×** | **3.277×** |
| `ballistic_push_f64` (`L=1, dt=1e-3`) | `65,536` particles | **0 ULP** (`bit_mm=0`) | **0 ULP** (`bit_mm=0`, `max_abs=0`, `hash=0x26b44fcad73bd28c`) | `oob=0`, `max_rel_dE=0.000e+00` (`< 1e-13`) | `781.29 us` (`11.92 ns/e`) | `576.44 us` (`8.80 ns/e`) | **`209.03 us`** (`3.19 ns/e`) | **2.758×** | **3.738×** |

\* *Trig accuracy note:* The `199 / 393,216` scalar-output differences vs the frozen glibc `libm` oracle occur exclusively in `v1y/v1z/v2y/v2z` on ~100/65,536 hard-to-round angles where Rattle's proved `@rattle//library/core` `sin`/`cos` is correctly rounded ($\le 0.5$ ULP) whereas glibc `libm` is faithful ($\sim 0.502$ ULP, e.g., at index `57904`, `eps = 2.9732633494310412`, glibc `sin(eps)` has `0.5024 ULP` error; subsequent `wcmf - 0.5*wc` cancellation near `0.347` magnifies that 1-ULP trig difference to `2.842e-14` absolute / `512` ULP). Both `v1x` and `v2x` match the oracle at **0 ULP** across all `65,536` pairs, and `base == opt` is formally proved and empirically verified **0 ULP** (`hash = 0x86ceeea6b9621b82`).
