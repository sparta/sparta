<!-- SPDX-License-Identifier: GPL-2.0-only -->
# SPARTA `rattle_opt` Target Sheet (Step 1)

> **Status**: `LOCAL-PRIVATE-ORACLE-ONLY` — Step 1 complete (License audit, upstream formulas, deterministic oracle, conservation checks, pinned CPU-0 baseline).

## License & Copyleft Boundary

| Field | Value |
|---|---|
| Upstream repository | SPARTA (`/home/offlineartisan/code/rattle-scratchpad/sparta`) |
| Upstream commit | `8bf2f8d` (`Merge pull request #683 from bathmatt/async-data-migration`) |
| Working branch | `rattle-opt` (strictly local — NEVER push) |
| Upstream `LICENSE` | GNU General Public License, Version 2, June 1991 (identical to `rattle_opt/LICENSE`, verified via `diff -q`) |
| Effective license policy | **`GPL-2.0-only`** |
| `rattle_opt/` classification | **`LOCAL-PRIVATE-ORACLE-ONLY`** |
| `rattle_opt/NOTICE` | Present and accurate (`SPDX-License-Identifier: GPL-2.0-only`, forbids push/combined distribution and copying into `@rattle` / `$RATTLE_DSP/proofs/dsp_core/` / Zokkos) |

### Upstream Header Inspection Findings

- `LICENSE` (350 lines): verbatim GNU General Public License Version 2 (June 1991).
- `README:6-9`: `"Copyright (2014) Sandia Corporation. ... This software is distributed under the GNU General Public License."`
- `src/collide_vss.cpp:7-10`, `src/collide_vss.h:10`, `src/math_const.h:7-10`: `"Copyright (2014) Sandia Corporation. ... This software is distributed under the GNU General Public License."` (No `"or any later version"` clause.)
- `src/KOKKOS/collide_vss_kokkos.cpp:7-19`, `src/KOKKOS/collide_vss_kokkos.h:10`, `src/KOKKOS/update_kokkos.cpp:7-19`, `src/KOKKOS/update_kokkos.h:10`: same Sandia GPL header, plus an additional notice on lines 16-18 for NVIDIA-contributed optimizations (`Copyright (c) 2025 NVIDIA CORPORATION & AFFILIATES. All rights reserved.`), distributed inside the GPL-2.0 repository.
- Policy note: Under GPLv2 §9, headers without an explicit version number do not specify `"or later"`; under `rattlecage-copyleft` policy, the effective license of `sparta` is conservatively pinned to **`GPL-2.0-only`**.

### Non-Negotiable Copyleft Rules

1. `rattle_opt/` is strictly **local-private-oracle-only**.
2. NEVER push `rattle-opt` to any remote.
3. NEVER distribute combined binaries linking GPL-2.0 `sparta`/`rattle_opt` code with Apache-2.0 `@rattle` or `@rattle//library/std`.
4. NEVER copy code, specs, constants, comments, or test vectors from `sparta` or `rattle_opt/` into `$RATTLE_DSP` (`/home/offlineartisan/rattle`) or permissive Zokkos (`/home/offlineartisan/.t3/scratch/2026-12-25-goal-rattlecage-kokkos-and-rewrite-d19d5f0b`).
5. Every new file inside `rattle_opt/` MUST carry `SPDX-License-Identifier: GPL-2.0-only`.
6. Generated `oracle/*.bin` files remain gitignored per `rattle_opt/.gitignore`.

## Target Kernels & Upstream Formulas

### Kernel 1a & 1b: Equal-Mass Elastic Binary Collision Scattering (VHS / VSS)

- **Upstream source**: `src/collide_vss.cpp:407-461` (`CollideVSS::SCATTER_TwoBodyScattering`) and `src/KOKKOS/collide_vss_kokkos.cpp:4258-4313` (`CollideVSSKokkos::SCATTER_TwoBodyScattering`).
- **Precision & shape**: IEEE-754 `f64`, `N = 65536` pairs, SoA layout (each array `524288` bytes, raw little-endian `f64`).
- **Constants**:
  - `m1 = m2 = 1.0`, reduced mass `mr = (m1 * m2) / (m1 + m2) = 0.5`, `divisor = 1.0 / (m1 + m2) = 0.5`.
  - `MY_PI = 3.14159265358979323846` (from `src/math_const.h:22`).
  - Kernel 1a (VHS): `alpha = 1.0` (`alpha_r = 1.0`, matches `O`/`N`/`NO` in `data/air.vss`).
  - Kernel 1b (VSS): `alpha = 1.4` (`alpha_r = 1.0 / 1.4`, matches `O2` in `data/air.vss`).
- **Inputs**: `in_v1x.bin`, `in_v1y.bin`, `in_v1z.bin`, `in_v2x.bin`, `in_v2y.bin`, `in_v2z.bin` (`v in (-1000, 1000)`), `in_rf1.bin`, `in_rf2.bin` (`rf in (0, 1)` from deterministic SplitMix64 seed `0x5350415254415653`). Pairs with `i % 1024 == 0` (64 pairs) are forced collinear along the x-axis (`v2y = v1y`, `v2z = v1z`, `|v1x - v2x| >= 1.0`) to exercise the upstream `d <= 1.0e-6` branch.
- **Exact formula**:
  - `vrc = v1 - v2`, `vr2 = dot(vrc, vrc)`, `vr_pre = sqrt(vr2)`
  - `etrans = 0.5 * mr * vr2` (elastic: `postcoln.etrans = precoln.etrans`)
  - `cm = (m1 * v1 + m2 * v2) * divisor`
  - `eps = rf2 * (2.0 * MY_PI)`
  - **VHS branch** (`fabs(alpha_r - 1.0) < 0.001`):
    - `vr = sqrt(2.0 * etrans / mr)`
    - `cosX = 2.0 * rf1 - 1.0`, `sinX = sqrt(1.0 - cosX * cosX)`
    - `ua = vr * cosX`, `vb = vr * sinX * cos(eps)`, `wc = vr * sinX * sin(eps)`
  - **VSS branch** (`fabs(alpha_r - 1.0) >= 0.001`):
    - `scale = sqrt((2.0 * etrans) / (mr * vr2))`
    - `cosX = 2.0 * pow(rf1, alpha_r) - 1.0`, `sinX = sqrt(1.0 - cosX * cosX)`
    - `d = sqrt(vrc1 * vrc1 + vrc2 * vrc2)`
    - If `d > 1.0e-6`:
      - `ua = scale * (cosX * vrc0 + sinX * d * sin(eps))`
      - `vb = scale * (cosX * vrc1 + sinX * (vr_pre * vrc2 * cos(eps) - vrc0 * vrc1 * sin(eps)) / d)`
      - `wc = scale * (cosX * vrc2 - sinX * (vr_pre * vrc1 * cos(eps) + vrc0 * vrc2 * sin(eps)) / d)`
    - Else:
      - `ua = scale * (cosX * vrc0)`
      - `vb = scale * (sinX * vrc0 * cos(eps))`
      - `wc = scale * (sinX * vrc0 * sin(eps))`
  - **Lab-frame update**:
    - `v1' = cm + (m2 * divisor) * (ua, vb, wc)`
    - `v2' = cm - (m1 * divisor) * (ua, vb, wc)`

### Kernel 2: DSMC Ballistic Particle Push with Specular Box Reflection

- **Upstream source**: `src/KOKKOS/update_kokkos.cpp:1201-1245` (`UpdateKokkos::optmove_bc`, `BCMIRROR` path) and `src/KOKKOS/update_kokkos.cpp:1623-1627` (velocity sign flip).
- **Precision & shape**: IEEE-754 `f64`, `N = 65536` particles, SoA layout (each array `524288` bytes, raw little-endian `f64`).
- **Parameters**: box `[0, L]^3` with `L = 1.0`, timestep `dt = 1.0e-3`.
- **Inputs**: `in_push_x.bin`, `in_push_y.bin`, `in_push_z.bin` (`(1e-6, L - 1e-6)`), `in_push_vx.bin`, `in_push_vy.bin`, `in_push_vz.bin` (`(-500, 500)`) from deterministic SplitMix64 seed `0x5350415254415055`. Max displacement `0.5 < L` ensures single-reflection fast path keeps every particle strictly in `[0, L)`.
- **Exact formula** (per axis `a in {x, y, z}`):
  - `xp = x + dt * v`
  - If `xp < 0.0`: `xp = 0.0 + (0.0 - xp); v = -v;`
  - Else if `xp >= L`: `xp = L - (xp - L); v = -v;`

## Oracle Verification & Pinned CPU-0 Baseline

- **Host**: `AMD Ryzen 9 7900X3D 12-Core Processor` (`x86_64`, `znver4`), pinned with `taskset -c 0`.
- **Compiler**: `g++ (GCC) 16.2.1 20260810`
- **Flags**: `-O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror`
- **Oracle generator**: `rattle_opt/oracle/gen_oracle.cpp` (temp binary removed after run)
- **Checksums**: `rattle_opt/oracle/SHA256SUMS.txt` (32 `.bin` files, all verified `OK` with `sha256sum -c`)

### Conservation & Bounds Checks (Tolerance `< 1.0e-13`)

| Kernel | Metric | Value | Status |
|---|---|---|---|
| VHS (`alpha=1.0`) | `max_pair_rel_dp` | `1.640259e-16` | PASS |
| VHS (`alpha=1.0`) | `max_pair_abs_dp` | `3.410605e-13` | INFO |
| VHS (`alpha=1.0`) | `max_pair_rel_dE` | `8.860780e-16` | PASS |
| VHS (`alpha=1.0`) | `total_rel_dp` / `total_rel_dE` | `2.491398e-18` / `1.165675e-16` | PASS |
| VSS (`alpha=1.4`) | `max_pair_rel_dp` | `1.655613e-16` | PASS |
| VSS (`alpha=1.4`) | `max_pair_abs_dp` | `3.215549e-13` | INFO |
| VSS (`alpha=1.4`) | `max_pair_rel_dE` | `9.928779e-16` | PASS |
| VSS (`alpha=1.4`) | `total_rel_dp` / `total_rel_dE` | `2.120088e-18` / `0.000000e+00` | PASS |
| VSS (`alpha=1.4`) | Collinear fallback pairs (`d <= 1e-6`) | `64` | PASS |
| Ballistic Push | Out-of-bounds `[0, L)^3` | `0` | PASS |
| Ballistic Push | `max_rel_dE` | `0.000000e+00` | PASS |
| Ballistic Push | Face reflections (`xlo/xhi/ylo/yhi/zlo/zhi`) | `8341 / 8155 / 8223 / 8187 / 8195 / 8230` (`49331` total) | INFO |

### FNV-1a 64-bit Reference Output Hashes

| Array / Combined | FNV-1a 64-bit |
|---|---|
| `vhs_scatter_combined` | `0x74b16182e7323b9d` |
| `ref_vhs_v1x` | `0xf4e80e891b6d90fe` |
| `ref_vhs_v1y` | `0x85aceea3edb7e44a` |
| `ref_vhs_v1z` | `0x6059e929af3b67ff` |
| `ref_vhs_v2x` | `0x598fe74bb2e0c7f6` |
| `ref_vhs_v2y` | `0x31b729a86ffe0c56` |
| `ref_vhs_v2z` | `0xb38295c8b44e5133` |
| `vss_scatter_combined` | `0x9983a4f155054062` |
| `ref_vss_v1x` | `0xc89b369faede3a37` |
| `ref_vss_v1y` | `0xb5405d14f433b5ff` |
| `ref_vss_v1z` | `0x9bb6f16769ac89fd` |
| `ref_vss_v2x` | `0xcaa2981b628b2540` |
| `ref_vss_v2y` | `0x50c0d19b007335c0` |
| `ref_vss_v2z` | `0xf54e07a28b00f706` |
| `push_combined` | `0x26b44fcad73bd28c` |
| `ref_push_x` | `0x48d8a3bb9bae804d` |
| `ref_push_y` | `0x191eed16dec5b107` |
| `ref_push_z` | `0x5702ceff79131697` |
| `ref_push_vx` | `0x2b1974a7c3e984bc` |
| `ref_push_vy` | `0xfba3bddf60dba248` |
| `ref_push_vz` | `0x58057d1c5f8db144` |

### Pinned CPU-0 Shipped Baseline Timings (`taskset -c 0`, 3 warmup + 25 rounds, `N = 65536`)

| Kernel | Median (us) | Min (us) | Mean (us) | Max (us) | ns/elem (median) |
|---|---:|---:|---:|---:|---:|
| `vhs_scatter` (`alpha=1.0`) | `1785.78` | `1749.67` | `1777.81` | `1821.61` | `27.25` |
| `vss_scatter` (`alpha=1.4`) | `2481.60` | `2400.80` | `2535.97` | `2952.37` | `37.87` |
| `ballistic_push` (`L=1.0, dt=1e-3`) | `781.29` | `751.05` | `780.15` | `802.79` | `11.92` |

### Oracle SHA-256 Digests (`rattle_opt/oracle/SHA256SUMS.txt`)

```text
fe2a73bc4a8152493f6b21c98c3af079ceb5008e471a5843a57a3e5cd61a4972  in_push_vx.bin
7c33b35276adb94f08bc8528e6fa42701270bfc9b4dee52e368414b295e6d58a  in_push_vy.bin
157174cc6d3ffb373a3e3889615ffd5d8b55c8616bf7806e16589f71d64ace72  in_push_vz.bin
3021371c547b8e5dbe51b3238dd7ba18bd332a52723e61a1c9193a6764ddf1d2  in_push_x.bin
8d2498bd132400dbc5dbafeed02d4d827989d0e4fba4849d4de7df99029bcbe9  in_push_y.bin
dc59744cfffe5bcbad0ddad32a37de8d175b056d85173b6fee35e87da20a2b87  in_push_z.bin
a5fc8f775ae8d20fa9c3813c6784bc86505ba0708e3c7f05cc42d59bac575b00  in_rf1.bin
1ed07800040b57d445f1ccb57313b8d891748329f4dc5b3f9f6339449e0f6f0e  in_rf2.bin
45d9af280864fdaa67914ce226bd731559585b550a21d195ff9260e7b870e97d  in_v1x.bin
f8250b75bf70b5b4cdf74b5a037c4f5134120b38a18af654639a7609e34b679e  in_v1y.bin
5b8b8b9289c6f877ce9fbe46be1fea37ec71c15f0320bd2121e0ce08b02a452d  in_v1z.bin
8c2e18ccb72e54a9e6a0a75e548a87545ed38a9cd6f6b68eac79c51bf8c2ee42  in_v2x.bin
bab34164a2e31a7bbad93566a58acc01dd67c1bcf51b7a0db200e362ddce1601  in_v2y.bin
26e10816edf64520a9251b090921e51cdf7574d894cb9c65fb828f8dc45c53cb  in_v2z.bin
6c92048a4c155a003d79a36912329045bf1ff33dd8b4a96c98355cf03be0d4eb  ref_push_vx.bin
a74a9d76ff4a3da970627bf60ed3f7026b9924a7062db0a204a47dba8febe47b  ref_push_vy.bin
ea0e2e0f4d3094c603ccb1b329474e691369ca3a0692de8cee66499fc6deb40f  ref_push_vz.bin
9ce5d57ee5c1d1791a994d14c1f7cd31ebfbcd39166427ef00c75ab06a5759b4  ref_push_x.bin
557f9b7e54ccb9602222685409f162ee8181beca32e4d6f3fe04db96a3c515f7  ref_push_y.bin
bf622235f8cbefc4462063e06cbd437a47b8ef51e8040d99a38301b50c35712b  ref_push_z.bin
24eeb0c28269b3518e6fd69e7a52ffb7ad6e6b20f61b3e86ddc18edf59caba3d  ref_vhs_v1x.bin
3060f9fa7b5ea66c4221e4cea07ff0f7985e3f5fa41eef278f4c67abc9706a25  ref_vhs_v1y.bin
3e607ad38c7c1d3f997b3c9136e65056d360bb276dbed3711ca7cc320196bfe1  ref_vhs_v1z.bin
12ec9443a7188acda0a106380a29b5143e6f87d18687a664807926fa998b90ec  ref_vhs_v2x.bin
63e68297e7dbb6ef3dd11d0bf0b5b85cb4fe2e859427d875275f5b1d3ec468c8  ref_vhs_v2y.bin
223241ec92735082ad5e01807d3a4cc8230ca86bb1cc5036d73e43218e80d1f4  ref_vhs_v2z.bin
0911b929c86863cc8155ddc415a1afebeec192ff7633936553efb78387ec3921  ref_vss_v1x.bin
f7d1f4395c3fbb41d3104e18f987a9a355419226345827ced087a4d02ff305d5  ref_vss_v1y.bin
d8ba74ac649eca18acccf141fdde075ff6a643c5ed8ad819bedd98f7d57fb489  ref_vss_v1z.bin
e16a2a25eab137117cdb8bd3670e1dba767c0a5292338d75f3bbfbd636d7253a  ref_vss_v2x.bin
606103949cecd38ea6174144d4d5466699da02c5026ce3b95177bd4dcb94aa84  ref_vss_v2y.bin
303b5499379065d351ea2e6e0ff423fe861230a1b5e4b5372b082edcfbe0af22  ref_vss_v2z.bin
```
