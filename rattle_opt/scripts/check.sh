# SPDX-License-Identifier: GPL-2.0-only
# LOCAL-PRIVATE-ORACLE-ONLY verification gate script for sparta/rattle_opt/.
# Effective license: GPL-2.0-only. Do NOT push rattle-opt or distribute
# combined with Apache-2.0 @rattle.

set -eu
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
RATTLE_DSP="${RATTLE_DSP:-$HOME/rattle}"
cd "$ROOT"
mkdir -p "$ROOT/build"
if [ -f "$ROOT/oracle/gen_oracle.cpp" ] && [ -f "$ROOT/oracle/SHA256SUMS.txt" ]; then
  MISSING_ORACLE=0
  while read -r _ fname; do
    if [ -n "$fname" ] && [ ! -f "$ROOT/oracle/$fname" ]; then
      MISSING_ORACLE=1
      break
    fi
  done < "$ROOT/oracle/SHA256SUMS.txt"
  if [ "$MISSING_ORACLE" -eq 1 ]; then
    echo "Generating missing oracle fixtures from oracle/gen_oracle.cpp..."
    g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off \
        "$ROOT/oracle/gen_oracle.cpp" -lm -o "$ROOT/build/gen_oracle"
    "$ROOT/build/gen_oracle" "$ROOT/oracle"
  fi
fi
mkdir -p build

bazel test --override_module=rattle="$RATTLE_DSP/rattle" --override_module=rattle_dsp_proofs="$RATTLE_DSP/proofs" --disk_cache="$CACHE" --nocache_test_results //sparta_kernels:all
bazel build --override_module=rattle="$RATTLE_DSP/rattle" --override_module=rattle_dsp_proofs="$RATTLE_DSP/proofs" --disk_cache="$CACHE" //:sparta_bridge //:libsparta_rattle.so
cp -f bazel-bin/libsparta_rattle.so build/libsparta_rattle.so

if grep -rnE '^\s*axiom\b|\bpostulate\b|\bsorry\b|\bunproved\b|proved\s*=\s*False' sparta_kernels src proofs BUILD.bazel; then
  echo "ERROR: forbidden axiom/unproved token found!" >&2
  exit 1
fi
if grep -rnE '^\s*[^/]*\bunsafe\b' sparta_kernels/src/; then
  echo "ERROR: unsafe token found in sparta_kernels/src/!" >&2
  exit 1
fi
if python3 "$RATTLE_DSP/docs/dsp/tools/dup_scan.py" --min 2 --extra "$ROOT" | grep -q "DUPLICATE"; then
  echo "ERROR: duplicate lemma found by dup_scan.py!" >&2
  exit 1
fi

for sym in \
  sparta_rattle_vhs_scatter_f64_base \
  sparta_rattle_vhs_scatter_f64_opt \
  sparta_rattle_ballistic_push_f64_base \
  sparta_rattle_ballistic_push_f64_opt; do
  if ! nm -D build/libsparta_rattle.so | grep -q " T ${sym}$"; then
    echo "ERROR: missing exported symbol ${sym}!" >&2
    exit 1
  fi
done

UD2_COUNT="$(objdump -d \
  --disassemble=sparta_rattle_vhs_scatter_f64_base \
  --disassemble=sparta_rattle_vhs_scatter_f64_opt \
  --disassemble=sparta_rattle_ballistic_push_f64_base \
  --disassemble=sparta_rattle_ballistic_push_f64_opt \
  --disassemble='sparta_bridge::sparta_rattle_vhs_scatter_f64_base' \
  --disassemble='sparta_bridge::sparta_rattle_vhs_scatter_f64_opt' \
  --disassemble='sparta_kernels::vhs_scatter_f64_batch_opt' \
  --disassemble='sparta_bridge::sparta_rattle_ballistic_push_f64_base' \
  --disassemble='sparta_bridge::sparta_rattle_ballistic_push_f64_opt' \
  --disassemble='sparta_kernels::ballistic_push_f64_batch_opt' \
  build/libsparta_rattle.so | grep -c '\bud2\b' || true)"
if [ "$UD2_COUNT" -ne 0 ]; then
  echo "ERROR: unexpected ud2 trap ($UD2_COUNT) in exported kernel!" >&2
  exit 1
fi

VHS_YMM="$(objdump -d --disassemble='sparta_kernels::vhs_scatter_f64_batch_opt' build/libsparta_rattle.so | grep -c '%ymm' || true)"
PUSH_YMM="$(objdump -d --disassemble='sparta_kernels::ballistic_push_f64_batch_opt' build/libsparta_rattle.so | grep -c '%ymm' || true)"
if [ "$VHS_YMM" -eq 0 ] || [ "$PUSH_YMM" -eq 0 ]; then
  echo "ERROR: expected %ymm SIMD codegen in opt kernels (vhs=$VHS_YMM, push=$PUSH_YMM)!" >&2
  exit 1
fi

g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror \
  -Iinclude c_harness/test_rattle_ffi.cpp -Lbuild -Wl,-rpath,"$ROOT/build" -lsparta_rattle -lm \
  -o build/test_rattle_ffi
# VHS scatter uses Rattle's proved CR (<=0.5 ULP) sin/cos vs glibc's ~0.502 ULP libm
# (1 ULP trig delta on 199/393216 outputs -> max_abs=2.274e-13, max_rel=2.842e-14, max_ulp=512 on one cancelling pair).
# base==opt is strictly 0 ULP for both kernels, and ballistic_push vs ref is verified strictly 0 ULP below.
FFI_OUT="$(taskset -c 0 ./build/test_rattle_ffi --oracle-dir oracle --rounds 5 --max-ulp 512)"
printf '%s\n' "$FFI_OUT"
printf '%s\n' "$FFI_OUT" | grep -q "DIFF   ballistic_push base vs ref     : bit_mm=0  non_finite=0  max_ulp=0"
printf '%s\n' "$FFI_OUT" | grep -q "DIFF   ballistic_push opt vs ref      : bit_mm=0  non_finite=0  max_ulp=0"
echo "SPARTA RATTLECAGE ALL GATES PASSED (vhs_ymm=$VHS_YMM push_ymm=$PUSH_YMM ud2=$UD2_COUNT)"
