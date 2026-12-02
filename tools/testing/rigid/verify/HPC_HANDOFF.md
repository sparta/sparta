# HPC handoff: testing and benchmarking `fix rigid` on one node

You are an agent on one HPC node, working in a sandboxed container with no
access to the conversation that produced this work. Everything you need is in
this file and in the repository. Your job is to **test and measure**, not to
develop. Do not modify `fix rigid` source code. If something fails, isolate
it, record a minimal reproduction, and report it.

There are three nodes. Find yours in Section 4. Do Section 3 first, then your
node's tasks, in order. A task may be skipped only when its stated
precondition is not met. Say so in the report.

## 1. What `fix rigid` is

`fix rigid` is a SPARTA (DSMC) command. It turns a closed group of surface
elements (a polygon in 2d, a triangulation in 3d) into rigid bodies. Gas
collisions, external forces and contacts drive the bodies, and the grid is
re-cut around them every step. It has host (CPU) and Kokkos (`fix rigid/kk`)
versions.

Verified so far, on a 4-core machine with the code at commit `23232a8b`
(the head of `surf-rigid-body`, the PR branch):

| Configuration | Result |
|---|---|
| Host regression suite, 1 rank | 66/66 |
| Host regression suite, 4 ranks | 66/66 |
| Host regression suite, 4 ranks `--dist` | 35/35 |
| Kokkos Serial build (`SPARTA_KOKKOS_EXACT`), 1 rank | 66/66 |
| Kokkos Serial build (`SPARTA_KOKKOS_EXACT`), 4 ranks | 66/66 |
| Kokkos Serial build (`SPARTA_KOKKOS_EXACT`), 4 ranks `--dist` | 35/35 |
| Examples against their logs | 14/14 |
| Six deterministic decks, host vs Kokkos Serial | bitwise identical |

**Never tested:**
- more than 4 MPI ranks;
- any GPU, which is the main reason you exist;
- the Kokkos OpenMP backend at the current commit;
- throughput at production sizes.

These gaps decide whether the method can be used for production physics runs
(see Section 6).

## 2. Rules

**Code and branches**
- Start from branch `surf-rigid-body-verify`: commit `0daaee7d` plus the
  commit that added this file, or later. Record the exact commit hash you
  tested (`git rev-parse HEAD`).
- Do not push to `surf-rigid-body` or `surf-rigid-body-verify`.
- If you can push to GitHub (`https://github.com/stanmoore1/sparta`), push
  your results to a new branch `rigid-hpc-<node>`, where `<node>` is
  `local`, `h100` or `mi300a`.
- If you cannot push, write everything into the results folder (Section 5)
  and tell the user to copy it back.

**Commits**
- Every commit message ends with this line, plus whatever attribution your
  environment requires:
  `Co-Authored-By: Stan Moore <stamoor@sandia.gov>`
- Never put a model name in code, comments, docs or results files.

**Builds**
- A `make` build and a `cmake` build cannot share one tree. CMake refuses to
  configure if `src/` holds make artifacts. Build Kokkos (cmake) in a second
  clone, or run `make purge` first.
- The cmake executable lands in `<build>/src/`, not in `<build>/`.
- If every deck "fails" with exit code 132, the executable path is wrong.
  The code is not crashing.
- Never rebuild a binary while a suite is running against it. Build
  experimental binaries under another name.

**Running suites**
- Every deck writes `log.sparta` into the test directory. Never run two
  suites in the same directory. To run them concurrently, copy the directory
  first (`cp -r tools/testing/rigid /tmp/rt_A`).
- Do not oversubscribe cores while a suite runs. Contention causes spurious
  timeouts (the `ghostmove` deck has a 120 s timeout and normally takes about
  1 s).
- Running as root under OpenMPI needs
  `export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1`.
- If MPI is not GPU-aware, add `-pk kokkos gpu/aware no` to Kokkos runs. If
  you are unsure, try without it first, and add it if the runs crash in MPI.

**Python**
- Python 3 is needed. `numpy` and `matplotlib` are also needed for
  `run_verify.py`.
- If the system Pillow is broken, `pip install --upgrade Pillow`.

## 3. Common steps (every node)

```bash
git clone -b surf-rigid-body-verify https://github.com/stanmoore1/sparta.git
cd sparta && git rev-parse HEAD
```

Host build: `cd src && make -j <ncores> mpi`, which produces `src/spa_mpi`.

Tools in `tools/testing/rigid/` and `tools/testing/rigid/verify/`:

| Tool | What it does |
|---|---|
| `run_tests.py` | The regression suite. `--exe` names the binary, `--mpi "mpirun -np N"` sets the launcher, `--args` passes extra flags (e.g. `"-k on g 1 -sf kk"`), `--dist` runs the distributed-surf subset, `--tests a,b` picks a subset. Exit code = number of failures. |
| `verify/run_verify.py` | Precision checks, steps 1-11. About 1 hour on 4 cores. Writes `results.json` and `plots/`. |
| `verify/check_examples.py` | Examples against their shipped logs, on 1 and 4 ranks. Logs exist only for 1 and 4 ranks. |
| `verify/in.soak` + `verify/check_soak.py` | A long 3D run (details below). |
| `verify/cmp_host_kk.py` | Host vs Kokkos on six deterministic decks. |

`verify/in.soak` runs a gas-driven cube past a 1200-triangle sphere.
- Default size: 253k particles, 70,000 steps.
- `-var nsteps N`, `-var dist 0|1` and `-var seed S` change the length,
  surf storage and seed.
- `-var nx` and `-var fnum` scale the size:
  - nx 64, fnum 1.25e15: 2e6 particles;
  - nx 128, fnum 1.5625e14: 1.6e7 particles;
  - nx 256, fnum 1.953125e13: 1.3e8 particles.
- Run it from a copy of `verify/`, then
  `python3 check_soak.py log.sparta`. It passes when no particles are
  deleted, the particle count is exact, and energy stays within 1%.

`SPARTA_RIGID_TIMING=1` in the environment makes `fix rigid` print, at the
end of a run, a breakdown of its time by stage and by re-map path. Capture
it for every benchmark.

## 4. Node tasks

### 4.1 `local`: 12-core Linux box (host CPU only)

**L1. Host suite beyond 4 ranks.** This is the first time `fix rigid` runs on
more than 4 ranks.
1. Run `run_tests.py` at `-np 1, 4, 8, 12`.
2. Run `--dist` at `-np 4, 8, 12`.
3. Report pass counts per configuration and the full output of any failure.

**L2. Examples.** Run `check_examples.py --exe <spa_mpi>`. Expect 14/14.

**L3. Verification package.** Run all steps:
`run_verify.py --exe <spa_mpi> --mpi "mpirun -np 12"`.
Report each step's PASS/FAIL and `detail` line. Compare the numbers with
`verify/reference/results.json`. That file is from an older commit and 4
ranks, so statistical steps will differ within their standard errors, but
steps 2, 7, 8 and 9 should stay at round-off (about 1e-14).

**L4. Soak.** Run `in.soak` at its default size, 70,000 steps:
1. on 12 ranks with `-var dist 1`;
2. on 12 ranks with `-var dist 0`;
3. again on 12 ranks with `-var dist 1 -var seed 777`.

Run `check_soak.py` on each.

**L5. Kokkos OpenMP.**
1. In a second clone, build:
   `cmake -C ../cmake/presets/kokkos_omp.cmake -D PKG_FFT=OFF -S ../cmake -B .`
   then `make -j 12`.
2. Run the suite with `--mpi "mpirun -np 6 -x OMP_NUM_THREADS=2" --args "-k on t 2 -sf kk"`.
3. Run `--dist` with the same settings.

Threaded results are not bitwise deterministic; the suite checks are written
to allow that.

**L6. CPU strong scaling.** Run `in.soak` at nx 64, fnum 1.25e15 (2e6
particles), 2000 steps, `dist 1`, on `-np 1, 2, 4, 8, 12`. Report:
- loop time;
- particle-steps per second (particles x steps / loop time);
- parallel efficiency;
- the `SPARTA_RIGID_TIMING` breakdown at 1 and 12 ranks.

### 4.2 `h100`: 4x NVIDIA H100, 112 CPU cores

**H1. Host build and CPU tests.** Build `src/spa_mpi` (`make -j 32 mpi`).
1. Run `run_tests.py` at `-np 4, 16, 32`.
2. Run `--dist` at `-np 16`.
3. Run `in.soak` (default size, 70,000 steps, `dist 1`) on 112 ranks, then
   `check_soak.py`.

**H2. CUDA build.** In a second clone:
1. Configure:
   `cmake -C ../cmake/presets/kokkos_cuda.cmake -D PKG_FFT=OFF -S ../cmake -B .`
   (the preset sets `Kokkos_ARCH_HOPPER90`).
2. Build with `make -j 32`, which produces `src/spa_kokkos_cuda`.

**H3. GPU correctness.** This is the first time `fix rigid/kk` runs on a GPU.
1. Run `run_tests.py --exe <spa_kokkos_cuda> --mpi "mpirun -np 1" --args "-k on g 1 -sf kk"`.
2. Repeat with `--mpi "mpirun -np 4" --args "-k on g 4 -sf kk"`.
3. Repeat step 2 with `--dist`.

Results are statistically equivalent to the host, not bitwise. Every failure
matters: for each one, report the deck, the check that failed, and whether it
fails on 1 GPU, on 4, or both. Re-run failures once alone to rule out
contention.

**H4. Deterministic agreement.** From `tools/testing/rigid`, run:
`python3 verify/cmp_host_kk.py --host <spa_mpi> --kk <spa_kokkos_cuda> --kkargs "-k on g 1 -sf kk"`.
- Expect agreement to about 1e-12 relative or better.
- Report the maximum relative difference per deck.
- A difference above 1e-8 is a finding: report it with the deck and the
  first differing row.

**H5. Throughput: GPU against CPU on the same node.** Use `in.soak` for 2000
steps with `dist 1` and `SPARTA_RIGID_TIMING=1`:

| Size | CPU run | GPU runs |
|---|---|---|
| nx 128 (1.6e7 particles) | `-np 112` host | 1 GPU, 4 GPUs |
| nx 256 (1.3e8 particles) | `-np 112` host | 1 GPU, 4 GPUs |

Report, for each run:
- particle-steps per second;
- peak GPU memory (`nvidia-smi --query-gpu=memory.used --format=csv -l 5`
  in the background);
- the rigid-body stage breakdown.

The key outputs are:
- the ratio of 1 H100 to 112 cores;
- the fraction of each step spent in `fix rigid` stages on the GPU, since
  the body integration runs on the host and syncs with the device every
  step;
- 4-GPU efficiency.

**H6. Long GPU soak.** Run `in.soak` at nx 128 for 70,000 steps on 4 GPUs,
then `check_soak.py`.

### 4.3 `mi300a`: 4x AMD MI300A (APU), 192 CPU cores

Do the same tasks as `h100`, with these changes:
- **Host runs:** M1 uses `-np 4, 16, 64` and the soak on 192 ranks.
- **HIP build:** configure with
  `cmake -C ../cmake/presets/kokkos_hip.cmake -D Kokkos_ARCH_VEGA90A=OFF -D Kokkos_ARCH_AMD_GFX942_APU=ON -D PKG_FFT=OFF -D CMAKE_CXX_COMPILER=hipcc -S ../cmake -B .`
  The preset targets MI250X; the bundled Kokkos 5.2.2 supports
  `AMD_GFX942_APU`. This produces `src/spa_kokkos_hip`.
  - If the build fails on the FFT library, `PKG_FFT=OFF` should already
    avoid it. Report any other build error verbatim and stop the GPU tasks.
- **GPU runs:** use `-k on g 1 -sf kk` and `-k on g 4 -sf kk` as on the H100.
- **Memory:** host and GPU share HBM on the MI300A. Record whether
  `HSA_XNACK=1` changes throughput in M5; that is optional, but useful
  because `fix rigid/kk` syncs host and device every step.
- **GPU memory:** use `rocm-smi --showmeminfo vram` in place of
  `nvidia-smi`.
- **Throughput comparison:** compare against 192 host ranks.

## 5. Results to return

Put everything in `tools/testing/rigid/verify/hpc/<node>/`, and keep it under
about 20 MB. No dump or restart files.

**`REPORT.md`** contains:
1. The commit tested, compilers, MPI, GPU driver and ROCm/CUDA versions, and
   the build commands used.
2. A table with one row per task (L1, L2, ...): configuration, command, result
   (pass counts or numbers), wall time.
3. The scaling and throughput tables from L6, H5 and M5, with
   particle-steps per second.
4. Every failure or anomaly: deck, command, rank and GPU count, the
   failing check's message, whether it reproduces alone, and the last 50
   lines of output.
5. Anything in this handoff that was wrong or unclear.

**Raw outputs:**
- suite stdout (`suite_*.txt`);
- `results.json` and `plots/` from L3;
- soak logs (`log.soak.*`);
- benchmark logs with the timing breakdowns.

Commit them to `rigid-hpc-<node>` and push if you can; otherwise leave them
in the folder and tell the user where they are.

## 6. What the results are for

The results will:
- decide whether the code can run beyond 4 ranks and on GPUs;
- set the real cost of three planned physics studies, using the throughput
  numbers from L6, H5 and M5:
  1. a freely rotating radiometer vane, compared with measured rotation
     rates;
  2. the rotational friction of non-spherical particles across the
     transition regime;
  3. gas-mediated interactions of several free particles.

These are planned at roughly 1e4-1e5 core-hours each, estimated at 5e6
particle-steps per second per core.

Production decks for those studies will come in a later handoff. Do not
start them.
