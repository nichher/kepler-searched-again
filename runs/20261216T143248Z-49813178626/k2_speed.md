# K2 TPS throughput optimization plan

## Executive recommendation

**I would not start by optimizing the CUDA kernels.** The K2 workload is sufficiently small that the execution model is probably a bigger problem than the arithmetic in the fold.

In particular, the supplied code does considerably more work per fold call than just launching a kernel and copying some arrays. For a six-pass K2 search, it potentially performs:

- 84 constructions of the period grid.
- 84 conversions of the period grid to fixed point.
- 84 constructions of the GPU screening plan.
- 84 FP16 packing operations on the CPU.
- **504 `cudaMalloc` and 504 `cudaFree` calls.**
- 168 CUDA event creations and destructions.
- 252 kernel launches.
- 252 explicit H2D copies and 84 D2H copies.
- 84 explicit event synchronizations, followed by synchronous result copies.
- One CUDA context initialization and, shortly afterwards, destruction.

That is a very different workload from running the same code on a four-year Kepler light curve.

My initial production architecture would be:

```text
                           One GPU machine
                 ┌──────────────────────────────────┐
                 │                                  │
Public S3 ──────►│  16–32 concurrent downloads      │
                 │            │                     │
                 │      bounded FITS queue          │
                 │            │                     │
                 │  4–8 persistent Python workers   │
                 │            │                     │
                 │      bounded dump queue          │
                 │            │                     │
                 │  4–8 persistent kr_search jobs   │
                 │  OMP_NUM_THREADS=1               │
                 │  one CUDA context per job        │
                 │  reusable GPU workspace          │
                 │            │                     │
                 │        RTX 3090                  │
                 │            │                     │
                 │  results + completion manifest   │
                 └──────────────────────────────────┘
```

The numbers 4–8 are starting points for a concurrency sweep, not established optima.

My **provisional engineering target** for a reasonably provisioned 3090 machine is 50,000–120,000 K2 light curves/hour, including preprocessing, once the process and allocation overheads are amortized. I would not budget the production run against that estimate until the first GPU benchmark and a warm-process benchmark are available.

At this scale, even fairly large errors in the throughput estimate translate into relatively small rental costs:

| Sustained throughput | Time for 445,000 light curves | Rental at $0.30/h |
|---:|---:|---:|
| 5,000/h | 89.0 h | $26.70 |
| 10,000/h | 44.5 h | $13.35 |
| 25,000/h | 17.8 h | $5.34 |
| 50,000/h | 8.9 h | $2.67 |
| 80,000/h | 5.6 h | $1.67 |
| 120,000/h | 3.7 h | $1.11 |

These are compute rental costs only, excluding provisioning, storage, network charges, retries, and validation.

That economics matters: **an elaborate CUDA rewrite that saves another $1–3 on a single production run is probably not worth doing.** It becomes more attractive if you expect repeated searches, injection campaigns, inverted light curves, or multiple parameter configurations.

Throughout this answer, “star” means one search job, normally one EPIC/campaign combination, not a unique astrophysical source.

---

# 1. Where the time goes

## 1.1 GPU arithmetic estimate

Your scaling calculation is a reasonable first approximation:

\[
\frac{153254 \times 11682}{3.8\times10^6 \times 214000}
\simeq 0.00220
\]

Therefore:

\[
1.3\ {\rm s}\times0.00220 \simeq 2.86\ {\rm ms/pass}
\]

on a 4090, **if the two workloads scale linearly**.

I would use the following provisional kernel-only estimates:

| GPU | Estimated kernel time/pass | Six passes |
|---|---:|---:|
| RTX 4090 | 3–7 ms | 18–42 ms |
| RTX 3090 | 4–11 ms | 24–66 ms |
| RTX A4000 | 7–20 ms | 42–120 ms |

These are extrapolations, not measurements or guaranteed bounds. In particular:

- Some durations have a phase step below one sample.
- The distribution of events per phase is different.
- K2's much shorter arrays have very different cache behavior.
- The fraction of ambiguous periods requiring dense FP64 refinement may differ substantially.
- Masking across passes can change the refinement workload.
- The 1.3 s Kepler measurement must be from a comparable kernel/configuration for the extrapolation to be meaningful.

One favorable aspect is that a K2 duration's packed input is only about 46 KB, versus approximately 856 KB for a full Kepler packed input. Cache locality could help considerably.

### It is not a conventional streaming-memory workload

The nominal 1.8 billion element visits at four bytes per packed element correspond to about 7.2 GB of logical reads per pass. A 3090's external memory bandwidth is about 936 GB/s.

That does **not** establish a 7.7 ms lower bound: many blocks read the same short input and should hit in cache. Conversely, repeated accesses, phase steps below one, instruction throughput and refinement can make the actual workload larger than the simple element-count model.

Measure kernel time rather than inferring it from advertised memory bandwidth.

---

## 1.2 The actual PCIe traffic is small

For the supplied `src/kfold_cuda_screen.cu`, using the usual CUDA ABI sizes:

| Data | Calculation | Bytes/pass |
|---|---:|---:|
| Original FP32 inputs | 14 × 11,682 × 8 | 1,308,384 |
| Packed FP16 inputs | 14 × 11,682 × 4 | 654,192 |
| `Plan` | 153,254 × 16 | 2,452,064 |
| `Output` | 153,254 × 24 | 3,678,096 |
| **Total** | | **8,092,736** |

That is approximately **8.1 MB/pass**, or **48.6 MB for six passes**.

At effective PCIe bandwidths of 12–25 GB/s, the pure bulk-transfer time is about:

\[
T_{\rm PCIe,6}=1.9\text{–}4.1\ {\rm ms}
\]

There is additional overhead from pageable host memory, staging, DMA setup, synchronization, and the number of individual API calls.

Nevertheless, this calculation substantially weakens the case for making masked-array residency the first optimization. The cost to attack initially is **the number of operations and synchronizations**, not the byte count.

---

## 1.3 Estimated current cost per star

Here is the model I would use before seeing the GPU numbers. It is for a representative six-pass, approximately 3,900-cadence light curve on a rented 3090 machine.

| Component | Estimated wall time/star | Basis |
|---|---:|---|
| Download, one request, not overlapped | 40–300 ms | Network-dependent assumption |
| Python interpreter and imports | 400 ms | Your measurement |
| Actual K2 preprocessing | 80 ms | Your measurement |
| `kr_search` executable startup and dump reads | 2–15 ms | Estimate |
| Whitening and related CPU statistics | 100–220 ms | Your 160 ms measurement, host-dependent |
| Initial CUDA context/module setup | 70–350 ms | Estimate; can be worse |
| CUDA allocations, frees, event management | 10–80 ms | Estimate; strongly driver-dependent |
| Grid construction, host plans, packing, output scanning | 20–80 ms | Estimate |
| GPU kernels | 24–66 ms | Extrapolation |
| Transfers, launches, synchronization overhead | 5–30 ms | Estimate |
| CUDA/process teardown | 5–60 ms | Estimate |
| GPU slot waiting | 0 to several seconds | Depends on contention |

The ranges are not independent, and concurrent execution changes several of them.

For planning purposes, I would initially expect something like **0.8–1.6 seconds per serial end-to-end job**, absent severe network or GPU contention. With many parallel jobs, throughput will improve, but individual job latency can increase considerably.

### Important timing issue in the current program

The printed `whiten_s` is not exclusively whitening:

```c
now_s() - tw0 - fold_s - gpu_wait
```

It includes, among other things:

- Grid construction.
- Period conversion.
- Host allocations in the pass loop.
- Output processing.
- Peak selection.
- Masking.
- Search bookkeeping.

Conversely, `fold_s` includes the entire call to `kfg_fold_periods_screen`, including:

- First-call CUDA initialization.
- Host plan construction.
- Input validation and packing.
- CUDA allocation and deallocation.
- Kernel execution and transfers.

It is therefore entirely possible to observe, for example, `fold_s = 0.25` while total CUDA kernel execution is only 0.035 seconds.

Also, the `ms` printed on the `fold` lines is only for the first pass. It cannot directly be compared with the all-pass `fold_s` without accounting for the subsequent passes.

---

## 1.4 How many passes should you budget?

The 16/24 threshold-exceedance measurement establishes that many stars run **at least two passes**. It does not yet establish that they run six.

If eight stars run one pass and sixteen run six:

\[
\bar P = \frac{8 + 16\times6}{24} = 4.33
\]

If those sixteen instead run only two:

\[
\bar P=1.67
\]

I would collect the actual histogram immediately. The following works on the existing benchmark results:

```bash
awk '
    $1 == "tce" { n++ }
    $1 == "star" {
        hist[n]++
        total += n
        stars++
        n = 0
    }
    END {
        for (i = 0; i <= 6; i++)
            printf "%d passes: %d\n", i, hist[i]+0
        if (stars)
            printf "mean passes: %.3f\n", total/stars
    }
' /root/k2b/out/gpu2/*.txt
```

Use that mean and, ideally, the distribution by campaign when estimating production costs.

---

# 2. Expected throughput with the current code

## 2.1 Model the GPU slot as a service station

Let:

- \(N\) = number of parallel end-to-end jobs.
- \(s\) = `KR_GPU_SLOTS`.
- \(A\) = time outside the GPU lock per job.
- \(H_s\) = mean lock holding time with \(s\) active GPU processes.
- \(L_s\) = mean effective idle handoff delay per slot.
- \(C\) = CPU-seconds consumed per job.
- \(B\) = sustained input bandwidth, in MB/s.
- \(D\) = mean downloaded MB per job.

An approximate throughput ceiling, in jobs/s, is:

\[
X \lesssim \min\left(
\frac{N}{A+H_s},
\frac{s}{H_s+L_s},
\frac{32}{C},
\frac{B}{D},
\frac{1}{G}
\right)
\]

where \(G\) is the GPU's effective exclusive service demand per job.

The last term matters because four CUDA contexts do not give you four GPUs.

Also, \(H_s\) generally **increases** with \(s\), because:

- Kernel execution competes for the same GPU.
- Context creation and module loading can contend.
- GPU memory management operations can serialize.
- The driver must schedule several contexts.
- CPU workers compete for resources and may be descheduled.

A model that simply multiplies single-process GPU throughput by `KR_GPU_SLOTS` will be optimistic.

---

## 2.2 Example numerical forecast

For a concrete, falsifiable example, suppose:

```text
A = 0.75 s
H_s = 0.16 + 0.070*s seconds
```

Here, `A` represents download, Python, whitening and other non-slot work. The illustrative `H_s` assumes 160 ms of per-process overhead and 70 ms of contended/serialized work.

For sufficiently many waiting workers, assume an effective 10 ms idle handoff cost per slot.

That gives:

| `KR_GPU_SLOTS` | Assumed mean lock hold | GPU-slot throughput ceiling | Approximate full-pipeline throughput, N=32 |
|---:|---:|---:|---:|
| 1 | 230 ms | 15,000/h | 15,000/h |
| 2 | 300 ms | 23,200/h | 23,200/h |
| 4 | 440 ms | 32,000/h | 32,000/h |
| 8 | 720 ms | 39,500/h | 39,500/h |

**These are example predictions under stated assumptions, not benchmark results.** In particular, the throughput might flatten at two slots or even decrease at four slots if context and driver contention are substantial.

For a single process, the same model gives:

\[
3600/(0.75+0.23)\simeq3670\ {\rm jobs/h}
\]

At two uncongested processes, approximately 7,000/h.

Before seeing your benchmark, I would consider **10,000–40,000/h** a plausible planning range for the current process-per-star implementation with sufficient CPU parallelism. The actual range could be wider.

### The current benchmark measures something slightly different

`scripts/k2/k2_gpu_bench.sh` runs download, dump and search as separate stages.

Its GPU stage therefore measures search-only throughput, rather than actual end-to-end throughput. This is good for attribution.

For a pipelined production run:

\[
X_{\rm pipeline} \approx
\min(X_{\rm download},X_{\rm dump},X_{\rm search})
\]

subject to shared CPU and memory bandwidth.

For a strictly staged production run:

\[
\frac{1}{X_{\rm staged}} =
\frac{1}{X_{\rm download}}+
\frac{1}{X_{\rm dump}}+
\frac{1}{X_{\rm search}}
\]

Do not use the latter if you are going to overlap the stages.

---

## 2.3 The 200 ms lock is particularly inappropriate for K2

With a 1.3-second Kepler pass, a 200 ms retry period is tolerable. With a 30–100 ms warm K2 fold, it is extremely coarse.

However, do not simply add 100 ms of lost GPU time per star.

If \(q\) waiting processes have independent polling phases, the expected time until the next one wakes after a slot becomes available is approximately:

\[
E[T_{\rm idle}] \approx \frac{200\ {\rm ms}}{q+1}
\]

For example:

| Waiting processes | Expected next wake-up under independent phases |
|---:|---:|
| 1 | 100 ms |
| 3 | 50 ms |
| 7 | 25 ms |
| 15 | 12.5 ms |
| 31 | 6.25 ms |

In practice, workers can synchronize their polling phases, making this worse.

Also distinguish:

- **GPU idle time caused by polling**, which reduces throughput.
- **Per-process waiting time**, which may be very large even while the GPU is fully occupied.

A large mean `gpu_wait_s` alone is not proof that the GPU is underutilized.

---

# 3. Changes ranked by expected return on engineering time

| Rank | Change | Estimated engineering time including basic testing | Expected benefit |
|---:|---|---:|---|
| 1 | Bounded persistent `kr_search` workers, stable GPU assignment, reusable whitening context | 2–4 h | Remove almost all per-star CUDA startup/teardown and polling overhead |
| 2 | Persistent Python dump workers | 0.5–1 h | Approximately 6× dump-stage throughput per CPU |
| 3 | Reuse screen-fold GPU buffers and CUDA events | 1–2 h | Remove most of 1,008 per-star GPU allocation/free operations |
| 4 | Cache period grids, fixed-point periods and screening plans | 2–4 h | Reduce host work and repeated allocation; no test-grid change |
| 5 | Optimize Python bin construction and window selection | 1–3 h | Modest additional preprocessing gain |
| 6 | Pack all durations into upload/output slabs; retain existing separate kernel dispatches initially | 4–8 h | Reduce API and synchronization overhead |
| 7 | Multi-duration kernels and device-resident mask updates | 1–3 days | Potential incremental improvement after the above |
| 8 | Port `k2_dump.py` to C | Several days | Probably poor return; significant numerical-validation burden |
| — | Skip durations or scientifically valid periods | Not recommended | Changes the search |

The first three changes are deliberately conservative. They do not modify the certified interval arithmetic, refinement algorithm, period grid, phase enumeration, tie handling, whitening coefficients, or Python preprocessing mathematics.

---

# 4. Patch 1 — bounded persistent search workers

## Design

Add a separate invocation:

```bash
build/kr_search --k2-batch 7.1 dump1 dump2 dump3 ...
```

The ordinary invocation remains:

```bash
build/kr_search dump1 7.1
```

The batch invocation:

- Processes up to 128 dump directories sequentially.
- Reuses the process and its CUDA context.
- Acquires a GPU slot once, if locking is enabled.
- Keeps the assigned GPU stable for the lifetime of the batch.
- Reuses a whitening context for each distinct `lay.F`.
- Frees per-star storage after every successful search.
- Emits a `k2done` record after each completed job.
- Exits on the first hard search failure.

The last point is intentional. Several existing functions, including `read_f64`, call `exit()` on errors. A design that pretends every failure can be recovered from inside the same process would be misleading.

A production scheduler should treat the completion markers as a committed prefix and retry the remaining jobs, isolating the failing job if necessary.

### Why bounded batches rather than an indefinitely running daemon?

At 128 stars/batch:

- A 200 ms CUDA startup costs just **1.56 ms/star**.
- A 50 ms teardown costs **0.39 ms/star**.
- A memory leak or bad CUDA state cannot persist across the entire campaign.

The supplied files do not include `whiten.h` or `whiten.c`. Consequently, I use only the whitening functions demonstrably available in the supplied code. The cached whitening contexts are deliberately batch-lifetime objects and are reclaimed on process exit. The patch does not invent a `wh_ctx_free` or `wh_layout_free` API.

Before raising the batch limit significantly, inspect `wh_layout_init` for any owning allocations and check that the context really contains the reusable FFTW plans. The supplied use of one context for multiple `wh_star` instances, including injections and rewhitening, is encouraging.

The following three patches are intended to be applied in order. They are source-level patches against the supplied files; I cannot compile or run them here.

```diff
diff --git a/tools/kr_search.cu b/tools/kr_search.cu
--- a/tools/kr_search.cu
+++ b/tools/kr_search.cu
@@ -341,6 +341,19 @@
   return isfinite(best) ? best : NAN;
 }
 
-int main(int argc, char **argv) {
+enum { K2_MAX_BATCH = 128 };
+/* Batch-lifetime contexts. wh_ctx_new depends only on F and the fixed filter. */
+static wh_ctx *k2_ctx(int F) {
+  static int keys[K2_MAX_BATCH], used;
+  static wh_ctx *values[K2_MAX_BATCH];
+  for (int i = 0; i < used; i++)
+    if (keys[i] == F) return values[i];
+  if (used == K2_MAX_BATCH) return NULL;
+  keys[used] = F;
+  values[used] = wh_ctx_new(F, wh_daub12, WH_FILTER_LEN);
+  return values[used++];
+}
+
+static int search_one(int argc, char **argv, int batch) {
   if (argc < 2) { fprintf(stderr, "usage: %s dumpdir [threshold]\n", argv[0]); return 2; }
   const char *dir = argv[1];
@@ -423,4 +436,4 @@
   if (wh_layout_init(&lay, lab, (int)n)) { fprintf(stderr, "%ld: layout failed\n", kic); return 1; }
-  wh_ctx *ctx = wh_ctx_new(lay.F, wh_daub12, WH_FILTER_LEN);
+  wh_ctx *ctx = batch ? k2_ctx(lay.F) : wh_ctx_new(lay.F, wh_daub12, WH_FILTER_LEN);
   wh_star st;
   if (!ctx || wh_star_init(&st, ctx, flux, lab, (int)n, out, ofill, (int)nf)) { fprintf(stderr, "%ld: whitening init failed\n", kic); return 1; }
@@ -568,5 +581,5 @@
   int no_fold = getenv("KR_NO_FOLD") != NULL;
   double gpu_wait = 0;
-  int gpu_fd = no_fold ? -1 : gpu_slot_acquire(&gpu_wait);
+  int gpu_fd = (no_fold || batch) ? -1 : gpu_slot_acquire(&gpu_wait);
   double peak_min = getenv("KR_PEAK_MIN") ? atof(getenv("KR_PEAK_MIN")) : thr;
   if (no_fold) maxpass = 0;
@@ -771,3 +784,38 @@
          n_invalid, n_stat_nonfinite, gpu_wait);
+  if (batch) {
+    wh_star_free(&st);
+    free(fluxm); free(rbuf); free(repl);
+    free(dh_pc); free(dh_lag); free(dh_d); free(dh_k);
+    free(cf); free(nf2); free(pulse); free(c1); free(n1);
+    free(w); free(ch); free(nh); free(wsr_d); free(dp);
+    free(lab); free(out); free(durs);
+    free(flux); free(qlab); free(oind); free(ofill); free(pos);
+    free(gap); free(fill); free(outl); free(disc); free(dp0);
+  }
   return 0;
 }
+
+int main(int argc, char **argv) {
+  if (argc < 2 || strcmp(argv[1], "--k2-batch"))
+    return search_one(argc, argv, 0);
+  if (argc < 4 || argc > 3 + K2_MAX_BATCH ||
+      getenv("KR_DUMP_FOLD") || getenv("KR_INJ_FILE")) {
+    fprintf(stderr, "usage: %s --k2-batch threshold dir... (1..128 dirs; no KR_DUMP_FOLD/KR_INJ_FILE)\n", argv[0]);
+    return 2;
+  }
+  double wait_s;
+  int fd = getenv("KR_NO_FOLD") ? -1 : gpu_slot_acquire(&wait_s);
+  int rc = 0;
+  for (int i = 3; i < argc; i++) {
+    if (!*argv[i] || strlen(argv[i]) > 990) { rc = 2; break; }
+    char *av[] = {argv[0], argv[i], argv[2], NULL};
+    rc = search_one(3, av, 1);
+    if (rc) break;
+    if (ferror(stdout) || printf("k2done %d\n", i - 3) < 0 || fflush(stdout)) {
+      rc = 2;
+      break;
+    }
+  }
+  if (fd >= 0) close(fd);
+  return rc;
+}
```

### How to run it

For a single GPU, with concurrency controlled by the job launcher:

```bash
export CUDA_VISIBLE_DEVICES=0
export KR_GPU_LOCK_DIR=none
export KR_NGPUS=1
export OMP_NUM_THREADS=1

build/kr_search --k2-batch 7.1 \
    /data/dumps/ktwo201367065-c01 \
    /data/dumps/ktwo206103150-c03 \
    /data/dumps/ktwo245950175-c12
```

The output now looks like:

```text
fold ...
peak ...
tce ...
best ...
star ...
k2done 0
fold ...
...
star ...
k2done 1
...
```

The index is zero-based within the input list.

**Do not use EPIC alone as the output key.** The same EPIC can appear in multiple campaigns. Use the input manifest's campaign/job identifier and the completion index.

### Launch several batches concurrently

For benchmarking a directory of existing dumps:

```bash
export CUDA_VISIBLE_DEVICES=0
export KR_GPU_LOCK_DIR=none
export KR_NGPUS=1
export OMP_NUM_THREADS=1

W=/root/k2b
OUT="$W/batch-test"
mkdir -p "$OUT/lists" "$OUT/results"

find "$W/dump" -mindepth 1 -maxdepth 1 -type d |
    LC_ALL=C sort |
    split -l 128 -d -a 5 - "$OUT/lists/list-"

export OUT

find "$OUT/lists" -type f -print0 |
    xargs -0 -r -n 1 -P 4 bash -c '
        set -e
        list=$1
        name=${list##*/}
        mapfile -t dirs < "$list"
        build/kr_search --k2-batch 7.1 "${dirs[@]}" \
            > "$OUT/results/$name.txt" \
            2> "$OUT/results/$name.err"
    ' _
```

In this configuration, `-P 4` is the GPU worker limit. There is no point in launching 32 batch workers and then serializing 28 of them with a lock.

For a production implementation, add recovery based on the number of `k2done` records and use atomic publication of completed results.

### Why this also solves most of the lock problem

A CUDA context belongs to the process/device combination. Closing a `flock` file descriptor does not destroy a CUDA context.

In a persistent worker, releasing and subsequently reacquiring arbitrary GPU slots would be particularly problematic on a multi-GPU machine: the original `gpu_pick_device()` modifies `CUDA_VISIBLE_DEVICES`, which is not a reliable method of changing an already initialized CUDA runtime's device selection.

The patch avoids that problem by fixing the GPU assignment for the entire batch.

For multiple GPUs, I would normally launch an independent worker group per GPU with its own `CUDA_VISIBLE_DEVICES`, rather than relying on dynamic device selection.

---

# 5. Patch 2 — persistent Python dump worker

This is the lowest-risk optimization in the entire project.

Your Python process spends:

\[
\frac{0.4}{0.4+0.08}=83.3\%
\]

of its runtime importing and initializing the interpreter and libraries.

For a batch of 128 light curves:

\[
T_{\rm dump,average}
=0.08+\frac{0.4}{128}
=0.083125\ {\rm s}
\]

That is a **5.77× improvement** in ideal per-process preprocessing throughput without changing a single scientific calculation.

| Python workers | Current theoretical throughput | Persistent theoretical throughput |
|---:|---:|---:|
| 1 | 7,500/h | 45,000/h |
| 2 | 15,000/h | 90,000/h |
| 4 | 30,000/h | 180,000/h |
| 8 | 60,000/h | 360,000/h |

These numbers assume linear CPU scaling and the measured per-star work time. They exclude filesystem and interprocess contention.

The new mode consumes tab-separated records from stdin:

```text
output_directory<TAB>EPIC<TAB>fits_path_1[<TAB>fits_path_2...]
```

It preserves the existing one-shot CLI and calls exactly the same preprocessing function for both modes.

```diff
diff --git a/tools/k2/k2_dump.py b/tools/k2/k2_dump.py
--- a/tools/k2/k2_dump.py
+++ b/tools/k2/k2_dump.py
@@ -178,8 +178,9 @@
-def main():
-    if len(sys.argv) < 4:
+def main(argv=None):
+    argv = sys.argv if argv is None else argv
+    if len(argv) < 4:
         print(__doc__, file=sys.stderr)
         return 2
-    out, epic = sys.argv[1], int(sys.argv[2])
-    files = sys.argv[3:]
+    out, epic = argv[1], int(argv[2])
+    files = argv[3:]
     trim_d = float(os.environ.get("K2_TRIM_START_D", "0.5"))
     knot_d = float(os.environ.get("K2_KNOT_D", "1.5"))
@@ -265,5 +266,25 @@
     return 0
 
 
+def batch():
+    failed = False
+    for i, line in enumerate(sys.stdin, 1):
+        fields = line.rstrip("\r\n").split("\t")
+        try:
+            if len(fields) < 3 or not all(fields):
+                raise ValueError("expected OUTDIR<TAB>EPIC<TAB>FITS[...]")
+            if os.path.lexists(fields[0]):
+                raise FileExistsError(fields[0])
+            rc = main([sys.argv[0], *fields])
+        except Exception as exc:
+            print(f"k2dump row {i}: {exc!r}", file=sys.stderr, flush=True)
+            rc = 2
+        print(f"k2dump_done {i} {rc}", flush=True)
+        failed |= rc != 0
+    return int(failed)
+
+
 if __name__ == "__main__":
+    if sys.argv[1:] == ["--k2-batch"]:
+        sys.exit(batch())
     sys.exit(main())
```

### Example

```bash
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

printf '%s\t%s\t%s\n' \
    /tmp/dump-k2-3 201367065 /data/ktwo201367065-c01_llc.fits \
    /tmp/dump-wasp47 206103150 /data/ktwo206103150-c03_llc.fits |
    python3 tools/k2/k2_dump.py --k2-batch
```

Expected output:

```text
k2dump 201367065 ... ok
k2dump_done 1 0
k2dump 206103150 ... ok
k2dump_done 2 0
```

Multiple FITS files belonging to one campaign/search must be on the **same record**.

The batch mode refuses to reuse an existing output directory. That prevents a failed retry from accidentally exposing a mixture of old and new dump files. For production, create each dump under a temporary name and publish it to the ready queue only after a successful completion record.

### Why I would not port this to C yet

At 100,000 jobs/hour the actual Python work consumes approximately:

\[
100000 \times 0.08 / 3600 = 2.22
\]

CPU cores.

Even allowing for contention, four to six dedicated CPU workers should be sufficient on many machines.

Porting FITS parsing, robust medians, least squares, random gap filling, and the preprocessing logic to C would:

- Require substantial code.
- Introduce a numerical-equivalence problem.
- Potentially require another FITS library, contrary to your dependency constraints.
- Save only a couple of CPU cores at the target throughput.

The Python worker is a much better investment.

---

# 6. Patch 3 — reuse CUDA buffers and events

## 6.1 Why this is worth doing

The current `run()` constructs six `DeviceBuffer` objects and an `EventPair` per call.

At six passes:

```text
84 folds × 6 allocations = 504 cudaMalloc
84 folds × 6 frees       = 504 cudaFree
84 folds × 2 events      = 168 cudaEventCreate
84 folds × 2 events      = 168 cudaEventDestroy
```

Even if the average allocation/free cost were only 10 microseconds:

\[
1008 \times 10\ \mu{\rm s}=10.1\ {\rm ms/star}
\]

At 50 microseconds, it becomes 50.4 ms/star.

Moreover, conventional `cudaFree` can introduce synchronization, and the cost becomes particularly unpleasant with competing CUDA contexts.

The patch below:

- Adds a reusable, thread-local screen workspace.
- Uses grow-only device buffers.
- Reuses the two timing events.
- Enables the cache only in the new K2 batch entry point.
- Explicitly releases the cached CUDA objects before leaving that entry point.
- Allows an A/B comparison using `KR_K2_REUSE=0`.
- Preserves the existing per-call allocation behavior by default for existing entry points.

It does **not** change any GPU kernel or mathematical operation.

```diff
diff --git a/src/kfold_cuda.h b/src/kfold_cuda.h
--- a/src/kfold_cuda.h
+++ b/src/kfold_cuda.h
@@ -21,5 +21,7 @@
 
+/* Opt-in, same thread and CUDA device until disabled. */
+void kfg_screen_reuse(int on);
 #ifdef __cplusplus
 }
 #endif
 #endif
diff --git a/src/kfold_cuda_screen.cu b/src/kfold_cuda_screen.cu
--- a/src/kfold_cuda_screen.cu
+++ b/src/kfold_cuda_screen.cu
@@ -687,4 +687,5 @@
 struct DeviceBuffer {
     T *p = nullptr;
+    size_t capacity = 0;
 
     DeviceBuffer() = default;
@@ -702,6 +703,13 @@
     cudaError_t allocate(size_t n)
     {
+        if (p && capacity >= n) return cudaSuccess;
+        if (p) {
+            cudaError_t rc = cudaFree(p);
+            p = nullptr;
+            if (rc != cudaSuccess) return rc;
+        }
+        capacity = n;
         return cudaMalloc(
             reinterpret_cast<void **>(&p),
             n * sizeof(T));
     }
@@ -718,4 +726,16 @@
         if (b) cudaEventDestroy(b);
     }
 };
+
+struct Workspace {
+    DeviceBuffer<float2> df;
+    DeviceBuffer<__half2> dh;
+    DeviceBuffer<Plan> dp;
+    DeviceBuffer<Output> dout;
+    DeviceBuffer<Candidates> dc;
+    DeviceBuffer<int2> dense;
+    EventPair events;
+};
+
+static thread_local Workspace *saved_workspace = nullptr;
 
@@ -889,10 +909,12 @@
     std::vector<Output> results((size_t)n_periods);
 
-    DeviceBuffer<float2> df;
-    DeviceBuffer<__half2> dh;
-    DeviceBuffer<Plan> dp;
-    DeviceBuffer<Output> dout;
-    DeviceBuffer<Candidates> dc;
-    DeviceBuffer<int2> dense;
+    Workspace local;
+    Workspace &ws = saved_workspace ? *saved_workspace : local;
+    auto &df = ws.df;
+    auto &dh = ws.dh;
+    auto &dp = ws.dp;
+    auto &dout = ws.dout;
+    auto &dc = ws.dc;
+    auto &dense = ws.dense;
 
     int capacity = std::min((int)n_periods, BATCH);
@@ -922,7 +944,7 @@
-    EventPair events;
+    EventPair &events = ws.events;
 
-    CF_CUDA(cudaEventCreate(&events.a));
-    CF_CUDA(cudaEventCreate(&events.b));
+    if (!events.a) CF_CUDA(cudaEventCreate(&events.a));
+    if (!events.b) CF_CUDA(cudaEventCreate(&events.b));
 
     CF_CUDA(cudaEventRecord(events.a));
 
@@ -991,5 +1013,16 @@
 } // namespace certified_fold
 
+extern "C" void kfg_screen_reuse(int on)
+{
+    using namespace certified_fold;
+    if (!on) {
+        delete saved_workspace;
+        saved_workspace = nullptr;
+    } else if (!saved_workspace) {
+        saved_workspace = new (std::nothrow) Workspace;
+    }
+}
+
 extern "C"
 int kfg_fold_periods_screen(
     const float *corr,
diff --git a/tools/kr_search.cu b/tools/kr_search.cu
--- a/tools/kr_search.cu
+++ b/tools/kr_search.cu
@@ -806,4 +806,8 @@
   double wait_s;
   int fd = getenv("KR_NO_FOLD") ? -1 : gpu_slot_acquire(&wait_s);
+#ifndef FOLD_CPU
+  const char *reuse = getenv("KR_K2_REUSE");
+  if (!reuse || atoi(reuse)) kfg_screen_reuse(1);
+#endif
   int rc = 0;
   for (int i = 3; i < argc; i++) {
@@ -817,5 +821,8 @@
     }
   }
+#ifndef FOLD_CPU
+  kfg_screen_reuse(0);
+#endif
   if (fd >= 0) close(fd);
   return rc;
 }
```

### Why the allocation reuse is safe here

Every invocation continues to overwrite:

- The complete active `df` input.
- The complete active `dh` input.
- All active plans.
- All active result entries.

The screening kernel establishes the candidate count and zero-phase information for every period. The refinement kernels only consume the parts of the candidate and dense tables that the screen has marked as meaningful.

Therefore, retaining previous contents of the unused workspace should not change results.

This is also a good reason to run an alternating-input regression test: a long star, a short star, an all-zero or heavily masked input, then the original long star.

The patch retains the existing stream and synchronization behavior. It intentionally does not try to overlap several asynchronous calls using the same workspace.

### One useful detail

Your duration ordering normally starts with 1.5 hours, which has the largest K2 grid. Therefore, for a given star, the first duration will generally allocate close to the maximum required workspace. Subsequent durations should require no additional device allocation.

---

# 7. GPU memory per worker

The `dense` allocation dominates the actual workspace.

For the largest stated K2 duration grid, `np = 29,558`:

| Buffer | Size |
|---|---:|
| `df`: `float2[11682]` | 93,456 B |
| `dh`: `half2[11682]` | 46,728 B |
| `dp`: `Plan[29558]` | 472,928 B |
| `dout`: `Output[29558]` | 709,392 B |
| `dc`: `Candidates[29558]` | 945,856 B |
| `dense`: `int2[29558 × 256]` | 60,534,784 B |
| **Total explicit workspace** | **62,803,144 B ≈ 59.9 MiB** |

The workspaces are not the main VRAM issue. The CUDA contexts, loaded modules, driver allocations, and runtime memory are likely much larger.

For planning, I would initially allow **250–750 MiB per CUDA process including workspace**, then replace that estimate with `nvidia-smi` measurements.

| Processes | At 250 MiB/process | At 750 MiB/process |
|---:|---:|---:|
| 2 | 0.49 GiB | 1.46 GiB |
| 4 | 0.98 GiB | 2.93 GiB |
| 8 | 1.95 GiB | 5.86 GiB |
| 16 | 3.91 GiB | 11.72 GiB |
| 32 | 7.81 GiB | 23.44 GiB |

The context memory depends on GPU, driver, CUDA runtime, module loading and host configuration. Do not treat this allowance as a hardware guarantee.

Measure while all workers have performed at least one fold:

```bash
nvidia-smi \
    --query-compute-apps=pid,process_name,used_gpu_memory \
    --format=csv
```

and:

```bash
nvidia-smi \
    --query-gpu=timestamp,name,memory.used,memory.free,utilization.gpu,power.draw,clocks.sm \
    --format=csv \
    -l 1
```

I would not run 32 CUDA processes just because the machine offers 32 CPU cores.

---

# 8. What I would do about the GPU lock and MPS

## 8.1 Preferred solution: process-count admission control

For persistent workers on a dedicated machine:

```bash
export KR_GPU_LOCK_DIR=none
```

Then run exactly \(W\) GPU worker processes.

That is simpler than maintaining a lock acquisition path, and it gives you a known upper bound on:

- Active CUDA contexts.
- GPU memory.
- Concurrent whitening jobs in the search workers.
- GPU scheduling contention.

My initial sweep would be:

```text
W = 1, 2, 3, 4, 6, 8, 12
```

Stop increasing once throughput plateaus or falls.

With the bounded batch patch, using the existing lock is also acceptable when several independent launchers share the machine. There will only be one acquisition per 128 stars, rather than one per star.

For example, a 100 ms lock delay becomes:

\[
100/128 = 0.78\ {\rm ms/star}
\]

## 8.2 Blocking `flock` for one slot

If you retain the current one-process-per-star design for a while, replacing polling with a blocking lock is reasonable for the special case `n == 1`.

The implementation logic is:

```c
if (n == 1 && getenv("KR_K2_BLOCKING_LOCK")) {
    snprintf(p, sizeof p, "%s/gpu0.lock", dir);

    int fd = open(p, O_RDWR | O_CREAT | O_NOFOLLOW, 0600);
    if (fd < 0) {
        perror(p);
        exit(2);
    }

    while (flock(fd, LOCK_EX) != 0) {
        if (errno == EINTR)
            continue;
        perror(p);
        close(fd);
        exit(2);
    }

    *wait_s = now_s() - t0;
    gpu_pick_device(0);
    return fd;
}
```

Insert this after the existing `char p[1024];` in `gpu_slot_acquire`.

Do **not** make the first lock in a multiple-slot loop blocking. A worker could block on slot zero when slot one is free.

For multiple dynamic slots, I would prefer a real queue, or simply the fixed persistent-worker count, rather than inventing an elaborate filesystem semaphore.

## 8.3 CUDA MPS

MPS is worthwhile as a **later benchmark variant**, not as a prerequisite.

Potential benefits:

- Better interprocess kernel concurrency.
- Less context-switch overhead.
- Better GPU occupancy when several processes submit relatively short kernels.

Potential disadvantages:

- Additional deployment complexity.
- Driver/container restrictions on marketplace machines.
- Different memory accounting.
- Harder failure isolation.
- No improvement if the GPU is already saturated by one process's kernels.
- No elimination of the host-side allocation, packing, grid or Python overhead by itself.

There is no useful universal “maximum number of ordinary CUDA contexts” to assume for these machines. Practical limits depend on resources, drivers and scheduling. MPS also has implementation-dependent client limits.

I would measure ordinary persistent CUDA workers first. If eight workers still leave the GPU intermittently idle and the host has sufficient headroom, try MPS on the same workload.

Do not combine an MPS experiment with other code modifications. You want to know which change produced the speedup.

---

# 9. Next inexpensive optimization: cache grids and plans

This is probably the most attractive follow-up to the three supplied patches.

## 9.1 The current grid allocation is oversized for K2

Every invocation of `grid()` does:

```c
int32_t cap = 1 << 21;
double *p = (double *)xmalloc(cap * sizeof(double));
```

That reserves **16 MiB** for every invocation, even though the largest ordinary K2 duration needs only approximately:

\[
29558\times8=236464\ {\rm bytes}
\]

The unused virtual allocation is not necessarily physically populated, but large repeated allocations can still involve repeated `mmap`/`munmap` activity, allocator bookkeeping, and fresh page faults.

For six passes, the program constructs the same period grid 84 times.

The grid does not depend on:

- The flux.
- The transit mask.
- The whitening results.
- The pass number.
- The measured MES.

It depends only on the configuration and cadence count.

## 9.2 First cache within one search

Store one structure per duration:

```c
typedef struct {
    double *per;
    kf_q *pq;
    int32_t np;
    kf_q step_q;
} duration_grid;
```

Construct it once before the pass loop, or lazily on its first use, and reuse it for all subsequent passes.

For all ordinary K2 durations:

```text
double periods: 153,254 × 8 = 1.23 MB
fixed periods:  153,254 × 8 = 1.23 MB
total:                          2.45 MB
```

Be careful not to retain fourteen 16 MiB virtual allocations for the cache. Shrink the allocations after construction or use a growing allocation with the same hard cap.

For example, the grow-on-demand pattern is:

```c
int32_t cap = 32768;
const int32_t hard_cap = 1 << 21;

double *p = (double *)xmalloc((size_t)cap * sizeof(double));

/* In the existing loop, before p[k++] = P: */
if (k == cap && cap < hard_cap) {
    int32_t next = cap * 2;
    double *q = (double *)realloc(p, (size_t)next * sizeof(double));

    if (!q) {
        free(p);
        fprintf(stderr, "period grid allocation failed\n");
        exit(3);
    }

    p = q;
    cap = next;
}
```

The surrounding loop and cap-failure condition must use `hard_cap`, not the initial capacity.

I would leave the actual floating-point period recurrence exactly as it is. Do not try to derive an algebraically equivalent closed-form period grid; that risks changing which periods are tested.

## 9.3 Cache the screen plans

The corresponding GPU `Plan` array is also unchanged from pass to pass.

A complete cache key must include at least:

```text
n
the fixed-point period array
fixed-point phase step
min_ses
```

For cross-star caching, it is insufficient merely to compare EPIC, campaign or the address of the period buffer. Allocators can reuse an address for completely different data.

Within one search, duration-index ownership makes the lifetime and identity straightforward.

Caching the plans for all durations needs approximately another 2.45 MB of GPU memory per worker. That is negligible.

I would first measure whether host grid and plan construction is a significant part of the warm-worker wall time.

---

# 10. Folding all 14 durations together

## 10.1 Should you do it?

Eventually, perhaps. **Not as the first CUDA change.**

The code is particularly interesting because each ordinary K2 duration fits within one `BATCH`:

```c
constexpr int BATCH = 65536;
```

The largest duration has 29,558 periods.

The current per-pass dispatch is therefore approximately:

```text
14 × screen_kernel
14 × refine_sparse_kernel
14 × refine_dense_kernel
```

or **42 kernel launches/pass**.

Across six passes, that is 252 launches. At 5–20 microseconds of host-side launch overhead, that corresponds to roughly 1.3–5 ms of launch overhead alone.

That is worth optimizing, but it is not the same magnitude as 400 ms of Python startup or a 200 ms CUDA initialization.

There is also an important correctness and design distinction:

**A certified fold cannot simply become one ordinary CUDA kernel launch by concatenating periods.** The current algorithm contains dependent screening and refinement stages. Those stages need an ordering mechanism.

The natural combined implementation has three kernel stages per group, not necessarily one kernel total.

## 10.2 An intermediate design I would implement first

Pack all the durations into contiguous slabs:

```cpp
struct DurationDesc {
    int sample_offset;
    int plan_offset;
    int period_count;
    kf_q step;
    int min_ses;
};
```

Use:

```text
original[14 * nsr]
packed[14 * nsr]
plans[sum_np]
results[sum_np]
```

Perform:

1. One packing operation over all duration inputs.
2. One or a small number of contiguous H2D transfers.
3. Upload the static plan slab once per search.
4. Launch the existing certified screen/refinement sequence separately for each duration, using offsets into the slabs.
5. Submit all durations to one stream without synchronizing after each duration.
6. Copy back the complete results slab once per pass.
7. Run the existing CPU winner selection in the original iteration order.

This already removes most of the API and synchronization overhead without modifying the certified screen itself.

In the existing asynchronous dispatch structure the dense and candidate workspace can also be reused across durations on the **same stream**, because the next duration's screen cannot overwrite the workspace until the previous duration's refinement kernels have completed.

You would need a separate workspace per simultaneously executing stream if you subsequently parallelized the durations.

### Preserve the existing dispatch variants

For your K2 parameters:

\[
{\rm step}=\min(0.05\times d_{\rm hours}\times2.0391251\times3,1)
\]

The step reaches one at approximately 3.27 hours.

Therefore:

- 1.5, 2, 2.5 and 3-hour durations require the general fixed-point phase-step path.
- The remaining ten durations generally use the unit-step path.

A single combined kernel should not accidentally force every duration through the slower general path.

Similarly, the existing selection between 128-thread and 256-thread blocks should be preserved or benchmarked independently.

## 10.3 A fully combined design

If further optimization is justified, group periods by:

```text
(unit step / general step)
(128 threads / 256 threads)
```

or use a per-period duration descriptor and suitable specialization.

Each CTA still owns one period. Conceptually:

```cpp
int global_p = blockIdx.x;
int duration = period_duration[global_p];

const DurationDesc d = desc[duration];

const __half2 *input = packed + d.sample_offset;
const Plan plan = plans[global_p];
```

The corresponding sparse and dense kernels must recover exactly the same duration, step and original-array offset.

The production version should preserve:

- The order of accumulation into `a0` and `a1`.
- The certified bounds.
- The largest lower-bound and second-upper-bound logic.
- The dense ambiguity handling.
- The smallest-lag tie break.
- Exact-reference-order FP64 refinement.
- The original host winner selection order.

I would **not** change any of those in the same patch as the batching change.

### Memory consequence

If a combined batch uses a separate dense record for all 153,254 periods:

\[
153254\times256\times8
=313,864,192\ {\rm bytes}
\]

That is approximately **299 MiB** for the dense table alone.

You can avoid this by retaining a bounded chunk size, as the current code does. With `BATCH=65536`, the maximum dense table remains 128 MiB.

This is another reason to consider the intermediate stream-ordered implementation before a fully flattened dispatch.

---

# 11. Keeping arrays resident between passes

For the normal search with `KR_REWHITEN` off, the masked inputs are monotonically zeroed. That is an attractive optimization opportunity.

However, two details matter.

## 11.1 Keep the FP32 and packed copies consistent

The certified screen uses:

```text
df: original FP32 values for exact refinement
dh: scaled packed FP16 values for screening
```

Both must be updated for each masked sample:

```cpp
original[i] = make_float2(0.0f, 0.0f);
packed[i]   = __floats2half2_rn(0.0f, 0.0f);
```

Updating only the packed representation could allow the exact refinement to use an event that the screen regarded as masked.

## 11.2 Scaling changes when the largest remaining sample is masked

The current implementation computes:

```cpp
int sx = scale_exponent(largest_x);
int sy = scale_exponent(largest_y);
```

on every call.

Masking can remove the largest input. Therefore, retaining the old packed data and only zeroing masked samples is not identical to the current packing behavior.

The original scale may still be suitable for a conservative screening algorithm, but that needs to be demonstrated against the actual certification assumptions, including underflow and the positive-norm clamp.

My preferred first implementation would be:

- Keep original FP32 inputs on the device.
- Compute mask ranges on the CPU using the existing double-precision calculations.
- Transfer integer ranges rather than recomputing boundary decisions using GPU floating-point arithmetic.
- Apply the ranges on the GPU.
- Recompute scales and packing as required, or formally establish that the retained scale is safe.
- Keep the static period plans resident.

Also retain the CPU-side arrays initially, because the existing code uses them for event statistics and masking decisions.

For `KR_REWHITEN`, the assumption that only masked samples change is false. That path must invalidate and rebuild the inputs.

### Maximum likely benefit from residency alone

Ignoring plans and output traffic, all 14 durations' floating-point inputs plus packed inputs occupy about 1.96 MB/pass.

Eliminating five reuploads saves only approximately 9.8 MB/star in bulk PCIe transfers:

\[
9.8\ {\rm MB}/12\ {\rm GB/s}\approx0.82\ {\rm ms}
\]

You may save more from avoiding host packing and API calls, but it is not a compelling standalone bandwidth optimization.

---

# 12. Review of `k2_dump.py`

The Python code is already fairly well vectorized at the data sizes involved. The main opportunities are avoiding startup, reducing repetitive small NumPy operations, and instrumenting numerical corner cases.

## 12.1 `np.linalg.lstsq` is not obviously the primary problem

With approximately 80 days and a three-day decorrelation window:

```text
~27 windows per flux column
× 2 columns
× up to 4 clipping iterations
= ~216 small least-squares solves
```

Each solve has approximately 100–145 observations and 10 columns.

This is small-matrix work. BLAS threading is generally counterproductive here.

Set these variables **before starting Python**, including before the current benchmark's dump stage:

```bash
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

The current benchmark sets `OMP_NUM_THREADS=1` only after dumping. That is too late to control libraries already initialized by the dump subprocesses, and OpenBLAS may use its own environment variable anyway.

### Do not replace `lstsq` with normal equations

The tempting optimization is:

```python
c = np.linalg.solve(A.T @ A, A.T @ yy)
```

I would reject that for this scientific path.

The pointing coordinates may be highly correlated, and the polynomial features can be nearly linearly dependent.

Normal equations square the condition number:

\[
\kappa(A^T A)=\kappa(A)^2
\]

This could change:

- The clipping mask in the next iteration.
- The final decorrelated flux.
- Which of SAP and PDCSAP wins.
- The positive-outlier mask.
- The whitened inputs.
- The final detection and subsequent masking passes.

That is not a float32-rounding-level change.

Retain the existing `np.linalg.lstsq(..., rcond=None)` unless you are willing to revalidate the preprocessing as a changed scientific algorithm.

## 12.2 Instrument poorly conditioned windows

You already pay for the decomposition. The code currently discards its diagnostics:

```python
c, *_ = np.linalg.lstsq(A[keep], yy[keep], rcond=None)
```

For a validation campaign, use:

```python
c, residuals, rank, singular = np.linalg.lstsq(
    A[keep], yy[keep], rcond=None
)

if os.environ.get("K2_NUMERIC_AUDIT"):
    cond = (
        singular[0] / singular[-1]
        if len(singular) and singular[-1] > 0
        else np.inf
    )
    if rank < A.shape[1] or cond > 1e10:
        print(
            f"k2numeric rank={rank} cond={cond:.3g} "
            f"n={int(keep.sum())} t={a:.5f}",
            file=sys.stderr,
        )
```

This does not change the fitted coefficients. It gives you a way to identify whether poorly conditioned fits are frequent enough to warrant scientific investigation.

Do not silently reject or replace such fits in the frozen production configuration.

## 12.3 `baseline()` unnecessarily recomputes constant arrays

Currently:

```python
for _ in range(3):
    edges = np.arange(t[0], t[-1] + knot_d, knot_d)
    idx = np.digitize(t, edges) - 1
```

Neither `edges` nor `idx` depends on the clipping iteration.

Move those two calculations outside the loop:

```python
edges = np.arange(t[0], t[-1] + knot_d, knot_d)
idx = np.digitize(t, edges) - 1

for _ in range(3):
    ...
```

This is a small, numerically neutral optimization.

The larger cost is creating a full-length boolean selection mask for each bin:

```python
m = keep & (idx == b)
```

For approximately 54 bins, three iterations, and two flux columns, this results in approximately 324 full-array boolean scans per star.

Because time is expected to be increasing, you could precompute contiguous bin boundaries and operate on slices. Before doing so, explicitly verify that the selected times are monotonic and preserve the current bin-end semantics.

I would not prioritize this until persistent-worker timing shows that dump work is actually limiting the pipeline.

## 12.4 Things I would audit before processing 445,000 light curves

These are more important than saving another 5 ms in Python.

| Issue | Current behavior | Recommended audit |
|---|---|---|
| Missing pointing data | Falls back to centroid coordinates only when all `p1` values are nonfinite | Count files where `p1` exists but `p2` is unusable |
| Trimmed good-data count | Checks a column both before and after trimming, but parts can disappear during preparation | Record rejected parts and partial campaigns |
| Campaign matching | Checks EPIC, but not explicitly the campaign family for multiple input files | Validate the manifest before grouping files |
| Overlapping segments | Later parts overwrite earlier entries in `flux`, `lab` and `noise` | Check for duplicate and overlapping cadence numbers |
| Missing or extreme cadence identifiers | Array length is derived from the extrema | Validate monotonicity and plausible campaign span before allocation |
| Time fitting | Fits all finite times, not just selected data | Audit the fitted slope and residuals |
| Robust CDPP | Computes running means after compressing good samples, potentially bridging gaps | Preserve for equivalence, but flag stars with extensive fragmentation |
| Least-squares conditioning | Ignores rank/singular values | Log problematic windows |
| Nonfinite detection | Final flux is checked | Also log where nonfinite values arise, rather than just the final failure |
| Gap-fill randomness | Seed is EPIC-based | Preserve exactly; do not change to worker/global RNG |

### Particularly important: campaign grouping

The Python interface supports multiple FITS files belonging to a single campaign, such as the split campaign example in its documentation.

The benchmark's `dump1()` currently processes one FITS file at a time. That is appropriate for a simple performance benchmark, but it must not accidentally become the production grouping policy.

Build a manifest keyed by something like:

```text
(EPIC, canonical campaign, search configuration)
```

with one or more FITS keys attached to each job.

Otherwise, the production run may silently perform a different search from the intended one.

---

# 13. Work that can be skipped without changing the search

## 13.1 Periods longer than half the span are already excluded

Your grid has:

```c
double maxP_d = fmin(
    pow((dur_h / 24.0) / 0.01696, 3),
    (ceil(n_lc / 2.0) - 1.0) / cpd
);
```

For `n_lc = 3894`:

\[
P_{\max} \leq \frac{1946}{48.9390024}
\simeq39.76\ {\rm days}
\]

Thus the suggested half-span cut is already present.

Moreover, the screening planner contains:

```cpp
if (m < min_ses) {
    hp[p] = Plan{P, 0, (int)m};
    continue;
}
```

and when only a prefix of phases could have three events, it calculates the active prefix:

```cpp
active = (last % P) / step + 1;
```

This is exactly the kind of safe pruning you want. Do not duplicate or weaken it.

## 13.2 A small duration grid is not evidence that it can be omitted

The 15-hour duration has approximately 5,272 trial periods. That is:

\[
5272/153254 \simeq 3.44\%
\]

of the trial-period count.

Removing it would not necessarily save even 3.44% of total runtime because whitening, contexts, other passes and fixed overheads remain.

More importantly, that duration can produce the winning signal.

The search explicitly gives longer durations priority on equal MES. Dropping a duration could therefore change the result even when it does not produce a strictly larger MES.

**Keep all fourteen durations.**

## 13.3 Safe cases already handled by the code

The supplied code already handles several useful shortcuts:

- No trial periods fit the grid.
- Invalid whitening duration.
- Too few possible events for a valid phase.
- Phase suffixes necessarily producing zero MES.
- All correlations exactly zero.
- Early termination after the first pass below threshold.

I would leave those intact.

## 13.4 Potential safe future optimizations

A few more opportunities exist without changing the search definition:

- Avoid regenerating unchanged grids and plans.
- Avoid copying or processing minimum MES results on later passes when the caller does not use them, provided the screening/refinement correctness contracts remain intact.
- Precompute invariant counting data for fully unmasked inputs.
- Avoid recomputing diagnostics that are only emitted on pass one.
- Explore the symmetry of the positive/negative dropout statistics, **but only after verifying the actual `wh_statistics` implementation**.

The last option could matter because the program computes six dropout/flare statistics for every duration. It may be a substantial part of the measured 160 ms whitening time.

However, I would not remove half of those calls based solely on the apparent sign symmetry in `kr_search.cu`. I would want to verify the internal normalization, handling of zeros, nonfinite counts and floating-point behavior in `src/whiten.c` first.

---

# 14. How to validate the patches

The present benchmark's agreement check:

```bash
awk '{printf "%.1f %.4f", $4, $5}'
```

on the `best` line is much too weak for these requirements.

It can miss:

- Different winning lags.
- Different later passes.
- Different threshold decisions.
- Different duration winners.
- Different masking histories.
- Differences in non-winning periods.
- Differences masked by decimal rounding.

Use three levels of validation.

## 14.1 Level 1: byte-identical Python dumps

For the same FITS inputs and environment:

```bash
set -e

T=$(mktemp -d)

F=/data/ktwo201367065-c01_llc.fits

python3 tools/k2/k2_dump.py \
    "$T/one" 201367065 "$F"

printf '%s\t%s\t%s\n' \
    "$T/batch" 201367065 "$F" |
    python3 tools/k2/k2_dump.py --k2-batch

diff -r "$T/one" "$T/batch"

echo "dump comparison passed"
```

Repeat with:

- Ordinary single-file campaigns.
- Split campaigns.
- Many gaps.
- High positive-outlier counts.
- SAP-selected and PDCSAP-selected stars.
- Inverted searches if relevant.

The Python patch performs the same arithmetic and initializes a new EPIC-based RNG on every call. I would demand **byte-for-byte identical dump files**, not merely numerical closeness.

## 14.2 Level 2: identical scientific output lines

Save the existing executable before rebuilding:

```bash
cp build/kr_search build/kr_search.original
```

Build the modified version with the same flags as the benchmark:

```bash
mkdir -p build

gcc -O3 -march=native -fopenmp \
    -c src/kfold.c -o build/kfold.o

gcc -O3 -march=native \
    -c src/whiten.c -o build/whiten.o

nvcc -O3 -std=c++17 -arch=native \
    -Xcompiler -fopenmp \
    tools/kr_search.cu \
    src/kfold_cuda.cu \
    src/kfold_cuda_screen.cu \
    build/kfold.o build/whiten.o \
    -o build/kr_search \
    -lgomp -lfftw3

g++ -O3 -march=native -fopenmp -std=c++17 \
    -DFOLD_CPU -x c++ tools/kr_search.cu \
    -x none build/kfold.o build/whiten.o \
    -o build/kr_search_cpu \
    -lfftw3 -lm
```

Do not introduce `--use_fast_math`, `--ftz=true`, or additional floating-point reassociation flags.

Use an output normalization function that removes timings, not scientific results:

```bash
normalize_search() {
    awk '
        $1 == "k2done" { next }

        $1 == "fold" && NF == 11 {
            $11 = "TIME"
        }

        $1 == "star" {
            for (i = 1; i < NF; i++) {
                if ($i == "whiten_s" ||
                    $i == "fold_s" ||
                    $i == "gpu_wait_s")
                    $(i+1) = "TIME"
            }
        }

        { print }
    ' "$1"
}
```

Then compare:

```bash
export KR_GPU_LOCK_DIR=none
export OMP_NUM_THREADS=1

mapfile -t dirs < validation-128.txt

for d in "${dirs[@]}"; do
    build/kr_search.original "$d" 7.1
done > original.txt

KR_K2_REUSE=0 build/kr_search \
    --k2-batch 7.1 "${dirs[@]}" > batch-no-reuse.txt

KR_K2_REUSE=1 build/kr_search \
    --k2-batch 7.1 "${dirs[@]}" > batch-reuse.txt

normalize_search original.txt > original.norm

normalize_search batch-no-reuse.txt > batch-no-reuse.norm
normalize_search batch-reuse.txt > batch-reuse.norm

diff -u original.norm batch-no-reuse.norm
diff -u original.norm batch-reuse.norm
```

Also compare the modified binary's **ordinary single-star mode** against the original. That explicitly tests the frozen Kepler behavior.

For the workspace cache especially, repeat the test with an input order such as:

```text
A, B, A, short-C, long-D, A, B
```

where A and B have substantially different flux distributions or masking histories.

The repeated stars must give the same scientific output every time.

## 14.3 Level 3: compare every period against the CPU reference

The strongest validation is to compare at the `kfg_fold_periods_screen` interface rather than only after `kr_search` has discarded the non-winners.

The following optional validation-only wrapper can be linked using GNU ld's `--wrap` feature. It calls the actual GPU implementation and obtains a CPU reference result on the exact same input arrays, including later-pass masked arrays.

Save as `build/check_screen.cpp`:

```cpp
#include "../src/kfold_cuda.h"

#include <cstdio>
#include <cstdlib>
#include <vector>

extern "C" decltype(kfg_fold_periods_screen)
    __real_kfg_fold_periods_screen;

extern "C"
int __wrap_kfg_fold_periods_screen(
    const float *corr,
    const float *norm2,
    int32_t n,
    const kf_q *periods,
    int32_t np,
    kf_q step,
    int32_t min_ses,
    float *mx,
    kf_q *lx,
    float *mn,
    kf_q *ln,
    float *mean,
    float *frac,
    const kf_hist_spec *hs,
    double *hist,
    double *ms)
{
    // This checker is for kr_search's winners-only calls.
    if (np <= 0 || !mx || !lx || !mn ||
        mean || frac || hs || hist) {
        return __real_kfg_fold_periods_screen(
            corr, norm2, n, periods, np, step, min_ses,
            mx, lx, mn, ln, mean, frac, hs, hist, ms);
    }

    std::vector<float> cpu_max(np), cpu_min(np);
    std::vector<kf_q> cpu_lmax(np), cpu_lmin(np);
    std::vector<kf_q> gpu_lmin(np);

    kf_q *actual_lmin = ln ? ln : gpu_lmin.data();

    int rc = __real_kfg_fold_periods_screen(
        corr, norm2, n, periods, np, step, min_ses,
        mx, lx, mn, actual_lmin,
        nullptr, nullptr, nullptr, nullptr, ms);

    if (rc)
        return rc;

    rc = kf_fold_periods(
        corr, norm2, n, periods, np, step, min_ses,
        cpu_max.data(), cpu_lmax.data(),
        cpu_min.data(), cpu_lmin.data(),
        nullptr, nullptr, nullptr, nullptr);

    if (rc) {
        std::fprintf(stderr, "CPU reference failed\n");
        std::abort();
    }

    for (int i = 0; i < np; ++i) {
        if (mx[i] != cpu_max[i] ||
            mn[i] != cpu_min[i] ||
            lx[i] != cpu_lmax[i] ||
            actual_lmin[i] != cpu_lmin[i]) {

            std::fprintf(
                stderr,
                "FOLD MISMATCH n=%d i=%d P=%lld step=%lld "
                "max=%.9g/%.9g min=%.9g/%.9g "
                "maxlag=%lld/%lld minlag=%lld/%lld\n",
                n, i,
                (long long)periods[i],
                (long long)step,
                mx[i], cpu_max[i],
                mn[i], cpu_min[i],
                (long long)lx[i],
                (long long)cpu_lmax[i],
                (long long)actual_lmin[i],
                (long long)cpu_lmin[i]);

            std::abort();
        }
    }

    return 0;
}
```

Compile the wrapper:

```bash
g++ -O3 -std=c++17 \
    -c build/check_screen.cpp \
    -o build/check_screen.o

nvcc -O3 -std=c++17 -arch=native \
    -Xcompiler -fopenmp \
    tools/kr_search.cu \
    src/kfold_cuda.cu \
    src/kfold_cuda_screen.cu \
    build/kfold.o build/whiten.o \
    build/check_screen.o \
    -Xlinker=--wrap=kfg_fold_periods_screen \
    -o build/kr_search_checked \
    -lgomp -lfftw3
```

Run the checked binary on a representative sample:

```bash
export OMP_NUM_THREADS=4
export KR_GPU_LOCK_DIR=none
export KR_FOLD_SCREEN=1

build/kr_search_checked --k2-batch 7.1 \
    "${dirs[@]}" > checked.txt
```

This validation deliberately uses strict float equality for the extrema and exact integer equality for the lags. If the existing unmodified implementation already has a documented float32 rounding difference on a particular platform, establish that baseline separately before deciding whether to allow an ULP tolerance. Never use a tolerance for the fixed-point lag.

The checked binary is expected to be slow. Do not use it for throughput measurement.

### Validation sample selection

I would include at least:

| Class | Suggested count |
|---|---:|
| Random ordinary K2 curves across campaigns | 100–200 |
| Six-pass detections | 20–50 |
| Mostly masked or highly gapped curves | 20 |
| Short campaigns | 10–20 |
| Split campaigns | 10–20 |
| Known planets | All existing benchmark targets |
| MES close to 7.1 | At least 20 |
| Invalid duration/dropout/nonfinite edge cases | All available |
| Frozen Kepler regression stars | Existing validation suite |

Also run the existing `tools/fold_gpu_check.cu` test on each rented GPU type.

The CPU reference audit is especially important because the supplied screening implementation's unsupported-case fallback can invoke the other GPU fold, which is documented as not bitwise equivalent. Normal K2 periods should be far below the `MAX_EVENTS=4096` limit: at a 0.5-day minimum period, there are only about 160 possible events in an 80-day curve. Any unexpected unsupported-screen fallback on normal K2 inputs deserves investigation.

---

# 15. How I would benchmark the changes

## 15.1 Use the same input list and separate the effects

Run these variants:

| Variant | Search process | GPU workspace | Python |
|---|---|---|---|
| A | Current per-star | Current | Current |
| B | Current per-star | Current | Persistent |
| C | Batch | `KR_K2_REUSE=0` | Persistent |
| D | Batch | `KR_K2_REUSE=1` | Persistent |
| E | D plus cached grids/plans | Reused | Persistent |

This distinguishes:

- Python startup savings.
- CUDA process/context savings.
- GPU allocation savings.
- Further application-level savings.

Do not change kernel tuning variables during this experiment.

## 15.2 Use enough work per concurrency setting

For small GPU kernels, a benchmark with a few dozen stars can be badly dominated by startup, tail effects and clock ramping.

My initial protocol:

```text
Warm-up:        32–64 stars
Measured:       512–2,048 stars
Batch size:     64 or 128
Worker counts:  1, 2, 3, 4, 6, 8, 12
Repeats:        3 if inexpensive
```

Make sure there are enough independent batches for all workers. For example, 512 stars split into four 128-star batches cannot measure eight-worker throughput.

For the high-concurrency sweep, use either a larger input sample or shorter batches.

Use the same star ordering or a fixed randomly shuffled ordering for all variants. This is important because the pass count can vary substantially by campaign and target.

## 15.3 What to measure

At a minimum:

```text
successful search jobs / wall second
wall time per job
CPU seconds per job
passes per job
fold calls per job
kernel milliseconds per job
GPU workspace high-water mark
GPU memory per process
GPU utilization and clocks
CPU throttling and usable core quota
download MB/s
dump jobs/s
failure and non-ok status counts
```

I would add one temporary instrumentation variable in `kr_search` for the total kernel milliseconds:

```c
double kernel_ms_total = 0;
```

Immediately after the existing fold call:

```c
kernel_ms_total += ms;
```

and print it to stderr only under a profiling environment variable:

```c
if (getenv("KR_K2_PROFILE"))
    fprintf(stderr,
            "k2profile %ld kernel_ms %.3f fold_ms %.3f\n",
            kic, kernel_ms_total, 1000.0 * fold_s);
```

Keep in mind that CUDA event elapsed time under context contention can include scheduling effects. The single-worker warm result is the best starting point for estimating actual GPU service demand.

### Interpreting the results

Suppose you measure the following illustrative warm-worker result:

```text
whitening and other CPU work:  160 ms
host fold preparation:          35 ms
GPU kernels:                    35 ms
remaining transfers/API:        10 ms
total:                         240 ms
```

One worker produces:

\[
3600/0.240=15000\ {\rm jobs/h}
\]

Four independent workers could ideally deliver:

\[
4\times15000=60000\ {\rm jobs/h}
\]

The kernel-only throughput ceiling is:

\[
3600/0.035 \simeq103000\ {\rm jobs/h}
\]

Six or eight workers might approach that ceiling, depending on contention.

If, instead, you measure 80 ms of actual GPU kernels per average job, the kernel-only ceiling is 45,000/h; no process-management optimization can overcome that without improving the kernels.

This is why obtaining the warm kernel time is the highest-value next measurement.

---

# 16. CPU, memory, storage and network pitfalls

## 16.1 CPU quotas and oversubscription

A Vast.ai listing advertising 32 CPUs does not necessarily provide 32 full physical cores.

Check:

```bash
nproc
lscpu
cat /sys/fs/cgroup/cpu.max
cat /sys/fs/cgroup/cpu.stat
cat /sys/fs/cgroup/memory.max
```

Pay attention to:

- SMT versus physical cores.
- CPU quota throttling.
- Noisy neighboring containers.
- NUMA placement.
- CPU frequency under sustained load.

The benchmark already checks `cpu.max`, which is good.

On the production GPU path, I would begin with:

```bash
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

At a target of 100,000 jobs/h:

\[
100000/3600 = 27.78\ {\rm jobs/s}
\]

The measured non-startup Python and whitening requirements alone are:

\[
27.78\times(0.08+0.16)=6.67\ {\rm CPU\ cores}
\]

Allowing another 40–100 ms of CPU work per search would bring the total to approximately 8–10 CPU cores, before OS, download, driver and contention overhead.

A genuinely available 16-core host may therefore be adequate once startup overheads have been removed. I would not automatically pay a large premium for 64 CPU cores.

## 16.2 Page cache and small files

Each K2 dump contains twelve files including `meta.txt`. At approximately 445,000 jobs, materializing all of them would create roughly:

```text
445,000 directories
5,340,000 dump files
```

before FITS inputs, logs and result files.

The four full-length arrays:

```text
flux
qlabel
outind
deemph0
```

alone consume:

\[
4\times3894\times8=124608\ {\rm bytes/star}
\]

or approximately 55.5 GB for the whole survey, before the additional arrays and filesystem overhead.

Millions of directories and small files can become a substantial burden on filesystem metadata, inodes and the page cache, particularly on a network-backed or overlay filesystem.

I recommend:

- Local NVMe scratch storage.
- A bounded queue of perhaps 1,000–5,000 ready dumps.
- Immediate deletion of scratch FITS/dump files after durable successful output.
- Large manifest/result shards, rather than millions of retained tiny result files.
- A job-status manifest that permits restart after machine interruption.

At 2,000 ready dumps, the dump payload is only a few hundred MB. Keeping consumption close behind production makes the search reads likely to hit the page cache.

Check inode capacity as well as disk capacity:

```bash
df -h /scratch
df -i /scratch
```

Avoid putting the entire 245 GB input dataset in `/dev/shm`.

## 16.3 S3 bandwidth and request rate

Using your stated total data volume:

\[
245000\ {\rm MB}/445000\simeq0.551\ {\rm MB/job}
\]

This is higher than the nominal 400 KB per FITS, so I would conservatively size production networking against the full 245 GB figure.

| Throughput | Jobs/s | Input MB/s | Approximate network rate |
|---:|---:|---:|---:|
| 25,000/h | 6.94 | 3.82 | 31 Mbps |
| 50,000/h | 13.89 | 7.65 | 61 Mbps |
| 80,000/h | 22.22 | 12.24 | 98 Mbps |
| 100,000/h | 27.78 | 15.29 | 122 Mbps |
| 150,000/h | 41.67 | 22.94 | 184 Mbps |

Even 100,000 jobs/hour is not a particularly high S3 request rate. The likely problems are:

- Geographic distance to the S3 endpoint.
- Host network throttling.
- Per-request TLS and connection setup.
- Temporary errors.
- The machine's shared network path.
- Unanticipated marketplace bandwidth charges.

For example, with 200 ms average request latency and a target of 28 requests/s:

\[
28\times0.2=5.6
\]

requests must be in flight just to cover latency.

I would start at 16–32 concurrent downloads and measure. There is little reason to start hundreds of concurrent requests for this target rate.

Use bounded retries with backoff, write temporary files, and promote only successfully downloaded files. Preserve the object's full manifest identity rather than assuming that an arbitrary basename is globally unique.

### The benchmark has a few production-relevant limitations

In `k2_gpu_bench.sh`:

- It starts a shell and `curl` for every download.
- It starts Python for every FITS.
- It does not isolate stale output directories between repeated runs by default.
- It counts existing dump directories, which can include failed or stale jobs.
- Its CPU comparison only checks a coarsely rounded first-pass winner.
- Later CPU/GPU comparison file globs and `grep` calls will eventually hit shell argument limits on very large runs.

These are acceptable for an initial benchmark over a small list, but I would not run the whole survey through this script without replacing the scheduling/accounting layer.

---

# 17. Choosing between 3090, 4090 and A4000

Do not choose the GPU based solely on advertised FP32 throughput.

This search has:

- CPU preprocessing.
- FP16 input conversions.
- Integer fixed-point arithmetic.
- Warp reductions.
- Shared-memory work.
- Irregular original-array FP64 refinement.
- Driver and synchronization overhead.

A 4090 may execute the actual kernels substantially faster than a 3090 while improving total pipeline throughput by much less.

The correct rental metric is:

\[
\text{jobs per dollar}
=
\frac{\text{sustained successful jobs/hour}}
{\text{rental dollars/hour}}
\]

For example, illustrative only:

| Machine | Sustained throughput | Price | Jobs/$ |
|---|---:|---:|---:|
| A4000 | 45,000/h | $0.20/h | 225,000 |
| 3090 | 75,000/h | $0.28/h | 267,857 |
| 4090 | 105,000/h | $0.48/h | 218,750 |

In this example the 3090 is the best buy, even though the 4090 finishes first.

The break-even test between two machines is simply:

\[
\frac{X_{4090}}{X_{3090}}>
\frac{\$_{4090}}{\$_{3090}}
\]

A $0.48/h 4090 must be more than 1.71× as productive as a $0.28/h 3090 to justify its price on throughput per dollar.

Once you have a production worker configuration, a 10–20 minute controlled measurement on each candidate machine class should be more valuable than further theoretical GPU comparisons.

---

# 18. Recommended implementation sequence

## First session: establish the baseline

1. Finish the current GPU benchmark.
2. Record actual mean pass count.
3. Record `fold_s`, `gpu_wait_s`, first-pass kernel timings and GPU memory.
4. Check single-process versus 2-/4-slot scaling.
5. Check whether screening unexpectedly falls back to another implementation.
6. Verify CPU/GPU scientific agreement at greater precision than the current script.

## Second session: remove lifetime overheads

1. Apply the Python worker patch.
2. Apply the bounded search batch patch.
3. Compare batch versus original scientific outputs.
4. Apply the reusable GPU workspace patch.
5. Compare reuse off/on, including all-period CPU reference checks.
6. Sweep persistent worker counts.
7. Run a few thousand jobs with bounded scratch queues and monitor RSS/VRAM.

## Third session: optimize only the measured bottleneck

- If Python is limiting: optimize the baseline/window scans.
- If host fold preparation is limiting: cache grids and screening plans.
- If synchronization is limiting: implement batched uploads and one result synchronization per pass.
- If actual GPU kernels dominate: revisit kernel dispatch, block sizes and the existing `KR_SCREEN_*` variants.
- If network is limiting: improve placement and connection reuse.
- If none of those are limiting and the run costs only a few dollars: run the survey.

**My expectation is that the first three patches, fixed worker counts, and a bounded download/dump pipeline will capture most of the economically worthwhile improvement without changing the scientific search at all.** The fully resident multi-duration GPU implementation is a good subsequent optimization project, but I would require evidence from the warm-process benchmark before committing to it.
