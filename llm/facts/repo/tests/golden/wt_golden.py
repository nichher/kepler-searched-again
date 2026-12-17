#!/usr/bin/env python3
"""wt_golden.py - Golden accuracy tests comparing C/CUDA ports against wotan 2.1.2.

Ported test harness for wotan 2.1.2 (MIT License, Copyright (c) 2019 Michael Hippke).
Builds libwt_slide.so via gcc, runs wotan.flatten vs wt_flatten (and wt_flatten_batch)
across synthetic Kepler-like light curves and edge cases, and also tests the CUDA CLI
when nvcc and an NVIDIA GPU are available. Exits with status 1 if any relative
difference exceeds 1e-10 or if NaN masks disagree.
"""
from __future__ import print_function, division

import ctypes
import os
import shutil
import subprocess
import sys
import tempfile
import warnings

import numpy as np
import wotan

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TOL = 1e-10

METHODS = [
    ("biweight", 1),
    ("andrewsinewave", 2),
    ("welsch", 3),
    ("median", 5),
    ("mean", 6),
    ("hampelfilt", 9),
    ("huber_psi", 10),
]


def add_limb_darkened_transit(time, flux, t0, period, dur, depth, u1=0.4, u2=0.26):
    """Add a simple quadratic limb-darkened transit dip."""
    phase = ((time - t0 + 0.5 * period) % period) - 0.5 * period
    in_tr = np.abs(phase) < 0.5 * dur
    b = 2.0 * np.abs(phase[in_tr]) / dur  # impact parameter proxy in [0, 1)
    mu = np.sqrt(np.clip(1.0 - b * b, 0.0, 1.0))
    ld = 1.0 - u1 * (1.0 - mu) - u2 * (1.0 - mu) ** 2
    ld_norm = 1.0 - u1 / 3.0 - u2 / 6.0
    flux[in_tr] -= depth * (ld / ld_norm)


def add_box_transit(time, flux, t0, period, dur, depth):
    phase = ((time - t0 + 0.5 * period) % period) - 0.5 * period
    flux[np.abs(phase) < 0.5 * dur] -= depth


def make_cases():
    """Build synthetic Kepler-like light curves and edge cases."""
    rng = np.random.default_rng(42)
    cases = []

    # 1. Kepler 29.4-min long cadence, 4 years, 2% spot variability, box + LD transits,
    #    3 gaps > break_tolerance, NaNs/infs, unsorted chunk, edge_cutoff > 0.
    cad_lc = 29.4 / 1440.0
    t = np.arange(0.0, 4.0 * 365.25, cad_lc)
    keep = ~(((t > 180.0) & (t < 185.0)) |
             ((t > 620.0) & (t < 628.0)) |
             ((t > 1100.0) & (t < 1103.5)))
    t = t[keep].copy()
    f = (1.0
         + 0.02 * np.sin(2.0 * np.pi * t / 13.7)
         + 0.008 * np.cos(2.0 * np.pi * t / 6.85 + 0.5)
         + rng.normal(0.0, 5e-4, size=len(t)))
    add_box_transit(t, f, t0=12.3, period=31.4, dur=0.18, depth=0.004)
    add_limb_darkened_transit(t, f, t0=5.1, period=19.2, dur=0.14, depth=0.0025)
    # Inject NaNs and infs in both time and flux
    f[100:105] = np.nan
    t[500] = np.nan
    f[1000] = np.inf
    t[1500] = -np.inf
    # Unsorted chunk
    chunk = slice(2000, 2250)
    perm = rng.permutation(250)
    t[chunk] = t[chunk][perm]
    f[chunk] = f[chunk][perm]
    cases.append(dict(
        name="kepler_lc_4yr",
        time=t, flux=f, mask=None,
        window=0.75, edge_cutoff=0.1, break_tolerance=-1.0, cval=0.0,
    ))

    # 2. Kepler 29.4-min long cadence, 1 year, 3% spot variability, masked transit,
    #    break_tolerance = 0 (infinity), NaNs.
    t = np.arange(0.0, 365.25, cad_lc)
    keep = ~(((t > 90.0) & (t < 92.0)) | ((t > 240.0) & (t < 244.0)))
    t = t[keep].copy()
    f = (1.0
         + 0.03 * np.sin(2.0 * np.pi * t / 9.3)
         + rng.normal(0.0, 4e-4, size=len(t)))
    add_limb_darkened_transit(t, f, t0=4.0, period=11.5, dur=0.20, depth=0.01)
    # Mask the transit: c_mask uses 0 = masked, 1 = usable
    phase = ((t - 4.0 + 0.5 * 11.5) % 11.5) - 0.5 * 11.5
    c_mask = (np.abs(phase) >= 0.12).astype(np.uint8)
    f[40] = np.nan
    cases.append(dict(
        name="kepler_lc_1yr_masked",
        time=t, flux=f, mask=c_mask,
        window=0.5, edge_cutoff=0.0, break_tolerance=0.0, cval=0.0,
    ))

    # 3. 1-min short cadence, 14 days (~20k points), 1.5% spot variability,
    #    box + LD transits, 2 gaps > break_tolerance.
    cad_sc = 1.0 / 1440.0
    t = np.arange(0.0, 14.0, cad_sc)
    keep = ~(((t > 4.2) & (t < 4.9)) | ((t > 9.5) & (t < 10.3)))
    t = t[keep].copy()
    f = (1.0
         + 0.015 * np.sin(2.0 * np.pi * t / 3.1)
         + rng.normal(0.0, 8e-4, size=len(t)))
    add_box_transit(t, f, t0=1.2, period=2.8, dur=0.08, depth=0.005)
    add_limb_darkened_transit(t, f, t0=0.6, period=1.9, dur=0.06, depth=0.003)
    cases.append(dict(
        name="kepler_sc_1min",
        time=t, flux=f, mask=None,
        window=0.25, edge_cutoff=0.02, break_tolerance=-1.0, cval=0.0,
    ))

    # 4. Edge cases: short segments (< 1 window), single-point segment, constant-flux
    #    segment (MAD == 0), fully masked window, unsorted chunk, NaNs, custom cval,
    #    edge_cutoff > window/2 (clamped to window/2).
    t_seg1 = np.arange(0.0, 0.2, cad_lc)               # shorter than window=0.5
    f_seg1 = 1.0 + 0.01 * np.sin(10.0 * t_seg1) + rng.normal(0.0, 1e-4, len(t_seg1))
    t_seg2 = np.array([5.0])                            # isolated single point
    f_seg2 = np.array([1.005])
    t_seg3 = np.arange(10.0, 14.0, cad_lc)             # constant flux (MAD == 0)
    f_seg3 = np.full(len(t_seg3), 1.25)
    t_seg4 = np.arange(20.0, 26.0, cad_lc)             # normal + fully masked window
    f_seg4 = 1.0 + 0.02 * np.cos(t_seg4) + rng.normal(0.0, 3e-4, len(t_seg4))
    t = np.concatenate([t_seg1, t_seg2, t_seg3, t_seg4])
    f = np.concatenate([f_seg1, f_seg2, f_seg3, f_seg4])
    c_mask = np.ones(len(t), dtype=np.uint8)
    # Fully mask a 1.0-day span inside seg4
    c_mask[(t >= 22.0) & (t <= 23.0)] = 0
    f[3] = np.nan
    # Swap two chunks to make unsorted
    t = np.concatenate([t[50:], t[:50]])
    f = np.concatenate([f[50:], f[:50]])
    c_mask = np.concatenate([c_mask[50:], c_mask[:50]])
    cases.append(dict(
        name="edge_cases",
        time=t, flux=f, mask=c_mask,
        window=0.5, edge_cutoff=0.05, break_tolerance=0.25, cval=0.0,
    ))

    # 5. Edge cutoff clamping (edge_cutoff > window/2) and non-default cval.
    t = np.arange(0.0, 30.0, cad_lc)
    f = 1.0 + 0.015 * np.sin(2.0 * np.pi * t / 5.0) + rng.normal(0.0, 3e-4, len(t))
    cases.append(dict(
        name="clamped_edge_custom_cval",
        time=t, flux=f, mask=None,
        window=0.6, edge_cutoff=0.9, break_tolerance=-1.0, cval=2.5,
    ))

    return cases


def build_shared_lib(tmpdir):
    so_path = os.path.join(tmpdir, "libwt_slide.so")
    src = os.path.join(ROOT, "src", "wt_slide.c")
    cmd = ["gcc", "-std=c99", "-O3", "-fPIC", "-shared", "-fopenmp", src, "-o", so_path, "-lm"]
    subprocess.check_call(cmd)
    lib = ctypes.CDLL(so_path)

    c_dbl_p = ctypes.POINTER(ctypes.c_double)
    c_u8_p = ctypes.POINTER(ctypes.c_uint8)
    c_sz_p = ctypes.POINTER(ctypes.c_size_t)

    lib.wt_flatten.argtypes = [
        c_dbl_p, c_dbl_p, c_u8_p, ctypes.c_size_t,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, c_dbl_p,
    ]
    lib.wt_flatten.restype = ctypes.c_int

    lib.wt_flatten_batch.argtypes = [
        c_dbl_p, c_dbl_p, c_u8_p, ctypes.c_size_t, c_sz_p,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, c_dbl_p,
    ]
    lib.wt_flatten_batch.restype = ctypes.c_int
    return lib


def call_c_flatten(lib, case, method_code):
    t = np.ascontiguousarray(case["time"], dtype=np.float64)
    f = np.ascontiguousarray(case["flux"], dtype=np.float64)
    n = len(t)
    out = np.empty(n, dtype=np.float64)
    if case["mask"] is not None:
        m = np.ascontiguousarray(case["mask"], dtype=np.uint8)
        m_ptr = m.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
    else:
        m_ptr = ctypes.POINTER(ctypes.c_uint8)()

    rc = lib.wt_flatten(
        t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        f.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        m_ptr,
        ctypes.c_size_t(n),
        ctypes.c_double(case["window"]),
        ctypes.c_double(case["edge_cutoff"]),
        ctypes.c_double(case["break_tolerance"]),
        ctypes.c_double(case["cval"]),
        ctypes.c_int(method_code),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if rc != 0:
        raise RuntimeError("wt_flatten returned %d" % rc)
    return out


def call_c_batch(lib, cases, method_code, window, edge_cutoff, break_tolerance, cval):
    ts = [np.ascontiguousarray(c["time"], dtype=np.float64) for c in cases]
    fs = [np.ascontiguousarray(c["flux"], dtype=np.float64) for c in cases]
    ms = [np.ascontiguousarray(c["mask"], dtype=np.uint8) if c["mask"] is not None
          else np.ones(len(c["time"]), dtype=np.uint8) for c in cases]
    offsets = np.zeros(len(cases) + 1, dtype=np.uintp)
    for i, t in enumerate(ts):
        offsets[i + 1] = offsets[i] + len(t)
    t_all = np.ascontiguousarray(np.concatenate(ts), dtype=np.float64)
    f_all = np.ascontiguousarray(np.concatenate(fs), dtype=np.float64)
    m_all = np.ascontiguousarray(np.concatenate(ms), dtype=np.uint8)
    out = np.empty(len(t_all), dtype=np.float64)
    rc = lib.wt_flatten_batch(
        t_all.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        f_all.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        m_all.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        ctypes.c_size_t(len(cases)),
        offsets.ctypes.data_as(ctypes.POINTER(ctypes.c_size_t)),
        ctypes.c_double(window),
        ctypes.c_double(edge_cutoff),
        ctypes.c_double(break_tolerance),
        ctypes.c_double(cval),
        ctypes.c_int(method_code),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if rc != 0:
        raise RuntimeError("wt_flatten_batch returned %d" % rc)
    return out, offsets


def call_wotan(case, method_name):
    bt = None if case["break_tolerance"] < 0 else case["break_tolerance"]
    cv = None if case["cval"] <= 0 else case["cval"]
    # wotan.flatten uses True = masked; C/running_segment uses 0 = masked.
    py_mask = None if case["mask"] is None else (case["mask"] == 0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, trend = wotan.flatten(
            case["time"],
            case["flux"],
            window_length=case["window"],
            edge_cutoff=case["edge_cutoff"],
            break_tolerance=bt,
            cval=cv,
            return_trend=True,
            method=method_name,
            mask=py_mask,
        )
    return trend


def compare_arrays(a, b):
    nan_a = np.isnan(a)
    nan_b = np.isnan(b)
    if not np.array_equal(nan_a, nan_b):
        n_diff = int(np.count_nonzero(nan_a != nan_b))
        return float("inf"), "NaN mask mismatch (%d points)" % n_diff
    valid = ~nan_a
    if not np.any(valid):
        return 0.0, "ok (all NaN)"
    denom = np.maximum(np.abs(b[valid]), 1e-15)
    rel = np.max(np.abs(a[valid] - b[valid]) / denom)
    return float(rel), "ok"


def gpu_available():
    if shutil.which("nvcc") is None or shutil.which("nvidia-smi") is None:
        return False
    try:
        r = subprocess.run(["nvidia-smi", "-L"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return r.returncode == 0 and b"GPU " in r.stdout
    except OSError:
        return False


def run_cuda_tests(tmpdir, cases, c_results):
    cuda_bin = os.path.join(tmpdir, "wt_detrend_cuda")
    cmd = [
        "nvcc", "-O3", "-arch=native",
        os.path.join(ROOT, "src", "wt_slide.c"),
        os.path.join(ROOT, "src", "wt_slide_cuda.cu"),
        os.path.join(ROOT, "tools", "wt_detrend_cuda.cu"),
        "-o", cuda_bin,
    ]
    print("\nBuilding CUDA tool for GPU verification...")
    subprocess.check_call(cmd)

    failed = False
    print("\n%-26s %-16s %12s  %s" % ("CASE (CUDA vs C)", "METHOD", "MAX_REL_DIFF", "STATUS"))
    print("-" * 68)
    for case in cases:
        in_csv = os.path.join(tmpdir, case["name"] + ".csv")
        m_arr = case["mask"] if case["mask"] is not None else np.ones(len(case["time"]), dtype=np.uint8)
        with open(in_csv, "w") as fp:
            fp.write("time,flux,mask\n")
            for tv, fv, mv in zip(case["time"], case["flux"], m_arr):
                fp.write("%.17g,%.17g,%d\n" % (tv, fv, int(mv)))

        for mname, mcode in METHODS:
            out_csv = os.path.join(tmpdir, "%s_%s_cuda.csv" % (case["name"], mname))
            run_cmd = [
                cuda_bin,
                "--method", mname,
                "--window", repr(case["window"]),
                "--edge-cutoff", repr(case["edge_cutoff"]),
                "--break-tolerance", repr(case["break_tolerance"]),
                "--cval", repr(case["cval"]),
                "--output", out_csv,
                in_csv,
            ]
            subprocess.check_call(run_cmd)
            data = np.loadtxt(out_csv, delimiter=",", skiprows=1)
            cuda_trend = data[:, 2]
            c_trend = c_results[(case["name"], mname)]
            rel, msg = compare_arrays(cuda_trend, c_trend)
            ok = rel <= TOL
            if not ok:
                failed = True
            print("%-26s %-16s %12.3e  %s" % (
                case["name"], mname, rel, "PASS" if ok else "FAIL (" + msg + ")"))
    return failed


def main():
    cases = make_cases()
    failed = False
    c_results = {}

    with tempfile.TemporaryDirectory(prefix="wt_golden_") as tmpdir:
        lib = build_shared_lib(tmpdir)

        print("%-26s %-16s %12s  %s" % ("CASE (C vs wotan)", "METHOD", "MAX_REL_DIFF", "STATUS"))
        print("-" * 68)
        for case in cases:
            for mname, mcode in METHODS:
                w_trend = call_wotan(case, mname)
                c_trend = call_c_flatten(lib, case, mcode)
                c_results[(case["name"], mname)] = c_trend
                rel, msg = compare_arrays(c_trend, w_trend)
                ok = rel <= TOL
                if not ok:
                    failed = True
                print("%-26s %-16s %12.3e  %s" % (
                    case["name"], mname, rel, "PASS" if ok else "FAIL (" + msg + ")"))

        # Verify wt_flatten_batch matches wt_flatten bit-for-bit across all cases
        print("\nVerifying wt_flatten_batch against wt_flatten...")
        for mname, mcode in METHODS:
            b_out, offsets = call_c_batch(lib, cases, mcode, 0.5, 0.05, -1.0, 0.0)
            max_rel = 0.0
            for idx, case in enumerate(cases):
                c_single = call_c_flatten(
                    lib,
                    dict(time=case["time"], flux=case["flux"], mask=case["mask"],
                         window=0.5, edge_cutoff=0.05, break_tolerance=-1.0, cval=0.0),
                    mcode,
                )
                c_slice = b_out[offsets[idx]:offsets[idx + 1]]
                rel, msg = compare_arrays(c_slice, c_single)
                max_rel = max(max_rel, rel)
            ok = max_rel <= TOL
            if not ok:
                failed = True
            print("  batch %-16s max_rel=%.3e  %s" % (mname, max_rel, "PASS" if ok else "FAIL"))

        if gpu_available():
            if run_cuda_tests(tmpdir, cases, c_results):
                failed = True
        else:
            print("\nCUDA/GPU not detected; skipping CUDA comparison.")

    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
