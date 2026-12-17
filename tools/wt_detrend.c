/* wt_detrend.c - Command-line sliding time-window detrender (C99 + OpenMP).
 *
 * Uses wt_slide.c, ported from wotan 2.1.2 (MIT License, Copyright (c) 2019 Michael Hippke).
 */
#define _POSIX_C_SOURCE 200809L
#include "../src/wt_slide.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef _OPENMP
#include <omp.h>
#endif

static void usage(const char *prog) {
  fprintf(stderr,
          "Usage: %s [options] <input.csv>\n"
          "\n"
          "Input format: CSV with columns time,flux[,mask] (optional header line).\n"
          "  mask column: 1 = usable, 0 = masked (default: 1 if omitted).\n"
          "  Use '-' as input filename to read from stdin.\n"
          "Output format: CSV with header time,flux,trend,flat (flat = flux / trend).\n"
          "\n"
          "Options:\n"
          "  --method <name|code>     biweight (1), andrewsinewave (2), welsch (3),\n"
          "                           median (5), mean (6), hampelfilt (9), huber_psi (10)\n"
          "                           [default: biweight]\n"
          "  --window <float>         Window length in time units [default: 0.5]\n"
          "  --edge-cutoff <float>    Edge cutoff in time units [default: 0.0]\n"
          "  --break-tolerance <f>    Gap split threshold (<0: window/2, 0: inf) [default: -1]\n"
          "  --cval <float>           Tuning parameter (<=0: method default) [default: 0]\n"
          "  --threads <int>          OpenMP thread count (0: default) [default: 0]\n"
          "  --output <path>          Output CSV path [default: stdout]\n"
          "  --bench <N>              Benchmark N repeats and print points/sec to stderr\n"
          "  -h, --help               Show this help message\n",
          prog);
}

static int parse_method(const char *s) {
  if (strcmp(s, "biweight") == 0 || strcmp(s, "1") == 0) return WT_METHOD_BIWEIGHT;
  if (strcmp(s, "andrewsinewave") == 0 || strcmp(s, "2") == 0) return WT_METHOD_ANDREWSINEWAVE;
  if (strcmp(s, "welsch") == 0 || strcmp(s, "3") == 0) return WT_METHOD_WELSCH;
  if (strcmp(s, "median") == 0 || strcmp(s, "5") == 0) return WT_METHOD_MEDIAN;
  if (strcmp(s, "mean") == 0 || strcmp(s, "6") == 0) return WT_METHOD_MEAN;
  if (strcmp(s, "hampelfilt") == 0 || strcmp(s, "9") == 0) return WT_METHOD_HAMPELFILT;
  if (strcmp(s, "huber_psi") == 0 || strcmp(s, "10") == 0) return WT_METHOD_HUBER_PSI;
  return -1;
}

static double wall_seconds(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int read_csv(FILE *fp, double **time_out, double **flux_out,
                    unsigned char **mask_out, size_t *n_out) {
  size_t cap = 4096, n = 0;
  double *t = (double *)malloc(cap * sizeof(double));
  double *f = (double *)malloc(cap * sizeof(double));
  unsigned char *m = (unsigned char *)malloc(cap * sizeof(unsigned char));
  if (!t || !f || !m) {
    free(t); free(f); free(m);
    return -1;
  }

  char line[1024];
  int first_line = 1;
  while (fgets(line, sizeof(line), fp)) {
    char *p = line;
    while (*p && isspace((unsigned char)*p)) p++;
    if (*p == '\0' || *p == '#') continue;

    char *end1 = NULL;
    double tv = strtod(p, &end1);
    if (end1 == p) {
      if (first_line) { first_line = 0; continue; } /* skip header */
      free(t); free(f); free(m);
      return -1;
    }
    first_line = 0;
    while (*end1 && (*end1 == ',' || isspace((unsigned char)*end1))) end1++;
    char *end2 = NULL;
    double fv = strtod(end1, &end2);
    if (end2 == end1) {
      free(t); free(f); free(m);
      return -1;
    }
    unsigned char mv = 1;
    while (*end2 && (*end2 == ',' || isspace((unsigned char)*end2))) end2++;
    if (*end2 != '\0') {
      char *end3 = NULL;
      double md = strtod(end2, &end3);
      if (end3 != end2) mv = (md != 0.0) ? 1 : 0;
    }

    if (n == cap) {
      cap *= 2;
      double *nt = (double *)realloc(t, cap * sizeof(double));
      double *nf = (double *)realloc(f, cap * sizeof(double));
      unsigned char *nm = (unsigned char *)realloc(m, cap * sizeof(unsigned char));
      if (!nt || !nf || !nm) {
        free(nt ? nt : t); free(nf ? nf : f); free(nm ? nm : m);
        return -1;
      }
      t = nt; f = nf; m = nm;
    }
    t[n] = tv;
    f[n] = fv;
    m[n] = mv;
    n++;
  }

  *time_out = t;
  *flux_out = f;
  *mask_out = m;
  *n_out = n;
  return 0;
}

int main(int argc, char **argv) {
  int method = WT_METHOD_BIWEIGHT;
  double window = 0.5;
  double edge_cutoff = 0.0;
  double break_tolerance = -1.0;
  double cval = 0.0;
  int threads = 0;
  int bench = 0;
  const char *in_path = NULL;
  const char *out_path = NULL;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
      usage(argv[0]);
      return 0;
    } else if (strcmp(argv[i], "--method") == 0 && i + 1 < argc) {
      method = parse_method(argv[++i]);
      if (method < 0) {
        fprintf(stderr, "Unknown method: %s\n", argv[i]);
        return 1;
      }
    } else if (strcmp(argv[i], "--window") == 0 && i + 1 < argc) {
      window = strtod(argv[++i], NULL);
    } else if (strcmp(argv[i], "--edge-cutoff") == 0 && i + 1 < argc) {
      edge_cutoff = strtod(argv[++i], NULL);
    } else if (strcmp(argv[i], "--break-tolerance") == 0 && i + 1 < argc) {
      break_tolerance = strtod(argv[++i], NULL);
    } else if (strcmp(argv[i], "--cval") == 0 && i + 1 < argc) {
      cval = strtod(argv[++i], NULL);
    } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
      threads = atoi(argv[++i]);
    } else if (strcmp(argv[i], "--output") == 0 && i + 1 < argc) {
      out_path = argv[++i];
    } else if (strcmp(argv[i], "--bench") == 0 && i + 1 < argc) {
      bench = atoi(argv[++i]);
    } else if (argv[i][0] != '-' || strcmp(argv[i], "-") == 0) {
      in_path = argv[i];
    } else {
      fprintf(stderr, "Unknown option: %s\n", argv[i]);
      usage(argv[0]);
      return 1;
    }
  }

  if (!in_path) {
    usage(argv[0]);
    return 1;
  }

#ifdef _OPENMP
  if (threads > 0) omp_set_num_threads(threads);
#else
  (void)threads;
#endif

  FILE *in_fp = (strcmp(in_path, "-") == 0) ? stdin : fopen(in_path, "r");
  if (!in_fp) {
    perror(in_path);
    return 1;
  }

  double *t = NULL, *f = NULL;
  unsigned char *m = NULL;
  size_t n = 0;
  if (read_csv(in_fp, &t, &f, &m, &n) != 0 || n == 0) {
    fprintf(stderr, "Failed to read input CSV: %s\n", in_path);
    if (in_fp != stdin) fclose(in_fp);
    free(t); free(f); free(m);
    return 1;
  }
  if (in_fp != stdin) fclose(in_fp);

  double *trend = (double *)malloc(n * sizeof(double));
  if (!trend) {
    fprintf(stderr, "Out of memory\n");
    free(t); free(f); free(m);
    return 1;
  }

  int rc = wt_flatten(t, f, m, n, window, edge_cutoff, break_tolerance, cval, method, trend);
  if (rc != WT_OK) {
    fprintf(stderr, "wt_flatten failed with code %d\n", rc);
    free(trend); free(t); free(f); free(m);
    return 1;
  }

  if (bench > 0) {
    double t0 = wall_seconds();
    for (int r = 0; r < bench; r++) {
      rc = wt_flatten(t, f, m, n, window, edge_cutoff, break_tolerance, cval, method, trend);
      if (rc != WT_OK) {
        fprintf(stderr, "wt_flatten failed during bench with code %d\n", rc);
        free(trend); free(t); free(f); free(m);
        return 1;
      }
    }
    double dt = wall_seconds() - t0;
    double pts_per_sec = ((double)n * (double)bench) / (dt > 0.0 ? dt : 1e-12);
    fprintf(stderr, "bench: %d repeats x %zu points in %.4f s (%.3e points/s)\n",
            bench, n, dt, pts_per_sec);
  }

  if (bench <= 0 || out_path != NULL) {
    FILE *out_fp = out_path ? fopen(out_path, "w") : stdout;
    if (!out_fp) {
      perror(out_path);
      free(trend); free(t); free(f); free(m);
      return 1;
    }
    fprintf(out_fp, "time,flux,trend,flat\n");
    for (size_t i = 0; i < n; i++) {
      double flat = f[i] / trend[i];
      fprintf(out_fp, "%.17g,%.17g,%.17g,%.17g\n", t[i], f[i], trend[i], flat);
    }
    if (out_fp != stdout) fclose(out_fp);
  }

  free(trend);
  free(t);
  free(f);
  free(m);
  return 0;
}
