/* wt_detrend_cuda.cu - Command-line CUDA batch sliding time-window detrender (FP64).
 *
 * Uses wt_slide_cuda.cu, ported from wotan 2.1.2 (MIT License, Copyright (c) 2019 Michael Hippke).
 */
#define _POSIX_C_SOURCE 200809L
#include "../src/wt_slide_cuda.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static void usage(const char *prog) {
  fprintf(stderr,
          "Usage: %s [options] <input1.csv> [input2.csv ...]\n"
          "\n"
          "Input formats:\n"
          "  1) One or more per-star CSV files with columns: time,flux[,mask]\n"
          "  2) A single multi-star CSV file with --multi-star and columns: star,time,flux[,mask]\n"
          "     (rows grouped contiguously by star ID).\n"
          "  mask column: 1 = usable, 0 = masked (default: 1 if omitted).\n"
          "Output format:\n"
          "  Single star (1 file, no --multi-star): time,flux,trend,flat\n"
          "  Multiple stars:                        star,time,flux,trend,flat\n"
          "\n"
          "Options:\n"
          "  --method <name|code>     biweight (1), andrewsinewave (2), welsch (3),\n"
          "                           median (5), mean (6), hampelfilt (9), huber_psi (10)\n"
          "                           [default: biweight]\n"
          "  --window <float>         Window length in time units [default: 0.5]\n"
          "  --edge-cutoff <float>    Edge cutoff in time units [default: 0.0]\n"
          "  --break-tolerance <f>    Gap split threshold (<0: window/2, 0: inf) [default: -1]\n"
          "  --cval <float>           Tuning parameter (<=0: method default) [default: 0]\n"
          "  --multi-star             Input is a single CSV with columns star,time,flux[,mask]\n"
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

typedef struct {
  double *time;
  double *flux;
  unsigned char *mask;
  size_t n;
  size_t cap;
  size_t *offset;
  long *star_id;
  size_t nstar;
  size_t star_cap;
} batch_buf;

static int batch_push_point(batch_buf *b, double tv, double fv, unsigned char mv) {
  if (b->n == b->cap) {
    size_t ncap = b->cap ? b->cap * 2 : 4096;
    double *nt = (double *)realloc(b->time, ncap * sizeof(double));
    double *nf = (double *)realloc(b->flux, ncap * sizeof(double));
    unsigned char *nm = (unsigned char *)realloc(b->mask, ncap * sizeof(unsigned char));
    if (!nt || !nf || !nm) {
      if (nt) b->time = nt;
      if (nf) b->flux = nf;
      if (nm) b->mask = nm;
      return -1;
    }
    b->time = nt;
    b->flux = nf;
    b->mask = nm;
    b->cap = ncap;
  }
  b->time[b->n] = tv;
  b->flux[b->n] = fv;
  b->mask[b->n] = mv;
  b->n++;
  return 0;
}

static int batch_push_star(batch_buf *b, long sid, size_t start_off) {
  if (b->nstar + 2 > b->star_cap) {
    size_t ncap = b->star_cap ? b->star_cap * 2 : 64;
    size_t *no = (size_t *)realloc(b->offset, ncap * sizeof(size_t));
    long *ni = (long *)realloc(b->star_id, ncap * sizeof(long));
    if (!no || !ni) {
      if (no) b->offset = no;
      if (ni) b->star_id = ni;
      return -1;
    }
    b->offset = no;
    b->star_id = ni;
    b->star_cap = ncap;
  }
  b->offset[b->nstar] = start_off;
  b->star_id[b->nstar] = sid;
  b->nstar++;
  b->offset[b->nstar] = b->n;
  return 0;
}

static void batch_free(batch_buf *b) {
  free(b->time);
  free(b->flux);
  free(b->mask);
  free(b->offset);
  free(b->star_id);
  memset(b, 0, sizeof(*b));
}

static int append_star_csv(FILE *fp, batch_buf *b, long sid) {
  size_t start_off = b->n;
  char line[1024];
  int first_line = 1;
  while (fgets(line, sizeof(line), fp)) {
    char *p = line;
    while (*p && isspace((unsigned char)*p)) p++;
    if (*p == '\0' || *p == '#') continue;

    char *end1 = NULL;
    double tv = strtod(p, &end1);
    if (end1 == p) {
      if (first_line) { first_line = 0; continue; }
      return -1;
    }
    first_line = 0;
    while (*end1 && (*end1 == ',' || isspace((unsigned char)*end1))) end1++;
    char *end2 = NULL;
    double fv = strtod(end1, &end2);
    if (end2 == end1) return -1;

    unsigned char mv = 1;
    while (*end2 && (*end2 == ',' || isspace((unsigned char)*end2))) end2++;
    if (*end2 != '\0') {
      char *end3 = NULL;
      double md = strtod(end2, &end3);
      if (end3 != end2) mv = (md != 0.0) ? 1 : 0;
    }
    if (batch_push_point(b, tv, fv, mv) != 0) return -1;
  }
  return batch_push_star(b, sid, start_off);
}

static int read_multistar_csv(FILE *fp, batch_buf *b) {
  char line[1024];
  int first_line = 1;
  int have_star = 0;
  long cur_sid = 0;
  size_t cur_start = 0;

  while (fgets(line, sizeof(line), fp)) {
    char *p = line;
    while (*p && isspace((unsigned char)*p)) p++;
    if (*p == '\0' || *p == '#') continue;

    char *end0 = NULL;
    long sid = strtol(p, &end0, 10);
    if (end0 == p) {
      if (first_line) { first_line = 0; continue; }
      return -1;
    }
    first_line = 0;
    while (*end0 && (*end0 == ',' || isspace((unsigned char)*end0))) end0++;
    char *end1 = NULL;
    double tv = strtod(end0, &end1);
    if (end1 == end0) return -1;
    while (*end1 && (*end1 == ',' || isspace((unsigned char)*end1))) end1++;
    char *end2 = NULL;
    double fv = strtod(end1, &end2);
    if (end2 == end1) return -1;

    unsigned char mv = 1;
    while (*end2 && (*end2 == ',' || isspace((unsigned char)*end2))) end2++;
    if (*end2 != '\0') {
      char *end3 = NULL;
      double md = strtod(end2, &end3);
      if (end3 != end2) mv = (md != 0.0) ? 1 : 0;
    }

    if (!have_star) {
      cur_sid = sid;
      cur_start = b->n;
      have_star = 1;
    } else if (sid != cur_sid) {
      if (batch_push_star(b, cur_sid, cur_start) != 0) return -1;
      cur_sid = sid;
      cur_start = b->n;
    }
    if (batch_push_point(b, tv, fv, mv) != 0) return -1;
  }
  if (have_star) {
    if (batch_push_star(b, cur_sid, cur_start) != 0) return -1;
  }
  return 0;
}

int main(int argc, char **argv) {
  int method = WT_METHOD_BIWEIGHT;
  double window = 0.5;
  double edge_cutoff = 0.0;
  double break_tolerance = -1.0;
  double cval = 0.0;
  int multi_star = 0;
  int bench = 0;
  const char *out_path = NULL;

  const char **in_paths = (const char **)malloc((size_t)argc * sizeof(char *));
  if (!in_paths) return 1;
  int n_files = 0;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
      usage(argv[0]);
      free(in_paths);
      return 0;
    } else if (strcmp(argv[i], "--method") == 0 && i + 1 < argc) {
      method = parse_method(argv[++i]);
      if (method < 0) {
        fprintf(stderr, "Unknown method: %s\n", argv[i]);
        free(in_paths);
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
    } else if (strcmp(argv[i], "--multi-star") == 0) {
      multi_star = 1;
    } else if (strcmp(argv[i], "--output") == 0 && i + 1 < argc) {
      out_path = argv[++i];
    } else if (strcmp(argv[i], "--bench") == 0 && i + 1 < argc) {
      bench = atoi(argv[++i]);
    } else if (argv[i][0] != '-') {
      in_paths[n_files++] = argv[i];
    } else {
      fprintf(stderr, "Unknown option: %s\n", argv[i]);
      usage(argv[0]);
      free(in_paths);
      return 1;
    }
  }

  if (n_files == 0) {
    usage(argv[0]);
    free(in_paths);
    return 1;
  }

  batch_buf b;
  memset(&b, 0, sizeof(b));

  if (multi_star) {
    FILE *fp = fopen(in_paths[0], "r");
    if (!fp) {
      perror(in_paths[0]);
      free(in_paths);
      return 1;
    }
    int r = read_multistar_csv(fp, &b);
    fclose(fp);
    if (r != 0 || b.nstar == 0 || b.n == 0) {
      fprintf(stderr, "Failed to read multi-star CSV: %s\n", in_paths[0]);
      batch_free(&b);
      free(in_paths);
      return 1;
    }
  } else {
    for (int f = 0; f < n_files; f++) {
      FILE *fp = fopen(in_paths[f], "r");
      if (!fp) {
        perror(in_paths[f]);
        batch_free(&b);
        free(in_paths);
        return 1;
      }
      int r = append_star_csv(fp, &b, (long)f);
      fclose(fp);
      if (r != 0) {
        fprintf(stderr, "Failed to read CSV: %s\n", in_paths[f]);
        batch_free(&b);
        free(in_paths);
        return 1;
      }
    }
    if (b.nstar == 0 || b.n == 0) {
      fprintf(stderr, "No data loaded.\n");
      batch_free(&b);
      free(in_paths);
      return 1;
    }
  }
  free(in_paths);

  double *trend = (double *)malloc(b.n * sizeof(double));
  if (!trend) {
    fprintf(stderr, "Out of memory\n");
    batch_free(&b);
    return 1;
  }

  int rc = wt_flatten_batch_cuda(b.time, b.flux, b.mask, b.nstar, b.offset,
                                 window, edge_cutoff, break_tolerance, cval, method, trend);
  if (rc != WT_OK) {
    fprintf(stderr, "wt_flatten_batch_cuda failed with code %d\n", rc);
    free(trend);
    batch_free(&b);
    return 1;
  }

  if (bench > 0) {
    double t0 = wall_seconds();
    for (int r = 0; r < bench; r++) {
      rc = wt_flatten_batch_cuda(b.time, b.flux, b.mask, b.nstar, b.offset,
                                 window, edge_cutoff, break_tolerance, cval, method, trend);
      if (rc != WT_OK) {
        fprintf(stderr, "wt_flatten_batch_cuda failed during bench with code %d\n", rc);
        free(trend);
        batch_free(&b);
        return 1;
      }
    }
    double dt = wall_seconds() - t0;
    double pts_per_sec = ((double)b.n * (double)bench) / (dt > 0.0 ? dt : 1e-12);
    fprintf(stderr, "cuda bench: %d repeats x %zu stars (%zu points) in %.4f s (%.3e points/s)\n",
            bench, b.nstar, b.n, dt, pts_per_sec);
  }

  if (bench <= 0 || out_path != NULL) {
    FILE *out_fp = out_path ? fopen(out_path, "w") : stdout;
    if (!out_fp) {
      perror(out_path);
      free(trend);
      batch_free(&b);
      return 1;
    }
    int write_star_col = (multi_star || b.nstar > 1);
    if (write_star_col) fprintf(out_fp, "star,time,flux,trend,flat\n");
    else fprintf(out_fp, "time,flux,trend,flat\n");

    for (size_t s = 0; s < b.nstar; s++) {
      size_t a = b.offset[s], e = b.offset[s + 1];
      for (size_t i = a; i < e; i++) {
        double flat = b.flux[i] / trend[i];
        if (write_star_col) {
          fprintf(out_fp, "%ld,%.17g,%.17g,%.17g,%.17g\n",
                  b.star_id[s], b.time[i], b.flux[i], trend[i], flat);
        } else {
          fprintf(out_fp, "%.17g,%.17g,%.17g,%.17g\n",
                  b.time[i], b.flux[i], trend[i], flat);
        }
      }
    }
    if (out_fp != stdout) fclose(out_fp);
  }

  free(trend);
  batch_free(&b);
  return 0;
}
