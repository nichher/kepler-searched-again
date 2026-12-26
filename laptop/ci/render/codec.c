// Real Blosc chunks through the installed c-blosc2, as stored and with the shuffle bit cleared.
#include <blosc2.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static double cpu(void) { struct timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t); return t.tv_sec + t.tv_nsec * 1e-9; }
int main(int argc, char** argv) {
    blosc2_init();
    blosc2_dparams p = BLOSC2_DPARAMS_DEFAULTS; p.nthreads = 1;
    blosc2_context* ctx = blosc2_create_dctx(p);
    double best[2] = {1e9, 1e9}, bytes = 0; int n = argc - 1, same = 1;
    unsigned char **in = malloc(sizeof(*in) * n), *out[2]; long* size = malloc(sizeof(long) * n); int max = 0;
    for (int i = 0; i < n; ++i) {
        FILE* f = fopen(argv[i + 1], "rb"); fseek(f, 0, SEEK_END); size[i] = ftell(f); rewind(f);
        in[i] = malloc(size[i]); if (fread(in[i], 1, size[i], f) != (size_t)size[i]) return 2; fclose(f);
        int raw; memcpy(&raw, in[i] + 4, 4); if (raw > max) max = raw; bytes += raw;
        if (in[i][3] != 1 || (in[i][2] & 15) != 1) { printf("%s is not byte-shuffled one-byte data\n", argv[i + 1]); return 2; }
    }
    out[0] = malloc(max); out[1] = malloc(max);
    for (int i = 0; i < n; ++i) {
        int a = blosc2_decompress_ctx(ctx, in[i], size[i], out[0], max); in[i][2] &= ~1;
        int b = blosc2_decompress_ctx(ctx, in[i], size[i], out[1], max); in[i][2] |= 1;
        same &= a > 0 && a == b && !memcmp(out[0], out[1], a);
    }
    for (int r = 0; r < 14; ++r) {
        int clear = (r + r / 2) % 2;
        for (int i = 0; i < n; ++i) if (clear) in[i][2] &= ~1; else in[i][2] |= 1;
        double t = cpu(); for (int i = 0; i < n; ++i) blosc2_decompress_ctx(ctx, in[i], size[i], out[0], max);
        t = cpu() - t; if (t < best[clear]) best[clear] = t;
    }
    printf("| %s | %s | %.2f | %.2f | %.2fx | %s |\n", getenv("LABEL") ? getenv("LABEL") : "", BLOSC2_VERSION_STRING,
           bytes / best[0] / 1e9, bytes / best[1] / 1e9, best[0] / best[1], same ? "same" : "DIFFERENT");
    return !same;
}
