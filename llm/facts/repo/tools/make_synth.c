/* Write the synthetic test star (tests/c/synth.h, with two injected planets) as float32 SES
 * inputs for the GPU benchmark: <prefix>.corr.f32 and <prefix>.norm2.f32. Usage: make_synth <prefix> [seed] */
#include "../tests/c/synth.h"
#include <stdio.h>
int main(int argc, char **argv)
{
    if (argc < 2) { fprintf(stderr, "usage: %s prefix [seed]\n", argv[0]); return 2; }
    const double planets[2][3] = {{12.3456, 3.21, 2.5}, {3.7, 0.9, 1.4}};
    sy_data d = sy_make(argc > 2 ? strtoull(argv[2], 0, 10) : 7, 2, planets);
    char p[512]; FILE *f;
    snprintf(p, sizeof p, "%s.corr.f32", argv[1]); f = fopen(p, "wb"); fwrite(d.corrf, 4, d.n, f); fclose(f);
    snprintf(p, sizeof p, "%s.norm2.f32", argv[1]); f = fopen(p, "wb"); fwrite(d.norm2f, 4, d.n, f); fclose(f);
    printf("%d samples (%d long cadences)\n", d.n, d.n / SY_SUPERRES);
    return 0;
}
