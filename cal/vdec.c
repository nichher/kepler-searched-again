#include "volcomp.h"
/* one 128^3 chunk; 0 = ok */
int vdec(const void *e, size_t n, uint8_t *d) { return (int)volcomp_decode(e, n, d); }
