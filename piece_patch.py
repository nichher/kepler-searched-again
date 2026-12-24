# trial patch (never committed to the project): piece size as a run option, wait after each piece, note the longest one
import sys
p=sys.argv[1]; s=open(p).read()
def r(a,b):
    global s
    assert s.count(a)==1,(a,s.count(a)); s=s.replace(a,b)
r('constexpr int BATCH = 65536;','''static const int BATCH = [] { const char *e = getenv("KR_GPU_BATCH"); int v = e ? atoi(e) : 65536; return v >= 256 && v <= 65536 ? v : 65536; }();
static double kr_longest = 0, kr_first = 0; static long kr_pieces = 0;
static void kr_report() { fprintf(stderr, "pieces %ld first_s %.3f longest_after_first_s %.3f\\n", kr_pieces, kr_first, kr_longest); }''')
r('int nb = std::min(BATCH, (int)n_periods - base);','int nb = std::min((int)BATCH, (int)n_periods - base); const auto kr_t0 = std::chrono::steady_clock::now();')
r('std::min((int)n_periods, BATCH)','std::min((int)n_periods, (int)BATCH)')
r('        base += nb;','''        if (BATCH != 65536) {
            CF_CUDA(cudaDeviceSynchronize());
            const double s_ = std::chrono::duration<double>(std::chrono::steady_clock::now() - kr_t0).count();
            if (kr_pieces++ == 0) { kr_first = s_; atexit(kr_report); } else if (s_ > kr_longest) kr_longest = s_;
        }
        base += nb;''')
r('#include <algorithm>\n','#include <algorithm>\n#include <chrono>\n')
open(p,'w').write(s)
