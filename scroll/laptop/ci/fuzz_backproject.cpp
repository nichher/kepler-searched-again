// cpu::backproject before (namespace vc_tomography_old) and after the change, compared bit by bit.
//   fuzz_backproject CASES SEED | time | edge
#include <vc_tomography/kernels.hpp>
#include <chrono>
#include <cstring>
#include <cstdio>
#include <cmath>
#include <random>
#include <algorithm>
#include <omp.h>
namespace vc_tomography_old { struct BackprojectParams; namespace cpu { void backproject(const float*, const float*, float*, int, int, int, int, const BackprojectParams&); } }
using P = vc_tomography::BackprojectParams;
static void before(const float* s, const float* a, float* o, int na, int nd, int ny, int nx, const P& p) { vc_tomography_old::cpu::backproject(s, a, o, na, nd, ny, nx, reinterpret_cast<const vc_tomography_old::BackprojectParams&>(p)); }
int main(int argc, char** argv) {
    std::string mode = argc > 1 ? argv[1] : "2000"; const float pi = 3.14159265f;
    if (mode == "time") {
        omp_set_num_threads(1); const int nd = 2048, na = 600, n = 512; std::mt19937 g(1); std::normal_distribution<float> z; std::vector<float> s(size_t(na) * nd), an(na), a(n * n), b(n * n), fan(nd);
        for (auto& v : s) v = z(g); for (int i = 0; i < na; ++i) an[i] = pi * i / na; for (int i = 0; i < nd; ++i) fan[i] = 1e-5f * (i - 1024);
        for (int k = 0; k < 5; ++k) for (int f = 0; f < 2; ++f) { P p; p.interp = k; p.rot_center = 1023.3f; p.center = 255.5f; if (f) p.fan = fan.data(), p.n_fan = nd;
            double t[2] = {1e9, 1e9}; for (int r = 0; r < 3; ++r) { auto x = std::chrono::steady_clock::now(); before(s.data(), an.data(), a.data(), na, nd, n, n, p); auto y = std::chrono::steady_clock::now(); vc_tomography::cpu::backproject(s.data(), an.data(), b.data(), na, nd, n, n, p); auto w = std::chrono::steady_clock::now();
                t[0] = std::min(t[0], std::chrono::duration<double>(y - x).count()); t[1] = std::min(t[1], std::chrono::duration<double>(w - y).count()); }
            const char* names[] = {"linear", "cubic", "lanczos3", "bspline3", "bspline5"}; double m = double(n) * n * na / 1e6;
            std::printf("%-9s %-8s %6.0f -> %6.0f million samples/s  %.1fx  %s\n", names[k], f ? "fan" : "parallel", m / t[0], m / t[1], t[0] / t[1], std::memcmp(a.data(), b.data(), a.size() * 4) ? "DIFFERENT" : "same bits"); }
        return 0;
    }
    std::mt19937 g(argc > 2 ? std::atoi(argv[2]) : 1); auto R = [&](int a, int b) { return std::uniform_int_distribution<int>(a, b)(g); }; auto U = [&](float a, float b) { return std::uniform_real_distribution<float>(a, b)(g); };
    long bad = 0, pixels = 0, nonzero = 0; int kinds[5] = {}, fans = 0, tiled = 0, clipped = 0, cases = mode == "edge" ? 0 : std::stoi(mode);
    for (int c = 0; c < cases; ++c) {
        const int nd = R(0, 9) ? R(8, 700) : R(1, 8), na = R(1, 60), ny = R(1, 110), nx = R(1, 110); std::vector<float> s(size_t(na) * nd), an(na), a(size_t(ny) * nx, 7), b(a), fan; std::vector<std::int32_t> tiles;
        for (auto& v : s) v = R(0, 15) ? U(-2, 2) : 0.f; for (int i = 0; i < na; ++i) an[i] = R(0, 5) ? U(-7, 7) : pi / 2 * R(-2, 4);   // right angles give exact positions
        P p; p.interp = R(0, 4); p.u_scale = R(0, 1) ? 1.f : float(R(1, 4)); p.rot_center = R(0, 2) ? U(-20, nd / p.u_scale + 20) : float(R(0, nd)); p.scale = U(0.001f, 2); p.x0 = R(-40, 400); p.y0 = R(-40, 400); if (R(0, 1)) p.x0 = p.y0 = 0;
        p.center = R(0, 1) ? -1.f : U(0, 300); if (R(0, 3) == 0) p.clip_outer_circle = true, p.clip_radius = R(0, 1) ? -1.f : U(0, 80), ++clipped;
        if (R(0, 1)) { fan.resize(R(1, nd + 5)); const float h = std::pow(10.f, U(-7, -0.5f)); for (auto& v : fan) v = U(-h, h); p.fan = fan.data(); p.n_fan = int(fan.size()); ++fans; }
        if (R(0, 2) == 0) { vc_tomography::BackprojectTiles t(ny, nx, p.x0, p.y0); for (int i = 0; i < t.count(); ++i) if (R(0, 1)) tiles.push_back(i); std::shuffle(tiles.begin(), tiles.end(), g); if (!tiles.empty()) p.tiles = tiles.data(), p.n_tiles = int(tiles.size()), ++tiled; }
        before(s.data(), an.data(), a.data(), na, nd, ny, nx, p); vc_tomography::cpu::backproject(s.data(), an.data(), b.data(), na, nd, ny, nx, p);
        ++kinds[p.interp]; pixels += a.size(); nonzero += std::count_if(a.begin(), a.end(), [](float v) { return v != 0; });
        if (std::memcmp(a.data(), b.data(), a.size() * 4) && ++bad < 4) { size_t i = 0; while (!std::memcmp(&a[i], &b[i], 4)) ++i; std::printf("DIFFERENT case %d interp %d fan %d tiles %d nd %d pixel %zu: %.9g %.9g\n", c, p.interp, p.n_fan, p.n_tiles, nd, i, a[i], b[i]); }
    }
    if (cases) { std::printf("%d cases (%d %d %d %d %d by interpolation, %d fan, %d tiles, %d clipped), %ld pixels, %ld not zero: %ld cases differ\n", cases, kinds[0], kinds[1], kinds[2], kinds[3], kinds[4], fans, tiled, clipped, pixels, nonzero, bad); return bad != 0; }
    // inputs outside the documented range
    auto edge = [&](const char* name, float us, float scale, bool clip, float fan1) { const int nd = 300, na = 40, n = 96; std::vector<float> s(na * nd, 1.f), an(na), a(n * n), b(n * n), fan(300, 0.f); for (int i = 0; i < na; ++i) an[i] = pi * i / na; for (auto& v : s) v = U(-1, 1); fan[150] = fan1;
        P p; p.interp = 3; p.rot_center = us < 0 ? -150.f : 150.f; p.u_scale = us; p.scale = scale; p.clip_outer_circle = clip; if (fan1 != 0) p.fan = fan.data(), p.n_fan = 300;
        before(s.data(), an.data(), a.data(), na, nd, n, n, p); vc_tomography::cpu::backproject(s.data(), an.data(), b.data(), na, nd, n, n, p); long d = 0, dv = 0; for (int i = 0; i < n * n; ++i) d += std::memcmp(&a[i], &b[i], 4) != 0, dv += !(a[i] == b[i] || (a[i] != a[i] && b[i] != b[i]));
        std::printf("%-28s bits differ in %ld of %d pixels, values in %ld\n", name, d, n * n, dv); };
    edge("negative u_scale", -1, 1, false, 0); edge("negative scale with a circle", 1, -1, true, 0); edge("NaN in the fan", 1, 1, false, NAN); edge("infinity in the fan", 1, 1, false, INFINITY);
}
