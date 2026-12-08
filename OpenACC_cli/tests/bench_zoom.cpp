// Zoom benchmark: the fp64_showdown protocol (perf_test branch) on main's renderer.
//
// The camera zooms geometrically from 1x to --max-zoom onto the shadow edge, at the
// --edge-index-th captured/not-captured boundary down image column --cx, found at 1x by
// bisection with the fp64 reference.  That is where the photon-ring cascade is, where rays are
// most sensitive to error, and where fp32 falls apart first.  Every frame is traced by every
// requested (precision, method, errormax) and compared with the reference, fp64 --ref at
// --ref-errormax, pixel by pixel, using ray_outcome_T (tests/bench_common.h), which runs the
// same trace_ray() as ray_step_T but also tells captured rays from escaped ones.
//
// Zoom uses main's own mechanism: a virtual screen of kepernyoSZELES x kepernyoMAGAS pixels
// (chosen here so the deepest frame still has 16 virtual pixels per output pixel) and a window
// ikezd..iveg, jkezd.. on it.  Field of view does not depend on the virtual screen size.
//
// One CSV row per (prec, method, errormax, frame):
//   agree       fraction of pixels whose outcome (captured / escaped / disk side A / disk side
//               B / nan / out of steps) equals the reference's
//   disk_err    mean |r - r_ref| / r_ref over pixels both put on the disk
//   sky_err     mean angle (rad, between escape points on the sugar_ki sphere) over pixels both
//               let escape
//   nonfinite, timeout   fractions of the frame
//   steps       mean integration steps per ray
//   seconds     wall time of the frame (kernel + copy-out), median of --reps
//
// Build & run (in OpenACC_cli/):  make bench_zoom && ./bench_zoom --methods RK_BS3,RK_CK5 ...
// Options: everything main accepts that describes the scene (--a, --rs, --r0, --theta0, ...), plus
//   --methods A,B,..|all   --errormax e1,e2,..   --prec f32,f64   --frames N   --max-zoom Z
//   --width W (height W/2)   --cx C   --edge-index K   --ref M   --ref-errormax E
//   --reps N   --csv FILE   --ref-cache DIR (reuse reference frames between runs)
//   --tile WxH (each warp traces a W x H block of pixels; default the production TILE_W x TILE_H,
//              0x0 the old row-by-row mapping; see bench_tile_w)
//   --max-steps N (step limit for the tested traces instead of step_budget(); to measure step needs)
//   --dump DIR (write every tested frame to DIR/f<prec>_<method>_<errormax>_<frame>.bin, the
//              reference frames to DIR/ref_<frame>.bin, both per pixel (column-major) four doubles
//              outcome, a, b, steps, and the frames' zoom factors to DIR/zoom.txt, one per line;
//              tests/zoom_gif.py turns a dump into an animated GIF)

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

#include "bench_common.h"
#include "cli_parser.h"

namespace
{

struct Window
{
    uint64_t SZ, MG;   // virtual screen
    uint64_t ikezd, jkezd, iveg;
    double zoom;
};

struct Opts
{
    std::vector<std::string> methods;
    std::vector<double> errormax{1e-6};
    std::vector<int> precs{32, 64};
    int frames = 13;
    double max_zoom = 1e6;
    uint64_t W = 320;
    double cx = 0.5;
    int edge_index = 0;
    std::string ref = "RK_PD8";
    double ref_errormax = 1e-9;
    int reps = 1;
    std::string csv;
    std::string ref_cache;
    int64_t max_steps = 0;   // 0: production step_budget()
    std::string dump;
};

std::vector<std::string> split(char const* s)
{
    std::vector<std::string> out;
    std::string cur;
    for (; *s; ++s)
    {
        if (*s == ',')
        {
            if (!cur.empty()) out.push_back(cur);
            cur.clear();
        }
        else cur += *s;
    }
    if (!cur.empty()) out.push_back(cur);
    return out;
}

template <class FP>
Method<FP> const& find(std::string const& name)
{
    for (auto const& m : bench_registry<FP>())
        if (name == m.name) return m;
    std::fprintf(stderr, "unknown method %s\n", name.c_str());
    std::exit(1);
}

// Traces one frame (W x H pixels) in precision FP and returns 4 doubles per pixel.
template <class FP>
std::vector<double> trace(Params const& p, outcome_kernel_fn<FP> k, double errormax, uint64_t W, uint64_t H,
                          Window const& w, double* seconds, int reps, int64_t max_steps = 0)
{
    FP const x[D] = {FP(p.t_0), FP(p.r_0), FP(p.theta_0), FP(p.phi_0)};
    FP const Omega[D - 1] = {0, FP(asin(1.0) * 2), 0};
    std::vector<FP> out(4 * W * H);
    std::vector<double> t;
    for (int r = 0; r < std::max(reps, 1); ++r)
    {
        auto b = std::chrono::steady_clock::now();
        k(out.data(), W, H, x, Omega, FP(p.a), FP(p.Q), FP(p.rs), FP(errormax), FP(p.de0), FP(p.kepernyo_high),
          FP(p.kepernyo_tav), FP(p.sugar_ki), FP(p.gyuru_sugar_kicsi), FP(p.gyuru_sugar_nagy), w.SZ, w.MG, w.ikezd,
          w.jkezd, w.iveg, max_steps);
        auto e = std::chrono::steady_clock::now();
        t.push_back(std::chrono::duration<double>(e - b).count());
    }
    std::sort(t.begin(), t.end());
    if (seconds) *seconds = t[t.size() / 2];
    return std::vector<double>(out.begin(), out.end());
}

// Outcome of the single ray through virtual pixel (i, j), fp64 reference.
int ray_code(Params const& p, Opts const& o, uint64_t SZ, uint64_t MG, uint64_t i, uint64_t j)
{
    Window w{SZ, MG, i, j, i + 1, 1};
    auto r = trace<double>(p, find<double>(o.ref).outcome, o.ref_errormax, 1, 1, w, nullptr, 1);
    return int(r[0]);
}

// Row (virtual pixel) of the edge-index-th boundary between captured and not captured down
// column ic, top first: sample, then bisect to one virtual pixel.
uint64_t find_edge(Params const& p, Opts const& o, uint64_t SZ, uint64_t MG, uint64_t ic)
{
    int const samples = 64;
    std::vector<uint64_t> rows;
    std::vector<bool> cap;
    for (int s = 0; s <= samples; ++s)
    {
        uint64_t j = std::min<uint64_t>(MG - 1, uint64_t(double(MG) * s / samples));
        rows.push_back(j);
        cap.push_back(ray_code(p, o, SZ, MG, ic, j) == RAY_CAPTURED);
    }
    int found = -1;
    for (int s = 0; s < samples; ++s)
        if (cap[s] != cap[s + 1] && found++ == o.edge_index - 1)
        {
            uint64_t lo = rows[s], hi = rows[s + 1];
            bool const cap_lo = cap[s];
            while (hi - lo > 1)
            {
                uint64_t mid = lo + (hi - lo) / 2;
                if ((ray_code(p, o, SZ, MG, ic, mid) == RAY_CAPTURED) == cap_lo) lo = mid;
                else hi = mid;
            }
            return lo;
        }
    std::fprintf(stderr, "no shadow edge #%d down column %g\n", o.edge_index, o.cx);
    std::exit(1);
}

struct Score
{
    double agree, disk_err, sky_err, nonfinite, timeout, steps;
    double p99, p999, smax;   // step-count percentiles over all rays
    double max_cap, max_esc, max_disk;   // most steps a captured / escaped / disk ray took
};

double percentile(std::vector<double>& v, double q)
{
    if (v.empty()) return 0;
    size_t k = std::min(v.size() - 1, size_t(q * (v.size() - 1) + 0.5));
    std::nth_element(v.begin(), v.begin() + k, v.end());
    return v[k];
}

Score compare(std::vector<double> const& a, std::vector<double> const& ref)
{
    size_t const n = a.size() / 4;
    size_t same = 0, nd = 0, ns = 0, nf = 0, to = 0;
    double de = 0, se = 0, st = 0;
    double mc = 0, me = 0, md = 0;
    std::vector<double> steps(n);
    for (size_t i = 0; i < n; ++i)
    {
        int const ca = int(a[4 * i]), cr = int(ref[4 * i]);
        steps[i] = a[4 * i + 3];
        if (ca == RAY_CAPTURED) mc = std::max(mc, steps[i]);
        if (ca == RAY_ESCAPED) me = std::max(me, steps[i]);
        if (ca == RAY_DISK_A || ca == RAY_DISK_B) md = std::max(md, steps[i]);
        same += ca == cr;
        nf += ca == RAY_NONFINITE;
        to += ca == RAY_TIMEOUT;
        st += a[4 * i + 3];
        if (ca == cr && (ca == RAY_DISK_A || ca == RAY_DISK_B))
        {
            ++nd;
            de += std::fabs(a[4 * i + 1] - ref[4 * i + 1]) / ref[4 * i + 1];
        }
        else if (ca == cr && ca == RAY_ESCAPED)
        {
            ++ns;
            double const t1 = a[4 * i + 1], p1 = a[4 * i + 2], t2 = ref[4 * i + 1], p2 = ref[4 * i + 2];
            double c = std::cos(t1) * std::cos(t2) + std::sin(t1) * std::sin(t2) * std::cos(p1 - p2);
            se += std::acos(std::max(-1.0, std::min(1.0, c)));
        }
    }
    double const p99 = percentile(steps, 0.99), p999 = percentile(steps, 0.999), smax = percentile(steps, 1.0);
    return {double(same) / n, nd ? de / nd : 0, ns ? se / ns : 0, double(nf) / n, double(to) / n, st / n,
            p99, p999, smax, mc, me, md};
}

template <class FP>
void warm_up(Params const& p, outcome_kernel_fn<FP> k, Window const& w)
{
    trace<FP>(p, k, 1e-3, 1, 1, w, nullptr, 1, 1000);
}

} // namespace

int main(int argc, char* argv[])
{
    Params p;
    parse_args(argc, argv, p);
    Opts o;
    for (int i = 1; i + 1 < argc; ++i)
    {
        char const* a = argv[i];
        char const* v = argv[i + 1];
        bool used = true;
        if (!std::strcmp(a, "--methods")) o.methods = split(v);
        else if (!std::strcmp(a, "--errormax")) { o.errormax.clear(); for (auto& s : split(v)) o.errormax.push_back(std::atof(s.c_str())); }
        else if (!std::strcmp(a, "--prec")) { o.precs.clear(); for (auto& s : split(v)) o.precs.push_back(std::atoi(s.c_str() + 1)); }
        else if (!std::strcmp(a, "--frames")) o.frames = std::max(1, std::atoi(v));
        else if (!std::strcmp(a, "--max-zoom")) o.max_zoom = std::atof(v);
        else if (!std::strcmp(a, "--width")) o.W = std::strtoull(v, nullptr, 10);
        else if (!std::strcmp(a, "--cx")) o.cx = std::atof(v);
        else if (!std::strcmp(a, "--edge-index")) o.edge_index = std::atoi(v);
        else if (!std::strcmp(a, "--ref")) o.ref = v;
        else if (!std::strcmp(a, "--ref-errormax")) o.ref_errormax = std::atof(v);
        else if (!std::strcmp(a, "--reps")) o.reps = std::max(1, std::atoi(v));
        else if (!std::strcmp(a, "--csv")) o.csv = v;
        else if (!std::strcmp(a, "--ref-cache")) o.ref_cache = v;
        else if (!std::strcmp(a, "--max-steps")) o.max_steps = std::atoll(v);
        else if (!std::strcmp(a, "--dump")) o.dump = v;
        else if (!std::strcmp(a, "--tile"))
        {
            if (std::sscanf(v, "%lux%lu", &bench_tile_w, &bench_tile_h) != 2)
            {
                std::fprintf(stderr, "--tile wants WxH, e.g. 4x8 (0x0: rows)\n");
                std::exit(1);
            }
        }
        else used = false;
        if (used) ++i;
    }
    if (o.methods.empty() || o.methods[0] == "all")
    {
        o.methods.clear();
        auto all = bench_registry<double>();
        std::sort(all.begin(), all.end(), [](auto const& x, auto const& y) { return x.index < y.index; });
        for (auto const& m : all) o.methods.push_back(m.name);
    }

    uint64_t const W = o.W, H = o.W / 2;
    uint64_t const SZ = uint64_t(double(W) * o.max_zoom * 16);
    uint64_t const MG = SZ / 2;
    uint64_t const ic = uint64_t(o.cx * double(SZ));

    std::fprintf(stderr, "virtual screen %llu x %llu, frame %llux%llu, reference %s fp64 errormax %g\n",
                 (unsigned long long)SZ, (unsigned long long)MG, (unsigned long long)W, (unsigned long long)H,
                 o.ref.c_str(), o.ref_errormax);
    uint64_t const jt = find_edge(p, o, SZ, MG, ic);
    std::fprintf(stderr, "shadow edge at row %.9f of the frame\n", double(jt) / double(MG));

    std::vector<Window> wins;
    for (int f = 0; f < o.frames; ++f)
    {
        double const zoom = o.frames > 1 ? std::pow(o.max_zoom, double(f) / (o.frames - 1)) : 1.0;
        uint64_t const w = std::max<uint64_t>(W, uint64_t(double(SZ) / zoom));
        uint64_t const h = w * H / W;
        int64_t ik = int64_t(ic) - int64_t(w / 2);
        int64_t jk = int64_t(jt) - int64_t(h / 2);
        ik = std::max<int64_t>(0, std::min<int64_t>(ik, int64_t(SZ - w)));
        jk = std::max<int64_t>(0, std::min<int64_t>(jk, int64_t(MG - h)));
        wins.push_back({SZ, MG, uint64_t(ik), uint64_t(jk), uint64_t(ik) + w, double(SZ) / double(w)});
    }

    // Reference frames, optionally cached on disk (keyed by everything that determines them).
    std::vector<std::vector<double>> ref(wins.size());
    for (size_t f = 0; f < wins.size(); ++f)
    {
        std::string file;
        if (!o.ref_cache.empty())
        {
            char key[512];
            std::snprintf(key, sizeof key, "%s/ref_%s_%g_%llu_%g_%d_%d_%g_%g_%g_%g_%g_%g_%g_%g_%g_%g_%g_%zu.bin",
                          o.ref_cache.c_str(), o.ref.c_str(), o.ref_errormax, (unsigned long long)W, o.max_zoom,
                          o.frames, o.edge_index, o.cx, p.a, p.Q, p.rs, p.r_0, p.theta_0, p.de0, p.kepernyo_high,
                          p.kepernyo_tav, p.sugar_ki, p.gyuru_sugar_nagy, f);
            file = key;
            if (FILE* fh = std::fopen(file.c_str(), "rb"))
            {
                ref[f].resize(4 * W * H);
                size_t got = std::fread(ref[f].data(), sizeof(double), ref[f].size(), fh);
                std::fclose(fh);
                if (got == ref[f].size()) continue;
            }
        }
        double t;
        ref[f] = trace<double>(p, find<double>(o.ref).outcome, o.ref_errormax, W, H, wins[f], &t, 1);
        size_t ref_to = 0;
        for (size_t i = 0; i < W * H; ++i) ref_to += int(ref[f][4 * i]) == RAY_TIMEOUT;
        if (ref_to) std::fprintf(stderr, "  warning: %zu reference rays ran out of steps\n", ref_to);
        std::fprintf(stderr, "  reference frame %zu/%zu, zoom %.3g: %.2f s\n", f + 1, wins.size(), wins[f].zoom, t);
        if (!file.empty())
            if (FILE* fh = std::fopen(file.c_str(), "wb"))
            {
                std::fwrite(ref[f].data(), sizeof(double), ref[f].size(), fh);
                std::fclose(fh);
            }
    }

    if (!o.dump.empty())
    {
        std::filesystem::create_directories(o.dump);
        if (FILE* fh = std::fopen((o.dump + "/zoom.txt").c_str(), "w"))
        {
            for (auto const& w : wins) std::fprintf(fh, "%.9g\n", w.zoom);
            std::fclose(fh);
        }
        for (size_t f = 0; f < wins.size(); ++f)
            if (FILE* fh = std::fopen((o.dump + "/ref_" + std::to_string(f) + ".bin").c_str(), "wb"))
            {
                std::fwrite(ref[f].data(), sizeof(double), ref[f].size(), fh);
                std::fclose(fh);
            }
    }

    FILE* csv = o.csv.empty() ? stdout : std::fopen(o.csv.c_str(), "w");
    std::fprintf(csv, "prec,method,errormax,de0,max_steps,frame,zoom,agree,disk_err,sky_err,nonfinite,timeout,steps,seconds,"
                      "steps_p99,steps_p999,steps_max,max_captured,max_escaped,max_disk\n");
    for (int prec : o.precs)
        for (auto const& name : o.methods)
            for (double em : o.errormax)
            {
                double total = 0, worst = 1;
                for (size_t f = 0; f < wins.size(); ++f)
                {
                    double t = 0;
                    std::vector<double> img;
                    if (prec == 32)
                    {
                        if (f == 0) warm_up<float>(p, find<float>(name).outcome, wins[0]);
                        img = trace<float>(p, find<float>(name).outcome, em, W, H, wins[f], &t, o.reps, o.max_steps);
                    }
                    else
                    {
                        if (f == 0) warm_up<double>(p, find<double>(name).outcome, wins[0]);
                        img = trace<double>(p, find<double>(name).outcome, em, W, H, wins[f], &t, o.reps, o.max_steps);
                    }
                    if (!o.dump.empty())
                    {
                        char fn[512];
                        std::snprintf(fn, sizeof fn, "%s/f%d_%s_%g_%zu.bin", o.dump.c_str(), prec, name.c_str(), em, f);
                        if (FILE* fh = std::fopen(fn, "wb"))
                        {
                            std::fwrite(img.data(), sizeof(double), img.size(), fh);
                            std::fclose(fh);
                        }
                    }
                    Score const s = compare(img, ref[f]);
                    total += t;
                    worst = std::min(worst, s.agree);
                    long long const budget = o.max_steps > 0 ? o.max_steps
                                           : (long long)(prec == 32 ? step_budget<float>(float(em), float(p.de0), float(p.sugar_ki))
                                                                    : step_budget<double>(em, p.de0, p.sugar_ki));
                    std::fprintf(csv, "f%d,%s,%g,%g,%lld,%zu,%.6g,%.6f,%.4e,%.4e,%.6f,%.6f,%.1f,%.5f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f\n",
                                 prec, name.c_str(), em, p.de0, budget, f, wins[f].zoom, s.agree, s.disk_err, s.sky_err,
                                 s.nonfinite, s.timeout, s.steps, t, s.p99, s.p999, s.smax, s.max_cap, s.max_esc, s.max_disk);
                }
                std::fflush(csv);
                std::fprintf(stderr, "  f%d %-16s errormax %-8g %8.3f s   worst agree %.4f\n", prec, name.c_str(), em,
                             total, worst);
            }
    if (csv != stdout) std::fclose(csv);
    return 0;
}
