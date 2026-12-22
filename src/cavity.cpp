// Lid-driven square cavity, 2D incompressible Navier-Stokes.
// Staggered (MAC) grid, second-order central differences, projection method,
// pressure Poisson equation solved by geometric multigrid. Marched to steady state.
//
//   cavity <Re> <N> [output_dir]        N = cells per side (a power of two)
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

struct Grid {                       // cell-centred field with one ghost layer
    int n;
    std::vector<double> v;
    explicit Grid(int n_) : n(n_), v((n_ + 2) * (n_ + 2), 0.0) {}
    double& operator()(int i, int j) { return v[j * (n + 2) + i]; }
};

static void neumann(Grid& p) {
    for (int k = 1; k <= p.n; ++k) {
        p(0, k) = p(1, k);  p(p.n + 1, k) = p(p.n, k);
        p(k, 0) = p(k, 1);  p(k, p.n + 1) = p(k, p.n);
    }
}

static void smooth(Grid& p, Grid& f, double h, int sweeps) {   // red-black Gauss-Seidel
    for (int s = 0; s < sweeps; ++s)
        for (int colour = 0; colour < 2; ++colour) {
            neumann(p);
            for (int j = 1; j <= p.n; ++j)
                for (int i = 1 + (j + colour) % 2; i <= p.n; i += 2)
                    p(i, j) = 0.25 * (p(i - 1, j) + p(i + 1, j) + p(i, j - 1) + p(i, j + 1) - h * h * f(i, j));
        }
}

static double residual(Grid& p, Grid& f, double h, Grid& r) {
    neumann(p);
    double worst = 0;
    for (int j = 1; j <= p.n; ++j)
        for (int i = 1; i <= p.n; ++i) {
            r(i, j) = f(i, j) - (p(i - 1, j) + p(i + 1, j) + p(i, j - 1) + p(i, j + 1) - 4 * p(i, j)) / (h * h);
            worst = std::max(worst, std::fabs(r(i, j)));
        }
    return worst;
}

static void vcycle(Grid& p, Grid& f, double h) {
    if (p.n <= 4) { smooth(p, f, h, 30); return; }
    smooth(p, f, h, 2);
    Grid r(p.n), fc(p.n / 2), ec(p.n / 2);
    residual(p, f, h, r);
    for (int j = 1; j <= fc.n; ++j)
        for (int i = 1; i <= fc.n; ++i)
            fc(i, j) = 0.25 * (r(2*i-1, 2*j-1) + r(2*i, 2*j-1) + r(2*i-1, 2*j) + r(2*i, 2*j));
    vcycle(ec, fc, 2 * h);
    neumann(ec);
    for (int j = 1; j <= p.n; ++j)                    // bilinear prolongation
        for (int i = 1; i <= p.n; ++i) {
            int I = (i + 1) / 2, J = (j + 1) / 2;
            int di = (i % 2) ? -1 : 1, dj = (j % 2) ? -1 : 1;
            auto at = [&](int a, int b) {
                return ec(std::min(std::max(a, 1), ec.n), std::min(std::max(b, 1), ec.n));
            };
            p(i, j) += (9 * at(I, J) + 3 * at(I + di, J) + 3 * at(I, J + dj) + at(I + di, J + dj)) / 16;
        }
    smooth(p, f, h, 2);
}

// cubic Lagrange interpolation on an increasing set of nodes
static double interp(const std::vector<double>& x, const std::vector<double>& y, double t) {
    int n = (int)x.size();
    int k = (int)(std::upper_bound(x.begin(), x.end(), t) - x.begin()) - 2;
    k = std::min(std::max(k, 0), n - 4);
    double s = 0;
    for (int a = k; a < k + 4; ++a) {
        double l = 1;
        for (int b = k; b < k + 4; ++b)
            if (a != b) l *= (t - x[b]) / (x[a] - x[b]);
        s += l * y[a];
    }
    return s;
}

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: cavity <Re> <N> [output_dir]\n"); return 2; }
    const double Re = std::atof(argv[1]);
    const int n = std::atoi(argv[2]);
    const std::string out = argc > 3 ? argv[3] : "results";
    if (Re <= 0 || n < 16 || (n & (n - 1))) { std::fprintf(stderr, "Re > 0 and N a power of two >= 16\n"); return 2; }

    const double h = 1.0 / n, lid = 1.0;
    const double dt = std::min({0.2 * h * h * Re, 0.4 * h, 1.0 / Re});
    // u(i,j): face x = i h, y = (j-1/2) h.   v(i,j): face x = (i-1/2) h, y = j h.
    Grid u(n), v(n), us(n), vs(n), p(n), f(n), r(n);

    auto walls = [&](Grid& a, Grid& b) {
        for (int k = 0; k <= n + 1; ++k) {
            a(0, k) = 0; a(n, k) = 0; b(k, 0) = 0; b(k, n) = 0;
        }
        for (int i = 0; i <= n; ++i) { a(i, 0) = -a(i, 1); a(i, n + 1) = 2 * lid - a(i, n); }
        for (int j = 0; j <= n; ++j) { b(0, j) = -b(1, j); b(n + 1, j) = -b(n, j); }
    };

    double change = 1, t = 0;
    long step = 0;
    walls(u, v);
    while (change > 1e-6 && t < 200) {
        for (int j = 1; j <= n; ++j)
            for (int i = 1; i < n; ++i) {
                double ue = 0.5 * (u(i, j) + u(i + 1, j)), uw = 0.5 * (u(i - 1, j) + u(i, j));
                double un = 0.5 * (u(i, j) + u(i, j + 1)), us_ = 0.5 * (u(i, j - 1) + u(i, j));
                double vn = 0.5 * (v(i, j) + v(i + 1, j)), vso = 0.5 * (v(i, j - 1) + v(i + 1, j - 1));
                double conv = (ue * ue - uw * uw + un * vn - us_ * vso) / h;
                double diff = (u(i+1, j) + u(i-1, j) + u(i, j+1) + u(i, j-1) - 4 * u(i, j)) / (h * h);
                us(i, j) = u(i, j) + dt * (diff / Re - conv);
            }
        for (int j = 1; j < n; ++j)
            for (int i = 1; i <= n; ++i) {
                double vn = 0.5 * (v(i, j) + v(i, j + 1)), vso = 0.5 * (v(i, j - 1) + v(i, j));
                double ve = 0.5 * (v(i, j) + v(i + 1, j)), vw = 0.5 * (v(i - 1, j) + v(i, j));
                double ue = 0.5 * (u(i, j) + u(i, j + 1)), uw = 0.5 * (u(i - 1, j) + u(i - 1, j + 1));
                double conv = (ue * ve - uw * vw + vn * vn - vso * vso) / h;
                double diff = (v(i+1, j) + v(i-1, j) + v(i, j+1) + v(i, j-1) - 4 * v(i, j)) / (h * h);
                vs(i, j) = v(i, j) + dt * (diff / Re - conv);
            }
        walls(us, vs);
        for (int j = 1; j <= n; ++j)
            for (int i = 1; i <= n; ++i)
                f(i, j) = (us(i, j) - us(i - 1, j) + vs(i, j) - vs(i, j - 1)) / (h * dt);
        for (int cycle = 0; cycle < 20 && residual(p, f, h, r) * dt > 1e-9; ++cycle) vcycle(p, f, h);
        neumann(p);
        change = 0;
        for (int j = 1; j <= n; ++j)
            for (int i = 1; i <= n; ++i) {
                if (i < n) {
                    double nu = us(i, j) - dt * (p(i + 1, j) - p(i, j)) / h;
                    change = std::max(change, std::fabs(nu - u(i, j)) / dt);
                    u(i, j) = nu;
                }
                if (j < n) {
                    double nv = vs(i, j) - dt * (p(i, j + 1) - p(i, j)) / h;
                    change = std::max(change, std::fabs(nv - v(i, j)) / dt);
                    v(i, j) = nv;
                }
            }
        walls(u, v);
        t += dt; ++step;
        if (!std::isfinite(change)) { std::fprintf(stderr, "diverged at t = %g\n", t); return 1; }
    }

    double div = 0;
    for (int j = 1; j <= n; ++j)
        for (int i = 1; i <= n; ++i)
            div = std::max(div, std::fabs(u(i, j) - u(i - 1, j) + v(i, j) - v(i, j - 1)) / h);

    // centreline profiles (the faces i = n/2 and j = n/2 lie exactly on them)
    std::vector<double> y{0}, uc{0}, x{0}, vc{0};
    for (int k = 1; k <= n; ++k) {
        y.push_back((k - 0.5) * h); uc.push_back(u(n / 2, k));
        x.push_back((k - 0.5) * h); vc.push_back(v(k, n / 2));
    }
    y.push_back(1); uc.push_back(lid); x.push_back(1); vc.push_back(0);

    // stream function at cell corners, u = d(psi)/dy
    std::vector<double> psi((n + 1) * (n + 1), 0.0);
    double best = 0; int bi = 0, bj = 0;
    for (int i = 0; i <= n; ++i)
        for (int j = 1; j <= n; ++j) {
            double s = psi[(j - 1) * (n + 1) + i] + h * u(i, j);
            psi[j * (n + 1) + i] = s;
            if (s < best) { best = s; bi = i; bj = j; }
        }

    const std::string tag = out + "/Re" + std::to_string((int)Re) + "_N" + std::to_string(n);
    auto write = [&](const std::string& name, const char* head, const std::vector<double>& a, const std::vector<double>& b) {
        FILE* fp = std::fopen((tag + name).c_str(), "w");
        if (!fp) { std::perror(tag.c_str()); std::exit(1); }
        std::fprintf(fp, "%s\n", head);
        for (size_t k = 0; k < a.size(); ++k) std::fprintf(fp, "%.7f,%.7f\n", a[k], b[k]);
        std::fclose(fp);
    };
    write("_u.csv", "y,u", y, uc);
    write("_v.csv", "x,v", x, vc);
    if (FILE* fp = std::fopen((tag + "_psi.csv").c_str(), "w")) {
        for (int j = 0; j <= n; ++j)
            for (int i = 0; i <= n; ++i)
                std::fprintf(fp, "%.7g%c", psi[j * (n + 1) + i], i == n ? '\n' : ',');
        std::fclose(fp);
    }

    // values at the published stations
    for (const char* which : {"u", "v"}) {
        FILE* in = std::fopen((std::string("benchmarks/ghia_") + which + ".csv").c_str(), "r");
        if (!in) continue;
        FILE* fp = std::fopen((tag + "_ghia_" + which + ".csv").c_str(), "w");
        std::fprintf(fp, "station,ghia,computed\n");
        char line[256];
        int col = Re == 100 ? 1 : Re == 400 ? 2 : Re == 1000 ? 3 : 0;
        double rms = 0, worst = 0; int count = 0;
        while (col && std::fgets(line, sizeof line, in)) {
            double s, a, b, c;
            if (std::sscanf(line, "%lf,%lf,%lf,%lf", &s, &a, &b, &c) != 4) continue;
            double ref = col == 1 ? a : col == 2 ? b : c;
            double got = which[0] == 'u' ? interp(y, uc, s) : interp(x, vc, s);
            std::fprintf(fp, "%.4f,%.5f,%.5f\n", s, ref, got);
            rms += (got - ref) * (got - ref); worst = std::max(worst, std::fabs(got - ref)); ++count;
        }
        if (count) std::printf("  %s vs Ghia: rms %.5f  max %.5f\n", which, std::sqrt(rms / count), worst);
        std::fclose(in); std::fclose(fp);
    }
    std::printf("Re %g  N %d  steps %ld  t %.1f  max divergence %.2e\n", Re, n, step, t, div);
    std::printf("  primary vortex: psi %.6f at (%.4f, %.4f)\n", best, bi * h, bj * h);
    return 0;
}
