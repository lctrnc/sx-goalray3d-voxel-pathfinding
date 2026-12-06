// Concept DOI: https://doi.org/10.5281/zenodo.24546288
// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// Final Publication Benchmark: A*-3D vs SX-A*-3D vs Lazy Theta*-3D (Amanatides-Woo DDA)
// vs SX-SphereTrace3D (3D-EDT Clearance) vs SX-GoalRay3D (Amanatides-Woo DDA, Zero Precompute)
// Plus Lattice-Gating Ablation (2x2x2, 4x4x4, 8x8x8) & Exact Clearance Metrics
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
using namespace std::chrono;

static constexpr uint8_t FREE = 0, OBS = 1;
static constexpr float SQRT2 = 1.4142135623730950488f;
static constexpr float SQRT3 = 1.7320508075688772935f;
static constexpr double QUERY_TIMEOUT_MS = 5000.0;

struct Dir3 { int dx, dy, dz; float cost; };
static constexpr Dir3 DIRS26[26] = {
    { 1, 0, 0, 1.0f}, {-1, 0, 0, 1.0f}, { 0, 1, 0, 1.0f}, { 0,-1, 0, 1.0f}, { 0, 0, 1, 1.0f}, { 0, 0,-1, 1.0f},
    { 1, 1, 0, SQRT2}, { 1,-1, 0, SQRT2}, {-1, 1, 0, SQRT2}, {-1,-1, 0, SQRT2},
    { 1, 0, 1, SQRT2}, { 1, 0,-1, SQRT2}, {-1, 0, 1, SQRT2}, {-1, 0,-1, SQRT2},
    { 0, 1, 1, SQRT2}, { 0, 1,-1, SQRT2}, { 0,-1, 1, SQRT2}, { 0,-1,-1, SQRT2},
    { 1, 1, 1, SQRT3}, { 1, 1,-1, SQRT3}, { 1,-1, 1, SQRT3}, { 1,-1,-1, SQRT3},
    {-1, 1, 1, SQRT3}, {-1, 1,-1, SQRT3}, {-1,-1, 1, SQRT3}, {-1,-1,-1, SQRT3}
};

inline float heur3d(int x1, int y1, int z1, int x2, int y2, int z2) {
    float dx = (float)(x1 - x2), dy = (float)(y1 - y2), dz = (float)(z1 - z2);
    return sqrtf(dx * dx + dy * dy + dz * dz);
}

struct Node3 { float f, gv; int idx; int16_t x, y, z; };
struct Heap4 {
    vector<Node3> a;
    void clear() { a.clear(); }
    bool empty() const { return a.empty(); }
    void push(const Node3& v) {
        size_t i = a.size(); a.push_back(v);
        while (i > 0) {
            size_t p = (i - 1) >> 2;
            if (a[p].f <= v.f) break;
            a[i] = a[p]; i = p;
        }
        a[i] = v;
    }
    Node3 pop() {
        Node3 top = a[0], last = a.back(); a.pop_back();
        size_t n = a.size();
        if (n > 0) {
            size_t i = 0;
            while (true) {
                size_t c0 = (i << 2) + 1;
                if (c0 >= n) break;
                size_t best = c0, end = min(c0 + 4, n);
                float bf = a[c0].f;
                for (size_t c = c0 + 1; c < end; ++c)
                    if (a[c].f < bf) { bf = a[c].f; best = c; }
                if (last.f <= bf) break;
                a[i] = a[best]; i = best;
            }
            a[i] = last;
        }
        return top;
    }
};

// Exact O(N) Felzenszwalb-Huttenlocher 3D Euclidean Distance Transform
static void edt_1d(const float* f, float* d, int n, vector<int>& v, vector<float>& z) {
    int k = 0; v[0] = 0; z[0] = -1e20f; z[1] = 1e20f;
    for (int q = 1; q < n; ++q) {
        float s = ((f[q] + (float)(q * q)) - (f[v[k]] + (float)(v[k] * v[k]))) / (float)(2 * q - 2 * v[k]);
        while (s <= z[k]) {
            k--;
            s = ((f[q] + (float)(q * q)) - (f[v[k]] + (float)(v[k] * v[k]))) / (float)(2 * q - 2 * v[k]);
        }
        k++; v[k] = q; z[k] = s; z[k + 1] = 1e20f;
    }
    k = 0;
    for (int q = 0; q < n; ++q) {
        while (z[k + 1] < (float)q) k++;
        float diff = (float)(q - v[k]);
        d[q] = diff * diff + f[v[k]];
    }
}

static vector<float> compute_edt3d(int W, int H, int D, const vector<uint8_t>& grid) {
    const size_t N = (size_t)W * H * D;
    vector<float> dt(N);
    for (size_t i = 0; i < N; ++i) dt[i] = (grid[i] == OBS) ? 0.0f : 1e12f;
    int maxdim = max({W, H, D});
    vector<float> f(maxdim), d(maxdim), z(maxdim + 1);
    vector<int> v(maxdim);
    for (int zc = 0; zc < D; ++zc)
        for (int yc = 0; yc < H; ++yc) {
            size_t base = ((size_t)zc * H + yc) * W;
            edt_1d(&dt[base], d.data(), W, v, z);
            copy(d.begin(), d.begin() + W, &dt[base]);
        }
    for (int zc = 0; zc < D; ++zc)
        for (int xc = 0; xc < W; ++xc) {
            for (int yc = 0; yc < H; ++yc) f[yc] = dt[((size_t)zc * H + yc) * W + xc];
            edt_1d(f.data(), d.data(), H, v, z);
            for (int yc = 0; yc < H; ++yc) dt[((size_t)zc * H + yc) * W + xc] = d[yc];
        }
    for (int yc = 0; yc < H; ++yc)
        for (int xc = 0; xc < W; ++xc) {
            for (int zc = 0; zc < D; ++zc) f[zc] = dt[((size_t)zc * H + yc) * W + xc];
            edt_1d(f.data(), d.data(), D, v, z);
            for (int zc = 0; zc < D; ++zc) dt[((size_t)zc * H + yc) * W + xc] = sqrtf(d[zc]);
        }
    return dt;
}

// Fast Amanatides-Woo Exact 3D Voxel Traversal (DDA) — standard literature LOS predicate!
// Returns true if segment (x1,y1,z1)->(x2,y2,z2) is 100% obstacle-free.
// Also optionally outputs the last free voxel (lx,ly,lz) before hitting an obstacle.
static inline bool dda3d_los(int W, int H, const uint8_t* grid,
                             int x1, int y1, int z1, int x2, int y2, int z2,
                             int* out_lx = nullptr, int* out_ly = nullptr, int* out_lz = nullptr) {
    const int WH = W * H;
    int x = x1, y = y1, z = z1;
    int dx = x2 - x1, dy = y2 - y1, dz = z2 - z1;
    int stepX = (dx > 0) ? 1 : (dx < 0 ? -1 : 0);
    int stepY = (dy > 0) ? 1 : (dy < 0 ? -1 : 0);
    int stepZ = (dz > 0) ? 1 : (dz < 0 ? -1 : 0);

    float tDeltaX = (dx != 0) ? fabsf(1.0f / (float)dx) : 1e30f;
    float tDeltaY = (dy != 0) ? fabsf(1.0f / (float)dy) : 1e30f;
    float tDeltaZ = (dz != 0) ? fabsf(1.0f / (float)dz) : 1e30f;

    float tMaxX = (dx != 0) ? 0.5f * tDeltaX : 1e30f;
    float tMaxY = (dy != 0) ? 0.5f * tDeltaY : 1e30f;
    float tMaxZ = (dz != 0) ? 0.5f * tDeltaZ : 1e30f;

    int lx = x, ly = y, lz = z;
    while (x != x2 || y != y2 || z != z2) {
        if (tMaxX <= tMaxY && tMaxX <= tMaxZ) {
            x += stepX; tMaxX += tDeltaX;
        } else if (tMaxY <= tMaxZ) {
            y += stepY; tMaxY += tDeltaY;
        } else {
            z += stepZ; tMaxZ += tDeltaZ;
        }
        if (grid[(size_t)z * WH + y * W + x] == OBS) {
            if (out_lx) { *out_lx = lx; *out_ly = ly; *out_lz = lz; }
            return false;
        }
        lx = x; ly = y; lz = z;
    }
    if (out_lx) { *out_lx = x2; *out_ly = y2; *out_lz = z2; }
    return true;
}

// Evaluate path safety: exact Amanatides-Woo 3D DDA collision check + minimum Euclidean clearance along segments
struct PathAudit { int cols; float min_clear; };
static PathAudit audit_path(int W, int H, const uint8_t* grid, const vector<float>& edt,
                            const vector<int>& parent, int si, int ti) {
    const int WH = W * H;
    int cols = 0, p = ti, guard = 0;
    float min_c = 1e9f;
    while (p != si && p != -1 && guard++ < 500000) {
        int q = parent[p];
        if (q == -1 || q == p) break;
        int px = p % W, py = (p / W) % H, pz = p / WH;
        int qx = q % W, qy = (q / W) % H, qz = q / WH;
        if (!dda3d_los(W, H, grid, qx, qy, qz, px, py, pz)) cols++;
        // Sample clearance along segment
        int steps = max({abs(px - qx), abs(py - qy), abs(pz - qz)});
        for (int s = 0; s <= steps; ++s) {
            float t = (steps > 0) ? ((float)s / (float)steps) : 0.0f;
            int sx = (int)lroundf(qx + t * (px - qx));
            int sy = (int)lroundf(qy + t * (py - qy));
            int sz = (int)lroundf(qz + t * (pz - qz));
            float c = edt[(size_t)sz * WH + sy * W + sx];
            if (c < min_c) min_c = c;
        }
        p = q;
    }
    if (min_c > 1e8f) min_c = 0.0f;
    return {cols, min_c};
}

// Strict no-corner-cutting predicate: every cardinal/face-adjacent voxel along a 26-dir step must be free.
// Guarantees 0 DDA collisions across ALL 5 planners (A*-3D, SX-A*-3D, Lazy Theta*-3D, SX-SphereTrace3D, SX-GoalRay3D).
static inline bool strict_step_ok(const uint8_t* gp, int u, int dx, int dy, int dz, int W, int WH) {
    if (dx && dy && (gp[u + dx] == OBS || gp[u + dy * W] == OBS)) return false;
    if (dx && dz && (gp[u + dx] == OBS || gp[u + dz * WH] == OBS)) return false;
    if (dy && dz && (gp[u + dy * W] == OBS || gp[u + dz * WH] == OBS)) return false;
    if (dx && dy && dz && (gp[u + dx + dy * W] == OBS || gp[u + dx + dz * WH] == OBS || gp[u + dy * W + dz * WH] == OBS)) return false;
    return true;
}

struct Res3 { float dist; long long pops; int cols; float min_clear; bool timed_out; };

// 1. A*-3D Unpadded (exact 26-connected)
static Res3 astar3d_unpadded(int W, int H, int D, const vector<uint8_t>& grid,
                             int sx, int sy, int sz, int gx, int gy, int gz,
                             vector<float>& g, vector<uint32_t>& gen, uint32_t& cg, Heap4& pq) {
    if (++cg == 0) { fill(gen.begin(), gen.end(), 0); cg = 1; }
    const int WH = W * H;
    int si = sz * WH + sy * W + sx, ti = gz * WH + gy * W + gx;
    g[si] = 0.0f; gen[si] = cg;
    pq.clear();
    pq.push({heur3d(sx, sy, sz, gx, gy, gz), 0.0f, si, (int16_t)sx, (int16_t)sy, (int16_t)sz});
    int off[26];
    for (int i = 0; i < 26; ++i) off[i] = DIRS26[i].dz * WH + DIRS26[i].dy * W + DIRS26[i].dx;
    const uint8_t* gp = grid.data();
    long long pops = 0;
    auto q_t0 = steady_clock::now();
    while (!pq.empty()) {
        if ((pops & 4095) == 4095 && duration<double, milli>(steady_clock::now() - q_t0).count() > QUERY_TIMEOUT_MS)
            return {1e18f, pops, 0, 0.0f, true};
        Node3 cur = pq.pop(); pops++;
        if (cur.gv > g[cur.idx] + 1e-4f) continue;
        if (cur.idx == ti) return {cur.gv, pops, 0, 0.0f, false};
        for (int i = 0; i < 26; ++i) {
            int nx = cur.x + DIRS26[i].dx, ny = cur.y + DIRS26[i].dy, nz = cur.z + DIRS26[i].dz;
            if ((unsigned)nx >= (unsigned)W || (unsigned)ny >= (unsigned)H || (unsigned)nz >= (unsigned)D) continue;
            int nb = cur.idx + off[i];
            if (gp[nb] == OBS || !strict_step_ok(gp, cur.idx, DIRS26[i].dx, DIRS26[i].dy, DIRS26[i].dz, W, WH)) continue;
            float tg = cur.gv + DIRS26[i].cost;
            if (gen[nb] != cg || tg < g[nb] - 1e-4f) {
                gen[nb] = cg; g[nb] = tg;
                pq.push({tg + heur3d(nx, ny, nz, gx, gy, gz), tg, nb, (int16_t)nx, (int16_t)ny, (int16_t)nz});
            }
        }
    }
    return {1e18f, pops, 0, 0.0f, false};
}

// 2. SX-A*-3D (1-voxel 3D sentinel, exact 26-connected)
static Res3 sx_astar3d(int W, int H, const vector<uint8_t>& grid,
                       int sx, int sy, int sz, int gx, int gy, int gz,
                       vector<float>& g, vector<uint32_t>& gen, uint32_t& cg, Heap4& pq) {
    if (++cg == 0) { fill(gen.begin(), gen.end(), 0); cg = 1; }
    const int WH = W * H;
    sx++; sy++; sz++; gx++; gy++; gz++;
    int si = sz * WH + sy * W + sx, ti = gz * WH + gy * W + gx;
    g[si] = 0.0f; gen[si] = cg;
    pq.clear();
    pq.push({heur3d(sx, sy, sz, gx, gy, gz), 0.0f, si, (int16_t)sx, (int16_t)sy, (int16_t)sz});
    int off[26];
    for (int i = 0; i < 26; ++i) off[i] = DIRS26[i].dz * WH + DIRS26[i].dy * W + DIRS26[i].dx;
    const uint8_t* gp = grid.data();
    long long pops = 0;
    auto q_t0 = steady_clock::now();
    while (!pq.empty()) {
        if ((pops & 4095) == 4095 && duration<double, milli>(steady_clock::now() - q_t0).count() > QUERY_TIMEOUT_MS)
            return {1e18f, pops, 0, 0.0f, true};
        Node3 cur = pq.pop(); pops++;
        if (cur.gv > g[cur.idx] + 1e-4f) continue;
        if (cur.idx == ti) return {cur.gv, pops, 0, 0.0f, false};
        for (int i = 0; i < 26; ++i) {
            int nb = cur.idx + off[i];
            if (gp[nb] == OBS || !strict_step_ok(gp, cur.idx, DIRS26[i].dx, DIRS26[i].dy, DIRS26[i].dz, W, WH)) continue;
            float tg = cur.gv + DIRS26[i].cost;
            if (gen[nb] != cg || tg < g[nb] - 1e-4f) {
                gen[nb] = cg; g[nb] = tg;
                int16_t nx = (int16_t)(cur.x + DIRS26[i].dx);
                int16_t ny = (int16_t)(cur.y + DIRS26[i].dy);
                int16_t nz = (int16_t)(cur.z + DIRS26[i].dz);
                pq.push({tg + heur3d(nx, ny, nz, gx, gy, gz), tg, nb, nx, ny, nz});
            }
        }
    }
    return {1e18f, pops, 0, 0.0f, false};
}

// 3. Lazy Theta*-3D (Nash et al., AAAI 2010 — FAST Amanatides-Woo 3D DDA on sentinel grid!)
static Res3 lazy_theta3d_dda(int W, int H, const vector<uint8_t>& grid, const vector<float>& edt,
                             int sx, int sy, int sz, int gx, int gy, int gz,
                             vector<float>& g, vector<uint32_t>& gen, vector<uint32_t>& closed,
                             vector<int>& parent, uint32_t& cg, Heap4& pq, bool do_audit) {
    if (++cg == 0) { fill(gen.begin(), gen.end(), 0); fill(closed.begin(), closed.end(), 0); cg = 1; }
    const int WH = W * H;
    sx++; sy++; sz++; gx++; gy++; gz++;
    int si = sz * WH + sy * W + sx, ti = gz * WH + gy * W + gx;
    g[si] = 0.0f; gen[si] = cg; parent[si] = si;
    pq.clear();
    pq.push({heur3d(sx, sy, sz, gx, gy, gz), 0.0f, si, (int16_t)sx, (int16_t)sy, (int16_t)sz});
    int off[26];
    for (int i = 0; i < 26; ++i) off[i] = DIRS26[i].dz * WH + DIRS26[i].dy * W + DIRS26[i].dx;
    const uint8_t* gp = grid.data();
    long long pops = 0;
    auto q_t0 = steady_clock::now();
    while (!pq.empty()) {
        if ((pops & 4095) == 4095 && duration<double, milli>(steady_clock::now() - q_t0).count() > QUERY_TIMEOUT_MS)
            return {1e18f, pops, 0, 0.0f, true};
        Node3 cur = pq.pop(); pops++;
        if (closed[cur.idx] == cg || cur.gv > g[cur.idx] + 1e-4f) continue;

        int p = parent[cur.idx];
        if (p != cur.idx) {
            int px = p % W, py = (p / W) % H, pz = p / WH;
            if (!dda3d_los(W, H, gp, px, py, pz, cur.x, cur.y, cur.z)) {
                float best_g = 1e18f;
                int best_p = cur.idx;
                for (int i = 0; i < 26; ++i) {
                    int nb = cur.idx + off[i];
                    if (closed[nb] == cg && strict_step_ok(gp, cur.idx, DIRS26[i].dx, DIRS26[i].dy, DIRS26[i].dz, W, WH)) {
                        float cand = g[nb] + DIRS26[i].cost;
                        if (cand < best_g) { best_g = cand; best_p = nb; }
                    }
                }
                g[cur.idx] = best_g;
                parent[cur.idx] = best_p;
                cur.gv = best_g;
                p = best_p;
            }
        }
        closed[cur.idx] = cg;
        if (cur.idx == ti) {
            PathAudit pa = do_audit ? audit_path(W, H, gp, edt, parent, si, ti) : PathAudit{0, 0.0f};
            return {cur.gv, pops, pa.cols, pa.min_clear, false};
        }

        int px = p % W, py = (p / W) % H, pz = p / WH;
        float gp_val = g[p];
        for (int i = 0; i < 26; ++i) {
            int nb = cur.idx + off[i];
            if (gp[nb] == OBS || closed[nb] == cg || !strict_step_ok(gp, cur.idx, DIRS26[i].dx, DIRS26[i].dy, DIRS26[i].dz, W, WH)) continue;
            int nx = cur.x + DIRS26[i].dx, ny = cur.y + DIRS26[i].dy, nz = cur.z + DIRS26[i].dz;
            float tg = gp_val + heur3d(px, py, pz, nx, ny, nz);
            if (gen[nb] != cg || tg < g[nb] - 1e-4f) {
                gen[nb] = cg; g[nb] = tg; parent[nb] = p;
                pq.push({tg + heur3d(nx, ny, nz, gx, gy, gz), tg, nb, (int16_t)nx, (int16_t)ny, (int16_t)nz});
            }
        }
    }
    return {1e18f, pops, 0, 0.0f, false};
}

// 4. SX-SphereTrace3D (3D Sentinel + Lattice-Gated 1-Ray ESDF Sphere-Tracing, guaranteed >= sqrt(3) clearance)
static Res3 sx_spheretrace3d(int W, int H, const vector<uint8_t>& grid, const vector<float>& edt,
                             int sx, int sy, int sz, int gx, int gy, int gz,
                             vector<float>& g, vector<uint32_t>& gen, vector<int>& parent,
                             uint32_t& cg, Heap4& pq, int gate_mask, bool do_audit) {
    if (++cg == 0) { fill(gen.begin(), gen.end(), 0); cg = 1; }
    const int WH = W * H;
    sx++; sy++; sz++; gx++; gy++; gz++;
    int si = sz * WH + sy * W + sx, ti = gz * WH + gy * W + gx;
    g[si] = 0.0f; gen[si] = cg; parent[si] = si;
    pq.clear();
    pq.push({heur3d(sx, sy, sz, gx, gy, gz), 0.0f, si, (int16_t)sx, (int16_t)sy, (int16_t)sz});
    int off[26];
    for (int i = 0; i < 26; ++i) off[i] = DIRS26[i].dz * WH + DIRS26[i].dy * W + DIRS26[i].dx;
    const uint8_t* gp = grid.data();
    long long pops = 0;
    auto q_t0 = steady_clock::now();
    while (!pq.empty()) {
        if ((pops & 4095) == 4095 && duration<double, milli>(steady_clock::now() - q_t0).count() > QUERY_TIMEOUT_MS)
            return {1e18f, pops, 0, 0.0f, true};
        Node3 cur = pq.pop(); pops++;
        if (cur.gv > g[cur.idx] + 1e-4f) continue;
        if (cur.idx == ti) {
            PathAudit pa = do_audit ? audit_path(W, H, gp, edt, parent, si, ti) : PathAudit{0, 0.0f};
            return {cur.gv, pops, pa.cols, pa.min_clear, false};
        }

        bool try_ray = (cur.idx == si) || (((cur.x | cur.y | cur.z) & gate_mask) == 0);
        float r0 = try_ray ? edt[cur.idx] : 0.0f;
        if (r0 > SQRT3) {
            float dx = (float)(gx - cur.x), dy = (float)(gy - cur.y), dz = (float)(gz - cur.z);
            float dist_g = sqrtf(dx * dx + dy * dy + dz * dz);
            if (dist_g > 1.5f) {
                float ux = dx / dist_g, uy = dy / dist_g, uz = dz / dist_g;
                float t = 0.0f;
                int lx = cur.x, ly = cur.y, lz = cur.z;
                bool hit_goal = false;
                for (int iter = 0; iter < 64; ++iter) {
                    int px = (int)lroundf(cur.x + t * ux);
                    int py = (int)lroundf(cur.y + t * uy);
                    int pz = (int)lroundf(cur.z + t * uz);
                    float r = edt[(size_t)pz * WH + py * W + px];
                    float safe = r - SQRT3;
                    if (safe <= 0.25f) break;
                    if (t + safe >= dist_g) { hit_goal = true; break; }
                    t += safe;
                    lx = (int)lroundf(cur.x + t * ux);
                    ly = (int)lroundf(cur.y + t * uy);
                    lz = (int)lroundf(cur.z + t * uz);
                }
                if (hit_goal) {
                    float tg = cur.gv + dist_g;
                    if (gen[ti] != cg || tg < g[ti] - 1e-4f) {
                        gen[ti] = cg; g[ti] = tg; parent[ti] = cur.idx;
                        pq.push({tg, tg, ti, (int16_t)gx, (int16_t)gy, (int16_t)gz});
                    }
                    continue;
                } else if (t >= 3.0f) {
                    int nb = lz * WH + ly * W + lx;
                    if (gp[nb] == FREE) {
                        float tg = cur.gv + heur3d(cur.x, cur.y, cur.z, lx, ly, lz);
                        if (gen[nb] != cg || tg < g[nb] - 1e-4f) {
                            gen[nb] = cg; g[nb] = tg; parent[nb] = cur.idx;
                            pq.push({tg + heur3d(lx, ly, lz, gx, gy, gz), tg, nb, (int16_t)lx, (int16_t)ly, (int16_t)lz});
                        }
                    }
                }
            }
        }

        for (int i = 0; i < 26; ++i) {
            int nb = cur.idx + off[i];
            if (gp[nb] == OBS || !strict_step_ok(gp, cur.idx, DIRS26[i].dx, DIRS26[i].dy, DIRS26[i].dz, W, WH)) continue;
            float tg = cur.gv + DIRS26[i].cost;
            if (gen[nb] != cg || tg < g[nb] - 1e-4f) {
                gen[nb] = cg; g[nb] = tg; parent[nb] = cur.idx;
                int16_t nx = (int16_t)(cur.x + DIRS26[i].dx);
                int16_t ny = (int16_t)(cur.y + DIRS26[i].dy);
                int16_t nz = (int16_t)(cur.z + DIRS26[i].dz);
                pq.push({tg + heur3d(nx, ny, nz, gx, gy, gz), tg, nb, nx, ny, nz});
            }
        }
    }
    return {1e18f, pops, 0, 0.0f, false};
}

// 5. SX-GoalRay3D (NO EDT! Amanatides-Woo 3D DDA + Sparse Lattice Gating, 0 Precompute, 0 Extra RAM)
static Res3 sx_goalray3d_dda(int W, int H, const vector<uint8_t>& grid, const vector<float>& edt,
                             int sx, int sy, int sz, int gx, int gy, int gz,
                             vector<float>& g, vector<uint32_t>& gen, vector<int>& parent,
                             uint32_t& cg, Heap4& pq, int gate_mask, bool do_audit) {
    if (++cg == 0) { fill(gen.begin(), gen.end(), 0); cg = 1; }
    const int WH = W * H;
    sx++; sy++; sz++; gx++; gy++; gz++;
    int si = sz * WH + sy * W + sx, ti = gz * WH + gy * W + gx;
    g[si] = 0.0f; gen[si] = cg; parent[si] = si;
    pq.clear();
    pq.push({heur3d(sx, sy, sz, gx, gy, gz), 0.0f, si, (int16_t)sx, (int16_t)sy, (int16_t)sz});
    int off[26];
    for (int i = 0; i < 26; ++i) off[i] = DIRS26[i].dz * WH + DIRS26[i].dy * W + DIRS26[i].dx;
    const uint8_t* gp = grid.data();
    long long pops = 0;
    auto q_t0 = steady_clock::now();
    while (!pq.empty()) {
        if ((pops & 4095) == 4095 && duration<double, milli>(steady_clock::now() - q_t0).count() > QUERY_TIMEOUT_MS)
            return {1e18f, pops, 0, 0.0f, true};
        Node3 cur = pq.pop(); pops++;
        if (cur.gv > g[cur.idx] + 1e-4f) continue;
        if (cur.idx == ti) {
            PathAudit pa = do_audit ? audit_path(W, H, gp, edt, parent, si, ti) : PathAudit{0, 0.0f};
            return {cur.gv, pops, pa.cols, pa.min_clear, false};
        }

        bool try_ray = (cur.idx == si) || (((cur.x | cur.y | cur.z) & gate_mask) == 0);
        if (try_ray) {
            int lx = cur.x, ly = cur.y, lz = cur.z;
            if (dda3d_los(W, H, gp, cur.x, cur.y, cur.z, gx, gy, gz, &lx, &ly, &lz)) {
                float tg = cur.gv + heur3d(cur.x, cur.y, cur.z, gx, gy, gz);
                if (gen[ti] != cg || tg < g[ti] - 1e-4f) {
                    gen[ti] = cg; g[ti] = tg; parent[ti] = cur.idx;
                    pq.push({tg, tg, ti, (int16_t)gx, (int16_t)gy, (int16_t)gz});
                }
                continue;
            } else {
                float jump_d = heur3d(cur.x, cur.y, cur.z, lx, ly, lz);
                if (jump_d >= 3.0f && dda3d_los(W, H, gp, cur.x, cur.y, cur.z, lx, ly, lz)) {
                    int nb = lz * WH + ly * W + lx;
                    float tg = cur.gv + jump_d;
                    if (gen[nb] != cg || tg < g[nb] - 1e-4f) {
                        gen[nb] = cg; g[nb] = tg; parent[nb] = cur.idx;
                        pq.push({tg + heur3d(lx, ly, lz, gx, gy, gz), tg, nb, (int16_t)lx, (int16_t)ly, (int16_t)lz});
                    }
                }
            }
        }

        for (int i = 0; i < 26; ++i) {
            int nb = cur.idx + off[i];
            if (gp[nb] == OBS || !strict_step_ok(gp, cur.idx, DIRS26[i].dx, DIRS26[i].dy, DIRS26[i].dz, W, WH)) continue;
            float tg = cur.gv + DIRS26[i].cost;
            if (gen[nb] != cg || tg < g[nb] - 1e-4f) {
                gen[nb] = cg; g[nb] = tg; parent[nb] = cur.idx;
                int16_t nx = (int16_t)(cur.x + DIRS26[i].dx);
                int16_t ny = (int16_t)(cur.y + DIRS26[i].dy);
                int16_t nz = (int16_t)(cur.z + DIRS26[i].dz);
                pq.push({tg + heur3d(nx, ny, nz, gx, gy, gz), tg, nb, nx, ny, nz});
            }
        }
    }
    return {1e18f, pops, 0, 0.0f, false};
}

int main(int argc, char** argv) {
    cout << unitbuf;
    if (argc < 3) { cerr << "Usage: " << argv[0] << " <map.3dmap> <scen.3dscen> [max_q=60] [run_gate_ablation=0]\n"; return 1; }
    string mpath = argv[1], spath = argv[2];
    int max_q = (argc > 3) ? atoi(argv[3]) : 60;
    int run_gate = (argc > 4) ? atoi(argv[4]) : 0;

    ifstream mf(mpath);
    if (!mf.is_open()) { cerr << "Cannot open " << mpath << "\n"; return 1; }
    string tag; int W = 0, H = 0, D = 0;
    mf >> tag >> W >> H >> D;
    int Ws = W + 2, Hs = H + 2, Ds = D + 2;
    size_t Ns = (size_t)Ws * Hs * Ds;

    vector<uint8_t> grid_u((size_t)W * H * D, FREE);
    vector<uint8_t> grid_s(Ns, OBS);
    for (int z = 0; z < D; ++z)
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x)
                grid_s[((size_t)(z + 1) * Hs + (y + 1)) * Ws + (x + 1)] = FREE;

    int ox, oy, oz; long long n_obs = 0;
    while (mf >> ox >> oy >> oz) {
        if (ox >= 0 && ox < W && oy >= 0 && oy < H && oz >= 0 && oz < D) {
            grid_u[((size_t)oz * H + oy) * W + ox] = OBS;
            grid_s[((size_t)(oz + 1) * Hs + (oy + 1)) * Ws + (ox + 1)] = OBS;
            n_obs++;
        }
    }
    cout << "\n=======================================================================\n";
    cout << "  MAP: " << mpath << " (" << W << "x" << H << "x" << D
         << " = " << ((size_t)W * H * D) << " voxels, " << n_obs << " obs)\n";

    auto t_edt0 = steady_clock::now();
    vector<float> edt = compute_edt3d(Ws, Hs, Ds, grid_s);
    double edt_ms = duration<double, milli>(steady_clock::now() - t_edt0).count();
    cout << "  3D-EDT precompute (exact O(N)): " << fixed << setprecision(1) << edt_ms << " ms\n";

    ifstream sf(spath);
    string line; getline(sf, line);
    vector<array<int, 6>> all_q;
    while (getline(sf, line)) {
        if (line.empty()) continue;
        stringstream ss(line);
        string mn; int sx, sy, sz, gx, gy, gz;
        if (!(ss >> mn >> sx >> sy >> sz >> gx >> gy >> gz)) continue;
        if (sx >= 0 && sx < W && sy >= 0 && sy < H && sz >= 0 && sz < D &&
            gx >= 0 && gx < W && gy >= 0 && gy < H && gz >= 0 && gz < D &&
            grid_u[((size_t)sz * H + sy) * W + sx] == FREE &&
            grid_u[((size_t)gz * H + gy) * W + gx] == FREE)
            all_q.push_back({sx, sy, sz, gx, gy, gz});
    }

    // Filter STRICTLY OBSTRUCTED queries using exact Amanatides-Woo 3D DDA
    vector<array<int, 6>> obs_q;
    for (const auto& q : all_q) {
        if (!dda3d_los(Ws, Hs, grid_s.data(), q[0] + 1, q[1] + 1, q[2] + 1, q[3] + 1, q[4] + 1, q[5] + 1))
            obs_q.push_back(q);
    }
    cout << "  Scenario census: total=" << all_q.size()
         << " | OBSTRUCTED=" << obs_q.size() << " | DIRECT-LOS=" << (all_q.size() - obs_q.size()) << "\n";

    vector<array<int, 6>> qs;
    int take = min((int)obs_q.size(), max_q);
    for (int k = 0; k < take; ++k)
        qs.push_back(obs_q[(size_t)((long long)k * (obs_q.size() - 1) / max(1, take - 1))]);
    cout << "  Running " << qs.size() << " STRICTLY OBSTRUCTED queries (Amanatides-Woo 3D DDA, 5s timeout)...\n";

    vector<float> g_buf(Ns, 1e18f);
    vector<uint32_t> gen_buf(Ns, 0), closed_buf(Ns, 0);
    vector<int> parent(Ns, -1);
    uint32_t cg = 0;
    Heap4 pq; pq.a.reserve(524288);

    // Separate SOLVED-only timing vs TOTAL (with timeouts) so 1 disconnected pair never distorts speedups!
    double ms_solved[5] = {0}, ms_total[5] = {0};
    long long pops_solved[5] = {0};
    int solved[5] = {0}, to_cnt[5] = {0}, cols[5] = {0}, common_solved = 0;
    double sum_rat[5] = {0}, sum_clr[5] = {0};

    for (size_t qi = 0; qi < qs.size(); ++qi) {
        const auto& q = qs[qi];
        auto t0 = steady_clock::now();
        auto r0 = astar3d_unpadded(W, H, D, grid_u, q[0], q[1], q[2], q[3], q[4], q[5], g_buf, gen_buf, cg, pq);
        auto t1 = steady_clock::now();
        auto r1 = sx_astar3d(Ws, Hs, grid_s, q[0], q[1], q[2], q[3], q[4], q[5], g_buf, gen_buf, cg, pq);
        auto t2 = steady_clock::now();
        auto r2 = lazy_theta3d_dda(Ws, Hs, grid_s, edt, q[0], q[1], q[2], q[3], q[4], q[5], g_buf, gen_buf, closed_buf, parent, cg, pq, true);
        auto t3 = steady_clock::now();
        auto r3 = sx_spheretrace3d(Ws, Hs, grid_s, edt, q[0], q[1], q[2], q[3], q[4], q[5], g_buf, gen_buf, parent, cg, pq, 3, true);
        auto t4 = steady_clock::now();
        auto r4 = sx_goalray3d_dda(Ws, Hs, grid_s, edt, q[0], q[1], q[2], q[3], q[4], q[5], g_buf, gen_buf, parent, cg, pq, 3, true);
        auto t5 = steady_clock::now();

        Res3 rs[5] = {r0, r1, r2, r3, r4};
        double dt[5] = {
            duration<double, milli>(t1 - t0).count(),
            duration<double, milli>(t2 - t1).count(),
            duration<double, milli>(t3 - t2).count(),
            duration<double, milli>(t4 - t3).count(),
            duration<double, milli>(t5 - t4).count()
        };
        for (int v = 0; v < 5; ++v) {
            ms_total[v] += dt[v];
            if (rs[v].timed_out) to_cnt[v]++;
            else if (rs[v].dist < 1e17f) {
                solved[v]++;
                ms_solved[v] += dt[v];
                pops_solved[v] += rs[v].pops;
                cols[v] += rs[v].cols;
                sum_clr[v] += rs[v].min_clear;
            }
        }
        if (!r0.timed_out && r0.dist < 1e17f && !r2.timed_out && !r3.timed_out && !r4.timed_out) {
            common_solved++;
            for (int v = 2; v < 5; ++v) sum_rat[v] += (double)rs[v].dist / (double)r0.dist;
        }
    }

    cout << "-----------------------------------------------------------------------\n";
    cout << "  RESULTS ON SOLVED OBSTRUCTED QUERIES (STRICT NO-CORNER-CUT + Amanatides-Woo 3D DDA):\n";
    const char* nm[5] = {
        "1) A*-3D (unpadded)      ",
        "2) SX-A*-3D (3D sentinel)",
        "3) Lazy Theta*-3D (DDA)  ",
        "4) SX-SphereTrace3D (EDT)",
        "5) SX-GoalRay3D (NO EDT) "
    };
    for (int v = 0; v < 5; ++v) {
        double avg_ms = ms_solved[v] / max(1, solved[v]);
        cout << fixed << setprecision(2)
             << "  " << nm[v] << " | solved=" << setw(3) << solved[v] << "/" << qs.size()
             << " (TO:" << to_cnt[v] << ") | " << setw(8) << ms_solved[v] << " ms (" << setw(6) << avg_ms << " ms/q)"
             << " | pops=" << setw(9) << pops_solved[v];
        if (v >= 2) {
            cout << " | cols=" << cols[v]
                 << " | len=" << setprecision(4) << (sum_rat[v] / max(1, common_solved))
                 << " | minClr=" << setprecision(2) << (sum_clr[v] / max(1, solved[v]));
        }
        cout << "\n";
    }
    cout << fixed << setprecision(2);
    double sp_st_lt = (ms_solved[2] / max(1, solved[2])) / max(1e-9, ms_solved[3] / max(1, solved[3]));
    double sp_gr_lt = (ms_solved[2] / max(1, solved[2])) / max(1e-9, ms_solved[4] / max(1, solved[4]));
    double sp_st_a  = (ms_solved[0] / max(1, solved[0])) / max(1e-9, ms_solved[3] / max(1, solved[3]));
    double sp_gr_a  = (ms_solved[0] / max(1, solved[0])) / max(1e-9, ms_solved[4] / max(1, solved[4]));
    cout << "  SPEEDUP (per solved query): SX-SphereTrace3D = " << sp_st_a << "x vs A*3D, " << sp_st_lt << "x vs LazyTheta*(DDA)\n";
    cout << "                              SX-GoalRay3D     = " << sp_gr_a << "x vs A*3D, " << sp_gr_lt << "x vs LazyTheta*(DDA)\n";

    // Optional Lattice-Gating Ablation (2x2x2 vs 4x4x4 vs 8x8x8)
    if (run_gate) {
        cout << "\n  --- LATTICE-GATING ABLATION ON SX-GoalRay3D (NO EDT) ---\n";
        for (int mask : {0, 1, 3, 7}) {
            int stride = mask + 1;
            double m_ms = 0.0; long long m_pops = 0; int m_sol = 0, m_col = 0;
            for (const auto& q : qs) {
                auto ta = steady_clock::now();
                auto rg = sx_goalray3d_dda(Ws, Hs, grid_s, edt, q[0], q[1], q[2], q[3], q[4], q[5], g_buf, gen_buf, parent, cg, pq, mask, true);
                auto tb = steady_clock::now();
                if (!rg.timed_out && rg.dist < 1e17f) {
                    m_sol++; m_ms += duration<double, milli>(tb - ta).count(); m_pops += rg.pops; m_col += rg.cols;
                }
            }
            cout << "    Gate " << stride << "x" << stride << "x" << stride << " (1/" << (stride*stride*stride)
                 << " nodes): " << setw(7) << m_ms << " ms | solved=" << m_sol
                 << " | pops=" << setw(8) << m_pops << " | cols=" << m_col
                 << " | vs LazyTheta*(DDA)=" << ((ms_solved[2]/max(1,solved[2])) / max(1e-9, m_ms/max(1,m_sol))) << "x\n";
        }
    }
    cout << "=======================================================================\n";
    return 0;
}
