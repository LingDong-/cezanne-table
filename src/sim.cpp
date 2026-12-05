// Physics of the still life - a small position-based (XPBD, many substeps) solver written for this scene:
//  · rigid bodies carry a shell of collision spheres and a signed distance field (a union of spheres, and for
//    anything turned on a wheel an exact distance field of its profile - so bowls are really hollow);
//    contacts are "spheres of A against the distance field of B", with Coulomb friction
//  · cloths are particle grids (stretch / shear / bend constraints, crease memory, self collision),
//    coupled both ways to the rigid bodies
// Ported from the web demo statement by statement: storage is float32 where the demo used Float32Array and
// double elsewhere, and the order of operations is the same, so a run can be compared with the browser's.
#include "sim.h"
#include "sound.h"
#include "par.h"
#include <algorithm>
#include <chrono>
#include <unordered_map>
#include <cstdio>

// wall time per phase of a step, for the tools (physcheck --prof)
double physProf[10]; const char* physProfName[10] = {"broadphase", "cloths | bodies", "sound taps", "pairs again", "cloth-body", "cloth self", "cloth tri", "world+velocity", "sound substep", "end of step"};
static double profT;
static inline void lap(int k) { double t = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); if (k >= 0) physProf[k] += t - profT; profT = t; }

Phy PHY;
Params P;
int dirtyLevel = 3;
uint32_t paintSeed = 7;

// ───────────────────────────── math ─────────────────────────────
static double hsh(double i, double j) { double s = std::sin(i * 127.1 + j * 311.7) * 43758.5453; return s - std::floor(s); }
double noise2(double x, double y) {
  double i = std::floor(x), j = std::floor(y), fx = x - i, fy = y - j;
  fx = fx * fx * (3 - 2 * fx); fy = fy * fy * (3 - 2 * fy);
  return (hsh(i, j) * (1 - fx) + hsh(i + 1, j) * fx) * (1 - fy) + (hsh(i, j + 1) * (1 - fx) + hsh(i + 1, j + 1) * fx) * fy;
}
double sstep(double a, double b, double x) { double t = std::min(1.0, std::max(0.0, (x - a) / (b - a))); return t * t * (3 - 2 * t); }
std::array<double, 2> crom(const Profile& pts, double t) {
  int n = (int)pts.size() - 1; double x = std::min(std::max(t, 0.0), 1.0) * n;
  int i = std::min((int)std::floor(x), n - 1); double f = x - i;
  const auto &p0 = pts[std::max(i - 1, 0)], &p1 = pts[i], &p2 = pts[i + 1], &p3 = pts[std::min(i + 2, n)];
  std::array<double, 2> o;
  for (int k = 0; k < 2; k++)
    o[k] = 0.5 * (2 * p1[k] + (-p0[k] + p2[k]) * f + (2 * p0[k] - 5 * p1[k] + 4 * p2[k] - p3[k]) * f * f + (-p0[k] + 3 * p1[k] - 3 * p2[k] + p3[k]) * f * f * f);
  return o;
}
void qmul(const double* a, const double* b, double* o) {
  double ax = a[0], ay = a[1], az = a[2], aw = a[3], bx = b[0], by = b[1], bz = b[2], bw = b[3];
  o[0] = aw * bx + ax * bw + ay * bz - az * by; o[1] = aw * by - ax * bz + ay * bw + az * bx;
  o[2] = aw * bz + ax * by - ay * bx + az * bw; o[3] = aw * bw - ax * bx - ay * by - az * bz;
}
void qaxis(double x, double y, double z, double a, double* o) { double s = std::sin(a / 2); o[0] = x * s; o[1] = y * s; o[2] = z * s; o[3] = std::cos(a / 2); }
void qnorm(double* q) { double l = hyp4(q[0], q[1], q[2], q[3]); if (!l) l = 1; q[0] /= l; q[1] /= l; q[2] /= l; q[3] /= l; }

// ───────────────────────────── the room: table (a box) + back wall ─────────────────────────────
static const double TB_cx = 0, TB_cy = -2, TB_cz = (TABLE_Z + WALL_Z) / 2, TB_hx = 6, TB_hy = 2, TB_hz = (TABLE_Z - WALL_Z) / 2;
double sdWorld(double x, double y, double z, double* n) {
  double px = x - TB_cx, py = y - TB_cy, pz = z - TB_cz;
  double qx = std::fabs(px) - TB_hx, qy = std::fabs(py) - TB_hy, qz = std::fabs(pz) - TB_hz, d;
  if (qx <= 0 && qy <= 0 && qz <= 0) {
    if (qy >= qx && qy >= qz) { d = qy; n[0] = 0; n[1] = py < 0 ? -1 : 1; n[2] = 0; }
    else if (qx >= qz) { d = qx; n[0] = px < 0 ? -1 : 1; n[1] = 0; n[2] = 0; }
    else { d = qz; n[0] = 0; n[1] = 0; n[2] = pz < 0 ? -1 : 1; }
  } else {
    double ax = qx > 0 ? qx : 0, ay = qy > 0 ? qy : 0, az = qz > 0 ? qz : 0;
    d = hyp3(ax, ay, az); n[0] = (px < 0 ? -ax : ax) / d; n[1] = (py < 0 ? -ay : ay) / d; n[2] = (pz < 0 ? -az : az) / d;
  }
  double dw = z - WALL_Z; if (dw < d) { d = dw; n[0] = 0; n[1] = 0; n[2] = 1; }
  return d;
}

// ───────────────────────────── lathe distance fields ─────────────────────────────
double Lathe::exact(double r, double y) const {
  double best = 1e18; bool inside = false; int n = (int)poly.size();
  for (int i = 0; i < n - 1; i++) {
    const auto &a = poly[i], &b = poly[i + 1];
    double ex = b[0] - a[0], ey = b[1] - a[1], l2 = ex * ex + ey * ey;
    double t = l2 > 0 ? ((r - a[0]) * ex + (y - a[1]) * ey) / l2 : 0; t = t < 0 ? 0 : t > 1 ? 1 : t;
    double dx = r - a[0] - t * ex, dy = y - a[1] - t * ey, d2 = dx * dx + dy * dy; if (d2 < best) best = d2;
    if ((a[1] > y) != (b[1] > y) && a[0] + (y - a[1]) / ey * ex > r) inside = !inside;
  }
  double d = std::sqrt(best); return inside ? -d : d;
}
std::shared_ptr<Lathe> buildLathe(const Profile& poly) {
  auto L = std::make_shared<Lathe>(); L->poly = poly;
  double rmax = 0, ymin = 1e9, ymax = -1e9;
  for (auto& p : poly) { rmax = std::max(rmax, p[0]); ymin = std::min(ymin, p[1]); ymax = std::max(ymax, p[1]); }
  double h = 0.015, pad = 0.3;
  L->h = h; L->nr = (int)std::ceil((rmax + pad) / h) + 1; L->y0 = ymin - pad; L->ny = (int)std::ceil((ymax - ymin + 2 * pad) / h) + 1;
  L->rmax = rmax; L->ymin = ymin; L->ymax = ymax;
  L->grid.resize((size_t)L->nr * L->ny);
  par::forRange(L->ny, 8, [&](int j0, int j1) {
    for (int j = j0; j < j1; j++) for (int i = 0; i < L->nr; i++) L->grid[(size_t)j * L->nr + i] = (float)L->exact(i * h, L->y0 + j * h);
  });
  return L;
}
static double latheEval(const Lathe* L, double x, double y, double z, double* g) {
  double r = hyp2(x, z), gi = r / L->h, gj = (y - L->y0) / L->h, d, gr, gy;
  if (gi < L->nr - 1 && gj >= 0 && gj < L->ny - 1) {
    int i = (int)gi, j = (int)gj; double fx = gi - i, fy = gj - j; size_t o = (size_t)j * L->nr + i; const float* G = L->grid.data();
    double d00 = G[o], d10 = G[o + 1], d01 = G[o + L->nr], d11 = G[o + L->nr + 1];
    d = (d00 * (1 - fx) + d10 * fx) * (1 - fy) + (d01 * (1 - fx) + d11 * fx) * fy;
    gr = (d10 - d00) * (1 - fy) + (d11 - d01) * fy; gy = (d01 - d00) * (1 - fx) + (d11 - d10) * fx;
  } else { double e = 1e-3; d = L->exact(r, y); gr = L->exact(r + e, y) - d; gy = L->exact(r, y + e) - d; }
  double l = hyp2(gr, gy); if (l < 1e-9) { gr = 0; gy = 1; l = 1; } gr /= l; gy /= l;
  if (r > 1e-6) { g[0] = gr * x / r; g[2] = gr * z / r; } else { g[0] = gr; g[2] = 0; } g[1] = gy;
  return d;
}
void latheShell(const Profile& poly, std::vector<double>& out) {      // rings of small spheres just under the surface
  double rs = 0.02, acc = 0, next = 0.03;
  for (size_t i = 0; i + 1 < poly.size(); i++) {
    const auto &a = poly[i], &b = poly[i + 1]; double ex = b[0] - a[0], ey = b[1] - a[1], len = hyp2(ex, ey);
    if (len < 1e-9) continue;
    while (next <= acc + len) {
      double t = (next - acc) / len, cr = a[0] + t * ex + ey / len * rs, cy = a[1] + t * ey - ex / len * rs;
      if (cr < 0.05) { out.insert(out.end(), {0, cy, 0, rs}); }
      else {
        int m = (int)std::min(20.0, std::max(6.0, jsround(TAU * cr / 0.13))); double ph = std::fmod(i * 0.7, 1.0);
        for (int k = 0; k < m; k++) out.insert(out.end(), {cr * std::cos(TAU * (k + ph) / m), cy, cr * std::sin(TAU * (k + ph) / m), rs});
      }
      next += 0.09;
    }
    acc += len;
  }
}

// ───────────────────────────── rigid bodies ─────────────────────────────
static void setR(Body* b) {
  const double *q = b->q; double x = q[0], y = q[1], z = q[2], w = q[3], *R = b->R;
  R[0] = 1 - 2 * (y * y + z * z); R[1] = 2 * (x * y - z * w); R[2] = 2 * (x * z + y * w);
  R[3] = 2 * (x * y + z * w); R[4] = 1 - 2 * (x * x + z * z); R[5] = 2 * (y * z - x * w);
  R[6] = 2 * (x * z - y * w); R[7] = 2 * (y * z + x * w); R[8] = 1 - 2 * (x * x + y * y);
}
static void rotQ(Body* b, double tx, double ty, double tz) {
  double* q = b->q; double x = q[0], y = q[1], z = q[2], w = q[3];
  q[0] = x + 0.5 * (tx * w + ty * z - tz * y); q[1] = y + 0.5 * (ty * w + tz * x - tx * z);
  q[2] = z + 0.5 * (tz * w + tx * y - ty * x); q[3] = w + 0.5 * (-tx * x - ty * y - tz * z);
  qnorm(q); setR(b);
}
void setW(Body* b) { bool s = b->asleep || b->pinned; b->w = s ? 0 : b->invM; b->wI = s ? 0 : b->invI; }
void wakeBody(Body* b) { b->asleep = false; b->sleepT = 0; b->deepSleep = false; setW(b); }
void wakeAll() { for (Body* b : PHY.bodies) if (!b->deepSleep) wakeBody(b); for (Cloth* c : PHY.cloths) { c->asleep = false; c->sleepT = 0; } }
Body* makeBody(std::shared_ptr<Def> def, double x, double y, double z, const double* q) {
  Body* b = new Body();
  b->def = def; b->pos[0] = b->pp[0] = x; b->pos[1] = b->pp[1] = y; b->pos[2] = b->pp[2] = z;
  for (int k = 0; k < 4; k++) b->q[k] = q[k];
  b->invM = 1 / def->mass; b->invI = 1 / (0.4 * def->mass * def->inR * def->inR);
  b->sph = def->sph.data(); b->nsph = (int)def->sph.size(); b->sdfSph = def->sdfSph.data(); b->nsdf = (int)def->sdfSph.size();
  b->lathe = def->lathe.get(); b->boundR = def->boundR; b->mu = def->mu; b->roll = def->roll;
  b->box = def->box[0] > 0 ? def->box : nullptr; b->exact = b->lathe || b->box;
  qnorm(b->q); setR(b); setW(b); PHY.bodies.push_back(b);
  std::copy(b->pos, b->pos + 3, b->ppos); std::copy(b->q, b->q + 4, b->pq);
  return b;
}
double sdBody(const Body* b, double x, double y, double z, double* n) {
  const double* R = b->R; double dx = x - b->pos[0], dy = y - b->pos[1], dz = z - b->pos[2];
  double lx = R[0] * dx + R[3] * dy + R[6] * dz, ly = R[1] * dx + R[4] * dy + R[7] * dz, lz = R[2] * dx + R[5] * dy + R[8] * dz;
  double d = 1e18, g[3] = {0, 1, 0};
  if (b->lathe) d = latheEval(b->lathe, lx, ly, lz, g);
  if (b->box) {                            // rounded box
    const double* h = b->box; double rb = h[3];
    double qx = std::fabs(lx) - (h[0] - rb), qy = std::fabs(ly) - (h[1] - rb), qz = std::fabs(lz) - (h[2] - rb);
    double ox = std::max(qx, 0.0), oy = std::max(qy, 0.0), oz = std::max(qz, 0.0), lo = std::sqrt(ox * ox + oy * oy + oz * oz);
    d = lo + std::min(std::max(qx, std::max(qy, qz)), 0.0) - rb;
    if (lo > 1e-12) { g[0] = (lx < 0 ? -ox : ox) / lo; g[1] = (ly < 0 ? -oy : oy) / lo; g[2] = (lz < 0 ? -oz : oz) / lo; }
    else if (qx >= qy && qx >= qz) { g[0] = lx < 0 ? -1 : 1; g[1] = 0; g[2] = 0; }
    else if (qy >= qz) { g[0] = 0; g[1] = ly < 0 ? -1 : 1; g[2] = 0; }
    else { g[0] = 0; g[1] = 0; g[2] = lz < 0 ? -1 : 1; }
  }
  const float* S = b->sdfSph;
  for (int k = 0; k < b->nsdf; k += 4) {
    double ex = lx - S[k], ey = ly - S[k + 1], ez = lz - S[k + 2], l = std::sqrt(ex * ex + ey * ey + ez * ez), dd = l - S[k + 3];
    if (dd < d) { d = dd; if (l > 1e-9) { g[0] = ex / l; g[1] = ey / l; g[2] = ez / l; } }
  }
  n[0] = R[0] * g[0] + R[1] * g[1] + R[2] * g[2]; n[1] = R[3] * g[0] + R[4] * g[1] + R[5] * g[2]; n[2] = R[6] * g[0] + R[7] * g[1] + R[8] * g[2];
  return d;
}
static inline void applyP(Body* b, double rx, double ry, double rz, double px, double py, double pz) {
  if (b->w == 0) return;
  b->pos[0] += px * b->w; b->pos[1] += py * b->w; b->pos[2] += pz * b->w;
  double tx = (ry * pz - rz * py) * b->wI, ty = (rz * px - rx * pz) * b->wI, tz = (rx * py - ry * px) * b->wI;
  b->dth[0] += tx; b->dth[1] += ty; b->dth[2] += tz; rotQ(b, tx, ty, tz);
}
static inline void applyV(Body* b, double rx, double ry, double rz, double px, double py, double pz) {
  if (b->w == 0) return;
  b->vel[0] += px * b->w; b->vel[1] += py * b->w; b->vel[2] += pz * b->w;
  b->omg[0] += (ry * pz - rz * py) * b->wI; b->omg[1] += (rz * px - rx * pz) * b->wI; b->omg[2] += (rx * py - ry * px) * b->wI;
}
static inline double gw(const Body* b, double rx, double ry, double rz, double nx, double ny, double nz) {
  double cx = ry * nz - rz * ny, cy = rz * nx - rx * nz, cz = rx * ny - ry * nx; return b->w + b->wI * (cx * cx + cy * cy + cz * cz);
}

// Contacts of this substep, kept for the velocity pass after it; and what the sound heard. One of these per group of
// bodies that touch each other (see broadphase), so groups can be worked on side by side.
struct Con { Body *A, *B; int m; double d[10]; };
struct Ctx { std::vector<Con> cons; std::vector<SndRec> snd; };
static thread_local double bt[BT * 8], btJ[BT];
// A body's distance field is never less than (distance to its centre − bounding radius) − 0.011 (the lathe grid's
// interpolation can undershoot by at most a cell's diagonal; spheres not at all). Points farther than this slack beyond
// a contact distance are skipped without evaluating the field: the result is the same as evaluating it.
static const double SDF_SLACK = 0.02;

// All the spheres of A (indices ks, or every one) against B (null = table and wall). The contacts of one pair are found
// first and then resolved together, each with 1/m of its correction, so that a body landing flat is not spun round.
static void contactBatch(Ctx& X, Body* A, Body* B, const int* ks, int nks) {
  const float* S = A->sph; const double* R = A->R; int cnt = ks ? nks : A->nsph >> 2, m = 0; double n[3];
  for (int q = 0; q < cnt; q++) {
    int k = ks ? ks[q] : q * 4; double lx = S[k], ly = S[k + 1], lz = S[k + 2], rs = S[k + 3];
    double ox = R[0] * lx + R[1] * ly + R[2] * lz, oy = R[3] * lx + R[4] * ly + R[5] * lz, oz = R[6] * lx + R[7] * ly + R[8] * lz;
    if (B) {     // plainly clear of B's bounding sphere: its distance field could not say otherwise (see clearOf)
      double ex = A->pos[0] + ox - B->pos[0], ey = A->pos[1] + oy - B->pos[1], ez = A->pos[2] + oz - B->pos[2], l = rs + B->boundR + SDF_SLACK;
      if (ex * ex + ey * ey + ez * ez > l * l) continue;
    }
    double sd = B ? sdBody(B, A->pos[0] + ox, A->pos[1] + oy, A->pos[2] + oz, n) : sdWorld(A->pos[0] + ox, A->pos[1] + oy, A->pos[2] + oz, n);
    if (sd >= rs || m >= BT) continue;
    double* o = bt + m++ * 8; o[0] = ox; o[1] = oy; o[2] = oz; o[3] = sd; o[4] = rs; o[5] = n[0]; o[6] = n[1]; o[7] = n[2];
  }
  if (!m) return;
  A->touch = 1;
  if (B) {
    B->touch = 1;
    if (A->asleep && !B->asleep && B->spd > 0.25) A->wake = 1;
    if (B->asleep && !A->asleep && A->spd > 0.25) B->wake = 1;
  }
  if (A->w == 0 && (!B || B->w == 0)) return;
  double sc = 1.0 / m, ax = A->pos[0], ay = A->pos[1], az = A->pos[2];
  double bx = B ? B->pos[0] : 0, by = B ? B->pos[1] : 0, bz = B ? B->pos[2] : 0, mu = B ? 0.5 * (A->mu + B->mu) : A->mu;
  double tv = 0, tj = 0, tn = 0, ts = 0; int to = 0;     // for the sound: hardest closing speed, impulse, load, load × slip
  for (int q = 0; q < m; q++) {
    const double* o = bt + q * 8; double sd = o[3], rs = o[4], nx = o[5], ny = o[6], nz = o[7];
    double rax = o[0] - nx * rs, ray = o[1] - ny * rs, raz = o[2] - nz * rs;
    double rbx = 0, rby = 0, rbz = 0, wB = 0;
    if (B) { rbx = ax + o[0] - nx * sd - bx; rby = ay + o[1] - ny * sd - by; rbz = az + o[2] - nz * sd - bz; wB = gw(B, rbx, rby, rbz, nx, ny, nz); }
    double ws = gw(A, rax, ray, raz, nx, ny, nz) + wB;
    const double *va = A->vel, *oa = A->omg;
    double vn = (va[0] + oa[1] * raz - oa[2] * ray) * nx + (va[1] + oa[2] * rax - oa[0] * raz) * ny + (va[2] + oa[0] * ray - oa[1] * rax) * nz;
    if (B) { const double *vb = B->vel, *ob = B->omg; vn -= (vb[0] + ob[1] * rbz - ob[2] * rby) * nx + (vb[1] + ob[2] * rbx - ob[0] * rbz) * ny + (vb[2] + ob[0] * rby - ob[1] * rbx) * nz; }
    X.cons.emplace_back(); Con& c = X.cons.back(); c.A = A; c.B = B; c.m = q == 0 ? m : 0;
    c.d[0] = rax; c.d[1] = ray; c.d[2] = raz; c.d[3] = rbx; c.d[4] = rby; c.d[5] = rbz; c.d[6] = nx; c.d[7] = ny; c.d[8] = nz; c.d[9] = vn;
    double lam = (rs - sd) / ws * sc;
    if (vn < tv) { tv = vn; to = q * 8; } if (vn < 0) tj -= vn / ws; tn += lam;
    applyP(A, rax, ray, raz, nx * lam, ny * lam, nz * lam);
    if (B) applyP(B, rbx, rby, rbz, -nx * lam, -ny * lam, -nz * lam);
    // friction: undo the tangential slip of the two contact points over this substep, up to the Coulomb limit
    const double* da = A->dth;
    double sx = A->pos[0] - A->pp[0] + da[1] * raz - da[2] * ray, sy = A->pos[1] - A->pp[1] + da[2] * rax - da[0] * raz, sz = A->pos[2] - A->pp[2] + da[0] * ray - da[1] * rax;
    if (B) { const double* db = B->dth; sx -= B->pos[0] - B->pp[0] + db[1] * rbz - db[2] * rby; sy -= B->pos[1] - B->pp[1] + db[2] * rbx - db[0] * rbz; sz -= B->pos[2] - B->pp[2] + db[0] * rby - db[1] * rbx; }
    double sn = sx * nx + sy * ny + sz * nz; sx -= sn * nx; sy -= sn * ny; sz -= sn * nz;
    double sl = std::sqrt(sx * sx + sy * sy + sz * sz);
    if (sl > 1e-10) {
      sx /= sl; sy /= sl; sz /= sl;
      double wt = gw(A, rax, ray, raz, sx, sy, sz) + (B ? gw(B, rbx, rby, rbz, sx, sy, sz) : 0);
      double lt = sl / wt * sc, lim = mu * lam; if (lt > lim) { ts += lam * sl * (1 - lim / lt); lt = lim; }
      applyP(A, rax, ray, raz, -sx * lt, -sy * lt, -sz * lt);
      if (B) applyP(B, rbx, rby, rbz, sx * lt, sy * lt, sz * lt);
    }
  }
  if (SND_tap) X.snd.push_back(SND_prep(A, B, -tv, tj * sc, tn, ts, bt + to));
}
static void integrateBody(Body* b, double h) {
  double *p = b->pos, *v = b->vel, *o = b->omg;
  b->pp[0] = p[0]; b->pp[1] = p[1]; b->pp[2] = p[2]; b->dth[0] = b->dth[1] = b->dth[2] = 0; b->touch = 0;
  if (b->w == 0) return;
  if (b->hasHeld) {      // carried: servo towards the hand
    const Held& H = b->held;
    double vx = (H.t[0] - p[0]) * 14, vy = (H.t[1] - p[1]) * 14, vz = (H.t[2] - p[2]) * 14, sp = hyp3(vx, vy, vz);
    if (sp > 16) { vx *= 16 / sp; vy *= 16 / sp; vz *= 16 / sp; }
    v[0] += (vx - v[0]) * 0.3; v[1] += (vy - v[1]) * 0.3; v[2] += (vz - v[2]) * 0.3;
    double c[4] = {-b->q[0], -b->q[1], -b->q[2], b->q[3]}, e[4]; qmul(H.q, c, e);
    double s = e[3] < 0 ? -20 : 20, wx = e[0] * s, wy = e[1] * s, wz = e[2] * s, wl = hyp3(wx, wy, wz);
    if (wl > 10) { wx *= 10 / wl; wy *= 10 / wl; wz *= 10 / wl; }
    o[0] += (wx - o[0]) * 0.3; o[1] += (wy - o[1]) * 0.3; o[2] += (wz - o[2]) * 0.3;
  } else v[1] -= PHY.g * h;
  p[0] += v[0] * h; p[1] += v[1] * h; p[2] += v[2] * h;
  b->dth[0] = o[0] * h; b->dth[1] = o[1] * h; b->dth[2] = o[2] * h; rotQ(b, b->dth[0], b->dth[1], b->dth[2]);
}

// ───────────────────────────── cloth ─────────────────────────────
static double clothRidges(double x, double s, double k) {
  double wx = x + 0.45 * (noise2(x * 0.7 + 3 + k, s * 0.7) - 0.5), ws = s + 0.45 * (noise2(x * 0.7, s * 0.7 + 9 + k) - 0.5);
  auto ridge = [&](double dx, double ds, double f, double ph, double p) { return std::pow(0.5 + 0.5 * std::sin((wx * dx + ws * ds) * f + ph + k), p); };
  double h = 0.26 * ridge(0.8, 0.6, 3.3, 0.5, 3) + 0.18 * ridge(-0.55, 0.83, 4.6, 2.0, 3) + 0.06 * ridge(1, 0.12, 7.1, 4.0, 2);
  return h * (0.25 + 0.95 * noise2(x * 0.9 + 11 + k, s * 0.9 + 5));
}
struct ClothOpt { double W, H, cx, cz, y, yaw, crumple, seed; bool onTop = false; };
Cloth* makeCloth(const ClothOpt& o) {
  double L = 0.075; Cloth* c = new Cloth();
  int nx = (int)jsround(o.W / L) + 1, ny = (int)jsround(o.H / L) + 1, n = nx * ny;
  c->nx = nx; c->ny = ny; c->n = n; c->L = L; c->W = (nx - 1) * L; c->H = (ny - 1) * L; c->rcS = 0.4 * L;
  c->x.assign(n * 3, 0); c->p.assign(n * 3, 0); c->v.assign(n * 3, 0);
  c->w.assign(n, (float)(1 / (0.8 * L * L))); c->w0 = 1 / (0.8 * L * L);
  c->gr.assign(n, 0); c->grN.assign(n, 0); c->load.assign(n, 0); c->pin.assign(n, 0); c->held.assign(n, 0); c->cand.resize(4096);
  double cr = o.crumple, sq = 1 - 0.13 * cr, ca = std::cos(o.yaw), sa = std::sin(o.yaw), k = o.seed * 7.31, W = c->W, H = c->H;
  float* X = c->x.data();
  for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
    int a = (j * nx + i) * 3; double lx = (i * L - W / 2) * sq, lz = (j * L - H / 2) * sq;
    X[a] = (float)(o.cx + lx * ca + lz * sa); X[a + 2] = (float)(o.cz - lx * sa + lz * ca); X[a + 1] = (float)(o.y + 2.6 * cr * clothRidges(i * L, j * L, k));
  }
  if (o.onTop && PHY.betterSelf && !PHY.cloths.empty()) {
    // thick cloth, put down by hand: start above whatever cloth is already there, not inside it (two crumpled sheets
    // dropped onto each other begin tangled, and may stay so); from then on the two are kept apart
    const double cs = 0.15; std::unordered_map<int64_t, float> top;
    auto key = [&](double x, double z) { return (int64_t)(((uint64_t)(int64_t)std::floor(x / cs) << 32) ^ (uint64_t)(uint32_t)(int32_t)std::floor(z / cs)); };
    for (Cloth* o2 : PHY.cloths) for (int q = 0; q < o2->n; q++) {
      int64_t k = key(o2->x[q * 3], o2->x[q * 3 + 2]); auto it = top.find(k); if (it == top.end() || o2->x[q * 3 + 1] > it->second) top[k] = o2->x[q * 3 + 1];
    }
    for (int q = 0; q < n; q++) {
      double x = X[q * 3], z = X[q * 3 + 2], need = -1e9;
      for (int dx = -1; dx <= 1; dx++) for (int dz = -1; dz <= 1; dz++) { auto it = top.find(key(x + dx * cs, z + dz * cs)); if (it != top.end()) need = std::max(need, (double)it->second + 0.1); }
      if (X[q * 3 + 1] < need) X[q * 3 + 1] = (float)need;
    }
    c->layered = true;
  }
  std::vector<int> A, B; std::vector<double> Rr;
  auto dist = [&](int a, int b) { return hyp3((double)X[a * 3] - X[b * 3], (double)X[a * 3 + 1] - X[b * 3 + 1], (double)X[a * 3 + 2] - X[b * 3 + 2]); };
  for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
    int a = j * nx + i;
    if (i + 1 < nx) { A.push_back(a); B.push_back(a + 1); Rr.push_back(L); }
    if (j + 1 < ny) { A.push_back(a); B.push_back(a + nx); Rr.push_back(L); }
  }
  c->nS = (int)A.size();
  for (int j = 0; j + 1 < ny; j++) for (int i = 0; i + 1 < nx; i++) {
    int a = j * nx + i;
    A.push_back(a); B.push_back(a + nx + 1); Rr.push_back(L * M_SQRT2); A.push_back(a + 1); B.push_back(a + nx); Rr.push_back(L * M_SQRT2);
  }
  c->nSh = (int)A.size();
  // pull the crumpled starting shape into one the fabric can really take (no stretch), then remember its creases:
  // the bending constraints rest at whatever angle the cloth starts with
  for (int it = 0; it < 60; it++) for (size_t k = 0; k < A.size(); k++) {
    int a = A[k] * 3, b = B[k] * 3; double dx = (double)X[b] - X[a], dy = (double)X[b + 1] - X[a + 1], dz = (double)X[b + 2] - X[a + 2];
    double d = hyp3(dx, dy, dz); if (!d) d = 1;
    double s = 0.5 * (d - Rr[k]) / d * ((int)k < c->nS ? 1 : 0.5);
    X[a] += s * dx; X[a + 1] += s * dy * 0.3; X[a + 2] += s * dz; X[b] -= s * dx; X[b + 1] -= s * dy * 0.3; X[b + 2] -= s * dz;
  }
  c->p = c->x;
  for (int sp : {2, 4}) {
    if (sp == 4) c->nB2 = (int)A.size();
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
      int a = j * nx + i;
      if (i + sp < nx) { A.push_back(a); B.push_back(a + sp); Rr.push_back(std::min(sp * L, dist(a, a + sp))); }
      if (j + sp < ny) { A.push_back(a); B.push_back(a + sp * nx); Rr.push_back(std::min(sp * L, dist(a, a + sp * nx))); }
    }
  }
  c->cA = A; c->cB = B; c->rest.resize(Rr.size()); for (size_t k = 0; k < Rr.size(); k++) c->rest[k] = (float)Rr[k];
  PHY.cloths.push_back(c);
  return c;
}
static void clothIntegrate(Cloth* c, double h) {
  float *x = c->x.data(), *p = c->p.data(), *v = c->v.data(); const float* w = c->w.data();
  double gh = PHY.g * h, damp = std::max(0.0, 1 - (c->age < 1.2 ? 6 : 1.2) * h);
  for (int i = 0, a = 0; i < c->n; i++, a += 3) {
    p[a] = x[a]; p[a + 1] = x[a + 1]; p[a + 2] = x[a + 2];
    if (w[i] == 0) continue;
    v[a + 1] -= gh; v[a] *= damp; v[a + 1] *= damp; v[a + 2] *= damp;
    x[a] += v[a] * h; x[a + 1] += v[a + 1] * h; x[a + 2] += v[a + 2] * h;
  }
  if (Grab* g = c->grab.get())
    for (size_t k = 0; k < g->ids.size(); k++) {
      int a = g->ids[k] * 3;
      double dx = g->base[k * 3] + g->d[0] - x[a], dy = g->base[k * 3 + 1] + g->d[1] - x[a + 1], dz = g->base[k * 3 + 2] + g->d[2] - x[a + 2], l = hyp3(dx, dy, dz), m = 0.025;
      if (l > m) { dx *= m / l; dy *= m / l; dz *= m / l; } x[a] += dx; x[a + 1] += dy; x[a + 2] += dz;
    }
}
static void clothConstraints(Cloth* c, double h) {
  float* x = c->x.data(); const float *w = c->w.data(), *rest = c->rest.data(); const int *cA = c->cA.data(), *cB = c->cB.data();
  double ih2 = 1 / (h * h), aSh = 2e-6 * ih2, aB = std::pow(10, 5.5 - 4.5 * PHY.bend);
  auto run = [&](int k0, int k1, double al) {
    for (int k = k0; k < k1; k++) {
      int i = cA[k], j = cB[k]; double wi = w[i], wj = w[j], ws = wi + wj; if (ws == 0) continue;
      float *xa = x + i * 3, *xb = x + j * 3;
      double dx = (double)xb[0] - xa[0], dy = (double)xb[1] - xa[1], dz = (double)xb[2] - xa[2], d = std::sqrt(dx * dx + dy * dy + dz * dz);
      if (d < 1e-9) continue;
      double s = (d - rest[k]) / ((ws + al) * d), si = s * wi, sj = s * wj;
      xa[0] += si * dx; xa[1] += si * dy; xa[2] += si * dz; xb[0] -= sj * dx; xb[1] -= sj * dy; xb[2] -= sj * dz;
    }
  };
  run(c->nSh, (int)c->cA.size(), aB); run(c->nS, c->nSh, aSh); run(0, c->nS, 0);
}
struct ClothTap { double sLand = 0, sLandX = 0, sRub = 0, sRubG = 0, sRubX = 0; };
static void clothBodies(Cloth* c, int q0, int q1, double ih, ClothTap& T) {
  float *x = c->x.data(), *p = c->p.data(), *load = c->load.data(); const float *w = c->w.data(), *cv = c->v.data();
  const uint8_t* gr = c->gr.data(); const int* cand = c->cand.data(); auto& B = PHY.bodies; bool stat = c->asleep, tap = SND_tap;
  double n[3];
  for (int q = q0; q < q1; q += 2) {
    Body* b = B[cand[q]]; int i = cand[q + 1], a = i * 3;
    if (stat && b->w == 0) continue;
    { double ex = x[a] - b->pos[0], ey = x[a + 1] - b->pos[1], ez = x[a + 2] - b->pos[2], l = RCB + b->boundR + SDF_SLACK; if (ex * ex + ey * ey + ez * ez > l * l) continue; }
    double sd = sdBody(b, x[a], x[a + 1], x[a + 2], n), d = sd - RCB; if (d >= 0) continue; if (d < -0.012) d = -0.012;      // ease out of deep overlaps
    double nx = n[0], ny = n[1], nz = n[2]; b->onCloth = 2; b->touch = 1;
    if (sd < 0 && b->lathe) {      // inside a thin wall: leave by the side it came in from, not by whichever face is nearer
      double s0 = sdBody(b, p[a] + b->pos[0] - b->pp[0], p[a + 1] + b->pos[1] - b->pp[1], p[a + 2] + b->pos[2] - b->pp[2], n); if (s0 > 0) { nx = n[0]; ny = n[1]; nz = n[2]; }
    }
    if (stat) { if (b->spd > 0.15) c->wake = 1; }
    else if (b->asleep) {
      if (c->grab) b->wake = 1;
      else {                               // (fruit set down as painted needs a real tug, not the cloth settling)
        double ux = (double)x[a] - p[a], uy = (double)x[a + 1] - p[a + 1], uz = (double)x[a + 2] - p[a + 2]; if ((ux * ux + uy * uy + uz * uz) * ih * ih > (b->deepSleep ? 9 : 2.2)) b->wake = 1;
      }
    }
    double rx = x[a] - nx * sd - b->pos[0], ry = x[a + 1] - ny * sd - b->pos[1], rz = x[a + 2] - nz * sd - b->pos[2];
    double wp = stat ? 0 : (double)w[i], my = ny, wpe = wp;
    if (gr[i] && ny < 0) { my = 0; wpe = wp * (nx * nx + nz * nz); }       // a supported particle cannot be pressed down
    double ws = wpe + gw(b, rx, ry, rz, nx, ny, nz); if (ws < 1e-12) continue;
    double lam = -d / ws;
    if (tap) {
      const double *vb = b->vel, *ob = b->omg;
      double va = (vb[0] + ob[1] * rz - ob[2] * ry) * nx + (vb[1] + ob[2] * rx - ob[0] * rz) * ny + (vb[2] + ob[0] * ry - ob[1] * rx) * nz; b->cC = c;
      if (gr[i] && ny < -0.3) { b->cN += lam; if (va > b->cV) { b->cV = va; b->cX = x[a]; b->cZ = x[a + 2]; } }      // borne by cloth lying on the table
      else { double vr = va - cv[a] * nx - cv[a + 1] * ny - cv[a + 2] * nz; if (vr > 0.7) { T.sLand += 0.5 * (vr - 0.7); T.sLandX += 0.5 * (vr - 0.7) * x[a]; } }
    }
    x[a] += wp * lam * nx; x[a + 1] += wp * lam * my; x[a + 2] += wp * lam * nz;
    applyP(b, rx, ry, rz, -nx * lam, -ny * lam, -nz * lam);
    if (ny < 0) load[i] -= lam * ny;
    const double* db = b->dth;
    double sx = x[a] - p[a] - (b->pos[0] - b->pp[0] + db[1] * rz - db[2] * ry), sy = x[a + 1] - p[a + 1] - (b->pos[1] - b->pp[1] + db[2] * rx - db[0] * rz), sz = x[a + 2] - p[a + 2] - (b->pos[2] - b->pp[2] + db[0] * ry - db[1] * rx);
    double sn = sx * nx + sy * ny + sz * nz; sx -= sn * nx; sy -= sn * ny; sz -= sn * nz;
    double sl = std::sqrt(sx * sx + sy * sy + sz * sz); if (sl < 1e-10) continue;
    sx /= sl; sy /= sl; sz /= sl;
    double wt = wp + gw(b, rx, ry, rz, sx, sy, sz); if (wt < 1e-12) continue;
    double lt = sl / wt, lm = MU_CB * lam;
    if (lt > lm) {
      if (tap) { double r = sl * (1 - lm / lt); if (r > RUB0) { T.sRub += r * b->rub; T.sRubG += r * b->rub * b->go; T.sRubX += r * b->rub * x[a]; } }
      lt = lm;
    }
    x[a] -= sx * lt * wp; x[a + 1] -= sy * lt * wp; x[a + 2] -= sz * lt * wp;
    applyP(b, rx, ry, rz, sx * lt, sy * lt, sz * lt);
  }
}
// Table and wall. Each particle on its own, so the work can be split up without changing the result; the sound's
// sums are kept per chunk and added up in order afterwards.
struct WorldTap { double sLand = 0, sLandX = 0, sSw = 0, sSwX = 0, sSwN = 0; };
static void clothWorldRange(Cloth* c, int i0, int i1, WorldTap& T) {
  float *x = c->x.data(); const float *p = c->p.data(), *w = c->w.data(), *load = c->load.data(), *cv = c->v.data();
  uint8_t* grN = c->grN.data(); const double zf = TABLE_Z - 0.06, zb = WALL_Z + 0.06; bool tap = SND_tap; double n[3];
  for (int i = i0, a = i0 * 3; i < i1; i++, a += 3) {
    double y = x[a + 1], z = x[a + 2], d, nx = 0, ny = 1, nz = 0;
    if (y > 0.4 && z > WALL_Z + 0.4) continue;
    if (y > -0.05 && z < zf && z > zb && x[a] > -5.9 && x[a] < 5.9) d = y - RCT;       // plainly on the table top
    else { d = sdWorld(x[a], y, z, n) - RCT; nx = n[0]; ny = n[1]; nz = n[2]; }
    if (d >= 0.004) continue; grN[i] = 1; if (d >= 0 || w[i] == 0) continue;
    if (tap) { double vn = -(cv[a] * nx + cv[a + 1] * ny + cv[a + 2] * nz); if (vn > 0.7) { T.sLand += vn - 0.7; T.sLandX += (vn - 0.7) * x[a]; } }
    x[a] -= nx * d; x[a + 1] -= ny * d; x[a + 2] -= nz * d;
    double sx = (double)x[a] - p[a], sy = (double)x[a + 1] - p[a + 1], sz = (double)x[a + 2] - p[a + 2], sn = sx * nx + sy * ny + sz * nz;
    sx -= sn * nx; sy -= sn * ny; sz -= sn * nz;
    double sl = std::sqrt(sx * sx + sy * sy + sz * sz), lim = MU_CT * (-d + load[i] * w[i]);
    double f = sl <= lim ? 1 : lim / sl;
    if (tap && f < 1) { double r = sl * (1 - f); if (r > RUB0) { T.sSw += r; T.sSwX += r * x[a]; T.sSwN++; } }
    x[a] -= sx * f; x[a + 1] -= sy * f; x[a + 2] -= sz * f;
  }
  for (int i = i0, a = i0 * 3; i < i1; i++, a += 3) {         // …and it rounds the table's front edge instead of cutting the corner
    double ey = x[a + 1] + 0.02, ez = x[a + 2] - TABLE_Z + 0.02;
    if (ey > 0.075 || ey < -0.075 || ez > 0.075 || ez < -0.075 || w[i] == 0) continue;
    double r = std::sqrt(ey * ey + ez * ez); if (r >= 0.075) continue;
    if (r < 1e-5) { x[a + 1] += 0.053; x[a + 2] += 0.053; } else { double s = (0.075 - r) / r; x[a + 1] += ey * s; x[a + 2] += ez * s; }
  }
}
// The velocities of a cloth's particles after a substep.
static void clothVelRange(Cloth* c, int i0, int i1, double ih) {
  const float *x = c->x.data(), *p = c->p.data(); float* v = c->v.data();
  for (int a = i0 * 3; a < i1 * 3; a += 3) {
    double ux = ((double)x[a] - p[a]) * ih, uy = ((double)x[a + 1] - p[a + 1]) * ih, uz = ((double)x[a + 2] - p[a + 2]) * ih, q = ux * ux + uy * uy + uz * uz;
    if (q < 0.09) { double k = 0.55 + 1.5 * std::sqrt(q); ux *= k; uy *= k; uz *= k; }          // linen does not quiver: slow motion dies out
    else if (q > 900) { double k = 30 / std::sqrt(q); ux *= k; uy *= k; uz *= k; }
    v[a] = ux; v[a + 1] = uy; v[a + 2] = uz;
  }
}

// ── point against triangle: the demo's particle spheres leave gaps that a fold can slip through (a particle crossing
// the middle of a cell is pushed sideways by its four corners, not back out). So each triangle of cloth is also given
// a little thickness on both sides: a particle that comes within it, over the triangle, is pushed back out along the
// triangle's normal, on the side it is on now (no memory of sides, so cloths that start out tangled can still come
// apart the way they do in the web version). Candidates come from the spheres' search: a triangle that close has a
// corner among the particle's neighbours. ──
struct PT { int ci, i, cj, t; };                     // particle i of cloth ci against triangle t of cloth cj
static std::vector<PT> ptPairs;
static inline void triVerts(const Cloth* c, int t, int* v) {   // two triangles per grid cell
  int cell = t >> 1, ci = cell % (c->nx - 1), cj = cell / (c->nx - 1), a = cj * c->nx + ci;
  if (t & 1) { v[0] = a + 1; v[1] = a + c->nx + 1; v[2] = a + c->nx; } else { v[0] = a; v[1] = a + 1; v[2] = a + c->nx; }
}
// The point's height over the triangle's plane (along its unit normal n), and the barycentric weights of its foot.
static bool overTri(const double* p, const double* a, const double* b, const double* c, double* w, double* n, double* h) {
  double e1[3], e2[3], ap[3];
  for (int k = 0; k < 3; k++) { e1[k] = b[k] - a[k]; e2[k] = c[k] - a[k]; ap[k] = p[k] - a[k]; }
  n[0] = e1[1] * e2[2] - e1[2] * e2[1]; n[1] = e1[2] * e2[0] - e1[0] * e2[2]; n[2] = e1[0] * e2[1] - e1[1] * e2[0];
  double nl = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]); if (nl < 1e-12) return false;
  n[0] /= nl; n[1] /= nl; n[2] /= nl; *h = ap[0] * n[0] + ap[1] * n[1] + ap[2] * n[2];
  double d00 = e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2], d01 = e1[0] * e2[0] + e1[1] * e2[1] + e1[2] * e2[2], d11 = e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2];
  double d20 = ap[0] * e1[0] + ap[1] * e1[1] + ap[2] * e1[2], d21 = ap[0] * e2[0] + ap[1] * e2[1] + ap[2] * e2[2], den = d00 * d11 - d01 * d01;
  if (den < 1e-18) return false;
  w[1] = (d11 * d20 - d01 * d21) / den; w[2] = (d00 * d21 - d01 * d20) / den; w[0] = 1 - w[1] - w[2];
  return true;
}
static const double TRI_REACH = 0.055, TRI_THICK = 0.04;
static const double TRI_NEAR = 0.095;       // a triangle within reach of a point has a corner this close (reach, and a stretched cell's circumradius)

// ── self collision (and cloth against cloth): candidate pairs from a spatial hash once a frame ──
static const double HELD_W = 0.5;          // thick cloth: what is in the hand moves against other cloth as if twice as heavy as the rest
static std::vector<int> selfPairs; static int nSelf = 0;
static std::vector<int> hStart, hEnt;
static inline int32_t toInt32(int64_t v) { return (int32_t)(uint32_t)(uint64_t)v; }
static inline int hashCell(int i, int j, int k, int ts) {
  int32_t h = toInt32((int64_t)i * 92837111) ^ toInt32((int64_t)j * 689287499) ^ toInt32((int64_t)k * 283923481);
  return (int)(std::llabs((int64_t)h) % ts);
}
static void buildSelfPairs() {
  nSelf = 0; ptPairs.clear(); auto& C = PHY.cloths; int tot = 0; bool any = false; double rc = 0;
  for (Cloth* c : C) { tot += c->n; if (!c->asleep) any = true; rc = std::max(rc, c->rcS); }
  if (!any) return;
  double cs = 2 * rc + 0.05, inv = 1 / cs, r2 = cs * cs; int ts = tot * 2 + 1;
  if ((int)hStart.size() < ts + 1) { hStart.resize(ts + 1); hEnt.resize(tot); }
  std::fill(hStart.begin(), hStart.begin() + ts + 1, 0);
  // cell of every particle, once
  std::vector<int> cellOff(C.size() + 1, 0);
  for (size_t ci = 0; ci < C.size(); ci++) cellOff[ci + 1] = cellOff[ci] + C[ci]->n;
  static std::vector<int> cell; cell.resize((size_t)tot * 3);
  par::forRange((int)C.size(), 1, [&](int c0, int c1) {
    for (int ci = c0; ci < c1; ci++) { const float* x = C[ci]->x.data(); int* o = cell.data() + cellOff[ci] * 3;
      for (int i = 0, a = 0; i < C[ci]->n; i++, a += 3) { o[a] = (int)std::floor(x[a] * inv); o[a + 1] = (int)std::floor(x[a + 1] * inv); o[a + 2] = (int)std::floor(x[a + 2] * inv); } }
  });
  for (int g = 0; g < tot; g++) hStart[hashCell(cell[g * 3], cell[g * 3 + 1], cell[g * 3 + 2], ts)]++;
  int s = 0; for (int i = 0; i < ts; i++) { s += hStart[i]; hStart[i] = s; } hStart[ts] = s;
  for (size_t ci = 0; ci < C.size(); ci++) for (int i = 0; i < C[ci]->n; i++) {
    int g = cellOff[ci] + i; hEnt[--hStart[hashCell(cell[g * 3], cell[g * 3 + 1], cell[g * 3 + 2], ts)]] = ((int)ci << 20) | i;
  }
  // the queries are independent: split them up and join the results in order
  bool thick = PHY.betterSelf;
  struct Chunk { int ci, i0, i1; std::vector<int> out; std::vector<PT> tri; };
  std::vector<Chunk> chunks;
  for (size_t ci = 0; ci < C.size(); ci++) for (int i0 = 0; i0 < C[ci]->n; i0 += 512) chunks.push_back({(int)ci, i0, std::min(C[ci]->n, i0 + 512), {}, {}});
  par::forEach((int)chunks.size(), [&](int q) {
    Chunk& K = chunks[q]; const Cloth* c = C[K.ci]; const float* x = c->x.data(); const int* cl = cell.data() + cellOff[K.ci] * 3;
    std::vector<int64_t> near;                         // (thick cloth) triangles around the neighbours: cloth << 32 | triangle
    for (int i = K.i0, a = K.i0 * 3; i < K.i1; i++, a += 3) {
      int gi = (K.ci << 20) | i, ix = cl[a], iy = cl[a + 1], iz = cl[a + 2], ii = i % c->nx, ij = i / c->nx;
      near.clear();
      for (int ox = -1; ox <= 1; ox++) for (int oy = -1; oy <= 1; oy++) for (int oz = -1; oz <= 1; oz++) {
        int hh = hashCell(ix + ox, iy + oy, iz + oz, ts);
        for (int e = hStart[hh]; e < hStart[hh + 1]; e++) {
          int gj = hEnt[e];
          if (gj > gi) {                               // the demo's pairs, in the demo's order
            int cj = gj >> 20, j = gj & 1048575, b = j * 3; const Cloth* d = C[cj];
            if (!(cj == K.ci && std::abs(j % c->nx - ii) <= 2 && std::abs(j / c->nx - ij) <= 2) && !(c->asleep && d->asleep)) {
              double dx = (double)x[a] - d->x[b], dy = (double)x[a + 1] - d->x[b + 1], dz = (double)x[a + 2] - d->x[b + 2];
              if (dx * dx + dy * dy + dz * dz <= r2) { K.out.push_back(gi); K.out.push_back(gj); }
            }
          }
          if (thick && gj != gi) {
            int cj = gj >> 20, j = gj & 1048575, b = j * 3; const Cloth* d = C[cj]; if (c->asleep && d->asleep) continue;
            if (cj != K.ci && !c->layered && !d->layered) continue;          // cloths laid out together interact as in the web version
            int jx = j % d->nx, jy = j / d->nx;
            if (cj == K.ci && std::abs(jx - ii) <= 1 && std::abs(jy - ij) <= 1) continue;     // its triangles are all next door
            double dx = (double)x[a] - d->x[b], dy = (double)x[a + 1] - d->x[b + 1], dz = (double)x[a + 2] - d->x[b + 2];
            if (dx * dx + dy * dy + dz * dz > TRI_NEAR * TRI_NEAR) continue;
            for (int cy = std::max(0, jy - 1); cy <= std::min(d->ny - 2, jy); cy++) for (int cx = std::max(0, jx - 1); cx <= std::min(d->nx - 2, jx); cx++)
              for (int par = 0; par < 2; par++) near.push_back(((int64_t)cj << 32) | (2 * (cy * (d->nx - 1) + cx) + par));
          }
        }
      }
      if (!thick || near.empty()) continue;
      std::sort(near.begin(), near.end()); near.erase(std::unique(near.begin(), near.end()), near.end());
      double p[3] = {x[a], x[a + 1], x[a + 2]};
      for (int64_t key : near) {
        int cj = (int)(key >> 32), t = (int)(key & 0xffffffff); const Cloth* d = C[cj]; int v[3]; triVerts(d, t, v);
        if (cj == K.ci) {                              // not against the triangles of its own neighbourhood (as the spheres)
          if (v[0] == i || v[1] == i || v[2] == i) continue;
          if (std::abs(v[0] % c->nx - ii) <= 2 && std::abs(v[0] / c->nx - ij) <= 2) continue;
        }
        const float* y = d->x.data();
        double A[3] = {y[v[0] * 3], y[v[0] * 3 + 1], y[v[0] * 3 + 2]}, B[3] = {y[v[1] * 3], y[v[1] * 3 + 1], y[v[1] * 3 + 2]}, Cc[3] = {y[v[2] * 3], y[v[2] * 3 + 1], y[v[2] * 3 + 2]};
        double w[3], n[3], ht;
        if (!overTri(p, A, B, Cc, w, n, &ht) || std::fabs(ht) > TRI_REACH) continue;
        if (w[0] < -0.1 || w[1] < -0.1 || w[2] < -0.1) continue;      // not over this triangle
        K.tri.push_back({K.ci, i, cj, t});
      }
    }
  });
  size_t total = 0; for (auto& K : chunks) total += K.out.size();
  if (selfPairs.size() < total) selfPairs.resize(total);
  for (auto& K : chunks) { std::copy(K.out.begin(), K.out.end(), selfPairs.begin() + nSelf); nSelf += (int)K.out.size(); }
  ptPairs.clear(); if (thick) for (auto& K : chunks) ptPairs.insert(ptPairs.end(), K.tri.begin(), K.tri.end());
}
static void clothSelf() {
  auto& C = PHY.cloths; bool thick = PHY.betterSelf;
  for (int q = 0; q < nSelf; q += 2) {
    int gi = selfPairs[q], gj = selfPairs[q + 1]; Cloth *c = C[gi >> 20], *d = C[gj >> 20]; int i = gi & 1048575, j = gj & 1048575, a = i * 3, b = j * 3;
    float *X = c->x.data(), *Y = d->x.data();
    double dx = (double)X[a] - Y[b], dy = (double)X[a + 1] - Y[b + 1], dz = (double)X[a + 2] - Y[b + 2], mn = c->rcS + d->rcS, l2 = dx * dx + dy * dy + dz * dz;
    if (l2 >= mn * mn || l2 < 1e-12) continue;
    double l = std::sqrt(l2); dx /= l; dy /= l; dz /= l;
    double wi = c->asleep ? 0 : (double)c->w[i], wj = d->asleep ? 0 : (double)d->w[j];
    if (dy > 0.6 && d->gr[j]) { wj = 0; c->grN[i] = 2; } else if (dy < -0.6 && c->gr[i]) { wi = 0; d->grN[j] = 2; }
    if (thick) {          // thick cloth: what is in the hand gives way a little to other cloth, instead of going through it
      if (c->held[i] && !c->asleep) wi = HELD_W * c->w0;
      if (d->held[j] && !d->asleep) wj = HELD_W * d->w0;
    }
    double ws = wi + wj; if (ws == 0) continue;
    double pen = mn - l, si = pen * wi / ws, sj = pen * wj / ws;
    X[a] += dx * si; X[a + 1] += dy * si; X[a + 2] += dz * si; Y[b] -= dx * sj; Y[b + 1] -= dy * sj; Y[b + 2] -= dz * sj;
    const float *cp = c->p.data(), *dp = d->p.data();
    double sx = (double)X[a] - cp[a] - ((double)Y[b] - dp[b]), sy = (double)X[a + 1] - cp[a + 1] - ((double)Y[b + 1] - dp[b + 1]), sz = (double)X[a + 2] - cp[a + 2] - ((double)Y[b + 2] - dp[b + 2]);
    double sn = sx * dx + sy * dy + sz * dz; sx -= sn * dx; sy -= sn * dy; sz -= sn * dz;
    double sl = std::sqrt(sx * sx + sy * sy + sz * sz); if (sl < 1e-10) continue;
    double f = std::min(1.0, MU_CC * pen / sl), fi = f * wi / ws, fj = f * wj / ws;
    if (f < 1 && SND_tap) { double r = sl * (1 - f); if (r > RUB0) { c->sSelf += r; c->sSelfX += r * X[a]; } }
    X[a] -= sx * fi; X[a + 1] -= sy * fi; X[a + 2] -= sz * fi; Y[b] += sx * fj; Y[b + 1] += sy * fj; Y[b + 2] += sz * fj;
  }
}

static const int SELF_EVERY = 3;            // thick cloth: look for new pairs every this many substeps
static void clothTriangles() {
  auto& C = PHY.cloths;
  for (const PT& e : ptPairs) {
    Cloth *c = C[e.ci], *d = C[e.cj]; int v[3]; triVerts(d, e.t, v);
    float *X = c->x.data(), *Y = d->x.data();
    double p[3] = {X[e.i * 3], X[e.i * 3 + 1], X[e.i * 3 + 2]};
    double A[3] = {Y[v[0] * 3], Y[v[0] * 3 + 1], Y[v[0] * 3 + 2]}, B[3] = {Y[v[1] * 3], Y[v[1] * 3 + 1], Y[v[1] * 3 + 2]}, Cc[3] = {Y[v[2] * 3], Y[v[2] * 3 + 1], Y[v[2] * 3 + 2]};
    double w[3], n[3], ht;
    if (!overTri(p, A, B, Cc, w, n, &ht)) continue;
    if (w[0] < 0 || w[1] < 0 || w[2] < 0) continue;                    // its foot is off the triangle now
    double side = ht < 0 ? -1 : 1, dist = std::fabs(ht);
    if (dist >= TRI_THICK) continue;
    for (int k = 0; k < 3; k++) n[k] *= side;                          // from the triangle towards the particle
    double wp = c->asleep ? 0 : (double)c->w[e.i], wt[3];
    for (int k = 0; k < 3; k++) wt[k] = d->asleep ? 0 : (double)d->w[v[k]];
    // as with the spheres: what lies on the table holds up what is on it, and is not pressed into it
    if (n[1] > 0.6 && d->gr[v[0]] && d->gr[v[1]] && d->gr[v[2]]) { wt[0] = wt[1] = wt[2] = 0; c->grN[e.i] = 2; }
    else if (n[1] < -0.6 && c->gr[e.i]) { wp = 0; for (int k = 0; k < 3; k++) if (w[k] > 0.3) d->grN[v[k]] = 2; }
    // what is in the hand gives way a little to other cloth
    if (c->held[e.i] && !c->asleep) wp = HELD_W * c->w0;
    for (int k = 0; k < 3; k++) if (d->held[v[k]] && !d->asleep) wt[k] = HELD_W * d->w0;
    double ws = wp + w[0] * w[0] * wt[0] + w[1] * w[1] * wt[1] + w[2] * w[2] * wt[2]; if (ws <= 0) continue;
    double lam = (TRI_THICK - dist) / ws;
    for (int k = 0; k < 3; k++) X[e.i * 3 + k] += lam * wp * n[k];
    for (int m = 0; m < 3; m++) { double s = lam * w[m] * wt[m]; for (int k = 0; k < 3; k++) Y[v[m] * 3 + k] -= s * n[k]; }
  }
}

// ───────────────────────────── stepping ─────────────────────────────
struct Pair { Body *A, *B; std::vector<int> la, lb; };
static std::vector<Pair> pairs;
// Work on disjoint things commutes, so each substep is done group by group, side by side, keeping the demo's order
// within a group (results do not depend on the split):
//  · bodies that may touch each other this step (pairs between awake bodies; a sleeping one is not moved, so it
//    does not join two groups)
//  · runs of cloth-body candidates, joined when they share a body or a particle
struct DSU {
  std::vector<int> p;
  void reset(int n) { p.resize(n); for (int i = 0; i < n; i++) p[i] = i; }
  int find(int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
  void unite(int a, int b) { a = find(a); b = find(b); if (a != b) p[std::max(a, b)] = std::min(a, b); }
};
struct BodyGroup { std::vector<Body*> bodies; std::vector<int> pairs; Ctx ctx; };
struct CBTask { int ci, q0, q1, bi; };
static std::vector<BodyGroup> bgroups;
static std::vector<CBTask> cbTasks; static std::vector<std::vector<int>> cbGroups;
static void makeGroups() {
  auto& B = PHY.bodies; auto& C = PHY.cloths; int nb = (int)B.size(); static DSU dsu;
  for (int i = 0; i < nb; i++) B[i]->idx = i;
  dsu.reset(nb);
  for (auto& pr : pairs) if (pr.A->w != 0 && pr.B->w != 0) dsu.unite(pr.A->idx, pr.B->idx);
  std::vector<int> gOf(nb, -1); bgroups.clear();
  for (int i = 0; i < nb; i++) {
    if (B[i]->w == 0) continue;
    int r = dsu.find(i); if (gOf[r] < 0) { gOf[r] = (int)bgroups.size(); bgroups.emplace_back(); }
    gOf[i] = gOf[r]; bgroups[gOf[i]].bodies.push_back(B[i]);
  }
  for (int k = 0; k < (int)pairs.size(); k++) { Body* a = pairs[k].A->w != 0 ? pairs[k].A : pairs[k].B; bgroups[gOf[a->idx]].pairs.push_back(k); }
  cbTasks.clear();
  for (int ci = 0; ci < (int)C.size(); ci++) {
    const int* cand = C[ci]->cand.data(); int n = C[ci]->nCand;
    for (int q = 0; q < n;) { int bi = cand[q], q1 = q; while (q1 < n && cand[q1] == bi) q1 += 2; cbTasks.push_back({ci, q, q1, bi}); q = q1; }
  }
  int nt = (int)cbTasks.size(); dsu.reset(nt);
  std::vector<int> byBody(nb, -1);
  for (int t = 0; t < nt; t++) { int bi = cbTasks[t].bi; if (byBody[bi] >= 0) dsu.unite(t, byBody[bi]); else byBody[bi] = t; }
  std::vector<int> owner;
  for (int ci = 0, t = 0; ci < (int)C.size(); ci++) {
    owner.assign(C[ci]->n, -1); const int* cand = C[ci]->cand.data();
    for (; t < nt && cbTasks[t].ci == ci; t++)
      for (int q = cbTasks[t].q0; q < cbTasks[t].q1; q += 2) { int i = cand[q + 1]; if (owner[i] >= 0) dsu.unite(t, owner[i]); else owner[i] = t; }
  }
  cbGroups.clear(); std::vector<int> gt(nt, -1);
  for (int t = 0; t < nt; t++) { int r = dsu.find(t); if (gt[r] < 0) { gt[r] = (int)cbGroups.size(); cbGroups.emplace_back(); } cbGroups[gt[r]].push_back(t); }
}
static void nearSpheres(const Body* A, const Body* O, double m, std::vector<int>& out) {
  out.clear(); const float* S = A->sph; const double* R = A->R; double lim = O->boundR + m;
  for (int k = 0; k < A->nsph; k += 4) {
    double x = A->pos[0] + R[0] * S[k] + R[1] * S[k + 1] + R[2] * S[k + 2] - O->pos[0], y = A->pos[1] + R[3] * S[k] + R[4] * S[k + 1] + R[5] * S[k + 2] - O->pos[1],
           z = A->pos[2] + R[6] * S[k] + R[7] * S[k + 1] + R[8] * S[k + 2] - O->pos[2], l = lim + S[k + 3];
    if (x * x + y * y + z * z < l * l) out.push_back(k);
  }
}
static void broadphase(double dt) {
  auto& B = PHY.bodies; int nb = (int)B.size();
  for (Body* b : B) { b->spd = hyp3(b->vel[0], b->vel[1], b->vel[2]) + 0.5 * b->boundR * hyp3(b->omg[0], b->omg[1], b->omg[2]); if (b->hasHeld) b->spd += 1; if (b->onCloth) b->onCloth--; }
  // body pairs: each row of the triangle is independent; rows are joined in order
  std::vector<std::vector<Pair>> rows(nb);
  par::forEach(nb, [&](int i) {
    auto& row = rows[i]; row.clear();
    for (int j = i + 1; j < nb; j++) {
      Body *X = B[i], *Y = B[j];
      if (X->w == 0 && Y->w == 0) continue;
      double m = 0.08 + (X->spd + Y->spd) * dt * 1.5, dx = X->pos[0] - Y->pos[0], dy = X->pos[1] - Y->pos[1], dz = X->pos[2] - Y->pos[2], l = X->boundR + Y->boundR + m;
      if (dx * dx + dy * dy + dz * dz > l * l) continue;
      row.push_back({X, Y, {}, {}}); Pair& pr = row.back();
      if (!X->exact || Y->exact) nearSpheres(X, Y, m, pr.la);       // (exact: turned on a wheel, as in the web demo, or a box)
      if (X->exact) nearSpheres(Y, X, m, pr.lb);
    }
  });
  pairs.clear(); for (auto& r : rows) for (auto& p : r) pairs.push_back(std::move(p));
  // cloth particles near each body
  for (Cloth* c : PHY.cloths) {
    c->nCand = 0; const float* x = c->x.data();
    double x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9, z0 = 1e9, z1 = -1e9;
    for (int a = 0; a < c->n * 3; a += 3) {
      if (x[a] < x0) x0 = x[a]; if (x[a] > x1) x1 = x[a]; if (x[a + 1] < y0) y0 = x[a + 1]; if (x[a + 1] > y1) y1 = x[a + 1]; if (x[a + 2] < z0) z0 = x[a + 2]; if (x[a + 2] > z1) z1 = x[a + 2];
    }
    c->bb[0] = x0; c->bb[1] = y0; c->bb[2] = z0; c->bb[3] = x1; c->bb[4] = y1; c->bb[5] = z1;
    std::vector<std::vector<int>> found(nb);
    par::forEach(nb, [&](int bi) {
      Body* b = B[bi]; double m = 0.1 + b->spd * dt * 1.5 + (c->asleep ? 0 : 0.08), r = b->boundR + m, px = b->pos[0], py = b->pos[1], pz = b->pos[2], n[3];
      if (px + r < x0 || px - r > x1 || py + r < y0 || py - r > y1 || pz + r < z0 || pz - r > z1) return;
      if (c->asleep && b->w == 0) return;
      auto& out = found[bi];
      for (int i = 0, a = 0; i < c->n; i++, a += 3) {
        double dx = x[a] - px, dy = x[a + 1] - py, dz = x[a + 2] - pz; if (dx * dx + dy * dy + dz * dz > r * r) continue;
        if (sdBody(b, x[a], x[a + 1], x[a + 2], n) > m + RCB) continue;
        out.push_back(bi); out.push_back(i);
      }
    });
    for (int bi = 0; bi < nb; bi++) {
      auto& f = found[bi]; if (f.empty()) continue;
      if ((int)c->cand.size() < c->nCand + (int)f.size()) c->cand.resize(std::max(c->cand.size() * 2, (size_t)(c->nCand + f.size())));
      std::copy(f.begin(), f.end(), c->cand.begin() + c->nCand); c->nCand += (int)f.size();
      if (c->asleep && B[bi]->spd > 0.15) { c->asleep = false; c->sleepT = 0; }      // wake the cloth before anything lands on it
    }
  }
  makeGroups();
  buildSelfPairs();
}
void physStep(double dt) {
  auto& B = PHY.bodies; auto& C = PHY.cloths; double h = dt / PHY.sub, ih = 1 / h;
  lap(-1); broadphase(dt); lap(0);
  int nC = (int)C.size(), nBG = (int)bgroups.size(), nCB = (int)cbGroups.size();
  std::vector<ClothTap> cbTaps((size_t)nCB * nC);
  struct WChunk { int ci, i0, i1; WorldTap T; }; std::vector<WChunk> wch;
  for (int s = 0; s < PHY.sub; s++) {
    for (Body* b : B) integrateBody(b, h);
    // the cloths on their own, and the bodies against each other and the table: independent, so all at once
    par::forEach(nC + nBG, [&](int k) {
      if (k < nC) {
        Cloth* c = C[k]; if (c->asleep) return;
        clothIntegrate(c, h); clothConstraints(c, h);
        std::fill(c->load.begin(), c->load.end(), 0.f); std::fill(c->grN.begin(), c->grN.end(), 0);
        return;
      }
      BodyGroup& G = bgroups[k - nC]; G.ctx.cons.clear(); G.ctx.snd.clear();
      for (int pi : G.pairs) {
        Pair& pr = pairs[pi];
        if (!pr.la.empty()) contactBatch(G.ctx, pr.A, pr.B, pr.la.data(), (int)pr.la.size());
        if (!pr.lb.empty()) contactBatch(G.ctx, pr.B, pr.A, pr.lb.data(), (int)pr.lb.size());
      }
      for (Body* b : G.bodies) { if (b->pos[1] - b->boundR > 0.05 && b->pos[2] - b->boundR > WALL_Z + 0.05) continue; contactBatch(G.ctx, b, nullptr, nullptr, 0); }
    });
    lap(1);
    if (SND_tap) for (auto& G : bgroups) for (auto& r : G.ctx.snd) SND_commit(r);
    lap(2);
    // cloth against bodies
    std::fill(cbTaps.begin(), cbTaps.end(), ClothTap());
    par::forEach(nCB, [&](int g) { for (int t : cbGroups[g]) { const CBTask& T = cbTasks[t]; clothBodies(C[T.ci], T.q0, T.q1, ih, cbTaps[(size_t)g * nC + T.ci]); } });
    for (int g = 0; g < nCB; g++) for (int ci = 0; ci < nC; ci++) {
      const ClothTap& T = cbTaps[(size_t)g * nC + ci]; Cloth* c = C[ci];
      c->sLand += T.sLand; c->sLandX += T.sLandX; c->sRub += T.sRub; c->sRubG += T.sRubG; c->sRubX += T.sRubX;
    }
    lap(4);
    clothSelf();
    lap(5);
    if (!ptPairs.empty()) clothTriangles();
    // thick cloth: look for new pairs every few substeps, not once a frame, so fast folds do not slip past each other
    if (PHY.betterSelf && s % SELF_EVERY == SELF_EVERY - 1 && s + 1 < PHY.sub) {
      lap(6); buildSelfPairs(); lap(3);
    }
    lap(6);
    // cloth on the table and its new velocities, particle by particle; the bodies' velocities, bounce and damping, group by group
    wch.clear();
    for (int ci = 0; ci < nC; ci++) {
      Cloth* c = C[ci]; if (c->asleep) continue;
      int n = c->n, nch = std::max(1, std::min(16, n / 512));
      for (int q = 0; q < nch; q++) wch.push_back({ci, (int)((int64_t)n * q / nch), (int)((int64_t)n * (q + 1) / nch), {}});
    }
    int nW = (int)wch.size();
    par::forEach(nW + nBG, [&](int k) {
      if (k < nW) { WChunk& W = wch[k]; Cloth* c = C[W.ci]; clothWorldRange(c, W.i0, W.i1, W.T); clothVelRange(c, W.i0, W.i1, ih); return; }
      BodyGroup& G = bgroups[k - nW];
      for (Body* b : G.bodies) {
        const double *p = b->pos, *q = b->pp;
        b->vel[0] = (p[0] - q[0]) * ih; b->vel[1] = (p[1] - q[1]) * ih; b->vel[2] = (p[2] - q[2]) * ih; b->omg[0] = b->dth[0] * ih; b->omg[1] = b->dth[1] * ih; b->omg[2] = b->dth[2] * ih;
        double sv = hyp3(b->vel[0], b->vel[1], b->vel[2]), so = hyp3(b->omg[0], b->omg[1], b->omg[2]);
        if (sv > 22) { double k = 22 / sv; b->vel[0] *= k; b->vel[1] *= k; b->vel[2] *= k; }
        if (so > 30) { double k = 30 / so; b->omg[0] *= k; b->omg[1] *= k; b->omg[2] *= k; }
      }
      const std::vector<Con>& cons = G.ctx.cons; int nCon = (int)cons.size();
      for (int i0 = 0; i0 < nCon;) {       // no popping out of overlaps; a little bounce on hard hits
        int m = cons[i0].m; Body *A = cons[i0].A, *O = cons[i0].B;
        for (int pass = 0; pass < 2; pass++) for (int q = 0; q < m; q++) {
          const double* o = cons[i0 + q].d; double rax = o[0], ray = o[1], raz = o[2], rbx = o[3], rby = o[4], rbz = o[5], nx = o[6], ny = o[7], nz = o[8], pre = o[9];
          if (pass) { double j = btJ[q] / m; applyV(A, rax, ray, raz, nx * j, ny * j, nz * j); if (O) applyV(O, rbx, rby, rbz, -nx * j, -ny * j, -nz * j); continue; }
          const double *va = A->vel, *oa = A->omg;
          double vn = (va[0] + oa[1] * raz - oa[2] * ray) * nx + (va[1] + oa[2] * rax - oa[0] * raz) * ny + (va[2] + oa[0] * ray - oa[1] * rax) * nz, ws = gw(A, rax, ray, raz, nx, ny, nz);
          if (O) { const double *vb = O->vel, *ob = O->omg; vn -= (vb[0] + ob[1] * rbz - ob[2] * rby) * nx + (vb[1] + ob[2] * rbx - ob[0] * rbz) * ny + (vb[2] + ob[0] * rby - ob[1] * rbx) * nz; ws += gw(O, rbx, rby, rbz, nx, ny, nz); }
          btJ[q] = ws > 0 ? ((pre < -2.5 ? -0.18 * pre : 0) - vn) / ws : 0;
        }
        i0 += std::max(m, 1);
      }
      for (Body* b : G.bodies) {
        double kl = 1 - 0.15 * h, ka = 1 / (1 + (b->hasHeld ? 6 : b->touch ? b->roll * (b->onCloth ? 2.5 : 1) : 0.3) * h);
        b->vel[0] *= kl; b->vel[1] *= kl; b->vel[2] *= kl; b->omg[0] *= ka; b->omg[1] *= ka; b->omg[2] *= ka;
        if (b->touch && !b->hasHeld) {
          double q = b->vel[0] * b->vel[0] + b->vel[1] * b->vel[1] + b->vel[2] * b->vel[2] + 0.25 * b->boundR * b->boundR * (b->omg[0] * b->omg[0] + b->omg[1] * b->omg[1] + b->omg[2] * b->omg[2]);
          if (q < 0.03) { double k = 0.92; b->vel[0] *= k; b->vel[1] *= k; b->vel[2] *= k; b->omg[0] *= k; b->omg[1] *= k; b->omg[2] *= k; }      // things at rest stay at rest
        }
      }
    });
    for (WChunk& W : wch) { Cloth* c = C[W.ci]; c->sLand += W.T.sLand; c->sLandX += W.T.sLandX; c->sSw += W.T.sSw; c->sSwX += W.T.sSwX; c->sSwN += W.T.sSwN; }
    for (Cloth* c : C) if (!c->asleep) std::swap(c->gr, c->grN);
    lap(7);
    if (SND_tap) SND_substep();
    lap(8);
  }
  // sleeping, waking, crease memory, things that fell off the table
  for (Body* b : B) {
    if (b->pos[1] < -7 || !(b->pos[0] == b->pos[0])) b->dead = true;
    if (b->wake) { b->wake = 0; if (b->asleep) wakeBody(b); }
    if (b->w == 0) continue;
    bool quiet = !b->hasHeld && hyp3(b->vel[0], b->vel[1], b->vel[2]) < 0.09 && hyp3(b->omg[0], b->omg[1], b->omg[2]) < 0.45;
    b->sleepT = quiet ? b->sleepT + dt : 0;
    if (b->sleepT > 0.4) { b->asleep = true; for (int k = 0; k < 3; k++) b->vel[k] = b->omg[k] = 0; setW(b); }
  }
  par::forEach((int)C.size(), [&](int ci) {
    Cloth* c = C[ci];
    if (c->wake) { c->wake = 0; c->asleep = false; c->sleepT = 0; }
    if (c->asleep) return;
    c->age += dt; c->ver++;
    double sum = 0; int fast = 0; float* v = c->v.data();
    for (int a = 0; a < c->n * 3; a += 3) { double s = (double)v[a] * v[a] + (double)v[a + 1] * v[a + 1] + (double)v[a + 2] * v[a + 2]; sum += s; if (s > 0.16) fast++; }
    c->sleepT = (!c->grab && sum / c->n < 0.0015 && fast < 0.004 * c->n) ? c->sleepT + dt : 0;
    if (c->sleepT > 0.7 && !PHY.noSleep) { c->asleep = true; std::fill(c->v.begin(), c->v.end(), 0.f); }
    if (c->bb[4] < -9) c->dead = true;
    // crease memory: where the cloth is bent past a small yield it gives, and that becomes its new rest shape - so a stiff
    // napkin keeps its folds, yet droops over the table edge and takes whatever shape it is tugged into
    double k = std::min(1.0, PHY.memory * PHY.mk * dt);
    if (k > 0 && c->age > 0.25) {
      const float* x = c->x.data(); float* rest = c->rest.data(); double L = c->L, yl = PHY.yl * L;
      for (int q = c->nSh; q < (int)c->cA.size(); q++) {
        int a = c->cA[q] * 3, b = c->cB[q] * 3;
        double d = hyp3((double)x[a] - x[b], (double)x[a + 1] - x[b + 1], (double)x[a + 2] - x[b + 2]), e = d - rest[q], mx = (q < c->nB2 ? 2 : 4) * L;
        if (e > yl) rest[q] = (float)std::min(mx, rest[q] + (e - yl) * k); else if (e < -yl) rest[q] = (float)std::max(0.55 * mx, rest[q] + (e + yl) * k);
      }
    }
  });
  PHY.frame++;
  lap(9);
}
void clothGrab(Cloth* c, int i0, int rad) {            // make a small patch of cloth follow the hand
  auto g = std::make_unique<Grab>(); int i = i0 % c->nx, j = i0 / c->nx;
  for (int b = std::max(0, j - rad); b <= std::min(c->ny - 1, j + rad); b++) for (int a = std::max(0, i - rad); a <= std::min(c->nx - 1, i + rad); a++) g->ids.push_back(b * c->nx + a);
  for (int id : g->ids) { for (int k = 0; k < 3; k++) g->base.push_back(c->x[id * 3 + k]); c->w[id] = 0; c->pin[id] = 0; c->held[id] = 1; }
  c->grab = std::move(g); c->asleep = false; c->sleepT = 0;
}
void clothRelease(Cloth* c, bool pin) {
  if (!c->grab) return;
  for (int id : c->grab->ids) { c->pin[id] = pin ? 1 : 0; c->w[id] = pin ? 0 : (float)c->w0; c->held[id] = 0; }
  c->grab.reset(); c->asleep = false; c->sleepT = 0;
}

// ───────────────────────────── putting things on the table ─────────────────────────────
Mulberry rndS(1);
double simT = 0;
struct Queued { double t; std::function<void()> f; };
static std::vector<Queued> queue;
std::function<void(const std::string&)> say = [](const std::string&) {};
std::function<void(const std::string&)> onWall = [](const std::string&) {};
std::function<void(const TableLook&)> onTable = [](const TableLook&) {};
std::function<void()> onLook = [] {};
void gfxAddBody(Body* b);                // the renderer (stubs in the headless tools)
void gfxAddCloth(Cloth* c);
void gfxRemove(void* gfx);
std::array<float, 3> lin3(const float* c) { return {(float)std::pow(c[0], 2.2), (float)std::pow(c[1], 2.2), (float)std::pow(c[2], 2.2)}; }

Cloth* spawnCloth(const std::string& type, double x, double z, const SpawnOpt& o) {
  const CatalogItem* T = catalogFind(type); if (!T || !T->cloth) return nullptr;
  if ((int)PHY.cloths.size() >= MAX_CLOTHS) { say("That is a lot of linen - sweep a cloth off the table first."); return nullptr; }
  ClothOpt co; co.W = T->cW; co.H = T->cH; co.cx = x; co.cz = z; co.y = o.hasY ? o.y : 0.3;
  co.yaw = o.hasYaw ? o.yaw : (rndS() - 0.5) * 0.4; co.crumple = T->crumple; co.seed = (int)(rndS() * 1000); co.onTop = o.onTop;
  if (o.clothSeed >= 0) co.seed = o.clothSeed;
  if (o.crumple >= 0) co.crumple = o.crumple;
  Cloth* c = makeCloth(co);
  c->type = type; c->look = T->look;
  if (c->look.pat == 1) { c->look.patP[0] = (float)c->W; c->look.patP[1] = (float)c->H; }
  gfxAddCloth(c);
  return c;
}
Body* spawnBody(const std::string& type, double x, double z, const SpawnOpt& o) {
  const CatalogItem* T = catalogFind(type); if (!T || T->cloth) return nullptr;
  if ((int)PHY.bodies.size() >= MAX_BODIES) { say("The table is full - take something away first."); return nullptr; }
  std::shared_ptr<Def> def = T->make(rndS, o.scale);
  double q[4];
  if (o.hasQ) for (int k = 0; k < 4; k++) q[k] = o.q[k];
  else {
    qaxis(0, 1, 0, o.hasYaw ? o.yaw : rndS() * TAU, q);
    double tilt = 0;
    if (!def->lathe) { if (def->lie && rndS() < def->lie) tilt = PI / 2; else tilt = (rndS() - 0.5) * 0.8; }
    if (tilt) { double t[4], r[4]; qaxis(0, 0, 1, tilt, t); qmul(q, t, r); for (int k = 0; k < 4; k++) q[k] = r[k]; }
  }
  Body* b = makeBody(def, x, o.hasY ? o.y : def->h0 + 0.9, z, q);
  b->type = type;
  const auto& c0 = def->parts[0].col; float pc[3];
  for (int k = 0; k < 3; k++) pc[k] = (float)(c0[0][k] * 0.6 + c0[1][k] * 0.4);
  auto l = lin3(pc); for (int k = 0; k < 3; k++) b->pcol[k] = l[k];
  gfxAddBody(b);
  return b;
}
void* spawn(const std::string& type, double x, double z, const SpawnOpt& o) {
  const CatalogItem* T = catalogFind(type); if (!T) return nullptr;
  return T->cloth ? (void*)spawnCloth(type, x, z, o) : (void*)spawnBody(type, x, z, o);
}
void removeBody(Body* b) {
  SND_gone(b);
  if (carry && carry->body == b) carry.reset();
  gfxRemove(b->gfx);
  auto it = std::find(PHY.bodies.begin(), PHY.bodies.end(), b); if (it != PHY.bodies.end()) PHY.bodies.erase(it);
  delete b;
  wakeAll();
}
void removeCloth(Cloth* c) {
  if (carry && carry->cloth == c) carry.reset();
  SND_clothGone(c);
  for (Body* b : PHY.bodies) if (b->cC == c) b->cC = nullptr;
  gfxRemove(c->gfx);
  auto it = std::find(PHY.cloths.begin(), PHY.cloths.end(), c); if (it != PHY.cloths.end()) PHY.cloths.erase(it);
  delete c;
  wakeAll();
}
void clearAll() {
  queue.clear();
  while (!PHY.bodies.empty()) removeBody(PHY.bodies[0]);
  while (!PHY.cloths.empty()) removeCloth(PHY.cloths[0]);
}
static void setWall(const std::string& name) { P.wall = name; onWall(name); }
static void norm3(double* v);
void canvasRay(const Cam& C, double aspect, double u, double v, double* e, double* d);
double castRay(const double* ro, const double* rd);
// A point on a painting (0..1 from its top left) → where on the table it is, seen with the scene's camera.
void canvasRay(const Cam& C, double aspect, double u, double v, double* e, double* d) {
  double dist = C.dist * std::max(1.0, 1.45 / aspect), ce = std::cos(C.el), f[3], r[3], up[3];
  e[0] = C.target[0] + dist * ce * std::sin(C.az); e[1] = C.target[1] + dist * std::sin(C.el); e[2] = C.target[2] + dist * ce * std::cos(C.az);
  for (int k = 0; k < 3; k++) f[k] = C.target[k] - e[k];
  norm3(f); r[0] = -f[2]; r[1] = 0; r[2] = f[0]; norm3(r);
  up[0] = r[1] * f[2] - r[2] * f[1]; up[1] = r[2] * f[0] - r[0] * f[2]; up[2] = r[0] * f[1] - r[1] * f[0];
  double t = std::tan(FOVY / 2), sx = (u * 2 - 1) * t * aspect, sy = (1 - v * 2) * t;
  for (int k = 0; k < 3; k++) d[k] = f[k] + r[k] * sx + up[k] * sy;
  norm3(d);
}
void canvasToTable(const Cam& C, double aspect, double u, double v, double height, double* x, double* z) {
  double e[3], d[3]; canvasRay(C, aspect, u, v, e, d);
  double s = (height - e[1]) / d[1]; *x = e[0] + d[0] * s; *z = e[2] + d[2] * s;
}
// How far along a ray the first thing is: the table or wall, a body, or cloth (a particle within a cell's width of it).
double castRay(const double* ro, const double* rd) {
  double best = 1e9, n[3];
  { double t = 0; for (int i = 0; i < 256; i++) { double d = sdWorld(ro[0] + rd[0] * t, ro[1] + rd[1] * t, ro[2] + rd[2] * t, n); if (d < 0.002) break; t += d; } best = t; }
  for (Body* b : PHY.bodies) {
    double ox = ro[0] - b->pos[0], oy = ro[1] - b->pos[1], oz = ro[2] - b->pos[2], bq = ox * rd[0] + oy * rd[1] + oz * rd[2];
    double h = bq * bq - (ox * ox + oy * oy + oz * oz - b->boundR * b->boundR); if (h < 0) continue;
    double t = std::max(0.0, -bq - std::sqrt(h)), t1 = -bq + std::sqrt(h);
    for (int i = 0; i < 128 && t < t1 && t < best; i++) { double d = sdBody(b, ro[0] + rd[0] * t, ro[1] + rd[1] * t, ro[2] + rd[2] * t, n); if (d < 0.004) { best = t; break; } t += std::max(d * 0.9, 0.004); }
  }
  for (Cloth* c : PHY.cloths) {
    const float* x = c->x.data(); double reach = 0.9 * c->L;
    for (int i = 0, a = 0; i < c->n; i++, a += 3) {
      double ox = x[a] - ro[0], oy = x[a + 1] - ro[1], oz = x[a + 2] - ro[2], t = ox * rd[0] + oy * rd[1] + oz * rd[2];
      if (t <= 0 || t >= best) continue;
      double px = ox - rd[0] * t, py = oy - rd[1] * t, pz = oz - rd[2] * t, q = px * px + py * py + pz * pz;
      if (q < reach * reach) best = t - std::sqrt(reach * reach - q) * 0.5;
    }
  }
  return best;
}
static bool settling = false;
void loadScene(const std::string& name) {
  const Scene* S = nullptr; for (auto& s : scenes()) if (s.name == name) S = &s;
  if (!S) return;
  clearAll(); setWall(S->wall); P.scene = name;
  onTable(S->hasTable ? S->table : DEFAULT_TABLE);
  // (an arrangement after a painting: its camera, light and palette, and the same layout every time)
  if (S->seed) rndS = Mulberry(S->seed);
  if (S->hasCam) cam = S->cam;
  if (!S->look.empty() || S->sway >= 0) {
    for (auto& kv : S->look) P.*(kv.first) = kv.second;
    if (S->sway >= 0) P.sway = S->sway;
    PHY.bend = P.bend; PHY.memory = P.memory; dirtyLevel = std::max(dirtyLevel, 2);
  }
  if (S->hasCam || !S->look.empty()) onLook();
  double tc = 0.05, tv = 0, tf = 0; bool hasCloth = false;
  for (auto& it : S->items) if (catalogFind(it.type)->cloth) hasCloth = true;
  for (const SceneItem& it : S->items) {
    const CatalogItem* T = catalogFind(it.type); SpawnOpt opt; opt.hasY = it.hasY; opt.y = it.y; opt.hasYaw = it.hasYaw; opt.yaw = it.yaw;
    opt.scale = it.scale; opt.clothSeed = it.clothSeed; opt.crumple = it.crumple;
    if (it.hasTurn) {                      // yaw, then sideways, then towards the viewer
      double a[4], b[4], c[4], t[4]; qaxis(0, 1, 0, it.yaw, a); qaxis(0, 0, 1, it.roll, b); qmul(b, a, t); qaxis(1, 0, 0, it.tilt, c); qmul(c, t, opt.q); opt.hasQ = true;
    }
    std::string type = it.type; double x = it.x, z = it.z, drop = it.drop; bool pin = it.pin, keepY = it.hasY;
    int tag = (int)(&it - S->items.data());
    auto place = [=](Body* b, double y) {
      if (!b) return;
      b->tag = tag;
      if (!keepY) b->pos[1] = y; else if (b->pos[1] < 0) b->pos[1] = b->def->h0 + 0.002;     // (y < 0: standing on the table)
      std::copy(b->pos, b->pos + 3, b->pp); std::copy(b->pos, b->pos + 3, b->ppos);
      if (pin) {
        b->pinned = true; setW(b);
        double back = 1e9;                   // (held where it is, it can't be pushed out of the wall: keep it clear)
        for (int k = 0; k < b->nsph; k += 4) {
          const float* s = b->sph + k;
          back = std::min(back, b->R[6] * s[0] + b->R[7] * s[1] + b->R[8] * s[2] + b->pos[2] - s[3]);
        }
        if (back < WALL_Z + 0.03) { b->pos[2] += WALL_Z + 0.03 - back; std::copy(b->pos, b->pos + 3, b->pp); std::copy(b->pos, b->pos + 3, b->ppos); }
      }
    };
    if (it.onRay) {                   // where the painting has it: in front of what its point looks at, set down there, still
      Cam C = S->cam; double asp = S->canvasAspect, u = it.x, v = it.z;
      queue.push_back({simT + (it.when >= 0 ? it.when : (hasCloth ? 2.5 : 0.9) + (tf += 0.13)), [=] {
        Body* b = spawnBody(type, 0, 0, opt); if (!b) return;
        b->pos[1] = 100;                     // (out of the way of its own rays)
        double ro[3], rd[3], down[3] = {0, -1, 0}, r = b->def->h0 * 1.01; canvasRay(C, asp, u, v, ro, rd);
        // the point on the ray, short of what it meets, that has the surface just r below it: resting there, centred on the ray
        double t = castRay(ro, rd), lo = std::max(0.0, t - 6 * r), hi = t, c[3];
        for (int k = 0; k < 24; k++) {
          double s = 0.5 * (lo + hi); for (int q = 0; q < 3; q++) c[q] = ro[q] + rd[q] * s;
          if (castRay(c, down) > r) lo = s; else hi = s;
        }
        for (int q = 0; q < 3; q++) c[q] = ro[q] + rd[q] * lo;
        b->pos[0] = c[0]; b->pos[2] = c[2];
        place(b, std::max(c[1], r));
        for (int k = 0; k < 8; k++) {        // clear of the cloth's contact margin, so that nothing has to give when it wakes
          double m = 1e9, n[3];
          for (Cloth* cl : PHY.cloths) for (int i = 0; i < cl->n; i++) {
            const float* x = &cl->x[i * 3]; double dx = x[0] - b->pos[0], dy = x[1] - b->pos[1], dz = x[2] - b->pos[2];
            if (dx * dx + dy * dy + dz * dz < sq(b->boundR + 0.05)) m = std::min(m, sdBody(b, x[0], x[1], x[2], n));
          }
          if (m >= RCB + 0.004) break;
          b->pos[1] += RCB + 0.006 - m; std::copy(b->pos, b->pos + 3, b->pp); std::copy(b->pos, b->pos + 3, b->ppos);
        }
        if (settling) { b->holdStill = true; b->pinned = true; } else { b->asleep = true; b->deepSleep = true; }   // as painted, until something disturbs it
        for (Cloth* cl : PHY.cloths) { cl->asleep = false; cl->sleepT = 0; }   // (and the cloth settles round it)
        setW(b);
      }});
    }
    else if (it.when >= 0 && T->cloth) queue.push_back({simT + it.when, [=] { spawn(type, x, z, opt); }});
    else if (it.when >= 0) queue.push_back({simT + it.when, [=] { Body* b = spawnBody(type, x, z, opt); if (b) place(b, b->def->h0 + (drop ? drop : 0.22)); }});
    else if (T->cloth) queue.push_back({simT + (tc += 0.05), [=] { spawn(type, x, z, opt); }});
    else if (T->group == "Vessels" || keepY) queue.push_back({simT + (hasCloth ? 1.5 : 0.1) + (tv += 0.12), [=] { Body* b = spawnBody(type, x, z, opt); if (b) place(b, b->def->h0 + 0.22); }});
    else queue.push_back({simT + (hasCloth ? 2.5 : 0.9) + (tf += 0.13), [=] {
      double jx = (rndS() - 0.5) * 0.06, jz = (rndS() - 0.5) * 0.06;
      Body* b = spawnBody(type, x + jx, z + jz, opt); if (b) place(b, b->def->h0 + (drop ? drop : 0.75)); }});
  }
  std::stable_sort(queue.begin(), queue.end(), [](const Queued& a, const Queued& b) { return a.t < b.t; });
  if (S->settle > 0) {                     // lay it all out now, quietly
    bool tap = SND_tap; SND_tap = false; settling = true;
    for (int k = 0; k < (int)(S->settle * 60); k++) simStep();
    for (Body* b : PHY.bodies) if (b->holdStill) {      // let go of what was held as painted: still, until something disturbs it
      b->holdStill = false; b->pinned = false; b->asleep = true; b->deepSleep = true; b->sleepT = 0;
      for (int q = 0; q < 3; q++) b->vel[q] = b->omg[q] = 0;
      setW(b);
    }
    settling = false; SND_tap = tap;
  }
}
void bumpTable() {
  for (Body* b : PHY.bodies) b->deepSleep = false;
  wakeAll(); SND_thump();
  for (Body* b : PHY.bodies) {
    if (b->pinned) continue;
    b->vel[1] += 3 + rndS() * 1.5; b->vel[0] += (rndS() - 0.5) * 1.5; b->vel[2] += (rndS() - 0.5) * 1.5; b->omg[0] += (rndS() - 0.5) * 4; b->omg[2] += (rndS() - 0.5) * 4;
  }
  for (Cloth* c : PHY.cloths) for (int i = 0; i < c->n; i++) if (c->w[i]) c->v[i * 3 + 1] += 2.2 + 0.8 * noise2(i * 0.37, 1.5);
}
static const double DT = 1.0 / 60;
void simStep() {
  simT += DT;
  while (!queue.empty() && queue[0].t <= simT) { auto f = queue[0].f; queue.erase(queue.begin()); f(); }
  if (carry && carry->body && !carry->turn) {
    Held& H = carry->body->held; Basis Bc = camBasis(); double s = 2.4 * DT;
    turnHeld(H, 0, 1, 0, ((keyDown[(int)'e'] ? 1 : 0) - (keyDown[(int)'q'] ? 1 : 0)) * s);
    turnHeld(H, Bc.r[0], Bc.r[1], Bc.r[2], ((keyDown[(int)'f'] ? 1 : 0) - (keyDown[(int)'r'] ? 1 : 0)) * s);
  }
  for (Body* b : PHY.bodies) { std::copy(b->pos, b->pos + 3, b->ppos); std::copy(b->q, b->q + 4, b->pq); }
  for (Cloth* c : PHY.cloths) c->px = c->x;
  physStep(DT); SND_step();
  std::vector<Body*> deadB; for (Body* b : PHY.bodies) if (b->dead) deadB.push_back(b);
  for (Body* b : deadB) removeBody(b);
  std::vector<Cloth*> deadC; for (Cloth* c : PHY.cloths) if (c->dead) deadC.push_back(c);
  for (Cloth* c : deadC) removeCloth(c);
}

void renderState(double a) {
  for (Body* b : PHY.bodies) {
    double q[4], d = 0; for (int k = 0; k < 4; k++) d += b->pq[k] * b->q[k];
    for (int k = 0; k < 3; k++) b->rpos[k] = b->ppos[k] + (b->pos[k] - b->ppos[k]) * a;
    for (int k = 0; k < 4; k++) q[k] = (d < 0 ? -b->pq[k] : b->pq[k]) * (1 - a) + b->q[k] * a;
    double l = hyp4(q[0], q[1], q[2], q[3]); if (!l) l = 1; for (int k = 0; k < 4; k++) q[k] /= l;
    double x = q[0], y = q[1], z = q[2], w = q[3], *R = b->rR;
    R[0] = 1 - 2 * (y * y + z * z); R[1] = 2 * (x * y - z * w); R[2] = 2 * (x * z + y * w);
    R[3] = 2 * (x * y + z * w); R[4] = 1 - 2 * (x * x + z * z); R[5] = 2 * (y * z - x * w);
    R[6] = 2 * (x * z - y * w); R[7] = 2 * (y * z + x * w); R[8] = 1 - 2 * (x * x + y * y);
  }
  for (Cloth* c : PHY.cloths) {
    if (c->px.size() != c->x.size() || a >= 1) { c->rx = c->x; continue; }
    c->rx.resize(c->x.size()); const float *p = c->px.data(), *x = c->x.data(); float* r = c->rx.data(); float af = (float)a;
    for (size_t k = 0; k < c->x.size(); k++) r[k] = p[k] + (x[k] - p[k]) * af;
  }
}

// ───────────────────────────── camera / hands ─────────────────────────────
Cam cam;
double viewW = 1190, viewH = 900;
std::unique_ptr<Carry> carry;
bool keyDown[256];
static void norm3(double* v) { double l = hyp3(v[0], v[1], v[2]); if (!l) l = 1; v[0] /= l; v[1] /= l; v[2] /= l; }
void camEye(double* e) {
  double asp = viewW / std::max(1.0, viewH), dist = cam.dist * std::max(1.0, 1.45 / asp), ce = std::cos(cam.el); const double* T = cam.target;
  e[0] = T[0] + dist * ce * std::sin(cam.az); e[1] = T[1] + dist * std::sin(cam.el); e[2] = T[2] + dist * ce * std::cos(cam.az);
}
Basis camBasis() {
  Basis B; camEye(B.e);
  for (int k = 0; k < 3; k++) B.f[k] = cam.target[k] - B.e[k];
  norm3(B.f); B.r[0] = -B.f[2]; B.r[1] = 0; B.r[2] = B.f[0]; norm3(B.r);
  B.u[0] = B.r[1] * B.f[2] - B.r[2] * B.f[1]; B.u[1] = B.r[2] * B.f[0] - B.r[0] * B.f[2]; B.u[2] = B.r[0] * B.f[1] - B.r[1] * B.f[0];
  return B;
}
void rayAt(double cx, double cy, double* ro, double* rd) {
  Basis B = camBasis(); double t = std::tan(FOVY / 2), sx = (cx / viewW * 2 - 1) * t * viewW / viewH, sy = (1 - cy / viewH * 2) * t;
  for (int k = 0; k < 3; k++) { ro[k] = B.e[k]; rd[k] = B.f[k] + B.r[k] * sx + B.u[k] * sy; }
  norm3(rd);
}
void planePoint(double cx, double cy, double y, double* out) {
  double ro[3], rd[3]; rayAt(cx, cy, ro, rd);
  double t = rd[1] < -0.02 ? (y - ro[1]) / rd[1] : 16; t = std::min(std::max(t, 0.5), 16.0);
  out[0] = ro[0] + rd[0] * t; out[1] = y; out[2] = ro[2] + rd[2] * t;
}
bool pick(const double* ro, const double* rd, Hit* hit) {
  bool found = false; double bt_ = 1e9, n[3]; Hit best;
  for (Body* b : PHY.bodies) {
    double ox = ro[0] - b->pos[0], oy = ro[1] - b->pos[1], oz = ro[2] - b->pos[2], bq = ox * rd[0] + oy * rd[1] + oz * rd[2];
    double h = bq * bq - (ox * ox + oy * oy + oz * oz - b->boundR * b->boundR);
    if (h < 0) continue;
    double t1 = -bq + std::sqrt(h), t = std::max(0.0, -bq - std::sqrt(h));
    for (int i = 0; i < 96 && t < t1 && t < bt_; i++) {
      double d = sdBody(b, ro[0] + rd[0] * t, ro[1] + rd[1] * t, ro[2] + rd[2] * t, n);
      if (d < 0.004) { bt_ = t; best = Hit(); best.body = b; found = true; break; }
      t += std::max(d * 0.9, 0.004);
    }
  }
  for (Cloth* c : PHY.cloths) {
    const float* x = c->x.data();
    for (int i = 0, a = 0; i < c->n; i++, a += 3) {
      double ox = x[a] - ro[0], oy = x[a + 1] - ro[1], oz = x[a + 2] - ro[2], t = ox * rd[0] + oy * rd[1] + oz * rd[2];
      if (t <= 0 || t > bt_ + 0.05) continue;
      double px = ox - rd[0] * t, py = oy - rd[1] * t, pz = oz - rd[2] * t;
      if (px * px + py * py + pz * pz < 0.0036 && t < bt_) { bt_ = t; best = Hit(); best.cloth = c; best.i = i; found = true; }
    }
  }
  if (!found) return false;
  double t = 0;
  for (int i = 0; i < 128 && t < bt_; i++) { double d = sdWorld(ro[0] + rd[0] * t, ro[1] + rd[1] * t, ro[2] + rd[2] * t, n); if (d < 0.003) break; t += d; }
  if (t < bt_ - 0.06) return false;                        // hidden behind the table or wall
  for (int k = 0; k < 3; k++) best.p[k] = ro[k] + rd[k] * bt_;
  *hit = best; return true;
}
void turnHeld(Held& H, double ax, double ay, double az, double ang) {
  if (!ang) return; double r[4]; qaxis(ax, ay, az, ang, r); qmul(r, H.q, H.q); qnorm(H.q);
}
void startCarry(const Hit& hit, double ex, double ey, bool turn, double lift, bool hasLift) {
  wakeAll(); carry = std::make_unique<Carry>();
  if (hit.body) {
    Body* b = hit.body; b->pinned = false; wakeBody(b); b->hasHeld = true;
    for (int k = 0; k < 3; k++) b->held.t[k] = b->pos[k]; for (int k = 0; k < 4; k++) b->held.q[k] = b->q[k];
    carry->body = b; carry->turn = turn; carry->planeY = hit.p[1]; for (int k = 0; k < 3; k++) carry->off[k] = b->pos[k] - hit.p[k];
    carry->lift = hasLift ? lift : 0.2;
  } else {
    clothGrab(hit.cloth, hit.i, 1);
    carry->cloth = hit.cloth; carry->planeY = hit.p[1]; for (int k = 0; k < 3; k++) carry->p0[k] = hit.p[k]; carry->lift = 0.16;
  }
  carry->x = ex; carry->y = ey;
  moveCarry(ex, ey, false);
}
void moveCarry(double ex, double ey, bool shift) {
  Carry* c = carry.get(); if (!c) return;
  double dx = ex - c->x, dy = ey - c->y; c->x = ex; c->y = ey; c->cx = ex; c->cy = ey; c->hasC = true;
  if (c->turn) { Basis B = camBasis(); Held& H = c->body->held; turnHeld(H, 0, 1, 0, dx * 0.012); turnHeld(H, B.r[0], B.r[1], B.r[2], dy * 0.012); }
  else if (shift) c->lift = std::min(3.5, std::max(-0.5, c->lift - dy * 0.012));
  aimCarry();
}
void aimCarry() {
  Carry* c = carry.get(); if (!c || !c->hasC) return;
  double p[3];
  if (c->body) {
    Held& H = c->body->held;
    if (c->turn) { H.t[1] = c->planeY + c->off[1] + c->lift; return; }
    planePoint(c->cx, c->cy, c->planeY, p);
    H.t[0] = std::min(5.7, std::max(-5.7, p[0] + c->off[0])); H.t[1] = std::max(-0.5, c->planeY + c->off[1] + c->lift);
    H.t[2] = std::min(TABLE_Z + 0.8, std::max(WALL_Z + 0.1, p[2] + c->off[2]));
  } else {
    planePoint(c->cx, c->cy, c->planeY, p); double* d = c->cloth->grab->d;
    d[0] = p[0] - c->p0[0]; d[1] = c->lift; d[2] = std::max(WALL_Z + 0.05 - c->p0[2], p[2] - c->p0[2]);
  }
}
void endCarry() {
  if (!carry) return;
  std::unique_ptr<Carry> c = std::move(carry);
  if (c->body) {
    Body* b = c->body; b->hasHeld = false;
    if (c->pin) { b->pinned = true; for (int k = 0; k < 3; k++) b->vel[k] = b->omg[k] = 0; setW(b); }
    else { double s = hyp3(b->vel[0], b->vel[1], b->vel[2]); if (s > 9) for (int k = 0; k < 3; k++) b->vel[k] *= 9 / s; }
  } else clothRelease(c->cloth, c->pin);
}
std::string physGroupStats() {
  size_t bmax = 0, cmax = 0, awake = 0; for (auto& g : bgroups) { bmax = std::max(bmax, g.bodies.size()); awake += g.bodies.size(); }
  for (auto& g : cbGroups) cmax = std::max(cmax, g.size());
  char b[200]; snprintf(b, 200, "%zu awake bodies in %zu groups (largest %zu); %zu cloth-body runs in %zu groups (largest %zu); %d self pairs",
    awake, bgroups.size(), bmax, cbTasks.size(), cbGroups.size(), cmax, nSelf / 2);
  return b;
}

// ── for the tools: how badly the cloth passes through itself (or another cloth) right now ──
// Counts cloth edges (the stretch constraints) that pierce a triangle not sharing a corner with them.
static bool segTri(const double* p, const double* q, const double* a, const double* b, const double* c) {
  double e1[3], e2[3], d[3], s[3];
  for (int k = 0; k < 3; k++) { e1[k] = b[k] - a[k]; e2[k] = c[k] - a[k]; d[k] = q[k] - p[k]; s[k] = p[k] - a[k]; }
  double h[3] = {d[1] * e2[2] - d[2] * e2[1], d[2] * e2[0] - d[0] * e2[2], d[0] * e2[1] - d[1] * e2[0]};
  double det = e1[0] * h[0] + e1[1] * h[1] + e1[2] * h[2]; if (std::fabs(det) < 1e-14) return false;
  double f = 1 / det, u = f * (s[0] * h[0] + s[1] * h[1] + s[2] * h[2]); if (u < 0 || u > 1) return false;
  double qq[3] = {s[1] * e1[2] - s[2] * e1[1], s[2] * e1[0] - s[0] * e1[2], s[0] * e1[1] - s[1] * e1[0]};
  double v = f * (d[0] * qq[0] + d[1] * qq[1] + d[2] * qq[2]); if (v < 0 || u + v > 1) return false;
  double t = f * (e2[0] * qq[0] + e2[1] * qq[1] + e2[2] * qq[2]); return t > 0 && t < 1;
}
int clothIntersections(bool tell) {
  auto& C = PHY.cloths; int count = 0; const double cs = 0.1, inv = 1 / cs;
  struct TR { int cj, t; };
  int nTri = 0; for (Cloth* c : C) nTri += 2 * (c->nx - 1) * (c->ny - 1);
  if (!nTri) return 0;
  int ts = nTri * 4 + 1; std::vector<std::vector<TR>> bk(ts);
  for (int cj = 0; cj < (int)C.size(); cj++) {
    Cloth* c = C[cj]; const float* x = c->x.data(); int nt = 2 * (c->nx - 1) * (c->ny - 1);
    for (int t = 0; t < nt; t++) {
      int v[3]; triVerts(c, t, v); int lo[3], hi[3];
      for (int k = 0; k < 3; k++) {
        lo[k] = (int)std::floor(std::min({x[v[0] * 3 + k], x[v[1] * 3 + k], x[v[2] * 3 + k]}) * inv);
        hi[k] = (int)std::floor(std::max({x[v[0] * 3 + k], x[v[1] * 3 + k], x[v[2] * 3 + k]}) * inv);
      }
      for (int i = lo[0]; i <= hi[0]; i++) for (int j = lo[1]; j <= hi[1]; j++) for (int k = lo[2]; k <= hi[2]; k++) bk[hashCell(i, j, k, ts)].push_back({cj, t});
    }
  }
  for (int ci = 0; ci < (int)C.size(); ci++) {
    Cloth* c = C[ci]; const float* x = c->x.data();
    for (int e = 0; e < c->nS; e++) {
      int a = c->cA[e], b = c->cB[e]; double p[3] = {x[a * 3], x[a * 3 + 1], x[a * 3 + 2]}, q[3] = {x[b * 3], x[b * 3 + 1], x[b * 3 + 2]};
      std::vector<std::pair<int, int>> seen;
      int lo[3], hi[3]; for (int k = 0; k < 3; k++) { lo[k] = (int)std::floor(std::min(p[k], q[k]) * inv); hi[k] = (int)std::floor(std::max(p[k], q[k]) * inv); }
      bool hit = false;
      for (int i = lo[0]; i <= hi[0] && !hit; i++) for (int j = lo[1]; j <= hi[1] && !hit; j++) for (int k = lo[2]; k <= hi[2] && !hit; k++)
        for (const TR& r : bk[hashCell(i, j, k, ts)]) {
          Cloth* d = C[r.cj]; int v[3]; triVerts(d, r.t, v);
          if (r.cj == ci) {                      // within a fold's crease (a few cells): hidden, and not what is looked for
            int ai = a % c->nx, aj = a / c->nx, vi = v[0] % c->nx, vj = v[0] / c->nx;
            if (std::abs(ai - vi) <= 4 && std::abs(aj - vj) <= 4) continue;
          }
          const float* y = d->x.data();
          double A[3] = {y[v[0] * 3], y[v[0] * 3 + 1], y[v[0] * 3 + 2]}, B[3] = {y[v[1] * 3], y[v[1] * 3 + 1], y[v[1] * 3 + 2]}, Cc[3] = {y[v[2] * 3], y[v[2] * 3 + 1], y[v[2] * 3 + 2]};
          if (segTri(p, q, A, B, Cc)) { hit = true; break; }
        }
      if (hit) { count++; if (tell) fprintf(stderr, "  cloth %d edge (%d,%d)-(%d,%d) at %.2f %.2f %.2f\n", ci, a % c->nx, a / c->nx, b % c->nx, b / c->nx, p[0], p[1], p[2]); }
    }
  }
  return count;
}

// The state as JSON, for comparing runs (the tools, and the app with --dump).
void dumpState(const char* path) {
  FILE* f = fopen(path, "w"); if (!f) { perror(path); return; }
  fprintf(f, "{\"bodies\":[");
  for (size_t i = 0; i < PHY.bodies.size(); i++) {
    Body* b = PHY.bodies[i];
    fprintf(f, "%s[\"%s\"", i ? "," : "", b->type.c_str());
    for (double v : {b->pos[0], b->pos[1], b->pos[2], b->q[0], b->q[1], b->q[2], b->q[3], b->vel[0], b->vel[1], b->vel[2]}) fprintf(f, ",%.17g", v);
    fprintf(f, ",%d]", b->tag);
  }
  fprintf(f, "],\"cloths\":[");
  for (size_t i = 0; i < PHY.cloths.size(); i++) {
    Cloth* c = PHY.cloths[i]; fprintf(f, "%s[", i ? "," : "");
    for (int k = 0; k < c->n * 3; k++) fprintf(f, "%s%.9g", k ? "," : "", c->x[k]);
    fprintf(f, "]");
  }
  fprintf(f, "]}\n"); fclose(f);
}
