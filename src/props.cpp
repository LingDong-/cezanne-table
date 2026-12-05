// The prop cupboard: fruit, vessels, a knife, cloths; the walls; the arrangements.
#include "sim.h"
#include <algorithm>

std::shared_ptr<Lathe> buildLathe(const Profile& poly);
void latheShell(const Profile& poly, std::vector<double>& out);

static double gauss(double x, double w) { return std::exp(-(x / w) * (x / w)); }
static void ring(std::vector<double>& out, int n, double R, double y, double r, double ph = 0) {
  for (int k = 0; k < n; k++) out.insert(out.end(), {R * std::cos(TAU * (k + ph) / n), y, R * std::sin(TAU * (k + ph) / n), r});
}
using Col = std::array<std::array<float, 3>, 3>;
static void setCol(PartSpec& p, const Col& c) { for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) p.col[i][k] = c[i][k]; }

struct DefIn {                               // what a prop says about itself; finish() works out the rest
  double mass = 1, inR = 0, mu = 0, roll = 0, h0 = 0, lie = 0;
  std::vector<double> sph, sdfSph; bool hasSdf = false;
  std::shared_ptr<Lathe> lathe;
  std::vector<std::array<double, 4>> proxies;
  std::vector<PartSpec> parts;
};
static std::shared_ptr<Def> finish(DefIn& in) {   // derived quantities shared by every prop
  auto d = std::make_shared<Def>();
  d->sph.assign(in.sph.begin(), in.sph.end());
  if (in.hasSdf) d->sdfSph.assign(in.sdfSph.begin(), in.sdfSph.end()); else d->sdfSph = d->sph;
  double br = 0;
  for (size_t k = 0; k < d->sph.size(); k += 4) br = std::max(br, hyp3(d->sph[k], d->sph[k + 1], d->sph[k + 2]) + d->sph[k + 3]);
  if (in.lathe) for (auto& p : in.lathe->poly) br = std::max(br, hyp2(p[0], p[1]));
  d->boundR = br + 0.01; d->inR = in.inR ? in.inR : br * 0.62; d->mu = in.mu ? in.mu : 0.5; d->roll = in.roll ? in.roll : 1.5;
  d->mass = in.mass; d->h0 = in.h0; d->lie = in.lie; d->lathe = in.lathe; d->proxies = in.proxies; d->parts = std::move(in.parts);
  return d;
}

// Fruit: a lumpy radial shape for the eye, a handful of spheres for the physics.
struct FruitKind {
  double r, sy, lump; std::function<double(double, double)> R; double mass, roll, lie;
  std::function<void(double, std::vector<double>&)> sph; double h0; double sz = 1;   // sz: flattened (biscuits)
};
static const FruitKind& fruitKind(const std::string& k) {
  static const std::vector<std::pair<std::string, FruitKind>> F = {
    {"apple", {0.25, 0.88, 0.03, [](double th, double) { return 1 - 0.2 * gauss(th, 0.5) - 0.14 * gauss(PI - th, 0.55); }, 1, 1.4, 0,
      [](double r, std::vector<double>& o) { ring(o, 6, 0.28 * r, 0, 0.72 * r); }, 0.72}},
    {"orange", {0.235, 0.96, 0.012, [](double th, double) { return 1 - 0.03 * gauss(th, 0.4) - 0.03 * gauss(PI - th, 0.4); }, 1, 3, 0,
      [](double r, std::vector<double>& o) { o.insert(o.end(), {0, 0, 0, 0.97 * r}); }, 0.97}},
    {"peach", {0.23, 0.95, 0.02, [](double th, double ph) { return 1 - 0.07 * gauss(th, 0.5) - 0.04 * gauss(PI - th, 0.5) - 0.035 * gauss(std::fabs(ph - PI), 0.16) * std::sin(th); }, 0.9, 3, 0,
      [](double r, std::vector<double>& o) { o.insert(o.end(), {0, 0, 0, 0.95 * r}); }, 0.95}},
    {"lemon", {0.19, 1.32, 0.02, [](double th, double) { return 1 + 0.16 * gauss(th, 0.28) + 0.1 * gauss(PI - th, 0.28); }, 0.7, 2.5, 1,
      [](double r, std::vector<double>& o) { o.insert(o.end(), {0, 0, 0, 0.98 * r, 0, 0.6 * r, 0, 0.76 * r, 0, -0.6 * r, 0, 0.76 * r, 0, 1.2 * r, 0, 0.36 * r, 0, -1.14 * r, 0, 0.33 * r}); }, 0.98}},
    {"pear", {0.27, 1, 0.03, [](double th, double) { return 1 + 0.75 * gauss(th, 0.62) - 0.05 * gauss(PI - th, 0.5); }, 1.3, 1.6, 0.4,
      [](double r, std::vector<double>& o) { o.insert(o.end(), {0, 0, 0, r, 0, 0.55 * r, 0, 0.74 * r, 0, 1.2 * r, 0, 0.48 * r}); ring(o, 5, 0.4 * r, -0.66 * r, 0.3 * r); }, 0.96}},
    {"onion", {0.2, 0.85, 0.02, [](double th, double) { return 1 + 0.45 * gauss(th, 0.22) - 0.05 * gauss(PI - th, 0.4); }, 0.6, 1.6, 0,
      [](double r, std::vector<double>& o) { ring(o, 5, 0.2 * r, 0, 0.78 * r); o.insert(o.end(), {0, 0.98 * r, 0, 0.18 * r}); }, 0.78}},
    {"egg", {0.135, 1.25, 0, [](double th, double) { return 1 + 0.12 * gauss(th, 0.7); }, 0.25, 3, 1,
      [](double r, std::vector<double>& o) { o.insert(o.end(), {0, -0.12 * r, 0, 0.98 * r, 0, 0.45 * r, 0, 0.8 * r, 0, 0.86 * r, 0, 0.52 * r}); }, 0.98}},
    {"melon", {0.46, 0.94, 0.012, [](double th, double ph) { return 1 - 0.035 * (0.5 + 0.5 * std::cos(9 * ph)) * std::sin(th); }, 5, 3.5, 0,
      [](double r, std::vector<double>& o) { o.insert(o.end(), {0, 0, 0, 0.955 * r}); }, 0.955}},
    {"bread", {0.15, 1.7, 0.035, [](double, double) { return 1.0; }, 0.4, 3, 1,
      [](double r, std::vector<double>& o) { o.insert(o.end(), {0, 0, 0, 0.98 * r, 0, 0.7 * r, 0, 0.88 * r, 0, -0.7 * r, 0, 0.88 * r, 0, 1.32 * r, 0, 0.5 * r, 0, -1.32 * r, 0, 0.5 * r}); }, 0.98}},
    // (not in the web demo) a ladyfinger: long, a little flat, a row of spheres
    {"biscuit", {0.12, 3.6, 0.05, [](double, double) { return 1.0; }, 0.15, 3, 1,
      [](double r, std::vector<double>& o) { for (int k = -4; k <= 4; k++) { double t = k / 4.6; o.insert(o.end(), {0, t * 3.6 * r, 0, 0.85 * r * std::max(0.45, std::sqrt(1 - t * t))}); } }, 0.85, 0.85}},
  };
  for (auto& f : F) if (f.first == k) return f.second;
  return F[0].second;
}
static std::shared_ptr<Def> fruit(const std::string& kind, Mulberry& rnd, const Col& col, double scale) {
  const FruitKind& F = fruitKind(kind);
  double r = F.r * (0.93 + 0.14 * rnd()) * scale; double k0 = rnd() * 6, k1 = rnd() * 6, k2 = rnd() * 6;
  DefIn in; F.sph(r, in.sph);
  double lump = F.lump, sy = F.sy, sz = F.sz; auto Rf = F.R;
  PartSpec p;
  p.f = [=](double u, double v, double* o) {
    double ph = TAU * u, th = PI * v, s = std::sin(th), dx = s * std::cos(ph), dy = std::cos(th), dz = s * std::sin(ph);
    double rr = r * Rf(th, ph) * (1 + lump * (std::sin(3 * dx + k0) * std::sin(2.5 * dz + k1) + 0.6 * std::sin(4 * dy + k2)));
    o[0] = rr * dx; o[1] = rr * dy * sy; o[2] = rr * dz * sz;
  };
  double s3 = std::pow(r / F.r, 3);
  in.mass = F.mass * s3; in.inR = r * (F.sy > 1.2 ? 1.25 : 1); in.roll = F.roll; in.h0 = F.h0 * r; in.lie = F.lie;
  in.proxies = {{0, kind == "pear" ? 0.2 * r : 0, 0, r * (F.sy > 1.2 ? 1.1 : 0.96)}};
  p.nu = 72; p.nv = 48; p.wrapU = true; p.tex = kind == "melon" ? 512 : 384; p.len = r * 0.95; p.wid = r * 0.4; setCol(p, col);
  double ax = rnd() - 0.5, ay = rnd() * 0.6 - 0.1, az = rnd() - 0.2, al = hyp3(ax, ay, az); if (!al) al = 1;
  p.axis[0] = (float)(ax / al); p.axis[1] = (float)(ay / al); p.axis[2] = (float)(az / al);
  p.noiseF = 2.5 / r; p.spec = kind == "bread" ? 0.02 : 0.15;
  in.parts.push_back(p);
  return finish(in);
}
// Anything turned on a wheel. pts = profile [[r, y]…] with the base at y = 0, from the axis (the inside floor of an
// open vessel, or the top of a closed one), over the rim, down the outside and back to the axis.
struct VesselIn {
  Profile pts; double yc, mass, inR = 0; Col col; double band = -1; float c3[3] = {};
  double spec = 0.3, len = 0.3, wid = 0.1, noiseF = 2.4; int tex = 512;
  std::vector<std::array<double, 2>> prox;
  Profile handle; Col handleCol; bool hasHandleCol = false; bool twoHandles = false;   // twoHandles: and the same on the other side
};
static std::shared_ptr<Def> vessel(VesselIn o, double scale = 1) {
  if (scale != 1) {
    for (auto& p : o.pts) { p[0] *= scale; p[1] *= scale; }
    for (auto& p : o.handle) { p[0] *= scale; p[1] *= scale; }
    for (auto& p : o.prox) { p[0] *= scale; p[1] *= scale; }
    o.yc *= scale; o.mass *= scale * scale * scale; o.inR *= scale; if (o.band >= 0) o.band *= scale;
  }
  Profile pts; for (auto& p : o.pts) pts.push_back({p[0], p[1] - o.yc});
  int m = ((int)pts.size() - 1) * 5; Profile poly;
  for (int i = 0; i <= m; i++) { auto q = crom(pts, (double)i / m); poly.push_back({std::max(q[0], 0.0), q[1]}); }
  poly[0][0] = 0; poly[m][0] = 0;
  DefIn in; in.lathe = buildLathe(poly); std::vector<double> extra;
  latheShell(poly, in.sph);
  PartSpec body; body.nu = 96; body.nv = 128; body.wrapU = true; body.tex = o.tex; body.len = o.len; body.wid = o.wid; body.noiseF = o.noiseF;
  body.spec = o.spec; setCol(body, o.col); body.refUp = 0.985;
  body.f = [pts](double u, double v, double* out) { auto q = crom(pts, v); double r = std::max(q[0], 0.0), ph = TAU * u; out[0] = r * std::cos(ph); out[1] = q[1]; out[2] = r * std::sin(ph); };
  if (o.band >= 0) { body.bandY = (float)(o.band - o.yc); for (int k = 0; k < 3; k++) body.c3[k] = o.c3[k]; }
  in.parts.push_back(body);
  for (int side = 0; side < (o.twoHandles ? 2 : 1) && !o.handle.empty(); side++) {
    double sx = side ? -1 : 1;                     // (the second one mirrored across the axis)
    Profile path; for (auto& p : o.handle) path.push_back({sx * p[0], p[1] - o.yc});
    double rad = 0.04 * scale;
    for (int i = 0; i <= 6; i++) { auto c = crom(path, i / 6.0); extra.insert(extra.end(), {c[0], c[1], 0, rad * 1.1}); }
    PartSpec h; h.nu = 12; h.nv = 40; h.wrapU = true; h.tex = 256; h.len = 0.2; h.wid = 0.06; h.noiseF = 4; h.spec = 0.2;
    setCol(h, o.hasHandleCol ? o.handleCol : o.col); h.refTube = path;
    h.f = [path, rad](double u, double v, double* out) {
      auto c = crom(path, v), c1 = crom(path, std::max(v - 2e-3, 0.0)), c2 = crom(path, std::min(v + 2e-3, 1.0));
      double tx = c2[0] - c1[0], ty = c2[1] - c1[1], l = hyp2(tx, ty), a = TAU * u; if (!l) l = 1; tx /= l; ty /= l;
      out[0] = c[0] - ty * rad * std::cos(a); out[1] = c[1] + tx * rad * std::cos(a); out[2] = rad * 1.35 * std::sin(a);
    };
    in.parts.push_back(h);
  }
  for (double e : extra) in.sph.push_back(e);
  in.sdfSph = extra; in.hasSdf = true;
  in.mass = o.mass; in.inR = o.inR; in.roll = 2; in.h0 = o.yc;
  for (auto& p : o.prox) in.proxies.push_back({0, p[0] - o.yc, 0, p[1]});
  return finish(in);
}
static std::shared_ptr<Def> knife(Mulberry& rnd) {
  DefIn in; double x0 = -0.2, Lb = 0.82, Lh = 0.42; bool ivory = rnd() < 0.4;
  for (int i = 0; i < 5; i++) in.sph.insert(in.sph.end(), {x0 - 0.045 - i * (Lh - 0.09) / 4, 0, 0, 0.04});
  for (int i = 0; i < 14; i++) {
    double t = i / 13.0, w = 0.028 * std::sqrt(1 - std::pow(t, 4) * 0.8);
    in.sph.insert(in.sph.end(), {x0 + 0.03 + t * (Lb - 0.07), 0, w, 0.03, x0 + 0.03 + t * (Lb - 0.07), 0, -w, 0.03});
  }
  PartSpec blade; blade.nu = 16; blade.nv = 40; blade.wrapU = true; blade.tex = 256; blade.len = 0.3; blade.wid = 0.06; blade.noiseF = 5; blade.spec = 0.8;
  setCol(blade, {{{0.3f, 0.33f, 0.38f}, {0.5f, 0.54f, 0.58f}, {0.16f, 0.18f, 0.24f}}});
  blade.f = [=](double u, double v, double* o) {
    double a = TAU * u, s = std::min(v, 0.999), tp = std::sqrt(std::max(1 - std::pow(s, 5), 0.0)), e = std::sin(std::min(s * 12, PI / 2));
    o[0] = x0 + s * Lb; o[1] = 0.013 * std::sin(a) * tp * e; o[2] = (0.055 * std::cos(a) - 0.012 * s) * tp * e;
  };
  PartSpec handle; handle.nu = 16; handle.nv = 24; handle.wrapU = true; handle.tex = 256; handle.len = 0.2; handle.wid = 0.06; handle.noiseF = 5; handle.spec = 0.2;
  setCol(handle, ivory ? Col{{{0.86f, 0.8f, 0.62f}, {0.93f, 0.88f, 0.7f}, {0.7f, 0.6f, 0.4f}}} : Col{{{0.1f, 0.09f, 0.09f}, {0.2f, 0.15f, 0.12f}, {0.06f, 0.07f, 0.12f}}});
  handle.f = [=](double u, double v, double* o) {
    double a = TAU * u, e = std::pow(std::max(1 - std::pow(std::fabs(2 * v - 1), 6), 0.0), 0.5);
    o[0] = x0 - v * Lh; o[1] = 0.034 * std::sin(a) * e; o[2] = 0.05 * std::cos(a) * e;
  };
  in.mass = 0.3; in.inR = 0.35; in.roll = 6; in.mu = 0.45; in.h0 = 0.04; in.lie = 0;
  in.parts = {blade, handle};
  return finish(in);
}

// (not in the web demo) A wooden block, as the one the basket is propped on in Cézanne's painting: a rounded box for the
// physics (a shell of spheres just under its faces, an exact distance field), a superellipsoid for the eye.
static std::shared_ptr<Def> block(Mulberry&, double scale) {
  double hx = 0.55 * scale, hy = 0.21 * scale, hz = 0.36 * scale, rb = 0.03, rs = 0.03, step = 0.1;
  DefIn in;
  const double H[3] = {hx, hy, hz};
  for (int ax = 0; ax < 3; ax++) for (int sgn = -1; sgn <= 1; sgn += 2) {      // the six faces
    int a1 = (ax + 1) % 3, a2 = (ax + 2) % 3;
    int n1 = (int)std::ceil(2 * (H[a1] - rs) / step) + 1, n2 = (int)std::ceil(2 * (H[a2] - rs) / step) + 1;
    for (int i = 0; i < n1; i++) for (int j = 0; j < n2; j++) {
      double c[3]; c[ax] = sgn * (H[ax] - rs);
      c[a1] = -(H[a1] - rs) + 2 * (H[a1] - rs) * i / std::max(1, n1 - 1); c[a2] = -(H[a2] - rs) + 2 * (H[a2] - rs) * j / std::max(1, n2 - 1);
      in.sph.insert(in.sph.end(), {c[0], c[1], c[2], rs});
    }
  }
  in.hasSdf = true;                                 // (no spheres in its field: the box is)
  in.mass = 3 * scale * scale * scale; in.inR = 0.45 * scale; in.roll = 3; in.mu = 0.6; in.h0 = hy; in.lie = 0;
  in.proxies = {{-0.27 * scale, 0, 0, 0.24 * scale}, {0.27 * scale, 0, 0, 0.24 * scale}};
  PartSpec p; p.nu = 48; p.nv = 32; p.wrapU = true; p.tex = 384; p.len = 0.3; p.wid = 0.1; p.noiseF = 3; p.spec = 0.05;
  setCol(p, {{{0.6f, 0.47f, 0.3f}, {0.7f, 0.58f, 0.38f}, {0.45f, 0.34f, 0.22f}}});
  p.f = [=](double u, double v, double* o) {
    auto spow = [](double x, double e) { return (x < 0 ? -1 : 1) * std::pow(std::fabs(x), e); };
    double th = PI * (v - 0.5), ph = TAU * u, e = 0.22;
    o[0] = hx * spow(std::cos(th), e) * spow(std::cos(ph), e); o[1] = hy * spow(std::sin(th), e); o[2] = hz * spow(std::cos(th), e) * spow(std::sin(ph), e);
  };
  in.parts.push_back(p);
  auto d = finish(in);
  d->box[0] = hx; d->box[1] = hy; d->box[2] = hz; d->box[3] = rb;
  return d;
}

// ───────────────────────────── the catalog ─────────────────────────────
static const Col WHITE = {{{0.88f, 0.88f, 0.84f}, {0.78f, 0.83f, 0.88f}, {0.92f, 0.86f, 0.74f}}};
static const Col C_CLOTH = {{{0.87f, 0.87f, 0.83f}, {0.76f, 0.82f, 0.88f}, {0.9f, 0.84f, 0.72f}}};
const float C_TABLE[3][3] = {{0.52f, 0.31f, 0.14f}, {0.64f, 0.42f, 0.18f}, {0.36f, 0.23f, 0.16f}};
const TableLook DEFAULT_TABLE = {{{0.52f, 0.31f, 0.14f}, {0.64f, 0.42f, 0.18f}, {0.36f, 0.23f, 0.16f}}, {{0.34f, 0.20f, 0.11f}, {0.42f, 0.27f, 0.13f}, {0.24f, 0.17f, 0.15f}}};
static const Col RED = {{{0.74f, 0.13f, 0.09f}, {0.90f, 0.60f, 0.16f}, {0.48f, 0.54f, 0.18f}}}, YEL = {{{0.91f, 0.71f, 0.20f}, {0.82f, 0.32f, 0.11f}, {0.56f, 0.62f, 0.20f}}},
  GRN = {{{0.50f, 0.59f, 0.19f}, {0.84f, 0.73f, 0.24f}, {0.72f, 0.26f, 0.12f}}}, ORA = {{{0.93f, 0.47f, 0.08f}, {0.96f, 0.66f, 0.14f}, {0.80f, 0.28f, 0.08f}}},
  LEM = {{{0.94f, 0.81f, 0.24f}, {0.86f, 0.72f, 0.18f}, {0.62f, 0.66f, 0.24f}}}, PEA = {{{0.62f, 0.63f, 0.20f}, {0.86f, 0.70f, 0.24f}, {0.70f, 0.40f, 0.14f}}},
  PEACH = {{{0.9f, 0.5f, 0.26f}, {0.95f, 0.74f, 0.34f}, {0.72f, 0.2f, 0.16f}}}, GPEAR = {{{0.42f, 0.56f, 0.2f}, {0.72f, 0.7f, 0.26f}, {0.56f, 0.36f, 0.14f}}},
  MELON = {{{0.4f, 0.55f, 0.3f}, {0.6f, 0.68f, 0.36f}, {0.28f, 0.4f, 0.26f}}}, ONION = {{{0.62f, 0.26f, 0.14f}, {0.78f, 0.48f, 0.22f}, {0.4f, 0.16f, 0.12f}}},
  EGG = {{{0.93f, 0.91f, 0.85f}, {0.84f, 0.86f, 0.9f}, {0.95f, 0.9f, 0.78f}}}, BREAD = {{{0.74f, 0.52f, 0.22f}, {0.87f, 0.68f, 0.34f}, {0.5f, 0.3f, 0.14f}}};

static CatalogItem fruitItem(const char* key, const char* name, const char* group, const Col& col, const char* kind, const float* sw = nullptr) {
  CatalogItem c; c.key = key; c.name = name; c.group = group; const float* s = sw ? sw : col[0].data(); for (int k = 0; k < 3; k++) c.sw[k] = s[k];
  std::string kd = kind; Col cc = col; c.make = [kd, cc](Mulberry& r, double s) { return fruit(kd, r, cc, s); };
  return c;
}
static CatalogItem vesselItem(const char* key, const char* name, std::array<float, 3> sw, std::function<VesselIn()> spec) {
  CatalogItem c; c.key = key; c.name = name; c.group = "Vessels"; for (int k = 0; k < 3; k++) c.sw[k] = sw[k];
  c.make = [spec](Mulberry&, double s) { return vessel(spec(), s); };
  return c;
}
static CatalogItem clothItem(const char* key, const char* name, std::array<float, 3> sw, double W, double H, const Col& col, double crumple, int pat = 0, std::array<float, 3> c3 = {}, std::array<float, 4> patP = {}) {
  CatalogItem c; c.key = key; c.name = name; c.group = "Cloth"; for (int k = 0; k < 3; k++) c.sw[k] = sw[k];
  c.cloth = true; c.cW = W; c.cH = H; c.crumple = crumple;
  for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) c.look.col[i][k] = col[i][k];
  c.look.pat = pat; for (int k = 0; k < 3; k++) c.look.c3[k] = c3[k]; for (int k = 0; k < 4; k++) c.look.patP[k] = patP[k];
  return c;
}
static VesselIn V(Profile pts, double yc, double mass, Col col, std::vector<std::array<double, 2>> prox) { VesselIn v; v.pts = pts; v.yc = yc; v.mass = mass; v.col = col; v.prox = prox; return v; }

const std::vector<CatalogItem>& catalog() {
  static std::vector<CatalogItem> C;
  if (!C.empty()) return C;
  C.push_back(fruitItem("redApple", "Red apple", "Fruit", RED, "apple"));
  C.push_back(fruitItem("yelApple", "Yellow apple", "Fruit", YEL, "apple"));
  C.push_back(fruitItem("grnApple", "Green apple", "Fruit", GRN, "apple"));
  C.push_back(fruitItem("orange", "Orange", "Fruit", ORA, "orange"));
  C.push_back(fruitItem("peach", "Peach", "Fruit", PEACH, "peach"));
  C.push_back(fruitItem("pear", "Pear", "Fruit", PEA, "pear"));
  C.push_back(fruitItem("grnPear", "Green pear", "Fruit", GPEAR, "pear"));
  C.push_back(fruitItem("lemon", "Lemon", "Fruit", LEM, "lemon"));
  C.push_back(fruitItem("melon", "Melon", "Fruit", MELON, "melon"));
  C.push_back(fruitItem("onion", "Onion", "Larder", ONION, "onion"));
  { static const float sw[3] = {0.93f, 0.91f, 0.85f}; C.push_back(fruitItem("egg", "Egg", "Larder", EGG, "egg", sw)); }
  { static const float sw[3] = {0.74f, 0.52f, 0.22f}; C.push_back(fruitItem("bread", "Bread roll", "Larder", BREAD, "bread", sw)); }
  { CatalogItem k; k.key = "knife"; k.name = "Knife"; k.group = "Larder"; k.sw[0] = 0.3f; k.sw[1] = 0.33f; k.sw[2] = 0.38f; k.make = [](Mulberry& r, double) { return knife(r); }; C.push_back(k); }
  // (not in the web demo: for the arrangement after Cézanne's painting)
  { static const float sw[3] = {0.84f, 0.56f, 0.3f}; C.push_back(fruitItem("biscuit", "Biscuit", "Larder", {{{0.7f, 0.4f, 0.18f}, {0.84f, 0.56f, 0.3f}, {0.52f, 0.28f, 0.14f}}}, "biscuit", sw)); }
  { CatalogItem k; k.key = "block"; k.name = "Wooden block"; k.group = "Larder"; k.sw[0] = 0.66f; k.sw[1] = 0.53f; k.sw[2] = 0.34f; k.make = block; C.push_back(k); }
  C.push_back(vesselItem("bottle", "Wine bottle", {0.1f, 0.2f, 0.13f}, [] {
    VesselIn v = V({{0, 1.76}, {0.065, 1.76}, {0.075, 1.62}, {0.07, 1.3}, {0.1, 1.05}, {0.2, 0.84}, {0.21, 0.4}, {0.2, 0.03}, {0.12, 0}, {0, 0}}, 0.6, 5,
      {{{0.07f, 0.15f, 0.11f}, {0.13f, 0.22f, 0.12f}, {0.22f, 0.19f, 0.08f}}}, {{0.24, 0.215}, {0.6, 0.215}, {0.92, 0.17}, {1.25, 0.09}, {1.58, 0.08}});
    v.inR = 0.5; v.len = 0.3; v.wid = 0.09; v.noiseF = 3; v.spec = 0.9; return v; }));
  C.push_back(vesselItem("flask", "Wicker flask", {0.62f, 0.5f, 0.24f}, [] {
    VesselIn v = V({{0, 1.5}, {0.07, 1.5}, {0.085, 1.4}, {0.07, 1.12}, {0.12, 0.95}, {0.36, 0.66}, {0.45, 0.36}, {0.38, 0.06}, {0.22, 0}, {0, 0}}, 0.42, 7,
      {{{0.15f, 0.24f, 0.2f}, {0.24f, 0.33f, 0.25f}, {0.1f, 0.13f, 0.14f}}}, {{0.36, 0.44}, {0.78, 0.24}, {1.2, 0.09}});
    v.band = 0.56; v.c3[0] = 0.64f; v.c3[1] = 0.52f; v.c3[2] = 0.25f; v.spec = 0.6; v.len = 0.3; v.wid = 0.09; return v; }));
  C.push_back(vesselItem("greenJar", "Green olive jar", {0.1f, 0.38f, 0.25f}, [] {
    VesselIn v = V({{0, 0.07}, {0.3, 0.07}, {0.4, 0.2}, {0.42, 0.45}, {0.36, 0.72}, {0.34, 0.86}, {0.4, 0.9}, {0.42, 0.74}, {0.49, 0.45}, {0.46, 0.15}, {0.34, 0}, {0, 0}}, 0.38, 9,
      {{{0.08f, 0.34f, 0.22f}, {0.16f, 0.46f, 0.3f}, {0.05f, 0.2f, 0.16f}}}, {{0.4, 0.47}});
    v.band = 0.2; v.c3[0] = 0.74f; v.c3[1] = 0.64f; v.c3[2] = 0.46f; v.spec = 0.7; v.len = 0.34; v.wid = 0.12; return v; }));
  C.push_back(vesselItem("gingerJar", "Ginger jar", {0.42f, 0.5f, 0.6f}, [] {
    VesselIn v = V({{0, 0.8}, {0.16, 0.8}, {0.18, 0.72}, {0.4, 0.6}, {0.48, 0.38}, {0.4, 0.12}, {0.26, 0}, {0, 0}}, 0.36, 8,
      {{{0.4f, 0.48f, 0.58f}, {0.6f, 0.64f, 0.64f}, {0.28f, 0.34f, 0.5f}}}, {{0.38, 0.47}});
    v.spec = 0.5; v.len = 0.34; v.wid = 0.12; return v; }));
  C.push_back(vesselItem("jug", "Stoneware jug", {0.62f, 0.58f, 0.52f}, [] {
    VesselIn v = V({{0, 1.2}, {0.1, 1.2}, {0.12, 1.1}, {0.1, 0.98}, {0.2, 0.85}, {0.4, 0.55}, {0.42, 0.3}, {0.3, 0.03}, {0.2, 0}, {0, 0}}, 0.42, 8,
      {{{0.62f, 0.58f, 0.52f}, {0.72f, 0.68f, 0.56f}, {0.46f, 0.44f, 0.48f}}}, {{0.4, 0.42}, {0.85, 0.2}, {1.1, 0.11}});
    v.spec = 0.35; v.len = 0.34; v.wid = 0.12; v.handle = {{0.08, 1.06}, {0.3, 1.14}, {0.5, 0.96}, {0.5, 0.72}, {0.36, 0.52}}; return v; }));
  C.push_back(vesselItem("kettle", "Pewter pitcher", {0.4f, 0.44f, 0.52f}, [] {
    VesselIn v = V({{0, 1.15}, {0.03, 1.12}, {0.06, 1.03}, {0.25, 0.96}, {0.24, 0.88}, {0.22, 0.72}, {0.36, 0.5}, {0.38, 0.25}, {0.3, 0.02}, {0.2, 0}, {0, 0}}, 0.42, 8,
      {{{0.36f, 0.4f, 0.48f}, {0.52f, 0.56f, 0.62f}, {0.2f, 0.22f, 0.3f}}}, {{0.36, 0.38}, {0.8, 0.24}});
    v.spec = 0.8; v.len = 0.3; v.wid = 0.11; v.handle = {{0.2, 0.9}, {0.45, 0.96}, {0.6, 0.76}, {0.55, 0.52}, {0.34, 0.4}};
    v.hasHandleCol = true; v.handleCol = {{{0.72f, 0.54f, 0.22f}, {0.82f, 0.66f, 0.3f}, {0.5f, 0.34f, 0.14f}}}; return v; }));
  C.push_back(vesselItem("glass", "Glass", {0.6f, 0.7f, 0.74f}, [] {
    VesselIn v = V({{0, 0.48}, {0.12, 0.5}, {0.17, 0.7}, {0.18, 0.95}, {0.21, 0.95}, {0.2, 0.66}, {0.14, 0.44}, {0.05, 0.38}, {0.04, 0.14}, {0.16, 0.03}, {0.18, 0}, {0, 0}}, 0.4, 1.6,
      {{{0.52f, 0.64f, 0.7f}, {0.72f, 0.8f, 0.82f}, {0.36f, 0.46f, 0.58f}}}, {{0.7, 0.19}});
    v.spec = 0.9; v.tex = 384; v.len = 0.2; v.wid = 0.07; return v; }));
  C.push_back(vesselItem("compotier", "Compotier", WHITE[0], [] {
    VesselIn v = V({{0, 0.6}, {0.35, 0.62}, {0.62, 0.74}, {0.7, 0.86}, {0.74, 0.86}, {0.66, 0.7}, {0.38, 0.56}, {0.1, 0.5}, {0.07, 0.3}, {0.1, 0.12}, {0.34, 0.03}, {0.34, 0}, {0, 0}}, 0.42, 7,
      WHITE, {{0.26, 0.2}});
    v.spec = 0.4; v.len = 0.28; v.wid = 0.1; return v; }));
  C.push_back(vesselItem("bowl", "Faience bowl", {0.8f, 0.84f, 0.88f}, [] {
    VesselIn v = V({{0, 0.06}, {0.3, 0.08}, {0.5, 0.25}, {0.56, 0.42}, {0.6, 0.42}, {0.54, 0.22}, {0.34, 0.04}, {0.25, 0}, {0, 0}}, 0.15, 4,
      {{{0.84f, 0.86f, 0.86f}, {0.66f, 0.76f, 0.88f}, {0.92f, 0.86f, 0.74f}}}, {{0, 0.3}});
    v.spec = 0.4; v.len = 0.26; v.wid = 0.09; return v; }));
  C.push_back(vesselItem("plate", "Plate", WHITE[0], [] {
    VesselIn v = V({{0, 0.05}, {0.4, 0.04}, {0.62, 0.07}, {0.78, 0.13}, {0.8, 0.12}, {0.62, 0.03}, {0.3, 0}, {0, 0}}, 0.05, 3, WHITE, {});
    v.spec = 0.3; v.len = 0.26; v.wid = 0.09; return v; }));
  C.push_back(vesselItem("basket", "Basket", {0.46f, 0.33f, 0.17f}, [] {
    VesselIn v = V({{0, 0.07}, {0.5, 0.08}, {0.74, 0.2}, {0.8, 0.5}, {0.87, 0.5}, {0.8, 0.16}, {0.56, 0}, {0, 0}}, 0.18, 4,
      {{{0.42f, 0.3f, 0.16f}, {0.56f, 0.41f, 0.2f}, {0.28f, 0.2f, 0.13f}}}, {{-0.1, 0.5}});
    v.spec = 0.05; v.tex = 768; v.len = 0.26; v.wid = 0.07; v.noiseF = 5; return v; }));
  C.push_back(vesselItem("handleBasket", "Basket with handles", {0.4f, 0.29f, 0.15f}, [] {
    VesselIn v = V({{0, 0.08}, {0.55, 0.1}, {0.8, 0.28}, {0.93, 0.6}, {1.01, 0.62}, {0.9, 0.24}, {0.62, 0}, {0, 0}}, 0.22, 5,
      {{{0.3f, 0.22f, 0.12f}, {0.42f, 0.31f, 0.17f}, {0.2f, 0.16f, 0.11f}}}, {{0.1, 0.55}});
    v.spec = 0.05; v.tex = 768; v.len = 0.26; v.wid = 0.07; v.noiseF = 5;
    v.handle = {{0.9, 0.6}, {1.04, 0.8}, {1.03, 0.98}, {0.88, 1.02}, {0.79, 0.84}, {0.82, 0.62}}; v.twoHandles = true; return v; }));
  C.push_back(clothItem("tablecloth", "White tablecloth", C_CLOTH[0], 4.1, 3.1, C_CLOTH, 0.75));
  C.push_back(clothItem("napkin", "Striped napkin", {0.9f, 0.88f, 0.84f}, 2.3, 2.2, {{{0.9f, 0.89f, 0.84f}, {0.8f, 0.84f, 0.88f}, {0.93f, 0.87f, 0.76f}}}, 0.8, 1, {0.8f, 0.45f, 0.38f}, {0, 0, 0.2f, 0.045f}));
  C.push_back(clothItem("drape", "Blue drapery", {0.25f, 0.38f, 0.56f}, 3.4, 3.0, {{{0.24f, 0.36f, 0.55f}, {0.38f, 0.5f, 0.66f}, {0.15f, 0.22f, 0.42f}}}, 0.9, 3, {0.78f, 0.83f, 0.86f}, {2.6f, 0, 0, 0}));
  C.push_back(clothItem("linen", "Striped linen", {0.88f, 0.88f, 0.84f}, 3.8, 3.2, {{{0.76f, 0.79f, 0.79f}, {0.66f, 0.73f, 0.8f}, {0.84f, 0.81f, 0.74f}}}, 0.85, 1, {0.84f, 0.5f, 0.5f}, {0, 0, 0.42f, 0.025f}));
  return C;
}
const CatalogItem* catalogFind(const std::string& key) {
  for (auto& c : catalog()) if (c.key == key) return &c;
  return nullptr;
}

const std::vector<std::pair<std::string, WallLook>>& walls() {
  static const std::vector<std::pair<std::string, WallLook>> W = {
    {"Blue-grey", {{{0.37f, 0.46f, 0.51f}, {0.43f, 0.50f, 0.47f}, {0.47f, 0.47f, 0.42f}}, 0.55, 0, {}, {}}},
    {"Ochre wallpaper", {{{0.5f, 0.42f, 0.15f}, {0.62f, 0.48f, 0.17f}, {0.4f, 0.4f, 0.17f}}, 0.6, 2, {0.13f, 0.19f, 0.46f}, {1.25f, 0.36f, 0, 0}}},
    {"Dark grey", {{{0.29f, 0.29f, 0.3f}, {0.35f, 0.35f, 0.35f}, {0.23f, 0.23f, 0.27f}}, 0.5, 0, {}, {}}},
    {"Blue foliage", {{{0.3f, 0.44f, 0.52f}, {0.4f, 0.54f, 0.56f}, {0.24f, 0.36f, 0.48f}}, 0.6, 3, {0.17f, 0.27f, 0.4f}, {1.5f, 0, 0, 0}}},
    {"Pale wash", {{{0.62f, 0.69f, 0.7f}, {0.72f, 0.75f, 0.66f}, {0.64f, 0.62f, 0.72f}}, 0.5, 0, {}, {}}},
    {"Grey-green", {{{0.5f, 0.62f, 0.57f}, {0.64f, 0.76f, 0.66f}, {0.46f, 0.5f, 0.46f}}, 0.55, 3, {0.45f, 0.57f, 0.62f}, {1.3f, 0, 0, 0}}},
  };
  return W;
}

// [type, x, z, {y, yaw} or drop height] - cloths first, then vessels, then the fruit rains down
static Scene basketOfApples();
static SceneItem I(const char* t, double x, double z, double drop = 0) { SceneItem s; s.type = t; s.x = x; s.z = z; s.drop = drop; return s; }
static SceneItem IY(const char* t, double x, double z, double yaw) { SceneItem s; s.type = t; s.x = x; s.z = z; s.hasYaw = true; s.yaw = yaw; return s; }
const std::vector<Scene>& scenes() {
  static std::vector<Scene> S = {
    {"Apples and a napkin", "Blue-grey", {IY("tablecloth", -0.25, 0.42, 0.06), I("bottle", 0.15, -1.3), I("basket", -1.45, -0.55), I("plate", 1.55, -0.6),
      I("redApple", -1.6, -0.5, 1), I("yelApple", -1.2, -0.75, 1), I("grnApple", -1.5, -0.3, 1), I("redApple", -1.1, -0.4, 1), I("yelApple", -1.75, -0.75, 1), I("redApple", -1.4, -0.6, 1.5),
      I("bread", 1.45, -0.6, 1), I("bread", 1.7, -0.5, 1), I("bread", 1.55, -0.75, 1.3),
      I("redApple", -0.5, 0.5), I("yelApple", 0.1, 0.8), I("redApple", 0.55, 0.35), I("grnApple", -0.1, 0.25), I("orange", 0.9, 0.9), I("redApple", -1.2, 0.9), I("yelApple", 1.3, 0.5), I("lemon", 2.4, 0.9), I("redApple", 2.6, 0.2)}},
    {"Kitchen table", "Dark grey", {IY("napkin", 0.1, 0.55, 0.5), I("greenJar", -0.15, -0.75), IY("kettle", 1.5, -0.55, 2.9),
      I("yelApple", -2.3, 0.2), I("onion", 0.5, 0.2), I("onion", 0.2, 0.5), I("egg", 0.9, 0.5), I("egg", 1.15, 0.3), I("egg", 1.2, 0.65), IY("knife", -0.3, 0.9, -0.9)}},
    {"Compotier, glass and apples", "Blue foliage", {IY("tablecloth", 0, 0.5, -0.08), I("compotier", -1.0, -0.5), I("glass", 0.75, -0.9),
      I("redApple", -1.2, -0.5, 1.2), I("peach", -0.8, -0.6, 1.2), I("yelApple", -1.0, -0.3, 1.2), I("grnApple", -0.95, -0.55, 1.7),
      I("grnApple", -1.5, 0.7), I("redApple", -0.2, 0.3), I("yelApple", 0.2, 0.75), I("grnApple", 0.45, 0.2), I("redApple", 0.75, 0.6), I("redApple", 1.7, 0.3), IY("knife", 1.8, 1.0, 0.35)}},
    {"Ginger jar and melon", "Pale wash", {IY("drape", -0.8, 0.3, 0.1), IY("napkin", 1.3, 0.5, -0.4), I("greenJar", -0.9, -1.1), I("gingerJar", 0.35, -0.6), I("melon", -1.3, 0.1), I("plate", 1.3, 0.3),
      I("peach", 1.1, 0.3, 1), I("redApple", 1.45, 0.2, 1), I("peach", 1.35, 0.5, 1), I("pear", 1.25, 0.3, 1.5), I("lemon", -0.3, 0.6), I("pear", 0.6, -1.3)}},
    {"Jug and pears", "Pale wash", {IY("jug", -2.0, -0.6, 2.6), I("plate", -1.3, 0.6), I("grnApple", -1.5, 0.55, 0.8), I("grnPear", -1.1, 0.65, 0.8),
      I("pear", -0.2, -0.2), I("grnPear", 0.7, -0.3), I("grnApple", 0.1, 0.7), I("grnPear", 1.3, 0.2), I("pear", 2.1, 0.5), I("peach", 2.4, -0.2)}},
    {"Empty table", "Blue-grey", {}},
  };
  static bool more = false;
  if (!more) { more = true; S.push_back(basketOfApples()); }
  return S;
}

// ───────────────────────────── after a painting ─────────────────────────────
// Paul Cézanne, The Basket of Apples (c. 1893): the basket tipped towards us on a wooden block, the bottle, the plate of
// biscuits, the crumpled linen hanging over the table's edge, apples. The camera is fitted to the painting
// (tool/camfit.py), things are put where they are in it - points of the painting found on the table through the camera -
// and the fruit in front is set down last, still, exactly on its painted spot (onRay), to stay so until disturbed.
static Scene basketOfApples() {
  Scene S; S.name = "The basket of apples (Cézanne)"; S.wall = "Grey-green"; S.seed = 1893; S.settle = 10;
  S.hasCam = true; S.cam.az = 0.0; S.cam.el = 0.60; S.cam.dist = 7.0; S.cam.target[0] = -0.1; S.cam.target[1] = 0.0; S.cam.target[2] = -0.8;
  S.canvasAspect = 2811.0 / 2250.0;
  S.look = {{&Params::lightAz, -45}, {&Params::lightEl, 32}, {&Params::sat, 1.15}, {&Params::key, 2.0}, {&Params::warm, 0.6},
            {&Params::amb, 0.5}, {&Params::cool, 0.7}, {&Params::expo, 0.85}, {&Params::bend, 1.0}, {&Params::memory, 0.5}};
  S.sway = 0;
  S.hasTable = true;
  S.table = {{{0.36f, 0.29f, 0.15f}, {0.45f, 0.37f, 0.2f}, {0.3f, 0.27f, 0.17f}}, {{0.5f, 0.4f, 0.23f}, {0.58f, 0.48f, 0.3f}, {0.38f, 0.3f, 0.19f}}};
  // where a point of the painting (scaled to 1200 × 960), at a height, is on the table
  struct XZ { double x, z; };
  auto at = [&](double u, double v, double h) { XZ p; canvasToTable(S.cam, S.canvasAspect, u / 1200, v / 960, h, &p.x, &p.z); return p; };
  auto put = [&](const char* t, XZ p, double y, double yaw, double tilt, double roll, bool pin, double scale = 1) {   // y < 0: standing on the table
    SceneItem s = I(t, p.x, p.z); s.hasY = true; s.y = y; s.hasYaw = true; s.yaw = yaw; s.hasTurn = true; s.tilt = tilt; s.roll = roll; s.pin = pin; s.scale = scale; return s;
  };
  auto drop = [&](const char* t, XZ p, double height, double yaw, double tilt, double roll) {
    SceneItem s = I(t, p.x, p.z, height); s.hasYaw = true; s.yaw = yaw; s.hasTurn = tilt || roll || yaw; s.tilt = tilt; s.roll = roll; return s;
  };
  // first the block and the basket propped on it (both pinned), the bottle, the plate and an apple that the linen will
  // heap up over; then the linen - crumpled more than the web demo's, dropped from above the basket's rim (its seed and
  // place: the best of a few tried); then the rest
  const double off = 0.17;               // (the basket brought forward, its back clear of the wall: raised on a bigger block to make up)
  auto atB = [&](double u, double v, double h) { XZ p = at(u, v, h); p.z += off; return p; };
  SceneItem block = put("block", at(150, 470, 0.25), 0.25, 0.15, 0, 0, true, 1.2); block.when = 0.05;
  SceneItem basket = put("handleBasket", atB(300, 330, 0.75), 0.68, -0.6, 0.42, -0.25, true, 1.08); basket.when = 0.1;
  XZ plate = at(855, 392, 0.05); plate.z = std::max(plate.z, WALL_Z + 0.85);   // (Cézanne tips the table up at the back: as far back as it fits)
  SceneItem bottle = put("bottle", at(585, 460, 0.0), -1, 0, 0, 0, false, 1.3); bottle.when = 0.15;
  SceneItem dish = put("plate", plate, -1, 0, 0, 0, false); dish.when = 0.2;
  SceneItem under = drop("redApple", at(470, 600, 0.25), 0.3, 0, 0, 0); under.when = 0.25;
  SceneItem cloth = IY("linen", 0.15, 0.65, 0.2); cloth.clothSeed = 5; cloth.when = 0.6; cloth.crumple = 1.3; cloth.hasY = true; cloth.y = 1.1;
  S.items = {block, basket, bottle, dish, under, cloth};
  // biscuits on the plate, two crossed layers
  for (int k = 0; k < 3; k++) S.items.push_back(drop("biscuit", {plate.x - 0.05, plate.z - 0.16 + 0.16 * k}, 0.2, 0.35, 0, PI / 2));
  for (int k = 0; k < 3; k++) S.items.push_back(drop("biscuit", {plate.x - 0.14 + 0.14 * k, plate.z + 0.02}, 0.45, 1.75, 0, PI / 2));
  for (int k = 0; k < 2; k++) {
    SceneItem b = put("biscuit", {plate.x - 0.2 + 0.34 * k, plate.z - 0.05}, 0.62, 0.3, -0.5, 0.6 + 0.15 * k, true); b.when = 2.3; S.items.push_back(b);
  }
  // apples into the basket (dropped over where it stands)
  const char* in[] = {"grnApple", "redApple", "grnApple", "yelApple", "orange", "grnApple", "redApple", "grnApple", "yelApple", "grnApple", "redApple", "yelApple", "orange", "grnApple", "grnApple", "redApple"};
  for (int k = 0; k < 16; k++) {
    double a = k * 2.4, rr = 0.3 + 0.6 * (k % 3) / 2.0;
    S.items.push_back(drop(in[k], atB(300 + 110 * rr * std::cos(a), 300 + 55 * rr * std::sin(a), 0.9), 0.88 + 0.35 * (k / 4), 0, 0, 0));
  }
  // on the table and the cloth, as in the painting
  struct A { const char* t; double x, y, h; } front[] = {
    {"redApple", 275, 520, 0.25}, {"yelApple", 445, 515, 0.35}, {"orange", 350, 612, 0.35}, {"redApple", 582, 640, 0.35},
    {"yelApple", 615, 462, 0.3}, {"yelApple", 700, 432, 0.25}, {"redApple", 690, 497, 0.3}, {"redApple", 765, 545, 0.35},
    {"grnApple", 780, 470, 0.3}, {"yelApple", 868, 505, 0.3}, {"redApple", 945, 470, 0.25}, {"redApple", 958, 545, 0.3},
  };
  // each where the camera's ray through it first meets cloth, table or fruit: farther ones first
  std::stable_sort(std::begin(front), std::end(front), [](const A& a, const A& b) { return a.y < b.y; });
  // (put down still, at the end, once the cloth has come to rest under them)
  int k = 0;
  for (auto& a : front) { SceneItem s = I(a.t, a.x / 1200, a.y / 960); s.onRay = true; s.when = S.settle - 2.5 + 0.05 * k++; S.items.push_back(s); }
  SceneItem pear = I("pear", 1095.0 / 1200, 535.0 / 960); pear.onRay = true; pear.hasYaw = true; pear.yaw = 0.5; pear.hasTurn = true; pear.when = S.settle - 1.8;
  S.items.push_back(pear);
  return S;
}
