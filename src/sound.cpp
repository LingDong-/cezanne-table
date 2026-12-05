// Nothing here is a recording. Every sound is computed from what the physics reports, the way the real thing makes it:
//  · a collision is a force pulse. Its length comes from Hertz contact theory (soft fruit: milliseconds, a dull thud;
//    glass on faience: a tenth of that, a bright click) and it shortens a little the harder the hit
//  · the pulse drives the vibration modes of BOTH bodies - each prop is a bank of damped resonators whose frequencies,
//    decay times and strike-position dependence follow from its shape and material - and the table top's plate modes
//  · rolling and scraping are the same thing done continuously: surface roughness swept past the contact point is a
//    noise force whose bandwidth rises with speed, fed into the same resonators
//  · cloth has no modes worth the name; it hisses and crackles - friction noise for sliding, sparse fibre ticks
//  · everything is then placed in front of the listener (level and arrival-time differences between the ears) and
//    in a small room.
// The instrument (Engine) runs on the audio thread; the taps run on the main thread and send it one message per step.
#include "sound.h"
#include "sim.h"
#include <AudioToolbox/AudioToolbox.h>
#include <algorithm>
#include <atomic>
#include <map>
#include <random>
#include <unordered_map>

// ───────────────────────────── the instrument (audio thread) ─────────────────────────────
namespace {
constexpr int NBUS = 5, BLK = 128, PT = 512;
const double AZ[NBUS] = {-0.96, -0.48, 0, 0.48, 0.96};
float PULSE[PT + 2];                       // Hertz: F(t) ∝ sin^{3/2}(πt/T); tabulated with unit area
uint32_t xseed = 0x1F123BB5;
inline double rnd() { xseed ^= xseed << 13; xseed ^= xseed >> 17; xseed ^= xseed << 5; return xseed * 2.3283064365386963e-10; }
void busW(double az, double lv, float* out) {
  for (int j = 0; j < NBUS; j++) out[j] = 0;
  double p = (az - AZ[0]) / (AZ[1] - AZ[0]); p = p < 0 ? 0 : p > NBUS - 1 ? NBUS - 1 : p;
  int i = std::min(NBUS - 2, (int)p); double f = p - i; out[i] = (float)(lv * (1 - f)); out[i + 1] = (float)(lv * f);
}

struct EBody {                             // a body: its modes, and the strip of force about to be applied to it
  int id, n; std::vector<double> f, d, g, gg, pa, pb, pc, a1, a2, gi, ggi, y1, y2; std::vector<uint8_t> kind;
  double acc, nin, send = 0.25; std::vector<float> ring; int64_t xEnd = 0; double xp = 0, damp = 1;
  float w[NBUS] = {}, wT[NBUS] = {}; double gr = 0, ga = 0, gNext = 1e30, bS = 0, bR = 0, bA = 0, bK = 1;
  bool live = false, dying = false; int quiet = 0;
};
struct ECon {
  double aR = 0, fR = 100, aS = 0, fS = 500, cR = 0, cFR = 100, cS = 0, cFS = 500, l1 = 0, l2 = 0, s1 = 0, s2 = 0, s3 = 0, m = 0.5, ph, wf = 0, wd = 0, wb = 0;
  EBody *a = nullptr, *b = nullptr, *c = nullptr; bool hit = false;
};
struct EHalf { double sl = 0, sb = 0, rl = 0, rb = 0, e = 0.5, g[3][2] = {}, nx = 1e30, lf = 0, z = 0; };
struct ECloth {
  double sw = 0, swF = 900, ru = 0, ruF = 4200, cr = 0, crA = 0, pat = 0, cSw = 0, cRu = 0, cSwF = 900, cRuF = 4200, cPat = 0;
  float w0[NBUS] = {}, w1[NBUS] = {}, t0[NBUS] = {}, t1[NBUS] = {}; EHalf h[2]; bool hit = false;
};
struct Msg {
  enum Kind { Frame, Body, Free, Set, Reset } c;
  double t = 0; std::vector<double> bod, imp, con, cl, pat;   // Frame
  EBody* body = nullptr;                                        // Body (built on the main thread)
  int id = 0; bool fast = false;                                // Free
  double vol = 0, room = 0;                                     // Set
};

struct Engine {
  double sr; int64_t s = 0; double tS = 0, tF = -1e9, vol = 0.8, room = 0.35; int RN = 1024;
  std::unordered_map<int, EBody*> bodies; std::unordered_map<int64_t, ECon> cons; std::unordered_map<int, ECloth> cloths;
  std::vector<EBody*> trash;
  float bus[NBUS][BLK], rev[BLK]; double x[BLK], xd[BLK], xg[BLK], o[BLK], wl[BLK], wr[BLK];
  struct Ear { double side, gn, gf; int dl; double ks, z = 0; float buf[256] = {}; int w = 0; } ear[NBUS];
  std::vector<float> pre; int pw = 0;
  struct ER { int d; double g; int side; } er[6];
  struct FD { int n; std::vector<float> buf; int p = 0; double g, z = 0, sl, sr_, f = 0; } fd[8];
  double kd, erz = 0, env = 0, kNoise;

  explicit Engine(double sr_) : sr(sr_) {
    while (RN < sr * 0.17) RN <<= 1;
    // ears: a source off to one side is louder in the near ear, and reaches the far ear later and duller
    for (int j = 0; j < NBUS; j++) {
      double a = AZ[j], b = std::fabs(a), ild = 7 * std::sin(b);
      ear[j].side = a > 0 ? 1 : a < 0 ? -1 : 0; ear[j].gn = std::pow(10, ild / 40); ear[j].gf = std::pow(10, -ild / 40);
      ear[j].dl = (int)jsround(0.8 * 0.0875 / 343 * (b + std::sin(b)) * sr); ear[j].ks = 1 - std::exp(-TAU * (9000 - 6000 * std::sin(b)) / sr);
    }
    // room: a few early reflections, then a small feedback-delay network (8 lines, Householder mixing)
    pre.assign(8192, 0);
    const double E[6][3] = {{0.0067, 0.34, 0}, {0.0093, 0.3, 1}, {0.0131, 0.24, 0}, {0.0179, 0.2, 1}, {0.0227, 0.15, 0}, {0.0263, 0.13, 1}};
    for (int k = 0; k < 6; k++) er[k] = {(int)jsround(E[k][0] * sr), E[k][1], (int)E[k][2]};
    const double MS[8] = {11.3, 14.9, 18.7, 22.1, 26.9, 31.3, 35.9, 40.7}; const int SL[8] = {1, -1, 1, -1, 1, 1, -1, -1}, SR[8] = {1, 1, -1, -1, 1, -1, 1, -1};
    for (int i = 0; i < 8; i++) { int n = (int)jsround(MS[i] * sr / 1000) | 1; fd[i].n = n; fd[i].buf.assign(n, 0); fd[i].g = std::pow(10, -3 * n / (0.42 * sr)); fd[i].sl = SL[i]; fd[i].sr_ = SR[i]; }
    kd = 1 - std::exp(-TAU * 5200 / sr); kNoise = 1 - std::exp(-TAU * 5000 / sr);
    bodies.reserve(4096); cons.reserve(8192); cloths.reserve(64); trash.reserve(4096);
  }

  EBody* makeBody(int id, const std::vector<double>& M, double acc, double nin) {   // (on the main thread)
    std::vector<int> keep; int n0 = (int)(M.size() / 8);
    for (int k = 0; k < n0; k++) if (M[k * 8] < 0.45 * sr && M[k * 8] > 15) keep.push_back(k);
    EBody* b = new EBody(); int n = (int)keep.size(); b->id = id; b->n = n;
    for (auto* v : {&b->f, &b->d, &b->g, &b->gg, &b->pa, &b->pb, &b->pc, &b->a1, &b->a2, &b->gi, &b->ggi, &b->y1, &b->y2}) v->assign(n, 0);
    b->kind.assign(n, 0); b->acc = acc; b->nin = nin; b->ring.assign(RN, 0);
    for (int i = 0; i < n; i++) { int o = keep[i] * 8; b->f[i] = M[o]; b->d[i] = M[o + 1]; b->g[i] = M[o + 2]; b->gg[i] = M[o + 3]; b->kind[i] = (uint8_t)M[o + 4]; b->pa[i] = M[o + 5]; b->pb[i] = M[o + 6]; b->pc[i] = M[o + 7]; }
    busW(0, 1, b->wT); std::copy(b->wT, b->wT + NBUS, b->w); coef(b); setPos(b, 0.6, 0.7, 0.4);
    return b;
  }
  void coef(EBody* b) {
    for (int k = 0; k < b->n; k++) { double r = std::exp(-b->d[k] * b->damp / sr), th = TAU * b->f[k] / sr; b->a1[k] = 2 * r * std::cos(th); b->a2[k] = r * r; b->ggi[k] = b->gg[k] * std::sin(th); }
  }
  // How strongly a blow at a given place drives each mode = the mode's shape there.
  void setPos(EBody* b, double p0, double p1, double p2) {
    for (int k = 0; k < b->n; k++) {
      double w = 1, a = b->pa[k], Bm = b->pb[k], C = b->pc[k];
      switch (b->kind[k]) {
        case 0: { double s = std::sin(k * 12.9898 + p0 * 78.233 + p2 * 37.719) * 43758.5453; w = 0.7 + 0.6 * (s - std::floor(s)); break; }   // a lump: much the same anywhere
        case 1: { int par = (int)(Bm / 10), m = (int)std::fmod(Bm, 10);                // shell of a vessel: n lobes round the rim, most motion at the rim
          w = (0.35 + 0.65 * std::pow(p0, 1.3)) * (m ? std::cos(m * 2.6 * p0) : 1) * (par == 0 ? std::cos(a * (p2 - C)) : par == 1 ? std::sin(a * (p2 - C)) : 0.8); break; }
        case 2: { int par = (int)(Bm / 10), m = (int)std::fmod(Bm, 10);                // disc: (n diameters, m circles)
          w = (a > 0 ? std::pow(p1, a) : 1) * (m ? 1 - (a > 0 ? 1.5 : 2.2) * p1 * p1 : 1) * (par == 0 ? std::cos(a * (p2 - C)) : par == 1 ? std::sin(a * (p2 - C)) : 0.8); break; }
        case 3: w = 1.414 * std::cos((a + 0.5) * PI * p0 - 0.7853982); break;       // free bar: ends are antinodes
        case 4: w = std::sin(a * PI * p0) * std::sin(Bm * PI * p1); break;            // supported rectangular plate
        case 5: w = 1.1 - 0.8 * p0; break;                                            // the knock of the foot
      }
      b->gi[k] = b->g[k] * w;
    }
  }
  // Write one contact-force pulse into a body's strip. t, T in samples; amp = its impulse; rough = how gritty the contact is.
  void pulse(EBody* b, double t, double amp, double T, double rough, double skew) {
    if (T < 2.5) T = 2.5;
    int64_t n0 = (int64_t)std::ceil(t); int64_t N = std::min<int64_t>((int64_t)std::ceil(t + T) - n0, RN - 256 - std::max<int64_t>(0, n0 - s));
    if (N <= 0) return;
    float* ring = b->ring.data(); int64_t mask = RN - 1; double z = 0, sc = amp / T;
    for (int64_t i = 0; i < N; i++) {
      double u = (n0 + i - t) / T; if (u <= 0 || u >= 1) continue; if (skew != 1) u = std::pow(u, skew);
      double q = u * PT; int i0 = (int)q;
      double v = (PULSE[i0] + (PULSE[i0 + 1] - PULSE[i0]) * (q - i0)) * sc * (skew != 1 ? skew * std::pow(u, 1 - 1 / skew) : 1);
      if (rough) { z += kNoise * (rnd() * 2 - 1 - z); v *= 1 + rough * 2.4 * z; }
      ring[(n0 + i) & mask] += (float)v;
    }
    if (n0 + N > b->xEnd) b->xEnd = n0 + N;
    b->live = true;
  }
  EBody* get(double id) { auto it = bodies.find((int)id); return it == bodies.end() ? nullptr : it->second; }

  void msg(Msg& m) {
    if (m.c == Msg::Frame) {
      auto at = [&](double t) { return std::max((double)s, s + (t - tS) * sr); };
      const auto& A = m.bod;
      for (size_t i = 0; i + 6 < A.size(); i += 7) {
        EBody* b = get(A[i]); if (!b) continue;
        busW(A[i + 1], A[i + 2], b->wT);
        if (std::fabs(A[i + 3] - b->damp) > 0.04 * b->damp) { b->damp = A[i + 3]; coef(b); }
        b->gr = A[i + 4]; b->ga = A[i + 5]; b->send = A[i + 6]; if (b->gr > 0) b->live = true;
      }
      const auto& I = m.imp;
      for (size_t i = 0; i + 11 < I.size(); i += 12) {
        EBody* b = get(I[i + 1]); if (!b) continue; double t = at(I[i]);
        setPos(b, I[i + 6], I[i + 7], I[i + 8]); pulse(b, t, I[i + 2], I[i + 3] * sr, I[i + 4], I[i + 5]);
        if (I[i + 9] > 0) { b->bS = t; b->bR = std::max(b->bR, I[i + 9]); b->bA = std::max(b->bA, I[i + 10]); b->bK = std::exp(-1 / (I[i + 11] * sr)); b->live = true; }
      }
      for (auto& kv : cons) kv.second.hit = false;
      const auto& C = m.con;
      for (size_t i = 0; i + 17 < C.size(); i += 18) {
        auto it = cons.find((int64_t)C[i]);
        if (it == cons.end()) { ECon c; c.ph = rnd() * TAU; it = cons.emplace((int64_t)C[i], c).first; }
        ECon& c = it->second;
        c.hit = true; c.a = get(C[i + 1]); c.b = get(C[i + 2]); c.wb = C[i + 3]; c.c = get(C[i + 4]);
        c.aR = C[i + 5]; c.fR = C[i + 6]; c.aS = C[i + 7]; c.fS = C[i + 8]; c.wf = C[i + 9]; c.wd = C[i + 10];
        int fl = (int)C[i + 11];
        if ((fl & 1) && c.a) setPos(c.a, C[i + 12], C[i + 13], C[i + 14]);
        if (fl & 2) { if (c.b) setPos(c.b, C[i + 15], C[i + 16], C[i + 17]); if (c.c) setPos(c.c, C[i + 15], C[i + 16], C[i + 17]); }
      }
      for (auto& kv : cons) if (!kv.second.hit) { kv.second.aR = 0; kv.second.aS = 0; }
      for (auto& kv : cloths) kv.second.hit = false;
      const auto& L = m.cl;
      for (size_t i = 0; i + 9 < L.size(); i += 10) {
        ECloth& c = cloths[(int)L[i]];
        c.hit = true; busW(L[i + 1] - L[i + 2], L[i + 3], c.t0); busW(L[i + 1] + L[i + 2], L[i + 3], c.t1);
        c.sw = L[i + 4]; c.swF = L[i + 5]; c.ru = L[i + 6]; c.ruF = L[i + 7]; c.cr = L[i + 8]; c.crA = L[i + 9];
      }
      const auto& Pt = m.pat;
      for (size_t i = 0; i + 1 < Pt.size(); i += 2) { auto it = cloths.find((int)Pt[i]); if (it != cloths.end() && Pt[i + 1] > it->second.pat) it->second.pat = Pt[i + 1]; }
      for (auto& kv : cloths) if (!kv.second.hit) { kv.second.sw = 0; kv.second.ru = 0; kv.second.cr = 0; }
      tF = (double)s;
    } else if (m.c == Msg::Body) {
      if (!bodies.count(m.body->id)) { bodies[m.body->id] = m.body; m.body = nullptr; }
    } else if (m.c == Msg::Free) {
      EBody* b = get(m.id);
      if (b) { b->dying = true; b->damp = std::max(b->damp, 1.0) * (m.fast ? 40 : 6); b->gr = 0; b->bR = 0; coef(b); }
    } else if (m.c == Msg::Set) { vol = m.vol; room = m.room; }
    else if (m.c == Msg::Reset) { for (auto& kv : bodies) trash.push_back(kv.second); bodies.clear(); cons.clear(); cloths.clear(); }
  }

  void process(float* L, float* R, int n, double t0) {
    int64_t s0 = s, mask = RN - 1;
    tS = t0;
    for (int j = 0; j < NBUS; j++) std::fill(bus[j], bus[j] + n, 0.f);
    std::fill(rev, rev + n, 0.f);
    bool stale = s0 - tF > 0.12 * sr; double kb = 1 - std::exp(-n / (0.012 * sr));        // physics paused: let go of everything continuous

    // ── rolling and scraping: roughness noise, low-passed in proportion to speed, pushed into both bodies ──
    for (auto it = cons.begin(); it != cons.end();) {
      ECon& c = it->second;
      if (stale) { c.aR = 0; c.aS = 0; }
      c.cR += kb * (c.aR - c.cR); c.cS += kb * (c.aS - c.cS); c.cFR += kb * (c.fR - c.cFR); c.cFS += kb * (c.fS - c.cFS);
      if (c.cR < 1e-6 && c.cS < 1e-6) { if (c.aR == 0 && c.aS == 0) it = cons.erase(it); else ++it; continue; }
      EBody *A = c.a, *Bb = c.b, *Cc = c.c; if (!A && !Bb) { ++it; continue; }
      double kR = 1 - std::exp(-TAU * c.cFR / sr), qR = (1 - kR) * (1 - kR), nR = std::sqrt(3 * (2 - kR) * (2 - kR) * (2 - kR) / (kR * (1 + qR))) * c.cR * 48000 / sr;
      double kS = 1 - std::exp(-TAU * c.cFS / sr), qS = (1 - kS) * (1 - kS), nS = std::sqrt(3 * (2 - kS) * (2 - kS) * (2 - kS) / (kS * (1 + qS))) * c.cS * 48000 / sr;
      double km = 1 - std::exp(-TAU * 22 / sr), dph = TAU * c.wf / sr;
      float *ra = A ? A->ring.data() : nullptr, *rb = Bb ? Bb->ring.data() : nullptr, *rc = Cc ? Cc->ring.data() : nullptr;
      double na = A ? A->nin : 0, wb = Bb ? c.wb * Bb->nin : 0, wc = Cc ? (1 - c.wb) * Cc->nin : 0;
      double l1 = c.l1, l2 = c.l2, s1 = c.s1, s2 = c.s2, s3 = c.s3, mm = c.m, ph = c.ph, kH = kS * 0.2;
      for (int i = 0; i < n; i++) {
        l1 += kR * (rnd() * 2 - 1 - l1); l2 += kR * (l1 - l2);
        s1 += kS * (rnd() * 2 - 1 - s1); s2 += kS * (s1 - s2); s3 += kH * (s2 - s3); mm += km * (rnd() - mm); ph += dph;      // scraping is grit: a band, not a rumble
        double st = 1 + 40 * (mm - 0.5); st = st < 0.15 ? 0.15 : st > 2.5 ? 2.5 : st;                                   // scraping catches and lets go
        double f = (l2 + 0.25 * (l1 - l2)) * nR * (1 + c.wd * std::sin(ph)) + (s2 - s3) * nS * st; int64_t q = (s0 + i) & mask;
        if (ra) ra[q] += (float)(f * na); if (rb) rb[q] -= (float)(f * wb); if (rc) rc[q] -= (float)(f * wc);
      }
      c.l1 = l1; c.l2 = l2; c.s1 = s1; c.s2 = s2; c.s3 = s3; c.m = mm; c.ph = std::fmod(ph, TAU);
      for (EBody* b : {A, Bb, Cc}) if (b) { b->xEnd = std::max(b->xEnd, s0 + n); b->live = true; }
      ++it;
    }

    // ── the bodies ring ──
    for (auto it = bodies.begin(); it != bodies.end();) {
      EBody* b = it->second;
      if (!b->live) { if (b->dying) { trash.push_back(b); it = bodies.erase(it); } else ++it; continue; }
      int nm = b->n; bool grains = false, drive = false;
      // the force on it over this block; what radiates follows its rate of change
      if (b->xEnd > s0) { float* ring = b->ring.data(); double xp = b->xp; for (int i = 0; i < n; i++) { int64_t q = (s0 + i) & mask; double v = ring[q]; ring[q] = 0; xd[i] = v - xp; xp = v; } b->xp = xp; drive = true; }
      else if (b->xp != 0) { std::fill(xd, xd + n, 0.0); xd[0] = -b->xp; b->xp = 0; drive = true; }
      // crackle: dry skin, crust and wicker give in many tiny steps
      double rate = stale ? 0 : b->gr, amp = b->ga;
      if (b->bR > 0 && s0 + n > b->bS) { rate += b->bR; amp = std::max(amp, b->bA); b->bR *= std::pow(b->bK, n); if (b->bR < 2) { b->bR = 0; b->bA = 0; } }
      if (rate > 0) {
        std::fill(xg, xg + n, 0.0); double p = rate / sr; if (b->gNext > 1e29) b->gNext = -std::log(1 - rnd()) / p;
        while (b->gNext < n) {
          int i = (int)b->gNext; double r1 = rnd(), r2 = rnd(); double v = amp * (0.25 - std::log(1 - r1)) * (r2 < 0.5 ? -1 : 1);
          xg[i] += v; if (i + 1 < n) xg[i + 1] -= 0.6 * v; b->gNext += 1 - std::log(1 - rnd()) / p; grains = true;
        }
        b->gNext -= n;
      } else b->gNext = 1e30;
      if (drive && b->acc) { double ac = b->acc; for (int i = 0; i < n; i++) o[i] = ac * xd[i]; } else std::fill(o, o + n, 0.0);
      double peak = 0; const double *a1 = b->a1.data(), *a2 = b->a2.data(), *gi = b->gi.data(), *ggi = b->ggi.data(); double *Y1 = b->y1.data(), *Y2 = b->y2.data();
      for (int k = 0; k < nm; k++) {
        double y1 = Y1[k], y2 = Y2[k]; const double c1 = a1[k], c2 = a2[k], g = gi[k], gg = ggi[k];
        if (drive && grains && gg != 0) for (int i = 0; i < n; i++) { double y = c1 * y1 - c2 * y2 + g * xd[i] + gg * xg[i]; y2 = y1; y1 = y; o[i] += y; }
        else if (drive) for (int i = 0; i < n; i++) { double y = c1 * y1 - c2 * y2 + g * xd[i]; y2 = y1; y1 = y; o[i] += y; }
        else if (grains && gg != 0) for (int i = 0; i < n; i++) { double y = c1 * y1 - c2 * y2 + gg * xg[i]; y2 = y1; y1 = y; o[i] += y; }
        else {
          if (std::fabs(y1) + std::fabs(y2) < 1e-7) { Y1[k] = 0; Y2[k] = 0; continue; }
          for (int i = 0; i < n; i++) { double y = c1 * y1 - c2 * y2; y2 = y1; y1 = y; o[i] += y; }
        }
        Y1[k] = y1; Y2[k] = y2; double e = std::fabs(y1) + std::fabs(y2); if (e > peak) peak = e;
      }
      if (!drive && rate == 0 && peak < 2e-6 && b->bR == 0) { if (++b->quiet > 3) { b->live = false; b->quiet = 0; std::fill(b->y1.begin(), b->y1.end(), 0.0); std::fill(b->y2.begin(), b->y2.end(), 0.0); } }
      else b->quiet = 0;
      double tot = 0;
      for (int j = 0; j < NBUS; j++) {
        double g0 = b->w[j], g1 = b->wT[j]; if (g0 == 0 && g1 == 0) continue;
        double dg = (g1 - g0) / n, g = g0; float* bj = bus[j];
        for (int i = 0; i < n; i++) { g += dg; bj[i] += (float)(o[i] * g); }
        b->w[j] = (float)g1; tot += g1;
      }
      double sg = b->send * tot; if (sg > 0) for (int i = 0; i < n; i++) rev[i] += (float)(o[i] * sg);
      ++it;
    }

    // ── cloth ──
    for (auto it = cloths.begin(); it != cloths.end();) {
      ECloth& c = it->second;
      if (stale) { c.sw = 0; c.ru = 0; c.cr = 0; }
      c.cSw += kb * (c.sw - c.cSw); c.cRu += kb * (c.ru - c.cRu); c.cSwF += kb * (c.swF - c.cSwF); c.cRuF += kb * (c.ruF - c.cRuF);
      if (c.pat > c.cPat) c.cPat += 0.5 * (c.pat - c.cPat);
      c.pat = 0; c.cPat *= std::exp(-n / (0.03 * sr));
      if (c.cSw < 1e-6 && c.cRu < 1e-6 && c.cPat < 1e-6 && c.cr < 1) { if (!c.hit && c.sw == 0) it = cloths.erase(it); else ++it; continue; }
      double fs = 2 * std::sin(PI * std::min(c.cSwF, sr / 7) / sr), fr = 2 * std::sin(PI * std::min(c.cRuF, sr / 7) / sr), ke = 1 - std::exp(-TAU * 140 / sr), eg = 0.8 / (0.2887 * std::sqrt(ke / (2 - ke)));
      double nsr = std::sqrt(sr / 48000), aSw = (c.cSw + 0.5 * c.cPat) * nsr, aRu = (c.cRu + c.cPat) * nsr, pc = c.cr / sr * 0.5;
      double gf[3]; const double GF[3] = {2000, 3200, 4900}; for (int k = 0; k < 3; k++) gf[k] = 2 * std::sin(PI * std::min(GF[k], sr / 7) / sr);
      double klf = 1 - std::exp(-TAU * 2 / sr), kz = 1 - std::exp(-TAU * 6500 / sr);
      for (int hi = 0; hi < 2; hi++) {
        EHalf& H = c.h[hi]; auto& G = H.g; double sl = H.sl, sb = H.sb, rl = H.rl, rb = H.rb, e = H.e, lf = H.lf, z = H.z;
        std::fill(xg, xg + n, 0.0);                                                        // crumpling: single fibres letting go, at their exact instants
        if (pc > 0) {
          if (H.nx > 1e29) H.nx = -std::log(1 - rnd()) / pc;
          while (H.nx < n) { double r1 = rnd(), r2 = rnd(); xg[(int)H.nx] += c.crA * (0.2 - std::log(1 - r1)) * (r2 < 0.5 ? -1 : 1); H.nx += 1 - std::log(1 - rnd()) / pc; }
          H.nx -= n;
        } else H.nx = 1e30;
        for (int i = 0; i < n; i++) {
          double wn = rnd() * 2 - 1;
          sl += fs * sb; sb += fs * (wn - sl - 1.1 * sb);                                       // sliding: a broad band that rises with speed
          e += ke * (rnd() - e); lf += klf * (rnd() - lf); double md = 1 + eg * (e - 0.5); md = md < 0 ? 0 : md > 2.4 ? 2.4 : md;
          rl += fr * rb; rb += fr * ((rnd() * 2 - 1) * md - rl - 1.1 * rb);                     // rubbing: higher, and never steady
          double sw = 1 + 80 * (lf - 0.5); if (sw < 0.3) sw = 0.3; double v = sb * aSw * sw + rb * aRu * 0.8;
          if (xg[i] != 0) { int k = (int)(rnd() * 3); G[k][1] += xg[i] * gf[k]; }
          for (int k = 0; k < 3; k++) { double f = gf[k]; G[k][0] += f * G[k][1]; G[k][1] += f * (-G[k][0] - 0.3 * G[k][1]); v += G[k][1]; }
          z += kz * (v - z); o[i] = z;                                                         // woven fibre is soft at the very top
        }
        H.z = std::fabs(z) < 1e-20 ? 0 : z; H.sl = sl; H.sb = sb; H.rl = rl; H.rb = rb; H.e = e; H.lf = lf;
        for (int k = 0; k < 3; k++) if (std::fabs(G[k][0]) + std::fabs(G[k][1]) < 1e-12) { G[k][0] = 0; G[k][1] = 0; }
        float *w = hi ? c.w1 : c.w0, *wT = hi ? c.t1 : c.t0; double tot = 0;
        for (int j = 0; j < NBUS; j++) {
          double g0 = w[j], g1 = wT[j]; if (g0 == 0 && g1 == 0) continue;
          double dg = (g1 - g0) / n, g = g0; float* bj = bus[j];
          for (int i = 0; i < n; i++) { g += dg; bj[i] += (float)(o[i] * g); }
          w[j] = (float)g1; tot += g1;
        }
        double sg = 0.2 * tot; for (int i = 0; i < n; i++) rev[i] += (float)(o[i] * sg);
      }
      ++it;
    }

    // ── ears ──
    std::fill(wl, wl + n, 0.0); std::fill(wr, wr + n, 0.0);
    for (int j = 0; j < NBUS; j++) {
      Ear& E = ear[j]; const float* bj = bus[j];
      if (E.side == 0) { for (int i = 0; i < n; i++) { wl[i] += bj[i]; wr[i] += bj[i]; } continue; }
      double *nearE = E.side < 0 ? wl : wr, *farE = E.side < 0 ? wr : wl; double z = E.z; int w = E.w;
      for (int i = 0; i < n; i++) { double v = bj[i]; nearE[i] += E.gn * v; E.buf[w] = (float)v; double d = E.buf[(w - E.dl) & 255]; w = (w + 1) & 255; z += E.ks * (d - z); farE[i] += E.gf * (0.4 * d + 0.6 * z); }
      E.z = std::fabs(z) < 1e-20 ? 0 : z; E.w = w;
    }

    // ── room ──
    for (int i = 0; i < n; i++) {
      pre[pw] = rev[i];
      double el = 0, er_ = 0; for (int k = 0; k < 6; k++) { double v = pre[(pw - er[k].d) & 8191] * er[k].g; if (er[k].side) er_ += v; else el += v; }
      double xin = pre[(pw - er[1].d) & 8191]; pw = (pw + 1) & 8191;
      double sum = 0, ol = 0, or_ = 0;
      for (int k = 0; k < 8; k++) { FD& l = fd[k]; double v = l.buf[l.p]; l.z += kd * (v - l.z); double f = l.z * l.g; l.f = f; sum += f; ol += v * l.sl; or_ += v * l.sr_; }
      sum *= 0.25;
      for (int k = 0; k < 8; k++) { FD& l = fd[k]; l.buf[l.p] = (float)(l.f - sum + xin * (k & 1 ? -0.5 : 0.5)); if (++l.p >= l.n) l.p = 0; }
      wl[i] += room * (1.5 * el + 0.62 * ol); wr[i] += room * (1.5 * er_ + 0.62 * or_);
    }
    for (int k = 0; k < 8; k++) if (std::fabs(fd[k].z) < 1e-20) fd[k].z = 0;

    // ── out: gentle levelling of the loudest moments, and a soft ceiling ──
    double ka = 1 - std::exp(-1 / (0.0015 * sr)), kr = 1 - std::exp(-1 / (0.18 * sr)), en = env;
    for (int i = 0; i < n; i++) {
      double l = wl[i] * vol, r = wr[i] * vol, pk = std::max(std::fabs(l), std::fabs(r));
      en += (pk > en ? ka : kr) * (pk - en);
      if (en > 0.18) { double g = (0.18 + (en - 0.18) * 0.25) / en; l *= g; r *= g; }
      double al = std::fabs(l), ar = std::fabs(r);
      if (al > 0.7) l = (l < 0 ? -1 : 1) * (0.7 + 0.28 * std::tanh((al - 0.7) / 0.28));
      if (ar > 0.7) r = (r < 0 ? -1 : 1) * (0.7 + 0.28 * std::tanh((ar - 0.7) / 0.28));
      L[i] = (float)l; R[i] = (float)r;
    }
    env = en < 1e-20 ? 0 : en;
    s = s0 + n;
  }
};

// ── between the threads: single-producer single-consumer rings of message pointers ──
struct Ring {
  static constexpr uint32_t N = 4096; std::atomic<uint32_t> head{0}, tail{0}; void* buf[N];
  bool push(void* p) { uint32_t h = head.load(std::memory_order_relaxed), t = tail.load(std::memory_order_acquire); if (h - t >= N) return false; buf[h % N] = p; head.store(h + 1, std::memory_order_release); return true; }
  void* pop() { uint32_t t = tail.load(std::memory_order_relaxed), h = head.load(std::memory_order_acquire); if (t == h) return nullptr; void* p = buf[t % N]; tail.store(t + 1, std::memory_order_release); return p; }
};
Ring toAudio, fromAudio;
Engine* eng = nullptr;
std::atomic<uint64_t> framesDone{0};
AudioComponentInstance unit = nullptr;
bool running = false, offline = false;

void drainTrash() {         // (main thread) free what the audio thread has finished with
  while (void* p = fromAudio.pop()) {
    Msg* m = (Msg*)p; if (m->body) delete m->body; delete m;
  }
}
void audioBlock(float* L, float* R, int frames) {
  while (void* p = toAudio.pop()) {
    Msg* m = (Msg*)p; eng->msg(*m);
    for (EBody* b : eng->trash) { Msg* t = new Msg(); t->c = Msg::Free; t->body = b; if (!fromAudio.push(t)) delete t; }   // (rare: bodies that died)
    eng->trash.clear();
    if (!fromAudio.push(m)) {}       // (if the ring is full the message leaks rather than being freed here)
  }
  for (int off = 0; off < frames; off += BLK) {
    int n = std::min(BLK, frames - off);
    eng->process(L + off, R + off, n, framesDone.load(std::memory_order_relaxed) / eng->sr);
    framesDone.fetch_add(n, std::memory_order_relaxed);
  }
  for (EBody* b : eng->trash) { Msg* t = new Msg(); t->c = Msg::Free; t->body = b; if (!fromAudio.push(t)) delete t; }
  eng->trash.clear();
}
OSStatus renderCb(void*, AudioUnitRenderActionFlags*, const AudioTimeStamp*, UInt32, UInt32 frames, AudioBufferList* io) {
  float* L = (float*)io->mBuffers[0].mData; float* R = io->mNumberBuffers > 1 ? (float*)io->mBuffers[1].mData : L;
  audioBlock(L, R, (int)frames);
  return noErr;
}
bool openDevice() {
  AudioComponentDescription desc = {kAudioUnitType_Output, kAudioUnitSubType_DefaultOutput, kAudioUnitManufacturer_Apple, 0, 0};
  AudioComponent comp = AudioComponentFindNext(nullptr, &desc);
  if (!comp || AudioComponentInstanceNew(comp, &unit) != noErr) return false;
  AudioStreamBasicDescription hw = {}; UInt32 sz = sizeof(hw);
  AudioUnitGetProperty(unit, kAudioUnitProperty_StreamFormat, kAudioUnitScope_Output, 0, &hw, &sz);
  double sr = hw.mSampleRate > 8000 ? hw.mSampleRate : 48000;
  AudioStreamBasicDescription f = {};
  f.mSampleRate = sr; f.mFormatID = kAudioFormatLinearPCM; f.mFormatFlags = kAudioFormatFlagIsFloat | kAudioFormatFlagIsPacked | kAudioFormatFlagIsNonInterleaved;
  f.mBytesPerPacket = 4; f.mFramesPerPacket = 1; f.mBytesPerFrame = 4; f.mChannelsPerFrame = 2; f.mBitsPerChannel = 32;
  if (AudioUnitSetProperty(unit, kAudioUnitProperty_StreamFormat, kAudioUnitScope_Input, 0, &f, sizeof(f)) != noErr) return false;
  AURenderCallbackStruct cb = {renderCb, nullptr};
  AudioUnitSetProperty(unit, kAudioUnitProperty_SetRenderCallback, kAudioUnitScope_Input, 0, &cb, sizeof(cb));
  eng = new Engine(sr);
  if (AudioUnitInitialize(unit) != noErr) return false;
  return true;
}
}  // namespace

// ───────────────────────────── what is hitting what (main thread) ─────────────────────────────
// The solver is tapped where it resolves contacts (rigid ↔ rigid, rigid ↔ table, cloth ↔ everything). From those taps
// come, sixty times a second: collisions (who, where on each body, closing speed, effective mass), the load and the
// rolling / slipping speed of every lasting contact, and how much each cloth is sliding, rubbing and creasing.
// Each prop is given an acoustic model once, when it first appears: its modes worked out from its material and size,
// and the stiffness and curvature that set how long a contact with it lasts.
bool SND_tap = false;
namespace {
const double LU = 0.16, MU = 0.18, SDT = 1.0 / 60;          // metres per scene unit, kilograms per mass unit (an apple: r ≈ 4 cm, 180 g)
const double VMIN = 0.35, VSOFT = 1.2, VCLOTH = 0.9, KJ = 0.45, KR = 0.00075, KS = 0.0008, KSW = 0.017, KRU = 0.055, KCR = 9, CLOTH_M = 0.15, REF = 6.8;
int gen = 0, statGen = -1, sidN = 15, gsub = 0, subI = 0; double aT = 0, simNow = 0; bool thump = false;
Mulberry srnd(12345);
}
struct Contact { double E, R, ro, sk; };
struct SndBody {
  int id = 0; std::vector<double> modes; int gen = -1;
  Contact c{}; bool hasC2 = false; Contact c2{};
  double nin = 1, rest = 0, acc = 0, rl = 0, rg = 0, sl = 0, sg = 0, rub = 1, bounce = 0, mf = 0, wob = 0; int geo = 0;
  bool hasGrain = false; double gHit[3] = {}, gSlide = 0, gLoad = 0;
  bool mov = true; double sp = 0, m[5] = {}, pv[3] = {}, damp = 1, N = 0, mv = 0, az = 0, lv = 1, sd = 0.25; int tt = 0, tc = 0, nb = 0, hit = 0;
};
struct SndCloth { int id; std::vector<float> d; bool d0 = false; std::vector<float> ax; };
namespace {
struct SPair {
  int64_t key; Body *a, *b; int sub = -9; double v = 0, pv = 0, env = 0, tHit = -9, tSoft = -9; int hs = -9;
  double n = 0, s = 0, x = 0, y = 0, z = 0, nx = 0, ny = 0, nz = 0; int cloth = 0; Cloth* cl = nullptr;
};
struct SHit { SPair* p; int s; double v, j, x, y, z, nx, ny, nz; bool cloth; };
struct Frame { std::vector<double> bod, imp, con, cl, pat; };
struct Later { double t; std::function<void(Frame&, double)> f; };
std::map<int64_t, SPair> pairs;
std::vector<SHit> hits;
std::vector<Later> later;

void post(Msg* m) {
  if (offline || running) { if (!toAudio.push(m)) { if (m->body) delete m->body; delete m; } }
  else { if (m->body) delete m->body; delete m; }
}
void postBody(int id, const std::vector<double>& modes, double acc, double nin) {
  if (!eng) return;
  Msg* m = new Msg(); m->c = Msg::Body; m->body = eng->makeBody(id, modes, acc, nin); post(m);
}
void postFree(int id, bool fast) { Msg* m = new Msg(); m->c = Msg::Free; m->id = id; m->fast = fast; post(m); }
double clamp(double x, double a, double b) { return x < a ? a : x > b ? b : x; }

// ── acoustic models ──
// A mode is [frequency Hz, decay rate 1/s, gain, crackle gain, shape kind, a, b, c] (see setPos in the instrument).
double Gn(double n) { return n * (n * n - 1) / std::sqrt(n * n + 1); }       // Rayleigh: bending modes of a ring go as n(n²-1)/√(n²+1)
void lump(std::vector<double>& M, double f, double Q, double g, double gg = 0, int kind = 0) { M.insert(M.end(), {f, PI * f / Q, g, gg, (double)kind, 0, 0, 0}); }
struct More { int n, m; double ratio, gk; };
struct Vess {                        // thin shells of revolution - glasses, bowls, jars, plates
  double lv = 0, mf = 0.2; bool disc = false; double f2, p; int nMax; double eta, etaF = 9000, split = 0, g; std::vector<More> more;
  double knock[3] = {}; bool hasKnock = false; double air[3] = {}; bool hasAir = false; bool straw = false;
  Contact c; bool hasC2 = false; Contact c2{}; double rest, acc, rl = 4e-4, rg = 1, sl = 1.2e-4, sg = 1, rub = 0.6, bounce = 0.25;
  bool grain = false; double gHit[3] = {}, gSlide = 0;
};
// The series starts at the n = 2 mode (the rim going oval), stretched by exponent p (a real goblet runs 1 : 2.3 : 4.2 : 6.6,
// a little under a bare ring). Decay follows the material's loss factor η: rate = π f η. Nothing hand-made is perfectly
// round, so in the glassier things each mode is a pair a fraction of a percent apart - which is why they shimmer.
void shell(std::vector<double>& M, const Vess& o) {
  int kind = o.disc ? 2 : 1; double f2 = o.f2 * (0.96 + 0.08 * srnd()), eF = o.etaF;
  for (int n = 2; n <= o.nMax; n++) {
    double f = f2 * std::pow(Gn(n) / Gn(2), o.p) * (1 + 0.016 * (srnd() - 0.5)); if (f > 16000) break;
    double g = o.g * std::pow(f / f2, -0.3), d = PI * f * o.eta * (1 + f / eF), ph = srnd() * PI;
    if (o.split) {
      double sp = o.split * (0.4 + 1.2 * srnd()), d1 = d * (0.85 + 0.3 * srnd()), d2 = d * (0.85 + 0.3 * srnd());
      M.insert(M.end(), {f * (1 - sp / 2), d1, g, 0, (double)kind, (double)n, 0, ph, f * (1 + sp / 2), d2, g, 0, (double)kind, (double)n, 10, ph});
    } else { double d1 = d * (0.85 + 0.3 * srnd()); M.insert(M.end(), {f, d1, g, 0, (double)kind, (double)n, 20, ph}); }
  }
  for (const More& mo : o.more) {
    double f = f2 * mo.ratio * (1 + 0.02 * (srnd() - 0.5)), d = PI * f * o.eta * (1 + f / eF) * (1 + 0.3 * srnd()), ph = srnd() * PI;
    M.insert(M.end(), {f, d, o.g * mo.gk, 0, (double)kind, (double)mo.n, 20.0 + mo.m, ph});
  }
  if (o.hasKnock) { double f = o.knock[0] * (0.9 + 0.2 * srnd()); M.insert(M.end(), {f, PI * o.knock[0] / o.knock[1], o.knock[2], 0, 5, 0, 0, 0}); }   // the foot meeting whatever it stands on
  if (o.hasAir) lump(M, o.air[0], o.air[1], o.air[2]);                                                                                              // the air inside (Helmholtz)
}
const std::map<std::string, Vess>& VESSEL() {
  static std::map<std::string, Vess> V;
  if (!V.empty()) return V;
  auto mk = [](double lv, double f2, double p, int nMax, double eta, double g, std::vector<More> more, std::array<double, 3> knock, Contact c, double rest, double acc) {
    Vess v; v.lv = lv; v.f2 = f2; v.p = p; v.nMax = nMax; v.eta = eta; v.g = g; v.more = more; v.hasKnock = true;
    for (int k = 0; k < 3; k++) v.knock[k] = knock[k]; v.c = c; v.rest = rest; v.acc = acc; return v; };
  Vess v;
  v = mk(3.5, 1150, 0.87, 6, 0.0011, 0.5, {{2, 1, 2.63, 0.4}, {3, 1, 4.1, 0.3}}, {650, 3, 0.25}, {6.5e10, 0.006, 0.03, 0}, 0.35, 5);
  v.mf = 0.12; v.split = 0.004; v.rl = 3e-4; v.sl = 1e-4; v.sg = 0.8; v.rub = 0.4; v.bounce = 0.3; V["glass"] = v;
  v = mk(1.6, 620, 0.9, 6, 0.006, 0.55, {{0, 1, 1.52, 0.5}, {2, 1, 3.3, 0.3}}, {330, 3, 0.4}, {4e10, 0.008, 0.06, 0}, 0.9, 5); v.mf = 0.12; v.split = 0.009; V["compotier"] = v;
  v = mk(2.0, 780, 0.9, 6, 0.006, 0.55, {{2, 1, 2.9, 0.3}}, {420, 3, 0.4}, {4e10, 0.01, 0.06, 0}, 1.2, 5); v.mf = 0.15; v.split = 0.008; V["bowl"] = v;
  v = mk(3.8, 400, 0.85, 6, 0.007, 0.5, {{0, 1, 1.73, 0.6}, {1, 1, 3.91, 0.4}, {2, 1, 6.71, 0.3}}, {520, 3, 0.4}, {4e10, 0.005, 0.06, 0}, 4, 6); v.mf = 0.15; v.disc = true; v.split = 0.008; V["plate"] = v;
  v = mk(0.47, 470, 0.9, 5, 0.012, 0.6, {{2, 1, 2.4, 0.5}, {3, 1, 4.3, 0.3}}, {240, 3, 0.6}, {2.5e10, 0.02, 0.08, 0}, 0.8, 4); v.hasAir = true; v.air[0] = 330; v.air[1] = 8; v.air[2] = 0.25; V["greenJar"] = v;
  v = mk(0.72, 560, 0.9, 5, 0.008, 0.6, {{2, 1, 2.5, 0.5}, {3, 1, 4.5, 0.3}}, {260, 3, 0.6}, {4e10, 0.02, 0.1, 0}, 0.8, 4); v.split = 0.006; V["gingerJar"] = v;
  v = mk(0.6, 850, 0.9, 5, 0.007, 0.55, {{2, 1, 2.2, 0.5}}, {290, 3, 0.6}, {4.5e10, 0.02, 0.15, 0}, 0.8, 4); v.hasAir = true; v.air[0] = 185; v.air[1] = 10; v.air[2] = 0.3; v.rub = 0.9; V["jug"] = v;
  v = mk(0.72, 205, 1, 8, 0.02, 0.5, {{2, 1, 3.1, 0.4}, {3, 1, 6.2, 0.3}}, {230, 3, 0.5}, {3e10, 0.012, 0.05, 0}, 0.7, 4); v.mf = 0.15; v.etaF = 4000; v.rub = 0.5; V["kettle"] = v;
  v = mk(1.15, 1750, 0.9, 4, 0.003, 0.5, {{2, 1, 1.29, 0.7}, {2, 2, 1.76, 0.5}, {3, 1, 3.03, 0.4}}, {380, 3, 0.5}, {6.5e10, 0.012, 0.03, 0}, 0.8, 5);
  v.mf = 0.3; v.split = 0.005; v.hasAir = true; v.air[0] = 108; v.air[1] = 12; v.air[2] = 0.2; v.rl = 3e-4; v.sl = 1e-4; v.sg = 0.8; v.rub = 0.4; V["bottle"] = v;
  v = mk(1.4, 900, 0.9, 4, 0.022, 0.45, {{2, 1, 2.4, 0.4}}, {260, 2.5, 0.6}, {5e7, 0.04, 0.6, 0.8}, 0.6, 2);
  v.mf = 1; v.hasAir = true; v.air[0] = 125; v.air[1] = 9; v.air[2] = 0.2; v.straw = true; v.hasC2 = true; v.c2 = {6.5e10, 0.01, 0.03, 0};
  v.rl = 2e-3; v.sl = 5e-4; v.sg = 1.2; v.rub = 1.8; v.grain = true; v.gHit[0] = 500; v.gHit[1] = 0.016; v.gHit[2] = 0.04; v.gSlide = 400; V["flask"] = v;
  return V;
}
// Fruit: the acoustic firmness test used on apples and melons runs the other way here - stiffness index S = f² m^(2/3)
// is fixed per kind, so the pitch of the thud follows from the weight. The flesh is lossy (low Q).
struct FruitS { double S, Q, E, R, ro, g, bounce, rub, wob; bool skin; };
const std::map<std::string, FruitS>& FRUIT() {
  static const std::map<std::string, FruitS> F = {
    {"apple", {2.4e7, 9, 1.0e7, 0.036, 0.05, 22, 0.3, 0.5, 0, false}}, {"pear", {1.5e7, 6, 6e6, 0.03, 0.05, 14, 0.25, 0.5, 0, false}},
    {"orange", {6.5e6, 3.2, 2.5e6, 0.036, 0.1, 13, 0.3, 0.8, 0.3, false}}, {"lemon", {1.1e7, 4, 4e6, 0.022, 0.1, 22, 0.3, 0.8, 0, false}},
    {"peach", {5e6, 2.6, 2e6, 0.034, 0.12, 16, 0.2, 0.9, 0.3, false}}, {"melon", {5.5e6, 11, 1.5e7, 0.07, 0.08, 1.9, 0.25, 0.8, 0.25, false}},
    {"onion", {1.7e7, 5, 8e6, 0.03, 0.45, 19, 0.25, 1.6, 0, true}},
  };
  return F;
}
std::shared_ptr<SndBody> acoustics(Body* b) {
  auto o = std::make_shared<SndBody>(); std::vector<double> M; double lv = 0;
  std::string type = b->type;
  if (type == "redApple" || type == "yelApple" || type == "grnApple") type = "apple"; else if (type == "grnPear") type = "pear";
  auto fi = FRUIT().find(type); auto vi = VESSEL().find(type);
  if (fi != FRUIT().end()) {
    const FruitS& F = fi->second; double f1 = std::sqrt(F.S * (0.85 + 0.3 * srnd()) / std::pow(b->def->mass * MU * 1000, 2.0 / 3));
    lump(M, f1, F.Q, F.g); lump(M, f1 * 1.52, F.Q * 0.8, 0.5 * F.g); lump(M, f1 * 2.07, F.Q * 0.6, 0.25 * F.g);
    o->c = {F.E, F.R, F.ro, 0.65}; o->nin = 0.08; o->rest = 0; o->acc = 1; o->rl = 1e-3; o->rg = 0.6; o->sl = 4e-4; o->sg = 0.3; o->rub = F.rub; o->bounce = F.bounce; o->wob = F.wob; o->geo = 0;
    if (F.skin) {
      lump(M, 3400, 2.2, 0.02, 0.5); lump(M, 5600, 2.5, 0.01, 0.5); lump(M, 7900, 2.5, 0, 0.35);
      o->hasGrain = true; o->gHit[0] = 700; o->gHit[1] = 0.012; o->gHit[2] = 0.03; o->gSlide = 500;
    }
  } else if (vi != VESSEL().end()) {
    const Vess& V = vi->second; shell(M, V);
    o->geo = 1; o->c = V.c; o->hasC2 = V.hasC2; o->c2 = V.c2; o->rest = V.rest; o->acc = V.acc; o->rl = V.rl; o->rg = V.rg; o->sl = V.sl; o->sg = V.sg;
    o->rub = V.rub; o->bounce = V.bounce; o->mf = V.mf; lv = V.lv;
    if (V.grain) { o->hasGrain = true; for (int k = 0; k < 3; k++) o->gHit[k] = V.gHit[k]; o->gSlide = V.gSlide; }
    if (V.straw) { lump(M, 1300, 2.5, 0, 0.5); lump(M, 2600, 3, 0, 0.5); lump(M, 4300, 3, 0, 0.4); }
  } else if (type == "egg") {                     // a thin stiff shell full of liquid: high, and dead within milliseconds
    double f = 3300 * (0.9 + 0.2 * srnd());
    lump(M, f, 16, 5); lump(M, f * 1.63, 13, 3.5); lump(M, f * 2.4, 10, 2); lump(M, 900, 3, 3);
    o->c = {4e9, 0.02, 0.06, 0}; o->mf = 0.5; o->rest = 0; o->acc = 3; o->rl = 4e-4; o->rg = 0.5; o->sl = 3e-4; o->sg = 0.5; o->rub = 0.5; o->bounce = 0; o->geo = 0;
  } else if (type == "bread") {                   // soft crumb (no ring at all) under a brittle crust
    lump(M, 170, 1.4, 4.5); lump(M, 420, 1.8, 2.2); lump(M, 1900, 2.2, 0.6, 0.6); lump(M, 3200, 2.5, 0.35, 0.6); lump(M, 5100, 2.5, 0.18, 0.4);
    o->c = {3e6, 0.03, 0.5, 0.6}; o->rest = 0; o->acc = 0.5; o->rl = 1.5e-3; o->rg = 0.5; o->sl = 5e-4; o->sg = 0.8; o->rub = 1.5; o->bounce = 0.15; o->geo = 0;
    o->hasGrain = true; o->gHit[0] = 500; o->gHit[1] = 0.01; o->gHit[2] = 0.03; o->gSlide = 400;
  } else if (type == "knife") {                   // a free steel bar: 1 : 2.76 : 5.40 : 8.93 …, the low ones deadened by the handle
    double f1 = 300 * (0.96 + 0.08 * srnd()); const double RR[8] = {1, 2.757, 5.404, 8.933, 13.34, 18.64, 24.81, 31.87};
    for (int k = 0; k < 8; k++) { double f = f1 * RR[k] * (1 + 0.01 * (srnd() - 0.5)); M.insert(M.end(), {f, PI * f * (0.004 + 0.012 / (k + 1)), 2.2, 0, 3, (double)(k + 1), 0, 0}); }
    o->c = {1.5e11, 0.004, 0.04, 0}; o->hasC2 = true; o->c2 = {4e9, 0.012, 0.1, 0}; o->mf = 0.3; o->rest = 4; o->acc = 4; o->rl = 5e-4; o->rg = 0.8; o->sl = 8e-5; o->sg = 1.2; o->rub = 0.5; o->bounce = 0.35; o->geo = 2;
  } else if (type == "block") {                   // (not in the web demo) a block of wood: a few lossy modes, a dull knock
    double f1 = 420 * (0.94 + 0.12 * srnd());
    lump(M, f1, 14, 2.4); lump(M, f1 * 2.45, 12, 1.3); lump(M, f1 * 4.3, 10, 0.7); lump(M, f1 * 7.1, 8, 0.35);
    o->c = {1e10, 0.03, 0.25, 0.85}; o->rest = 0.6; o->acc = 2; o->rl = 1e-3; o->rg = 0.8; o->sl = 4e-4; o->sg = 1; o->rub = 1.2; o->bounce = 0.25; o->geo = 0;
  } else if (type == "biscuit") {                 // (not in the web demo) dry and crisp: no ring, a little crackle
    lump(M, 1500, 2, 0.8, 0.5); lump(M, 2600, 2.5, 0.5, 0.5); lump(M, 4200, 2.5, 0.3, 0.4);
    o->c = {5e6, 0.015, 0.5, 0.6}; o->rest = 0; o->acc = 0.5; o->rl = 1.5e-3; o->rg = 0.5; o->sl = 5e-4; o->sg = 0.8; o->rub = 1.5; o->bounce = 0.15; o->geo = 0;
    o->hasGrain = true; o->gHit[0] = 600; o->gHit[1] = 0.008; o->gHit[2] = 0.02; o->gSlide = 400;
  } else {                                        // basket: woven cane - all creak and crunch, nothing sustained
    const double FF[9] = {230, 390, 640, 1000, 1550, 2300, 3300, 4700, 6500};
    for (int k = 0; k < 9; k++) lump(M, FF[k] * (0.93 + 0.14 * srnd()), 3 + 0.4 * (k % 4), 0.95 * std::pow(FF[k] / 230, -0.4), 0.5 * std::pow(FF[k] / 1000, 0.8));
    o->c = {2.5e7, 0.03, 0.8, 0.8}; o->nin = 0.4; o->rest = 0.5; o->acc = 0.5; o->rl = 2e-3; o->rg = 0.8; o->sl = 5e-4; o->sg = 1.3; o->rub = 2.2; o->bounce = 0.3; o->geo = 1;
    o->hasGrain = true; o->gHit[0] = 900; o->gHit[1] = 0.016; o->gHit[2] = 0.05; o->gSlide = 350; o->gLoad = 900;
  }
  b->rub = o->rub;
  if (lv) for (size_t k = 2; k < M.size(); k += 8) M[k] *= lv;
  if (!b->sid) b->sid = ++sidN;
  o->id = b->sid; o->modes = M;
  return o;
}
// The table top: a board held round its edges - f(m,n) ∝ (m/a)² + (n/b)² - so where on it something lands matters.
// The same board is set up at seven places along its length so that a knock is heard from where it happened.
void statics() {
  std::vector<double> T; double a = 12 * LU, c = (TABLE_Z - WALL_Z) * LU;
  for (int n = 1; n <= 5; n++) for (int m = 1; m <= std::max(1, 9 - 2 * n); m++) {
    double f = 30 * (m * m / (a * a) + n * n / (c * c)); T.insert(T.end(), {f, PI * f * 0.09 * (1 + f / 2500), 0.45 * std::pow(f / 116, -0.35), 0, 4, (double)m, (double)n, 0});
  }
  lump(T, 68, 5, 0.05); lump(T, 92, 6, 0.06);                                                       // the whole table giving on its legs
  for (int k = 1; k <= 7; k++) postBody(k, T, 1.5, 0.4);
  std::vector<double> W; const double WM[5][3] = {{110, 3, 0.8}, {190, 4, 0.7}, {310, 4, 0.5}, {520, 3, 0.3}, {900, 2.5, 0.15}};
  for (auto& m : WM) lump(W, m[0], m[1], m[2]);
  postBody(8, W, 1, 1);                                                                             // the plastered wall
  std::vector<double> Fl; const double FM[7][3] = {{80, 5, 0.9}, {130, 6, 0.8}, {205, 5, 0.7}, {330, 5, 0.5}, {540, 4, 0.35}, {860, 3.5, 0.2}, {1400, 3, 0.1}};
  for (auto& m : FM) lump(Fl, m[0], m[1], m[2]);
  postBody(9, Fl, 1, 1);                                                                            // the floor, for whatever rolls off
}
const Contact C_TABLE_S = {2.5e9, 0, 0.22, 0.8}, C_WALL = {3e9, 0, 0.4, 0.75}, C_FLOOR = {1.5e9, 0, 0.3, 0.8};

// Where on a body a world point lies, in the terms its mode shapes use.
void where(const Body* b, double x, double y, double z, double* w) {
  const double* R = b->R; double dx = x - b->pos[0], dy = y - b->pos[1], dz = z - b->pos[2];
  double lx = R[0] * dx + R[3] * dy + R[6] * dz, ly = R[1] * dx + R[4] * dy + R[7] * dz, lz = R[2] * dx + R[5] * dy + R[8] * dz; int g = b->snd->geo;
  if (g == 1 && b->lathe) { const Lathe* L = b->lathe; w[0] = clamp((ly - L->ymin) / (L->ymax - L->ymin), 0, 1); w[1] = clamp(hyp2(lx, lz) / L->rmax, 0, 1); w[2] = std::atan2(lz, lx); }
  else if (g == 2) { w[0] = clamp((lx + 0.62) / 1.24, 0, 1); w[1] = 0; w[2] = 0; }
  else { w[0] = ly / b->boundR; w[1] = 0.5; w[2] = std::atan2(lz, lx); }
}
const Contact& propsAt(const SndBody* sd, double p0) { return sd->hasC2 && (sd->geo == 2 ? p0 < 0.34 : p0 > 0.62) ? sd->c2 : sd->c; }   // knife handle / the flask's bare neck

// ── taps from the solver ──
SPair* pairOf(Body* A, Body* B) {
  if (!A->sid) A->sid = ++sidN; int64_t ka = A->sid, kb = 0;
  if (B) { if (!B->sid) B->sid = ++sidN; kb = B->sid; }
  int64_t key = ka < kb ? ka * 1048576 + kb : kb * 1048576 + ka;
  auto it = pairs.find(key);
  if (it == pairs.end()) { SPair p; p.key = key; p.a = A; p.b = B; it = pairs.emplace(key, p).first; }
  return &it->second;
}
bool going(const Body* b) { return b && b->snd && b->snd->mov; }
// A new collision is one that was not there a substep ago, or closes much faster than it did; while one rings on, only a
// harder one counts again (so a plate settling flat is one clack and a few lesser ones, not a buzz). A heavy thing
// standing on cloth can go on hopping by a fraction of a millimetre in the solver long after it looks still: faint
// touches between things that are not going anywhere are let through once, then not again until they stop.
void closing(SPair* p, double v, double j, double x, double y, double z, double nx, double ny, double nz, bool cloth) {
  if (p->sub != gsub) { p->pv = p->sub == gsub - 1 ? p->v : 0; p->v = 0; p->sub = gsub; }
  if (v > p->v) p->v = v;
  if (v > VMIN && p->hs != gsub && v > 2.5 * p->pv + (p->pv > 0 ? 0.3 : 0)) {
    double t = simNow + subI * SDT / PHY.sub;
    if (v < VSOFT && !going(p->a) && !going(p->b)) { double dt = t - p->tSoft; p->tSoft = t; if (dt < 0.8) return; }
    if (v > p->env * std::exp(-(t - p->tHit) / 0.035)) { p->env = v; p->tHit = t; p->hs = gsub; hits.push_back({p, subI, v, j, x, y, z, nx, ny, nz, cloth}); }
  }
}
// The solver's contact velocities chatter from substep to substep even when things are at rest (invisibly - but it
// would be heard), so a collision must also show in the bodies' velocities averaged over the last few milliseconds.
double drift(const Body* b, double x, double y, double z, double nx, double ny, double nz) {
  if (!b->hasSv) return 0; const double* s = b->sv; double rx = x - b->pos[0], ry = y - b->pos[1], rz = z - b->pos[2];
  return (s[0] + s[4] * rz - s[5] * ry) * nx + (s[1] + s[5] * rx - s[3] * rz) * ny + (s[2] + s[3] * ry - s[4] * rx) * nz;
}

// ── a collision becomes two force pulses ──
// Hertz: two elastic bodies meeting at speed v stay in contact for  T = 2.87 (m² / (R E*² v))^(1/5)  with m the effective
// mass, R the combined radius of curvature at the contact and E* the combined stiffness. The softer and heavier, the
// longer - and a longer pulse cannot excite high modes. This one line is most of why an apple on a table says "thup"
// and a knife on a plate says "tink".
void emit(std::vector<double>& imp, double t, int id, double amp, double tau, double ro, double sk, double p0, double p1, double p2, const SndBody* sd) {
  double br = 0, ba = 0, bT = 0;
  if (sd && sd->hasGrain) { br = sd->gHit[0] * std::min(1.6, std::sqrt(amp / 0.25)); ba = sd->gHit[1] * std::pow(amp, 0.6); bT = sd->gHit[2]; }
  imp.insert(imp.end(), {t, (double)id, amp, tau, ro, sk, p0, p1, p2, br, ba, bT});
}
void tableHit(std::vector<double>& imp, double t, double x, double z, double amp, double tau, double ro, double sk) {
  double u = clamp((x + 6) / 12, 0.04, 0.96), v = clamp((z - WALL_Z) / (TABLE_Z - WALL_Z), 0.06, 0.94), zf = clamp((x + 4.5) / 1.5, 0, 6); int i = std::min(5, (int)zf); double f = zf - i;
  if (f < 0.999) emit(imp, t, 1 + i, amp * (1 - f), tau, ro, sk, u, v, 0, nullptr);
  if (f > 0.001) emit(imp, t, 2 + i, amp * f, tau, ro, sk, u, v, 0, nullptr);
}
void strike(Frame& F, double t, const SHit& h) {
  SPair* p = h.p; Body *A = p->a, *B = p->b; SndBody* sa = A->snd.get(); SndBody* sb = B ? B->snd.get() : nullptr; if (!sa || (B && !sb)) return;
  double v = h.v * LU, m = std::max(0.002, h.j / h.v * MU), wa[3]; where(A, h.x, h.y, h.z, wa); const Contact& ca = propsAt(sa, wa[0]);
  Contact cb; double b0 = 0, b1 = 0, b2 = 0; bool wall = false;
  if (B) { double wb[3]; where(B, h.x, h.y, h.z, wb); b0 = wb[0]; b1 = wb[1]; b2 = wb[2]; cb = propsAt(sb, b0); }
  else { wall = std::fabs(h.nz) > 0.7 && h.z < WALL_Z + 0.2; cb = wall ? C_WALL : C_TABLE_S; }
  double Es = 1 / (1 / ca.E + 1 / cb.E), Rs = cb.R ? ca.R * cb.R / (ca.R + cb.R) : ca.R;
  double mc = m * std::min(sa->mf ? sa->mf : 1, sb ? (sb->mf ? sb->mf : 1) : 1);        // thin shells and blades meet things with only part of their mass at first
  double tau = 2.87 * std::pow(mc * mc / (Rs * Es * Es * v), 0.2), amp = KJ * std::pow(m * v, 0.75), ro = std::min(0.9, hyp2(ca.ro, cb.ro));
  double sk = std::min(ca.sk ? ca.sk : 0.9, cb.sk ? cb.sk : 0.9);                         // lossy contacts push back unevenly: quick to rise, slow to let go
  if (h.cloth || p->cloth) {                                                               // linen in between
    tau = hyp2(tau, 0.0019); amp *= 0.85; ro = std::max(ro, 0.45);
    if (p->cl && p->cl->snd) F.pat.insert(F.pat.end(), {(double)p->cl->snd->id, 0.02 * std::pow(amp, 0.6)});
  }
  tau = clamp(tau, 5e-5, 0.02); amp = std::min(amp, 1.2);
  emit(F.imp, t, sa->id, amp, tau, ro, sk, wa[0], wa[1], wa[2], sa); sa->hit = 2;
  if (B) { emit(F.imp, t, sb->id, amp, tau, ro, sk, b0, b1, b2, sb); sb->hit = 2; }
  else if (wall) emit(F.imp, t, 8, amp, tau, ro, sk, 0.5, 0.5, h.x, nullptr);
  else tableHit(F.imp, t, h.x, h.z, amp, tau, ro, sk);
}

// ── the listener sits where the camera is ──
double eye[3] = {0, 2, 6.6}, fw[3] = {0, -0.3, -1}, rt[3] = {1, 0, 0};
struct Place { double az = 0, lv = 1, sd = 0.25; };
Place place(double x, double y, double z) {
  double dx = x - eye[0], dy = y - eye[1], dz = z - eye[2], d = hyp3(dx, dy, dz); if (!d) d = 1; Place o;
  o.az = clamp(1.6 * std::atan2(dx * rt[0] + dy * rt[1] + dz * rt[2], dx * fw[0] + dy * fw[1] + dz * fw[2]), -0.96, 0.96);
  o.lv = clamp(REF / d, 0.45, 2); o.sd = 0.22 + 0.25 * clamp(d / REF - 1, 0, 1.5); return o;
}

// Whatever leaves the table is heard landing on the floor beneath it.
void fall(Body* b) {
  std::shared_ptr<SndBody> sd = b->snd; double x = b->pos[0], z = std::max(b->pos[2], TABLE_Z + 0.3), m = b->def->mass * MU, e = sd->bounce ? sd->bounce : 0.25;
  double av = std::fabs(b->vel[1]); double v = std::min(12.0, av ? av : 12) * LU, t = 0.03 + 0.05 * srnd(); int k = 0;
  while (v > 0.22 && k < 6) {
    double vk = v, xk = x + 0.5 * k * (srnd() - 0.5);
    later.push_back({simNow + t, [sd, xk, z, m, vk](Frame& F, double t0) {
      Place pl = place(xk, -6.5, z); double lv = 0.32 * pl.lv; const Contact& c = propsAt(sd.get(), srnd());
      F.bod.insert(F.bod.end(), {(double)sd->id, pl.az, lv, 1, 0, 0, 0.5, 9, pl.az, lv, 1, 0, 0, 0.5});
      double mc = m * (sd->mf ? sd->mf : 1), tau = clamp(2.87 * std::pow(mc * mc / (c.R * std::pow(1 / (1 / c.E + 1 / C_FLOOR.E), 2) * vk), 0.2), 5e-5, 0.02), amp = KJ * std::pow(m * vk, 0.75);
      double r1 = srnd(), r2 = 0.3 + 0.7 * srnd(), r3 = srnd() * 6.28; emit(F.imp, t0, sd->id, amp, tau, 0.3, 0.8, r1, r2, r3, sd.get());
      double q1 = srnd(), q2 = srnd(), q3 = srnd(); emit(F.imp, t0, 9, amp, tau, 0.3, 0.8, q1, q2, q3, nullptr);
    }});
    v *= e; t += 2 * v / (PHY.g * LU); k++;
  }
  int id = sd->id; later.push_back({simNow + t + 2.5, [id](Frame&, double) { postFree(id, false); }});
}
void ready() { gen++; pairs.clear(); SND_tap = true; SND_set(); }
}  // namespace

// from contactBatch: closing speed, impulse, Σ load, Σ load·slip, the hardest-hit sphere
SndRec SND_prep(Body* A, Body* B, double v, double j, double n, double s, const double* o) {
  SndRec r; r.A = A; r.B = B; r.v = v; r.j = j; r.n = n; r.s = s; r.nx = o[5]; r.ny = o[6]; r.nz = o[7];
  double rs = o[4]; r.x = A->pos[0] + o[0] - r.nx * rs; r.y = A->pos[1] + o[1] - r.ny * rs; r.z = A->pos[2] + o[2] - r.nz * rs;
  r.vs = v > VMIN ? (B ? drift(B, r.x, r.y, r.z, r.nx, r.ny, r.nz) : 0) - drift(A, r.x, r.y, r.z, r.nx, r.ny, r.nz) : 0;
  return r;
}
void SND_commit(const SndRec& r) {
  SPair* p = pairOf(r.A, r.B); double v = r.v, j = r.j;
  if (v > VMIN) {
    if (r.vs < v) { j *= std::max(0.0, r.vs) / v; v = r.vs; }
    if (p->cloth && v < VCLOTH) v = 0;
  }
  closing(p, v, j, r.x, r.y, r.z, r.nx, r.ny, r.nz, false);
  double n = r.n;
  if (n > 0) { double sg = r.A == p->a ? 1 : -1; p->n += n; p->s += r.s; p->x += n * r.x; p->y += n * r.y; p->z += n * r.z; p->nx += sg * n * r.nx; p->ny += sg * n * r.ny; p->nz += sg * n * r.nz; }
}
void SND_substep() {                  // bodies borne by cloth that lies on the table: the table is still what they land on, softened
  for (Body* b : PHY.bodies) {
    if (b->cN > 0) {
      SPair* p = pairOf(b, nullptr); p->cloth = 4; p->cl = b->cC;
      double v = std::min(b->cV, -drift(b, b->cX, 0, b->cZ, 0, 1, 0)); if (v < VCLOTH) v = 0;
      closing(p, v, b->w > 0 ? v / b->w : 0, b->cX, 0, b->cZ, 0, 1, 0, true);
      p->n += b->cN; p->x += b->cN * b->cX; p->z += b->cN * b->cZ; p->ny += b->cN;
    }
    b->cN = 0; b->cV = 0;
    double* s = b->sv; const double *u = b->vel, *w = b->omg; b->hasSv = true;
    if (b->w == 0) for (int k = 0; k < 6; k++) s[k] = 0;
    else { for (int k = 0; k < 3; k++) s[k] += 0.22 * (u[k] - s[k]); for (int k = 0; k < 3; k++) s[3 + k] += 0.22 * (w[k] - s[3 + k]); }
  }
  gsub++; subI++;
}
void SND_gone(Body* b) {
  for (auto it = pairs.begin(); it != pairs.end();) { if (it->second.a == b || it->second.b == b) it = pairs.erase(it); else ++it; }
  hits.erase(std::remove_if(hits.begin(), hits.end(), [b](const SHit& h) { return h.p->a == b || h.p->b == b; }), hits.end());
  SndBody* sd = b->snd.get(); if (!sd || sd->gen != gen) return;
  if (b->dead && b->pos[1] < -5 && SND_tap) fall(b); else postFree(sd->id, true);
}
void SND_clothGone(Cloth* c) { for (auto& kv : pairs) if (kv.second.cl == c) kv.second.cl = nullptr; }
void SND_thump() { thump = true; }

void SND_step() {
  drainTrash();
  if (!SND_tap) { hits.clear(); subI = 0; return; }
  simNow += SDT;
  double now = framesDone.load() / (eng ? eng->sr : 48000.0);
  if (!(aT > now + 0.012 && aT < now + 0.11)) aT = now + 0.04;
  double t0 = aT, hh = SDT / PHY.sub; Frame F; aT += SDT;
  Basis Bc = camBasis(); for (int k = 0; k < 3; k++) { eye[k] = Bc.e[k]; fw[k] = Bc.f[k]; rt[k] = Bc.r[k]; }
  if (statGen != gen) { statics(); statGen = gen; }
  for (Body* b : PHY.bodies) {
    if (!b->snd) b->snd = acoustics(b);
    SndBody* sd = b->snd.get();
    if (sd->gen != gen) { postBody(sd->id, sd->modes, sd->acc, sd->nin); sd->gen = gen; }
    sd->tt = 0; sd->tc = 0; sd->nb = 0; sd->N = 0; sd->mv = 0;
  }
  for (Cloth* c : PHY.cloths) if (!c->snd) { c->snd = std::make_shared<SndCloth>(); c->snd->id = ++sidN; }

  // collisions
  for (const SHit& h : hits) strike(F, t0 + h.s * hh, h);
  hits.clear(); subI = 0;
  if (thump) { thump = false; for (int k = 0; k < 7; k++) emit(F.imp, t0, 1 + k, 0.2 - 0.02 * std::abs(k - 3), 0.007, 0.15, 0.7, 0.12 + 0.127 * k, 0.45, 0, nullptr); }

  // lasting contacts: rolling and scraping
  for (auto it = pairs.begin(); it != pairs.end();) {
    SPair& p = it->second; int64_t key = it->first;
    if (p.cloth) p.cloth--;
    if (!(p.n > 0)) { if (gsub - p.sub > 720) it = pairs.erase(it); else ++it; continue; }
    ++it;
    Body *A = p.a, *B = p.b; SndBody* sa = A->snd.get(); SndBody* sb = B ? B->snd.get() : nullptr;
    if (!sa || (B && !sb)) { p.n = 0; p.s = 0; continue; }
    double wmax = 3 * std::min(A->def->mass, B ? B->def->mass : 1e9) * PHY.g * MU * LU;      // (things pressed or spawned into each other: the solver's shove is not a real load)
    double N = std::min(wmax, p.n / (hh * hh * PHY.sub) * MU * LU), vs = std::min(3.0, p.s / p.n / hh * LU), x = p.x / p.n, y = p.y / p.n, z = p.z / p.n;
    double nx = p.nx, ny = p.ny, nz = p.nz, nl = hyp3(nx, ny, nz); if (!nl) nl = 1; nx /= nl; ny /= nl; nz /= nl;
    double rx = A->vel[0], ry = A->vel[1], rz = A->vel[2]; if (B) { rx -= B->vel[0]; ry -= B->vel[1]; rz -= B->vel[2]; }
    double rn = rx * nx + ry * ny + rz * nz, vt = hyp3(rx - rn * nx, ry - rn * ny, rz - rn * nz) * LU;
    // only things that are really travelling roll or scrape; what trembles in place (the solver again) is silent
    double go = clamp((std::max(sa->sp, sb ? sb->sp : 0) - 0.2) / 0.3, 0, 1), vr = go * std::max(0.0, vt - vs - 0.012), vsl = go * std::max(0.0, vs - 0.012);
    p.n = 0; p.s = 0; p.x = 0; p.y = 0; p.z = 0; p.nx = 0; p.ny = 0; p.nz = 0;
    sa->N += N; if (sb) { sb->N += N; sa->nb++; sb->nb++; } else if (p.cloth) sa->tc = 1; else sa->tt = 1;
    double mv = vr + vsl; if (mv > sa->mv) sa->mv = mv; if (sb && mv > sb->mv) sb->mv = mv;
    if (vr <= 0 && vsl <= 0) continue;
    double rg = sb ? std::sqrt(sa->rg * sb->rg) : sa->rg, sg = sb ? std::sqrt(sa->sg * sb->sg) : sa->sg, rl = sb ? std::max(sa->rl, sb->rl) : sa->rl, sl = sb ? std::max(sa->sl, sb->sl) : sa->sl;
    double aR = KR * rg * std::sqrt(N) * std::pow(vr, 1.1), fR = clamp(vr / rl, 40, 5000), aS = KS * sg * std::pow(N, 0.6) * std::pow(vsl, 0.9), fS = clamp(vsl / sl, 150, 7000);
    if (p.cloth) { aR *= 0.12; fR *= 0.4; aS *= 0.06; fS *= 0.5; }                       // through linen: little of it reaches the wood
    if (aR + aS < 1e-5) continue;
    double wa[3]; where(A, x, y, z, wa); double om = hyp3(A->omg[0], A->omg[1], A->omg[2]) / 6.283; int fl = aR + aS > 0.004 ? 3 : 0;
    if (B) { double wb[3]; where(B, x, y, z, wb); F.con.insert(F.con.end(), {(double)key, (double)sa->id, (double)sb->id, 1, 0, aR, fR, aS, fS, om, sa->wob, (double)fl, wa[0], wa[1], wa[2], wb[0], wb[1], wb[2]}); }
    else if (std::fabs(nz) > 0.7 && z < WALL_Z + 0.2) F.con.insert(F.con.end(), {(double)key, (double)sa->id, 8, 1, 0, aR, fR, aS, fS, om, sa->wob, (double)(fl & 1), wa[0], wa[1], wa[2], 0, 0, 0});
    else {
      double zf = clamp((x + 4.5) / 1.5, 0, 6); int i = std::min(5, (int)zf); double f = zf - i;
      F.con.insert(F.con.end(), {(double)key, (double)sa->id, (double)(1 + i), 1 - f, (double)(2 + i), aR, fR, aS, fS, om, sa->wob, (double)fl, wa[0], wa[1], wa[2],
        clamp((x + 6) / 12, 0.04, 0.96), clamp((z - WALL_Z) / (TABLE_Z - WALL_Z), 0.06, 0.94), 0});
    }
  }

  // each body: where it is heard from, how deadened it is by what it touches, and whether its skin is crackling
  for (Body* b : PHY.bodies) {
    SndBody* sd = b->snd.get(); double* m = sd->m; Place pl = place(b->pos[0], b->pos[1], b->pos[2]); sd->az = pl.az; sd->lv = pl.lv; sd->sd = pl.sd;
    m[0] += 0.15 * (b->vel[0] - m[0]); m[1] += 0.15 * (b->vel[2] - m[1]); m[2] += 0.15 * (b->omg[0] - m[2]); m[3] += 0.15 * (b->omg[1] - m[3]); m[4] += 0.15 * (b->omg[2] - m[4]);
    sd->sp = b->hasHeld ? 1 : hyp2(m[0], m[1]) + 0.5 * b->boundR * hyp3(m[2], m[3], m[4]); sd->mov = sd->sp > 0.35; b->go = clamp((sd->sp - 0.2) / 0.3, 0, 1);   // really travelling or turning, not trembling in place
    if (b->w != 0 || sd->hit) sd->damp = 1 + sd->rest * (sd->tc ? 1.8 : sd->tt ? 1 : 0) + 1.2 * std::min(4, sd->nb) + (b->hasHeld ? 0.4 : 0) + 4 * std::min(1.0, sd->mv / 0.15);   // a rubbing contact deadens too
    if (sd->hit) sd->hit--;
    double gr = 0, ga = 0;
    if (sd->hasGrain) {                         // wicker creaks as it is swung about
      double* q = sd->pv; const double* u = b->vel;
      double jerk = b->hasHeld && sd->gLoad ? hyp3(u[0] - q[0], u[1] - q[1], u[2] - q[2]) : 0; q[0] = u[0]; q[1] = u[1]; q[2] = u[2];
      gr = sd->gSlide * std::min(1.0, sd->mv / 0.25) + std::min(700.0, sd->gLoad * jerk); if (gr < 8) gr = 0;
      ga = sd->gHit[1] * 0.15 * std::min(1.5, 0.3 + std::pow(sd->N, 0.4));
    }
    F.bod.insert(F.bod.end(), {(double)sd->id, sd->az, sd->lv, sd->damp, gr, ga, sd->sd});
  }
  for (int k = 1; k <= 7; k++) { Place pl = place(-6 + 1.5 * k, 0, 0); F.bod.insert(F.bod.end(), {(double)k, pl.az, pl.lv, 1, 0, 0, pl.sd}); }
  { Place pl = place(0, 1.5, WALL_Z); F.bod.insert(F.bod.end(), {8, pl.az, pl.lv, 1, 0, 0, pl.sd + 0.1}); }

  // cloth: how much of it slid over the table, rubbed on things or on itself, and how fast its creases changed
  for (Cloth* c : PHY.cloths) {
    SndCloth* sd = c->snd.get(); double a2 = c->L * c->L, k = a2 / SDT, bend = 0;
    if (!c->asleep) {
      int n0 = c->nSh, n1 = c->nB2; const float* x = c->x.data(); bool first = !sd->d0; double th = 0.002; sd->d0 = true;
      if ((int)sd->d.size() != n1 - n0) sd->d.assign(n1 - n0, 0);
      for (int q = n0; q < n1; q++) {
        int a = c->cA[q] * 3, b = c->cB[q] * 3; double ux = (double)x[a] - x[b], uy = (double)x[a + 1] - x[b + 1], uz = (double)x[a + 2] - x[b + 2], d = std::sqrt(ux * ux + uy * uy + uz * uz), e = std::fabs(d - sd->d[q - n0]);
        sd->d[q - n0] = (float)d; if (e > th && !first) bend += e - th;
      }
    }
    // …but no more than the cloth has really travelled in the last tenth of a second (area × speed), unless the thing rubbing
    // it is itself on the move: fabric trembling under a heavy jar (the solver once more) slips all the time without going
    // anywhere, and must not hiss
    double tr = 0;
    if (!c->asleep) {
      const float* x = c->x.data(); int n3 = c->n * 3; if ((int)sd->ax.size() != n3) sd->ax.assign(x, x + n3);
      float* ax = sd->ax.data();
      for (int a = 0; a < n3; a += 3) {
        double dx = (double)x[a] - ax[a], dy = (double)x[a + 1] - ax[a + 1], dz = (double)x[a + 2] - ax[a + 2], d2 = dx * dx + dy * dy + dz * dz;
        ax[a] += 0.15 * dx; ax[a + 1] += 0.15 * dy; ax[a + 2] += 0.15 * dz; if (d2 > 1.44e-4) tr += std::sqrt(d2) - 0.012;
      }
    }
    double cap = 1.5 * tr * a2 / 0.111; auto lim = [cap](double v) { return v < cap ? v : cap; };
    double sw = lim(c->sSw * k), rub = c->sRubG * k + lim((c->sRub - c->sRubG) * k), self = lim(c->sSelf * k), cr = bend / SDT * std::min(1.0, cap / 0.08), wsum = c->sSw + c->sRub + c->sSelf + 1e-9;
    double vm = c->sSwN ? c->sSw / (c->sSwN * hh) : 0, land = c->sLand * 0.8 * a2 * CLOTH_M * MU * LU * std::min(1.0, cap / 0.03);
    double cx = (c->sSwX + c->sRubX + c->sSelfX) / wsum; if (wsum < 1e-6) cx = 0.5 * (c->bb[0] + c->bb[3]);
    if (land > 2e-4) { double lx = c->sLand > 0 ? c->sLandX / c->sLand : cx; tableHit(F.imp, t0, lx, 0.2, KJ * std::pow(land, 0.75), 0.034, 0.6, 1); F.pat.insert(F.pat.end(), {(double)sd->id, 0.035 * std::pow(land, 0.5)}); }
    c->sSw = c->sSwX = c->sSwN = c->sRub = c->sRubG = c->sRubX = c->sSelf = c->sSelfX = c->sLand = c->sLandX = 0;
    double aSw = std::max(0.0, KSW * std::sqrt(sw) - 0.0007), aRu = std::max(0.0, KRU * std::sqrt(rub + 0.6 * self) + 0.0045 * std::sqrt(cr * c->L) - 0.0025), crR = std::min(3500.0, std::max(0.0, KCR * cr - 25));
    if (aSw + aRu < 1e-4 && crR < 4) continue;
    Place pl = place(cx, 0.1, 0.5 * (c->bb[2] + c->bb[5]));
    F.cl.insert(F.cl.end(), {(double)sd->id, pl.az, 0.22, pl.lv, aSw, clamp(900 + 1300 * std::pow(vm, 0.7), 900, 3800), aRu, 3300 + 800 * std::min(1.0, vm / 3), crR, 0.012 * (1 + std::min(2.0, cr / 150))});
  }

  // things scheduled for later (what fell off the table)
  for (int i = (int)later.size() - 1; i >= 0; i--)
    if (later[i].t <= simNow + SDT) { Later L = later[i]; later.erase(later.begin() + i); L.f(F, t0 + std::max(0.0, L.t - simNow)); }
  Msg* m = new Msg(); m->c = Msg::Frame; m->t = t0; m->bod = std::move(F.bod); m->imp = std::move(F.imp); m->con = std::move(F.con); m->cl = std::move(F.cl); m->pat = std::move(F.pat);
  post(m);
}

// ── starting and stopping ──
static void initTables() {
  static bool done = false; if (done) return; done = true;
  double s = 0; for (int i = 0; i <= PT; i++) { PULSE[i] = (float)std::pow(std::sin(PI * i / PT), 1.5); s += PULSE[i]; }
  s /= PT; for (int i = 0; i <= PT; i++) PULSE[i] = (float)(PULSE[i] / s);
  std::random_device rd; srnd = Mulberry(rd());
}
void SND_enable(bool on) {
  initTables();
  if (on) {
    if (!unit && !openDevice()) { SND_tap = false; return; }
    if (!running) { AudioOutputUnitStart(unit); running = true; }
    if (statGen < 0) ready(); else SND_tap = true;
  } else {
    SND_tap = false;
    if (running) { AudioOutputUnitStop(unit); running = false; }
  }
}
std::string SND_status() {
  char b[160]; snprintf(b, 160, "audio: %s, %.0f Hz, %.2f s rendered, %zu bodies in the instrument", running ? "running" : "stopped", eng ? eng->sr : 0.0,
                       eng ? framesDone.load() / eng->sr : 0.0, eng ? eng->bodies.size() : (size_t)0);
  return b;
}
void SND_set() { Msg* m = new Msg(); m->c = Msg::Set; m->vol = P.vol * P.vol * 2.4; m->room = P.room; post(m); }
void SND_offline(double sampleRate) { initTables(); offline = true; eng = new Engine(sampleRate); ready(); }
void SND_render(float* L, float* R, int n) { audioBlock(L, R, n); drainTrash(); }
