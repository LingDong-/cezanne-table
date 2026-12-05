// Shared state of the still life: physics, props, camera, parameters.
// A port of the web demo's simulation; the algorithms are kept exactly, only the containers changed.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include <array>

constexpr double PI = 3.141592653589793, TAU = 2 * PI;

// ── small math (JS semantics where it matters) ──
static inline double sq(double x) { return x * x; }
static inline double jsround(double x) { return std::floor(x + 0.5); }
static inline double clampd(double x, double a, double b) { return x < a ? a : x > b ? b : x; }
#ifdef JS_EXACT
// V8's Math.hypot (normalised Kahan sum), so a run can be compared bit for bit with the browser
static inline double hyp(std::initializer_list<double> v) {
  double mx = 0; for (double x : v) { x = std::fabs(x); if (x > mx) mx = x; }
  if (mx == 0) return 0;
  double sum = 0, comp = 0;
  for (double x : v) { double n = std::fabs(x) / mx, s = n * n - comp, p = sum + s; comp = (p - sum) - s; sum = p; }
  return std::sqrt(sum) * mx;
}
static inline double hyp2(double a, double b) { return hyp({a, b}); }
static inline double hyp3(double a, double b, double c) { return hyp({a, b, c}); }
static inline double hyp4(double a, double b, double c, double d) { return hyp({a, b, c, d}); }
#else
static inline double hyp2(double a, double b) { return std::sqrt(a * a + b * b); }
static inline double hyp3(double a, double b, double c) { return std::sqrt(a * a + b * b + c * c); }
static inline double hyp4(double a, double b, double c, double d) { return std::sqrt(a * a + b * b + c * c + d * d); }
#endif

struct Mulberry {                          // mulberry32, as in the demo
  uint32_t a;
  explicit Mulberry(uint32_t s = 0) : a(s) {}
  double operator()() {
    a = a + 0x6D2B79F5u; uint32_t t = (a ^ (a >> 15)) * (1u | a);
    t = (t + (t ^ (t >> 7)) * (61u | t)) ^ t;
    return (double)(t ^ (t >> 14)) / 4294967296.0;
  }
};
double noise2(double x, double y);
double sstep(double a, double b, double x);
void qmul(const double* a, const double* b, double* o);
void qaxis(double x, double y, double z, double a, double* o);
void qnorm(double* q);
std::array<double, 2> crom(const std::vector<std::array<double, 2>>& pts, double t);

// ── world constants ──
constexpr double TABLE_Z = 1.5, WALL_Z = -1.8;
constexpr double RCT = 0.012, RCB = 0.016, MU_CT = 0.6, MU_CB = 0.55, MU_CC = 0.5, RUB0 = 1.2e-4;
constexpr int BT = 160;                    // contacts gathered per body pair and substep
constexpr int MAX_BODIES = 600, MAX_CLOTHS = 16;   // (the web demo: 46 and 3)

// ── props ──
using Profile = std::vector<std::array<double, 2>>;
struct Lathe {                             // signed distance to a profile turned about the y axis
  Profile poly;
  double h, y0, rmax, ymin, ymax; int nr, ny;
  std::vector<float> grid;
  double exact(double r, double y) const;
};
using Surf = std::function<void(double u, double v, double* o)>;
struct PartSpec {                          // a painted surface: what the renderer needs to build one
  Surf f;
  int nu = 8, nv = 8; bool wrapU = false, wrapV = false;
  int tex = 384; double len = 0.3, wid = 0.1, noiseF = 1, spec = 0;
  float col[3][3] = {}; float c3[3] = {}; float center[3] = {}, axis[3] = {};
  float bandY = -99; int pat = 0; float patP[4] = {};
  float ground[3] = {};
  double refUp = -1; Profile refTube; bool hasHint = false; double hint[3] = {};
};
struct Def {
  std::vector<float> sph, sdfSph;          // (x, y, z, r) in the body frame
  std::shared_ptr<Lathe> lathe;
  double box[4] = {0, 0, 0, 0};            // a rounded box instead: half sizes x, y, z and the rounding (0: none)
  double mass = 1, inR = 0, mu = 0, roll = 0, boundR = 0, h0 = 0, lie = 0;
  std::vector<std::array<double, 4>> proxies;      // spheres that stand in for it when lighting the others
  std::vector<PartSpec> parts;
};

struct SndBody;                            // sound.cpp
struct SndCloth;
struct Cloth;
struct Held { double t[3], q[4]; };
struct Body {
  std::shared_ptr<Def> def;
  double pos[3], pp[3], q[4], R[9], vel[3] = {}, omg[3] = {}, dth[3] = {};
  double invM, invI, w = 0, wI = 0;
  const float* sph; int nsph;              // nsph = floats (4 per sphere)
  const float* sdfSph; int nsdf;
  const Lathe* lathe; const double* box;   // box: null unless it is one
  bool exact = false;                      // its distance field is exact (turned, or a box): others' spheres are tested against it
  double boundR, mu, roll;
  bool asleep = false, pinned = false, dead = false, hasHeld = false;
  double sleepT = 0; Held held;
  int touch = 0, wake = 0, onCloth = 0, idx = 0; double spd = 0;
  int tag = -1;                            // which item of the arrangement it is (tools)
  bool holdStill = false;                  // (an arrangement after a painting: held while the rest is laid out,
  bool deepSleep = false;                  //  then asleep until something really disturbs it - not woken by wakeAll)
  // for the sound
  int sid = 0; std::shared_ptr<SndBody> snd; double rub = 1, go = 0, cV = 0, cN = 0, cX = 0, cZ = 0; Cloth* cC = nullptr;
  double sv[6] = {}; bool hasSv = false;
  // for the eye
  std::string type; float pcol[3] = {}; int own0 = 0, ownN = 0;
  double ppos[3], pq[4];                   // where it was a step ago, and where it is drawn (in between)
  double rpos[3], rR[9];
  void* gfx = nullptr;
};

struct Grab { std::vector<int> ids; std::vector<float> base; double d[3] = {0, 0, 0}; };
struct ClothLook { float col[3][3]; int pat; float c3[3]; float patP[4]; };
struct Cloth {
  int nx, ny, n; double L, W, H, rcS;
  std::vector<float> x, p, v, w, load, rest;
  std::vector<uint8_t> gr, grN, pin, held;      // held: in the hand right now
  std::vector<int> cA, cB, cand;
  int nS = 0, nSh = 0, nB2 = 0, nCand = 0;
  double w0; std::unique_ptr<Grab> grab;
  bool asleep = false, dead = false; double sleepT = 0, age = 0; int wake = 0, ver = 1;
  double bb[6] = {};
  // for the sound: sliding, rubbing, landing
  std::shared_ptr<SndCloth> snd;
  double sSw = 0, sSwX = 0, sSwN = 0, sRub = 0, sRubG = 0, sRubX = 0, sSelf = 0, sSelfX = 0, sLand = 0, sLandX = 0;
  std::string type; ClothLook look;
  std::vector<float> px, rx;               // a step ago, and as drawn
  bool layered = false;                    // (thick cloth) put down on top of the others: kept apart from them
  void* gfx = nullptr;
};

struct Phy {
  double yl = 0.08, mk = 24, g = 40; int sub = 12;
  std::vector<Body*> bodies; std::vector<Cloth*> cloths;
  double bend = 0.85, memory = 0.25; int frame = 0; bool noSleep = false;
  bool betterSelf = true;                  // point-triangle cloth self collision on top of the demo's particle spheres
};
extern Phy PHY;

double sdWorld(double x, double y, double z, double* n);
double sdBody(const Body* b, double x, double y, double z, double* n);
void wakeBody(Body* b);
void wakeAll();
void setW(Body* b);
void physStep(double dt);
void clothGrab(Cloth* c, int i0, int rad);
void clothRelease(Cloth* c, bool pin);

// ── parameters (the panel) ──
struct Params {
  std::string scene = "Apples and a napkin", wall = "Blue-grey", display = "final", quality = "1";
  double bend = 0.85, memory = 0.25; bool pause = false;
  bool sound = true; double vol = 0.8, room = 0.35;
  double paint = 1;
  double size = 1, coverage = 3.5, diag = 0.6, diagAng = 32, jitter = 0.18, colVar = 0.7, soft = 0.2, dry = 0.3, relief = 0.1, posQ = 0.9;
  double lightAz = -52, lightEl = 44; bool sway = true;
  double key = 2.0, warm = 0.6, amb = 0.5, cool = 0.7, bounce = 2.4, ao = 0.9, shK = 7, sat = 1.15, expo = 0.85;
  double outline = 0.45, lineW = 1.6, wobble = 2.5, grain = 0.1;
};
extern Params P;
extern int dirtyLevel;                     // 0 shading only, 1 re-bake, 2 re-scatter, 3 reallocate maps
extern uint32_t paintSeed;

struct Cam { double az = 0.0, el = 0.3, dist = 6.6, target[3] = {-0.05, 0.62, 0}; };

// ── catalog, walls, scenes ──
struct CatalogItem {
  std::string key, name, group; float sw[3];
  std::function<std::shared_ptr<Def>(Mulberry&, double scale)> make;   // rigid props (scale: 1 = as in the web demo)
  bool cloth = false; double cW = 0, cH = 0, crumple = 0.7; ClothLook look{};
};
struct WallLook { float col[3][3]; double noiseF; int pat; float c3[3]; float patP[4]; };
struct SceneItem {
  std::string type; double x, z; double drop = 0; bool hasY = false, hasYaw = false; double y = 0, yaw = 0;
  // (the arrangements after paintings)
  double tilt = 0, roll = 0;               // turned towards the viewer (about x), and sideways (about z), after the yaw
  bool hasTurn = false, pin = false;       // pin: stays where it is put until picked up
  double scale = 1; int clothSeed = -1; double crumple = -1;
  bool onRay = false;                      // x, z: a point on the painting; put where the camera's ray through it meets what is there
  double when = -1;                        // seconds after laying out starts (-1: the web demo's order - cloths, vessels, fruit)
};
struct TableLook { float top[3][3], front[3][3]; };
struct Scene {
  std::string name, wall; std::vector<SceneItem> items;
  // (the arrangements after paintings: everything else as it was)
  uint32_t seed = 0;                       // the same every time it is laid out
  bool hasCam = false; Cam cam; double canvasAspect = 1.25;
  std::vector<std::pair<double Params::*, double>> look; int sway = -1;
  bool hasTable = false; TableLook table;
  double settle = 0;                       // seconds run straight away, so it opens already laid out
};
const std::vector<CatalogItem>& catalog();
const CatalogItem* catalogFind(const std::string& key);
const std::vector<std::pair<std::string, WallLook>>& walls();
const std::vector<Scene>& scenes();
extern const float C_TABLE[3][3];
std::array<float, 3> lin3(const float* c);

// ── the table: putting things on it, taking them away ──
struct SpawnOpt {
  bool hasY = false, hasYaw = false; double y = 0, yaw = 0; bool onTop = false;   // onTop: (thick cloth) a cloth put down by hand lands on the cloth below
  bool hasQ = false; double q[4] = {0, 0, 0, 1}; double scale = 1; int clothSeed = -1; double crumple = -1;
};   // onTop: (thick cloth) a cloth put down by hand lands on the cloth below
extern Mulberry rndS;
extern double simT;
Body* spawnBody(const std::string& type, double x, double z, const SpawnOpt& o = {});
Cloth* spawnCloth(const std::string& type, double x, double z, const SpawnOpt& o = {});
void* spawn(const std::string& type, double x, double z, const SpawnOpt& o = {});
void removeBody(Body* b);
void removeCloth(Cloth* c);
void clearAll();
void loadScene(const std::string& name);
// A point on a painting (0..1 from its top left), at a height over the table → where it is on the table, seen with cam.
void canvasToTable(const Cam& cam, double aspect, double u, double v, double height, double* x, double* z);
void bumpTable();
void simStep();                            // one 1/60 s step: the queue, the hands, physics, sound
void renderState(double alpha);
void dumpState(const char* path);           // positions as JSON (tools)            // positions to draw: alpha of the way from the step before to the last one
extern std::function<void(const std::string&)> say;      // a short message to show
extern std::function<void(const std::string&)> onWall;   // the wall changed
extern std::function<void(const TableLook&)> onTable;   // the table's colours changed
extern std::function<void()> onLook;                    // a scene set the camera or the panel's settings
extern const TableLook DEFAULT_TABLE;

// ── camera and hands ──
extern Cam cam;
constexpr double FOVY = 0.6;
extern double viewW, viewH;                // size of the view in points
struct Basis { double e[3], f[3], r[3], u[3]; };
void camEye(double* e);
Basis camBasis();
void rayAt(double cx, double cy, double* ro, double* rd);  // cx, cy: points from the view's top left
void planePoint(double cx, double cy, double y, double* out);
struct Hit { Body* body = nullptr; Cloth* cloth = nullptr; int i = 0; double p[3]; };
bool pick(const double* ro, const double* rd, Hit* hit);
struct Carry {
  Body* body = nullptr; Cloth* cloth = nullptr; bool turn = false;
  double planeY, off[3], p0[3], lift; double x, y; bool hasC = false; double cx, cy; bool pin = false;
};
extern std::unique_ptr<Carry> carry;
extern bool keyDown[256];
void startCarry(const Hit& hit, double ex, double ey, bool turn, double lift, bool hasLift);
void moveCarry(double ex, double ey, bool shift);
void aimCarry();
void endCarry();
void turnHeld(Held& H, double ax, double ay, double az, double ang);
