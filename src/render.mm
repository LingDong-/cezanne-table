// Every rigid prop is one or two "parts" (a jug and its handle), each with its own mesh and painted maps in the prop's
// own frame. A cloth is one part whose mesh follows the simulation. The room is three more parts.
// Ported from the web demo's WebGL code; the shaders are in shaders.metal.
#import "render.h"
#include "sim.h"
#include <simd/simd.h>
#include <map>
#include <algorithm>

// ── uniform blocks (layouts match shaders.metal) ──
struct ObjU {
  simd_float4 c0, c1, c2, c3, center, axis, bbMin, bbSize, patP, rotT0, rotT1, rotT2;
  float noiseF, bandY, dyn, texel; int pat, pad0, pad1, pad2;
  simd_float2 rest, wrap;
  float len, wid, diag, diagAng, jitter, var, soft, dry, relief, pad3, pad4, pad5;
};
struct SceneU { simd_float4x4 mvp; simd_float4 light, cam, key, sky; int numSph, display, pad0, pad1; float paint, posQ, bounce, ao, shK, sat, expo, pad2; };
struct MeshU { simd_float4x4 model; simd_float4 bbMin, bbSize, ground; int own0, ownN; float spec, id, two, pad0, pad1, pad2; };
struct PostU { simd_float2 res; float wobble, outline, lineW, grain, px, pad; };

static const int MAXS = 4096, FRAMES = 3, ST = 10;    // proxy spheres (the web demo: 40); frames in flight; floats per vertex

struct Part {
  PartSpec s; Body* body = nullptr; Cloth* cloth = nullptr; int pid = 0;
  int nu = 8, nv = 8, count = 0;
  id<MTLBuffer> vbo = nil, dyn[FRAMES] = {nil, nil, nil}, ibo = nil, strokes = nil; int nStrokes = 0;
  std::vector<float> vdata; std::vector<double> cdf; double area = 0;
  float bbMin[3] = {0, 0, 0}, bbSize[3] = {1, 1, 1};
  id<MTLTexture> tN = nil, tC = nil, tP = nil; int size = 0;
  bool needBake = true; double bR[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}; int ver = -1;
  id<MTLBuffer> vertexBuffer(int f) const { return cloth ? dyn[f] : vbo; }
};
struct Group { std::vector<Part*> parts; };

static id<MTLDevice> dev; static id<MTLLibrary> lib;
static id<MTLRenderPipelineState> pBase, pFill, pStroke, pMesh, pPost;
static id<MTLDepthStencilState> dsLess, dsOff;
static id<MTLSamplerState> samp[2][2];             // [wrapU][mipmapped]
static id<MTLSamplerState> sampClamp;
static std::vector<Part*> OBJ; static std::vector<int> freeIds; static int nextId = 1;
static Part* wallPart = nullptr; static Part *tablePart = nullptr, *frontPart = nullptr;
static std::array<float, 3> tableGround = {0, 0, 0};    // (light coming back up off the table: its first colour)
struct Scratch { id<MTLTexture> n, p; };
static std::map<int, Scratch> scratch;
static id<MTLBuffer> sphBuf[FRAMES], sphColBuf[FRAMES];
static id<MTLTexture> msColor, msDepth, resolved; static int sceneW = 0, sceneH = 0;
static int frameIdx = 0, rr = 0; static GfxStats stats;
static int maxTex = 16384;

static id<MTLTexture> makeTex(MTLPixelFormat f, int w, int h, bool mips, MTLTextureUsage use, MTLStorageMode sm = MTLStorageModePrivate, int samples = 1) {
  MTLTextureDescriptor* d = [MTLTextureDescriptor texture2DDescriptorWithPixelFormat:f width:w height:h mipmapped:mips];
  d.usage = use; d.storageMode = sm;
  if (samples > 1) { d.textureType = MTLTextureType2DMultisample; d.sampleCount = samples; d.mipmapLevelCount = 1; }
  return [dev newTextureWithDescriptor:d];
}
static id<MTLRenderPipelineState> pipeline(NSString* vs, NSString* fs, std::vector<MTLPixelFormat> colors, bool blend, MTLPixelFormat depth = MTLPixelFormatInvalid, int samples = 1) {
  MTLRenderPipelineDescriptor* d = [MTLRenderPipelineDescriptor new];
  d.vertexFunction = [lib newFunctionWithName:vs]; d.fragmentFunction = [lib newFunctionWithName:fs];
  for (size_t i = 0; i < colors.size(); i++) {
    auto* a = d.colorAttachments[i]; a.pixelFormat = colors[i];
    if (blend) {
      a.blendingEnabled = YES; a.rgbBlendOperation = MTLBlendOperationAdd; a.alphaBlendOperation = MTLBlendOperationAdd;
      a.sourceRGBBlendFactor = MTLBlendFactorSourceAlpha; a.destinationRGBBlendFactor = MTLBlendFactorOneMinusSourceAlpha;
      a.sourceAlphaBlendFactor = MTLBlendFactorOne; a.destinationAlphaBlendFactor = MTLBlendFactorOneMinusSourceAlpha;
    }
  }
  d.depthAttachmentPixelFormat = depth; d.rasterSampleCount = samples;
  NSError* err = nil; id<MTLRenderPipelineState> p = [dev newRenderPipelineStateWithDescriptor:d error:&err];
  if (!p) NSLog(@"pipeline %@/%@: %@", vs, fs, err);
  return p;
}

bool gfxInit(id<MTLDevice> device, id<MTLLibrary> library, MTLPixelFormat outFormat) {
  dev = device; lib = library;
  const MTLPixelFormat F16 = MTLPixelFormatRGBA16Float, U10 = MTLPixelFormatRGB10A2Unorm, U8 = MTLPixelFormatRGBA8Unorm;
  pBase = pipeline(@"vsBase", @"fsBase", {F16, F16}, false);
  pFill = pipeline(@"vsQuad", @"fsFill", {U10, U8, U10}, false);
  pStroke = pipeline(@"vsStroke", @"fsStroke", {U10, U8, U10}, true);
  pMesh = pipeline(@"vsMesh", @"fsMesh", {F16}, false, MTLPixelFormatDepth32Float, 4);
  pPost = pipeline(@"vsPost", @"fsPost", {outFormat}, false);
  if (!pBase || !pFill || !pStroke || !pMesh || !pPost) return false;
  MTLDepthStencilDescriptor* dd = [MTLDepthStencilDescriptor new]; dd.depthCompareFunction = MTLCompareFunctionLess; dd.depthWriteEnabled = YES;
  dsLess = [dev newDepthStencilStateWithDescriptor:dd];
  dd.depthCompareFunction = MTLCompareFunctionAlways; dd.depthWriteEnabled = NO; dsOff = [dev newDepthStencilStateWithDescriptor:dd];
  for (int w = 0; w < 2; w++) for (int m = 0; m < 2; m++) {
    MTLSamplerDescriptor* s = [MTLSamplerDescriptor new];
    s.minFilter = MTLSamplerMinMagFilterLinear; s.magFilter = MTLSamplerMinMagFilterLinear; s.mipFilter = m ? MTLSamplerMipFilterLinear : MTLSamplerMipFilterNotMipmapped;
    s.sAddressMode = w ? MTLSamplerAddressModeRepeat : MTLSamplerAddressModeClampToEdge; s.tAddressMode = MTLSamplerAddressModeClampToEdge;
    samp[w][m] = [dev newSamplerStateWithDescriptor:s];
  }
  sampClamp = samp[0][0];
  for (int f = 0; f < FRAMES; f++) {
    sphBuf[f] = [dev newBufferWithLength:MAXS * 16 options:MTLResourceStorageModeShared];
    sphColBuf[f] = [dev newBufferWithLength:MAXS * 16 options:MTLResourceStorageModeShared];
  }
  return true;
}

// ───────────────────────────── meshes ─────────────────────────────
static void derivs(const Part* ob, double u, double v, double* Pu, double* Pv) {
  double h = 1e-4, vv = ob->s.wrapV ? v : std::min(std::max(v, 2e-3), 1 - 2e-3), a[3], b[3];
  ob->s.f(u + h, vv, a); ob->s.f(u - h, vv, b); for (int k = 0; k < 3; k++) Pu[k] = (a[k] - b[k]) / (2 * h);
  ob->s.f(u, vv + h, a); ob->s.f(u, vv - h, b); for (int k = 0; k < 3; k++) Pv[k] = (a[k] - b[k]) / (2 * h);
}
static std::vector<uint32_t> gridIndex(int nu, int nv) {
  int W = nu + 1; std::vector<uint32_t> idx; idx.reserve((size_t)nu * nv * 6);
  for (int j = 0; j < nv; j++) for (int i = 0; i < nu; i++) { uint32_t a = j * W + i, b = a + 1, c = a + W, d = c + 1; idx.insert(idx.end(), {a, c, b, b, c, d}); }
  return idx;
}
static void meshBuffers(Part* ob, const std::vector<float>& data, bool dynamic) {
  auto idx = gridIndex(ob->nu, ob->nv); ob->count = (int)idx.size();
  ob->ibo = [dev newBufferWithBytes:idx.data() length:idx.size() * 4 options:MTLResourceStorageModeShared];
  if (dynamic) for (int f = 0; f < FRAMES; f++) ob->dyn[f] = [dev newBufferWithBytes:data.data() length:data.size() * 4 options:MTLResourceStorageModeShared];
  else ob->vbo = [dev newBufferWithBytes:data.data() length:data.size() * 4 options:MTLResourceStorageModeShared];
}
static void buildMesh(Part* ob) {
  int nu = ob->nu, nv = ob->nv, W = nu + 1, H = nv + 1;
  std::vector<float> data((size_t)W * H * ST); double p[3], Pu[3], Pv[3], mn[3] = {1e9, 1e9, 1e9}, mx[3] = {-1e9, -1e9, -1e9}, mean[3] = {0, 0, 0};
  for (int j = 0; j < H; j++) for (int i = 0; i < W; i++) {
    double u = (double)i / nu, v = (double)j / nv; size_t o = ((size_t)j * W + i) * ST;
    ob->s.f(u, v, p); derivs(ob, u, v, Pu, Pv);
    double nx = Pu[1] * Pv[2] - Pu[2] * Pv[1], ny = Pu[2] * Pv[0] - Pu[0] * Pv[2], nz = Pu[0] * Pv[1] - Pu[1] * Pv[0], l = hyp3(nx, ny, nz); if (!l) l = 1;
    float vals[ST] = {(float)p[0], (float)p[1], (float)p[2], (float)(nx / l), (float)(ny / l), (float)(nz / l), (float)u, (float)v, 1, 1};
    std::copy(vals, vals + ST, data.begin() + o);
    for (int k = 0; k < 3; k++) { mn[k] = std::min(mn[k], p[k]); mx[k] = std::max(mx[k], p[k]); mean[k] += p[k] / (W * H); }
  }
  double flux = 0;                                     // make the normals face outward
  if (ob->s.refUp >= 0) flux = -data[(size_t)jsround(ob->s.refUp * nv) * W * ST + 4];          // underside of a turned vessel faces down
  else if (!ob->s.refTube.empty()) {
    size_t o = (size_t)jsround(nv / 2.0) * W * ST; auto c = crom(ob->s.refTube, 0.5);
    flux = (data[o] - c[0]) * data[o + 3] + (data[o + 1] - c[1]) * data[o + 4];
  } else if (ob->s.hasHint) for (size_t o = 0; o < data.size(); o += ST) flux += ob->s.hint[0] * data[o + 3] + ob->s.hint[1] * data[o + 4] + ob->s.hint[2] * data[o + 5];
  else for (size_t o = 0; o < data.size(); o += ST) flux += (data[o] - mean[0]) * data[o + 3] + (data[o + 1] - mean[1]) * data[o + 4] + (data[o + 2] - mean[2]) * data[o + 5];
  if (flux < 0) for (size_t o = 0; o < data.size(); o += ST) { data[o + 3] *= -1; data[o + 4] *= -1; data[o + 5] *= -1; }
  ob->cdf.assign((size_t)nu * nv, 0); double acc = 0;
  auto P3 = [&](int i, int j, double* q) { size_t o = ((size_t)j * W + i) * ST; q[0] = data[o]; q[1] = data[o + 1]; q[2] = data[o + 2]; };
  auto triArea = [](const double* a, const double* b, const double* c) {
    double x1 = b[0] - a[0], y1 = b[1] - a[1], z1 = b[2] - a[2], x2 = c[0] - a[0], y2 = c[1] - a[1], z2 = c[2] - a[2];
    return 0.5 * hyp3(y1 * z2 - z1 * y2, z1 * x2 - x1 * z2, x1 * y2 - y1 * x2);
  };
  for (int j = 0; j < nv; j++) for (int i = 0; i < nu; i++) {
    double a[3], b[3], c[3], d[3]; P3(i, j, a); P3(i + 1, j, b); P3(i, j + 1, c); P3(i + 1, j + 1, d);
    acc += triArea(a, b, c) + triArea(d, c, b); ob->cdf[(size_t)j * nu + i] = acc;
  }
  meshBuffers(ob, data, false);
  ob->area = acc;
  for (int k = 0; k < 3; k++) { ob->bbMin[k] = (float)(mn[k] - 0.01); ob->bbSize[k] = (float)(mx[k] - mn[k] + 0.02); }
}
static void buildClothMesh(Part* ob) {
  Cloth* c = ob->cloth; ob->nu = c->nx - 1; ob->nv = c->ny - 1; ob->vdata.assign((size_t)c->n * ST, 0);
  for (int j = 0; j < c->ny; j++) for (int i = 0; i < c->nx; i++) { size_t o = ((size_t)j * c->nx + i) * ST; ob->vdata[o + 6] = (float)i / ob->nu; ob->vdata[o + 7] = (float)j / ob->nv; }
  meshBuffers(ob, ob->vdata, true); ob->area = c->W * c->H; ob->ver = -1;
}
// positions, normals, a crease-darkening term and the folds' own cast shadows, from the particles
static void updateClothMesh(Part* ob, const double* Ld, id<MTLBuffer> out) {
  Cloth* c = ob->cloth; int nx = c->nx, ny = c->ny; const float* x = c->rx.size() == c->x.size() ? c->rx.data() : c->x.data(); float* d = (float*)out.contents; double iL = 1 / c->L;
  struct MinMax { double mn[3] = {1e9, 1e9, 1e9}, mx[3] = {-1e9, -1e9, -1e9}; };
  std::vector<MinMax> mm(ny); MinMax* mmp = mm.data();
  dispatch_apply((size_t)ny, DISPATCH_APPLY_AUTO, ^(size_t jj) {
    int j = (int)jj; MinMax& M = mmp[j];
    for (int i = 0; i < nx; i++) {
      int q = j * nx + i, a = q * 3; size_t o = (size_t)q * ST;
      int l = (i > 0 ? q - 1 : q) * 3, r = (i < nx - 1 ? q + 1 : q) * 3, dn = (j > 0 ? q - nx : q) * 3, up = (j < ny - 1 ? q + nx : q) * 3;
      double ux = (double)x[r] - x[l], uy = (double)x[r + 1] - x[l + 1], uz = (double)x[r + 2] - x[l + 2], vx = (double)x[up] - x[dn], vy = (double)x[up + 1] - x[dn + 1], vz = (double)x[up + 2] - x[dn + 2];
      double nX = vy * uz - vz * uy, nY = vz * ux - vx * uz, nZ = vx * uy - vy * ux, ln = hyp3(nX, nY, nZ); if (!ln) ln = 1; nX /= ln; nY /= ln; nZ /= ln;
      int l2 = (i > 1 ? q - 2 : q) * 3, r2 = (i < nx - 2 ? q + 2 : q) * 3, d2 = (j > 1 ? q - 2 * nx : q) * 3, u2 = (j < ny - 2 ? q + 2 * nx : q) * 3;
      double cc = (((double)x[l2] + x[r2] + x[d2] + x[u2]) * 0.25 - x[a]) * nX + (((double)x[l2 + 1] + x[r2 + 1] + x[d2 + 1] + x[u2 + 1]) * 0.25 - x[a + 1]) * nY + (((double)x[l2 + 2] + x[r2 + 2] + x[d2 + 2] + x[u2 + 2]) * 0.25 - x[a + 2]) * nZ;
      d[o] = x[a]; d[o + 1] = x[a + 1]; d[o + 2] = x[a + 2]; d[o + 3] = (float)nX; d[o + 4] = (float)nY; d[o + 5] = (float)nZ;
      d[o + 6] = (float)i / (nx - 1); d[o + 7] = (float)j / (ny - 1);
      d[o + 8] = (float)std::min(1.0, std::max(0.3, 1 - 1.6 * std::fabs(cc) * iL));
      // march towards the light across the neighbouring cloth (treated locally as a height field)
      double sh = 1, sx = (i > 0 && i < nx - 1) ? 0.5 : 1, sz = (j > 0 && j < ny - 1) ? 0.5 : 1, a11 = ux * sx, a21 = uz * sx, a12 = vx * sz, a22 = vz * sz, det = a11 * a22 - a12 * a21;
      if (std::fabs(det) > 0.25 * c->L * c->L)
        for (int k = 1; k <= 10; k++) {
          double t = k * 0.085, hx = Ld[0] * t, hz = Ld[2] * t;
          int gi = (int)jsround(i + (hx * a22 - hz * a12) / det), gj = (int)jsround(j + (hz * a11 - hx * a21) / det);
          if (gi < 0 || gj < 0 || gi >= nx || gj >= ny) break;
          double over = x[(gj * nx + gi) * 3 + 1] - (x[a + 1] + Ld[1] * t) - 0.015; if (over > 0) { double s = 1 - std::min(1.0, over * 14); if (s < sh) sh = s; }
        }
      d[o + 9] = (float)sh;
      for (int k = 0; k < 3; k++) { if (x[a + k] < M.mn[k]) M.mn[k] = x[a + k]; if (x[a + k] > M.mx[k]) M.mx[k] = x[a + k]; }
    }
  });
  if (ob->ver != c->ver) {
    double mn[3] = {1e9, 1e9, 1e9}, mx[3] = {-1e9, -1e9, -1e9};
    for (auto& M : mm) for (int k = 0; k < 3; k++) { mn[k] = std::min(mn[k], M.mn[k]); mx[k] = std::max(mx[k], M.mx[k]); }
    for (int k = 0; k < 3; k++) { ob->bbMin[k] = (float)(mn[k] - 0.02); ob->bbSize[k] = (float)(mx[k] - mn[k] + 0.04); }
  }
}
static void scatter(Part* ob) {
  double len = ob->s.len * P.size, wid = ob->s.wid * P.size;
  int n = (int)jsround(std::min(30000.0, std::max(40.0, P.coverage * ob->area / (len * wid * 0.7))));
  Mulberry rnd((uint32_t)(int64_t)((double)paintSeed * 131 + ob->pid));
  std::vector<float> data((size_t)n * 15, 0.f); double Pu[3], Pv[3], p[3]; int nu = ob->nu;
  for (int s = 0; s < n; s++) {
    float* o = data.data() + (size_t)s * 15;
    if (ob->cloth) { o[0] = (float)(0.004 + 0.992 * rnd()); o[1] = (float)(0.004 + 0.992 * rnd()); for (int k = 8; k < 12; k++) o[k] = (float)rnd(); continue; }
    double r = rnd() * ob->area; int lo = 0, hi = (int)ob->cdf.size() - 1;
    while (lo < hi) { int m = (lo + hi) >> 1; if (ob->cdf[m] < r) lo = m + 1; else hi = m; }
    double u = ((lo % nu) + rnd()) / nu; double v = std::min(std::max((std::floor((double)lo / nu) + rnd()) / ob->nv, 0.004), 0.996);
    derivs(ob, u, v, Pu, Pv); ob->s.f(u, v, p);
    o[0] = (float)u; o[1] = (float)v; for (int k = 0; k < 3; k++) { o[2 + k] = (float)Pu[k]; o[5 + k] = (float)Pv[k]; }
    for (int k = 8; k < 12; k++) o[k] = (float)rnd();
    for (int k = 0; k < 3; k++) o[12 + k] = (float)p[k];
  }
  ob->strokes = [dev newBufferWithBytes:data.data() length:data.size() * 4 options:MTLResourceStorageModeShared];
  ob->nStrokes = n;
}

// ───────────────────────────── painted maps ─────────────────────────────
static void allocMaps(Part* ob) {
  double q = atof(P.quality.c_str()); if (q <= 0) q = 1;
  ob->size = std::min(maxTex, std::max(128, (int)jsround(ob->s.tex * q / 64) * 64));
  MTLTextureUsage use = MTLTextureUsageRenderTarget | MTLTextureUsageShaderRead;
  ob->tN = makeTex(MTLPixelFormatRGB10A2Unorm, ob->size, ob->size, true, use);
  ob->tC = makeTex(MTLPixelFormatRGBA8Unorm, ob->size, ob->size, true, use);
  ob->tP = makeTex(MTLPixelFormatRGB10A2Unorm, ob->size, ob->size, false, use);
  if (!scratch.count(ob->size)) scratch[ob->size] = {makeTex(MTLPixelFormatRGBA16Float, ob->size, ob->size, false, use), makeTex(MTLPixelFormatRGBA16Float, ob->size, ob->size, false, use)};
}
static simd_float4 v4(const float* c, float w = 0) { return simd_make_float4(c[0], c[1], c[2], w); }
static ObjU objUniforms(const Part* ob) {
  ObjU u = {};
  u.c0 = v4(ob->s.col[0]); u.c1 = v4(ob->s.col[1]); u.c2 = v4(ob->s.col[2]); u.c3 = v4(ob->s.c3);
  u.center = v4(ob->s.center); u.axis = v4(ob->s.axis); u.bbMin = v4(ob->bbMin); u.bbSize = v4(ob->bbSize, 1); u.patP = simd_make_float4(ob->s.patP[0], ob->s.patP[1], ob->s.patP[2], ob->s.patP[3]);
  const double* R = ob->body ? ob->body->R : nullptr; static const double I3[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}; if (!R) R = I3;
  u.rotT0 = simd_make_float4(R[0], R[1], R[2], 0); u.rotT1 = simd_make_float4(R[3], R[4], R[5], 0); u.rotT2 = simd_make_float4(R[6], R[7], R[8], 0);   // row-major R read as columns = its transpose
  u.noiseF = (float)ob->s.noiseF; u.bandY = ob->s.bandY; u.dyn = ob->cloth ? 1 : 0; u.texel = 1.0f / ob->size; u.pat = ob->s.pat;
  u.rest = ob->cloth ? simd_make_float2(ob->cloth->W, ob->cloth->H) : simd_make_float2(1, 1); u.wrap = simd_make_float2(ob->s.wrapU ? 1 : 0, ob->s.wrapV ? 1 : 0);
  u.len = (float)(ob->s.len * P.size); u.wid = (float)(ob->s.wid * P.size); u.diag = (float)P.diag; u.diagAng = (float)(P.diagAng * PI / 180); u.jitter = (float)P.jitter;
  u.var = (float)P.colVar; u.soft = (float)P.soft; u.dry = (float)P.dry; u.relief = (float)P.relief;
  return u;
}
static void bake(id<MTLCommandBuffer> cb, Part* ob) {
  Scratch& sc = scratch[ob->size];
  ObjU u = objUniforms(ob);
  // true normals + positions → UV space
  MTLRenderPassDescriptor* rp = [MTLRenderPassDescriptor renderPassDescriptor];
  rp.colorAttachments[0].texture = sc.n; rp.colorAttachments[1].texture = sc.p;
  for (int i = 0; i < 2; i++) { rp.colorAttachments[i].loadAction = MTLLoadActionDontCare; rp.colorAttachments[i].storeAction = MTLStoreActionStore; }
  id<MTLRenderCommandEncoder> e = [cb renderCommandEncoderWithDescriptor:rp];
  [e setRenderPipelineState:pBase]; [e setVertexBuffer:ob->vertexBuffer(frameIdx) offset:0 atIndex:0];
  [e drawIndexedPrimitives:MTLPrimitiveTypeTriangle indexCount:ob->count indexType:MTLIndexTypeUInt32 indexBuffer:ob->ibo indexBufferOffset:0];
  [e endEncoding];
  // un-painted starting point, then the strokes
  rp = [MTLRenderPassDescriptor renderPassDescriptor];
  id<MTLTexture> t3[3] = {ob->tN, ob->tC, ob->tP};
  for (int i = 0; i < 3; i++) { rp.colorAttachments[i].texture = t3[i]; rp.colorAttachments[i].loadAction = MTLLoadActionDontCare; rp.colorAttachments[i].storeAction = MTLStoreActionStore; }
  e = [cb renderCommandEncoderWithDescriptor:rp];
  id<MTLSamplerState> sm = samp[ob->s.wrapU ? 1 : 0][0];
  [e setRenderPipelineState:pFill];
  [e setFragmentTexture:sc.n atIndex:0]; [e setFragmentTexture:sc.p atIndex:1]; [e setFragmentSamplerState:sm atIndex:0];
  [e setFragmentBytes:&u length:sizeof(u) atIndex:0];
  [e drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3];
  [e setRenderPipelineState:pStroke];
  [e setVertexBuffer:ob->strokes offset:0 atIndex:0]; [e setVertexBytes:&u length:sizeof(u) atIndex:1];
  [e setVertexTexture:sc.n atIndex:0]; [e setVertexTexture:sc.p atIndex:1]; [e setVertexSamplerState:sm atIndex:0];
  [e drawPrimitives:MTLPrimitiveTypeTriangleStrip vertexStart:0 vertexCount:4 instanceCount:(NSUInteger)ob->nStrokes * 9];
  [e endEncoding];
  id<MTLBlitCommandEncoder> b = [cb blitCommandEncoder];
  [b generateMipmapsForTexture:ob->tN]; [b generateMipmapsForTexture:ob->tC];
  [b endEncoding];
  ob->needBake = false; if (ob->body) std::copy(ob->body->R, ob->body->R + 9, ob->bR);
  stats.bakes++;
}

// ───────────────────────────── parts come and go ─────────────────────────────
static Part* addPart(const PartSpec& spec, Body* body, Cloth* cloth) {
  Part* ob = new Part(); ob->s = spec; ob->body = body; ob->cloth = cloth;
  if (!freeIds.empty()) { ob->pid = freeIds.back(); freeIds.pop_back(); } else ob->pid = nextId++;
  if (cloth) buildClothMesh(ob); else { ob->nu = spec.nu; ob->nv = spec.nv; buildMesh(ob); }
  allocMaps(ob); scatter(ob); ob->needBake = true; OBJ.push_back(ob);
  return ob;
}
static void removePart(Part* ob) {
  freeIds.push_back(ob->pid);
  OBJ.erase(std::find(OBJ.begin(), OBJ.end(), ob));
  delete ob;                                 // (Metal keeps the textures alive for frames still in flight)
}
void gfxAddBody(Body* b) {
  Group* g = new Group();
  for (const PartSpec& s : b->def->parts) g->parts.push_back(addPart(s, b, nullptr));
  b->gfx = g;
}
void gfxAddCloth(Cloth* c) {
  PartSpec s; s.tex = 1024; s.len = 0.32; s.wid = 0.11; s.noiseF = 1.3; s.spec = 0.03;
  for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) s.col[i][k] = c->look.col[i][k];
  s.pat = c->look.pat; for (int k = 0; k < 3; k++) s.c3[k] = c->look.c3[k]; for (int k = 0; k < 4; k++) s.patP[k] = c->look.patP[k];
  auto g3 = lin3(C_TABLE[0]); for (int k = 0; k < 3; k++) s.ground[k] = g3[k];
  Group* g = new Group(); g->parts.push_back(addPart(s, nullptr, c)); c->gfx = g;
}
void gfxRemove(void* gfx) {
  if (!gfx) return; Group* g = (Group*)gfx;
  for (Part* p : g->parts) removePart(p);
  delete g;
}

// ───────────────────────────── the room ─────────────────────────────
static PartSpec plane(std::array<double, 3> o, std::array<double, 3> du, std::array<double, 3> dv, std::array<double, 3> hint) {
  PartSpec p; p.f = [=](double u, double v, double* out) { for (int k = 0; k < 3; k++) out[k] = o[k] + u * du[k] + v * dv[k]; };
  p.hasHint = true; for (int k = 0; k < 3; k++) p.hint[k] = hint[k];
  return p;
}
static void applyWall(PartSpec& s, const std::string& name) {
  for (auto& w : walls()) if (w.first == name) {
    const WallLook& L = w.second;
    for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) s.col[i][k] = L.col[i][k];
    s.noiseF = L.noiseF; s.pat = L.pat; for (int k = 0; k < 3; k++) s.c3[k] = L.c3[k]; for (int k = 0; k < 4; k++) s.patP[k] = L.patP[k];
  }
}
static std::unique_ptr<TableLook> pendingTable;          // (set before the room was built)
void gfxSetTable(const TableLook& t) {
  tableGround = lin3(t.top[0]);
  if (!tablePart) { pendingTable = std::make_unique<TableLook>(t); return; }
  for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) { tablePart->s.col[i][k] = t.top[i][k]; frontPart->s.col[i][k] = t.front[i][k]; }
  for (int k = 0; k < 3; k++) tablePart->s.ground[k] = tableGround[k];
  tablePart->needBake = frontPart->needBake = true;
}
void gfxSetWall(const std::string& name) {
  if (!wallPart) return;
  applyWall(wallPart->s, name); wallPart->needBake = true;
}
static void buildRoom() {
  auto g = lin3(C_TABLE[0]);
  PartSpec w = plane({-10, -0.3, WALL_Z}, {20, 0, 0}, {0, 5.6, 0}, {0, 0, 1});
  w.tex = 1536; w.len = 0.6; w.wid = 0.2; for (int k = 0; k < 3; k++) w.ground[k] = g[k] * 0.35f;
  applyWall(w, P.wall);
  wallPart = addPart(w, nullptr, nullptr);
  PartSpec t = plane({-6, 0, WALL_Z}, {12, 0, 0}, {0, 0, TABLE_Z - WALL_Z}, {0, 1, 0});
  t.tex = 1536; t.len = 0.6; t.wid = 0.17; for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) t.col[i][k] = C_TABLE[i][k];
  t.noiseF = 0.9; t.spec = 0.05; for (int k = 0; k < 3; k++) t.ground[k] = g[k];
  tablePart = addPart(t, nullptr, nullptr);
  PartSpec f = plane({-6, 0, TABLE_Z}, {12, 0, 0}, {0, -3.2, 0}, {0, 0, 1});
  f.tex = 1024; f.len = 0.6; f.wid = 0.17; const float fc[3][3] = {{0.34f, 0.20f, 0.11f}, {0.42f, 0.27f, 0.13f}, {0.24f, 0.17f, 0.15f}};
  for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) f.col[i][k] = fc[i][k];
  f.noiseF = 0.9; f.spec = 0.02;
  frontPart = addPart(f, nullptr, nullptr);
}

// ───────────────────────────── a frame ─────────────────────────────
using M4 = std::array<double, 16>;           // column major, as in the web page
static M4 perspective(double fovy, double asp, double n, double f) {
  double t = 1 / std::tan(fovy / 2); return {t / asp, 0, 0, 0, 0, t, 0, 0, 0, 0, (f + n) / (n - f), -1, 0, 0, 2 * f * n / (n - f), 0};
}
static M4 lookAt(const double* e, const double* c) {
  double zx = e[0] - c[0], zy = e[1] - c[1], zz = e[2] - c[2], l = hyp3(zx, zy, zz); zx /= l; zy /= l; zz /= l;
  double xx = zz, xz = -zx; l = hyp2(xx, xz); if (!l) l = 1; xx /= l; xz /= l;
  double yx = zy * xz, yy = zz * xx - zx * xz, yz = -zy * xx;
  return {xx, yx, zx, 0, 0, yy, zy, 0, xz, yz, zz, 0, -(xx * e[0] + xz * e[2]), -(yx * e[0] + yy * e[1] + yz * e[2]), -(zx * e[0] + zy * e[1] + zz * e[2]), 1};
}
static M4 mul(const M4& a, const M4& b) {
  M4 o; for (int c = 0; c < 4; c++) for (int r = 0; r < 4; r++) { double s = 0; for (int k = 0; k < 4; k++) s += a[k * 4 + r] * b[c * 4 + k]; o[c * 4 + r] = s; } return o;
}
static simd_float4x4 toSimd(const M4& m) {
  simd_float4x4 o; for (int c = 0; c < 4; c++) o.columns[c] = simd_make_float4(m[c * 4], m[c * 4 + 1], m[c * 4 + 2], m[c * 4 + 3]); return o;
}
static bool turned(const Part* ob) { const double *R = ob->body->R, *Q = ob->bR; double tr = 0; for (int k = 0; k < 9; k++) tr += R[k] * Q[k]; return tr < 2.975; }   // ≈ 9° since it was painted

GfxStats gfxStats() { return stats; }

void gfxFrame(id<MTLCommandBuffer> cb, id<MTLTexture> target, double dpr, double now, double alpha) {
  static bool roomBuilt = false; if (!roomBuilt) { tableGround = lin3(C_TABLE[0]); buildRoom(); roomBuilt = true; if (pendingTable) gfxSetTable(*pendingTable); }
  static double t0 = now;
  int w = (int)target.width, h = (int)target.height;
  frameIdx = (frameIdx + 1) % FRAMES; stats = {};
  renderState(alpha);
  if (!msColor || sceneW != w || sceneH != h) {
    sceneW = w; sceneH = h;
    msColor = makeTex(MTLPixelFormatRGBA16Float, w, h, false, MTLTextureUsageRenderTarget, MTLStorageModeMemoryless, 4);
    msDepth = makeTex(MTLPixelFormatDepth32Float, w, h, false, MTLTextureUsageRenderTarget, MTLStorageModeMemoryless, 4);
    resolved = makeTex(MTLPixelFormatRGBA16Float, w, h, false, MTLTextureUsageRenderTarget | MTLTextureUsageShaderRead);
  }
  // repaint whatever needs it: everything after a brush setting changed, cloth while it moves, props once they have turned
  if (dirtyLevel >= 3) { scratch.clear(); for (Part* ob : OBJ) allocMaps(ob); }
  if (dirtyLevel >= 2) for (Part* ob : OBJ) scatter(ob);
  double sway = P.sway ? std::sin((now - t0) * 0.35) * 28 : 0;
  double la = (P.lightAz + sway) * PI / 180, le = P.lightEl * PI / 180;
  double light[3] = {std::cos(le) * std::sin(la), std::sin(le), std::cos(le) * std::cos(la)};
  int budget = 32; bool all = dirtyLevel >= 1; dirtyLevel = 0;
  int nOb = (int)OBJ.size();
  // cloth meshes first (their vertex data is written on the CPU), then the bakes in the demo's round-robin order
  for (Part* ob : OBJ) if (ob->cloth) updateClothMesh(ob, light, ob->dyn[frameIdx]);
  for (int q = 0; q < nOb; q++) {
    Part* ob = OBJ[(q + rr) % nOb];
    if (ob->cloth) { bool mv = ob->ver != ob->cloth->ver; ob->ver = ob->cloth->ver; if (all || ob->needBake || mv) bake(cb, ob); }
    else if (all || ob->needBake) bake(cb, ob);
    else if (ob->body && budget > 0 && turned(ob)) { bake(cb, ob); budget--; }
  }
  rr++;

  double asp = (double)w / h, eye[3]; camEye(eye);
  M4 mvp = mul(perspective(FOVY, asp, 0.2, 60), lookAt(eye, cam.target));
  const M4 zfix = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0.5, 0, 0, 0, 0.5, 1};      // GL depth range → Metal's
  mvp = mul(zfix, mvp);
  double key[3], sky[3]; const double warmC[3] = {1.0, 0.85, 0.62}, coolC[3] = {0.5, 0.66, 1.0};
  for (int k = 0; k < 3; k++) { key[k] = (1 + (warmC[k] - 1) * P.warm) * P.key; sky[k] = (1 + (coolC[k] - 1) * P.cool) * P.amb; }
  // the spheres that stand in for each prop when lighting the others
  int ns = 0; simd_float4* S = (simd_float4*)sphBuf[frameIdx].contents; simd_float4* SC = (simd_float4*)sphColBuf[frameIdx].contents;
  for (Body* b : PHY.bodies) {
    b->own0 = ns; const double *R = b->rR, *p = b->rpos;
    for (const auto& s : b->def->proxies) {
      if (ns >= MAXS) break;
      S[ns] = simd_make_float4(p[0] + R[0] * s[0] + R[1] * s[1] + R[2] * s[2], p[1] + R[3] * s[0] + R[4] * s[1] + R[5] * s[2], p[2] + R[6] * s[0] + R[7] * s[1] + R[8] * s[2], s[3]);
      SC[ns] = simd_make_float4(b->pcol[0], b->pcol[1], b->pcol[2], 0); ns++;
    }
    b->ownN = ns - b->own0;
  }
  std::array<float, 3> gTable = tableGround, gCloth = {0, 0, 0}; bool hasCloth = !PHY.cloths.empty();
  if (hasCloth) gCloth = lin3(PHY.cloths[0]->look.col[0]);

  MTLRenderPassDescriptor* rp = [MTLRenderPassDescriptor renderPassDescriptor];
  rp.colorAttachments[0].texture = msColor; rp.colorAttachments[0].resolveTexture = resolved;
  rp.colorAttachments[0].loadAction = MTLLoadActionClear; rp.colorAttachments[0].clearColor = MTLClearColorMake(0.2, 0.25, 0.28, 0);
  rp.colorAttachments[0].storeAction = MTLStoreActionMultisampleResolve;
  rp.depthAttachment.texture = msDepth; rp.depthAttachment.loadAction = MTLLoadActionClear; rp.depthAttachment.clearDepth = 1; rp.depthAttachment.storeAction = MTLStoreActionDontCare;
  id<MTLRenderCommandEncoder> e = [cb renderCommandEncoderWithDescriptor:rp];
  [e setRenderPipelineState:pMesh]; [e setDepthStencilState:dsLess];
  SceneU su = {}; su.mvp = toSimd(mvp); su.light = simd_make_float4(light[0], light[1], light[2], 0); su.cam = simd_make_float4(eye[0], eye[1], eye[2], 0);
  su.key = simd_make_float4(key[0], key[1], key[2], 0); su.sky = simd_make_float4(sky[0], sky[1], sky[2], 0); su.numSph = ns;
  su.display = P.display == "albedo" ? 1 : P.display == "bounce" ? 2 : P.display == "light" ? 3 : P.display == "normals" ? 4 : 0;
  su.paint = P.paint; su.posQ = P.posQ; su.bounce = P.bounce; su.ao = P.ao; su.shK = P.shK; su.sat = P.sat; su.expo = P.expo;
  [e setVertexBytes:&su length:sizeof(su) atIndex:1]; [e setFragmentBytes:&su length:sizeof(su) atIndex:1];
  [e setFragmentBuffer:sphBuf[frameIdx] offset:0 atIndex:3]; [e setFragmentBuffer:sphColBuf[frameIdx] offset:0 atIndex:4];
  for (Part* ob : OBJ) {
    Body* b = ob->body; MeshU mu = {};
    if (b) {
      const double* R = b->rR;
      mu.model.columns[0] = simd_make_float4(R[0], R[3], R[6], 0); mu.model.columns[1] = simd_make_float4(R[1], R[4], R[7], 0);
      mu.model.columns[2] = simd_make_float4(R[2], R[5], R[8], 0); mu.model.columns[3] = simd_make_float4(b->rpos[0], b->rpos[1], b->rpos[2], 1);
    } else mu.model = matrix_identity_float4x4;
    mu.bbMin = v4(ob->bbMin); mu.bbSize = v4(ob->bbSize);
    const float* gr = b ? (b->onCloth && hasCloth ? gCloth.data() : gTable.data()) : ob->s.ground; mu.ground = v4(gr);
    mu.own0 = b ? b->own0 : 0; mu.ownN = b ? b->ownN : 0; mu.spec = (float)ob->s.spec; mu.id = ob->pid / 128.0f; mu.two = ob->cloth ? 1 : 0;
    int wu = ob->s.wrapU ? 1 : 0;
    [e setVertexBuffer:ob->vertexBuffer(frameIdx) offset:0 atIndex:0];
    [e setVertexBytes:&mu length:sizeof(mu) atIndex:2]; [e setFragmentBytes:&mu length:sizeof(mu) atIndex:2];
    [e setFragmentTexture:ob->tN atIndex:0]; [e setFragmentTexture:ob->tC atIndex:1]; [e setFragmentTexture:ob->tP atIndex:2];
    [e setFragmentSamplerState:samp[wu][1] atIndex:0]; [e setFragmentSamplerState:samp[wu][0] atIndex:1];
    [e drawIndexedPrimitives:MTLPrimitiveTypeTriangle indexCount:ob->count indexType:MTLIndexTypeUInt32 indexBuffer:ob->ibo indexBufferOffset:0];
  }
  [e endEncoding];

  // finish
  rp = [MTLRenderPassDescriptor renderPassDescriptor];
  rp.colorAttachments[0].texture = target; rp.colorAttachments[0].loadAction = MTLLoadActionDontCare; rp.colorAttachments[0].storeAction = MTLStoreActionStore;
  e = [cb renderCommandEncoderWithDescriptor:rp];
  bool fin = P.display == "final";
  PostU pu = {simd_make_float2(w, h), (float)P.wobble, (float)(fin ? P.outline : 0), (float)P.lineW, (float)(fin ? P.grain : 0), (float)dpr, 0};
  [e setRenderPipelineState:pPost]; [e setFragmentTexture:resolved atIndex:0]; [e setFragmentSamplerState:sampClamp atIndex:0];
  [e setFragmentBytes:&pu length:sizeof(pu) atIndex:0];
  [e drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3];
  [e endEncoding];
  stats.parts = (int)OBJ.size(); stats.spheres = ns;
  for (Part* ob : OBJ) stats.strokes += ob->nStrokes;
}
