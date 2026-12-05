// The painting pipeline, ported from the web demo's GLSL:
//  1) bake the true normals and positions of a part into its own UV space
//  2) start each painted map from the un-painted values, then paint strokes - each stroke carries ONE normal, ONE colour
//     and ONE position, picked up at its anchor
//  3) light the scene from the painted maps
//  4) finish: wobble the edges, draw broken dark-blue contours where object IDs change, add grain
// Passes that draw into a part's UV space put uv (0,0) at the first texel row, so writes and reads agree.
#include <metal_stdlib>
using namespace metal;

struct MeshV { packed_float3 pos; packed_float3 nrm; packed_float2 uv; packed_float2 ao; };
struct StrokeV { packed_float2 uv; packed_float3 Pu; packed_float3 Pv; packed_float4 rnd; packed_float3 P; };

struct ObjU {                      // one painted part (see render.mm)
  float4 c0, c1, c2, c3, center, axis, bbMin, bbSize, patP;
  float4 rotT0, rotT1, rotT2;      // columns of the transpose of the body's rotation
  float noiseF, bandY, dyn, texel;
  int pat, pad0, pad1, pad2;
  float2 rest, wrap;
  float len, wid, diag, diagAng;
  float jitter, var, soft, dry;
  float relief, pad3, pad4, pad5;
};
struct SceneU {
  float4x4 mvp;
  float4 light, cam, key, sky;
  int numSph, display, pad0, pad1;
  float paint, posQ, bounce, ao, shK, sat, expo, pad2;
};
struct MeshU { float4x4 model; float4 bbMin, bbSize, ground; int own0, ownN; float spec, id, two, pad0, pad1, pad2; };
struct PostU { float2 res; float wobble, outline, lineW, grain, px, pad; };

static float4 uvPos(float2 uv) { return float4(uv.x * 2 - 1, 1 - uv.y * 2, 0, 1); }

// ── local colour of an object: two colours blended across it (the red and yellow sides of an apple) plus patches of a
// third; optionally a band of a fourth below some height (wicker, unglazed clay) or a printed pattern ──
static float h3(float3 p) { return fract(sin(dot(p, float3(127.1, 311.7, 74.7))) * 43758.5453); }
static float n3(float3 p) {
  float3 i = floor(p), f = fract(p); f = f * f * (3.0 - 2.0 * f);
  return mix(mix(mix(h3(i), h3(i + float3(1, 0, 0)), f.x), mix(h3(i + float3(0, 1, 0)), h3(i + float3(1, 1, 0)), f.x), f.y),
             mix(mix(h3(i + float3(0, 0, 1)), h3(i + float3(1, 0, 1)), f.x), mix(h3(i + float3(0, 1, 1)), h3(i + float3(1, 1, 1)), f.x), f.y), f.z);
}
static float3 objColor(float3 p, constant ObjU& u) {
  float n1 = n3(p * u.noiseF + 7.0), n2 = n3(p * u.noiseF * 1.9 + 23.0);
  float t = dot(u.axis.xyz, u.axis.xyz) > 0.0 ? mix(dot(normalize(p - u.center.xyz), u.axis.xyz) * 0.5 + 0.5, n1, 0.4) : n1;
  float3 c = mix(u.c0.xyz, u.c1.xyz, smoothstep(0.42, 0.9, t));
  c = mix(c, u.c2.xyz, smoothstep(0.58, 0.85, n2) * 0.6);
  if (u.bandY > -50.0) c = mix(c, u.c3.xyz * (0.8 + 0.4 * n1), smoothstep(0.02, -0.02, p.y - u.bandY + 0.06 * (n2 - 0.5)));
  if (u.pat == 1) {                                        // a stripe a little way in from the hem
    float d = min(min(p.x, u.patP.x - p.x), min(p.z, u.patP.y - p.z));
    c = mix(c, u.c3.xyz, 0.6 * smoothstep(0.03, 0.0, abs(d - u.patP.z) - u.patP.w));
  } else if (u.pat == 2) {                                 // wallpaper: four-petalled motifs on a staggered grid
    float2 g = p.xy / u.patP.x; g.x += 0.5 * floor(g.y); float2 f = (fract(g) - 0.5) * u.patP.x; f = abs(f);
    float petal = min(f.x * 3.2 + f.y, f.y * 3.2 + f.x) - u.patP.y;
    c = mix(c, u.c3.xyz, smoothstep(0.03, -0.03, petal) * step(0.06, max(f.x, f.y)));
  } else if (u.pat == 3) {                                 // loose leafy blotches
    float n = n3(p * u.patP.x + 31.0) * 0.7 + n3(p * u.patP.x * 2.3 + 5.0) * 0.3;
    c = mix(c, u.c3.xyz, 0.8 * smoothstep(0.54, 0.6, n));
  }
  return c;
}

// ── 1) true normals and positions into UV space ──
struct BaseOut { float4 pos [[position]]; float3 n; float3 p; };
vertex BaseOut vsBase(uint vid [[vertex_id]], const device MeshV* V [[buffer(0)]]) {
  MeshV v = V[vid]; BaseOut o; o.n = float3(v.nrm); o.p = float3(v.pos); o.pos = uvPos(float2(v.uv)); return o;
}
struct BaseFrag { float4 n [[color(0)]]; float4 p [[color(1)]]; };
fragment BaseFrag fsBase(BaseOut in [[stage_in]]) { BaseFrag o; o.n = float4(normalize(in.n), 1.0); o.p = float4(in.p, 1.0); return o; }

// ── 2a) start each painted map from the un-painted values… ──
struct QuadOut { float4 pos [[position]]; float2 uv; };
vertex QuadOut vsQuad(uint vid [[vertex_id]]) {
  float2 p = float2(float((vid << 1) & 2), float(vid & 2)); QuadOut o; o.uv = p; o.pos = uvPos(p); return o;
}
struct PaintFrag { float4 n [[color(0)]]; float4 c [[color(1)]]; float4 p [[color(2)]]; };
fragment PaintFrag fsFill(QuadOut in [[stage_in]], texture2d<float> tNrm [[texture(0)]], texture2d<float> tPos [[texture(1)]],
                          sampler sm [[sampler(0)]], constant ObjU& u [[buffer(0)]]) {
  float3 p = tPos.sample(sm, in.uv).xyz;
  float3 pc = u.dyn > 0.5 ? float3(in.uv.x * u.rest.x, 0.0, in.uv.y * u.rest.y) : p;
  PaintFrag o;
  o.n = float4(normalize(tNrm.sample(sm, in.uv).xyz) * 0.5 + 0.5, 1.0); o.c = float4(objColor(pc, u), 1.0); o.p = float4((p - u.bbMin.xyz) / u.bbSize.xyz, 1.0);
  return o;
}

// ── 2b) …then paint strokes. Rigid things are painted in their own frame (and repainted when they have turned, so the
// hatching keeps its direction on the canvas); cloth is repainted every frame it moves, from its current shape. ──
struct StrokeOut {
  float4 pos [[position]];
  float3 N [[flat]]; float3 T [[flat]]; float3 B [[flat]]; float2 misc [[flat]]; float3 col [[flat]]; float3 P [[flat]];
  float2 q;
};
vertex StrokeOut vsStroke(uint vid [[vertex_id]], uint iid [[instance_id]], const device StrokeV* S [[buffer(0)]], constant ObjU& u [[buffer(1)]],
                          texture2d<float> tNrm [[texture(0)]], texture2d<float> tPos [[texture(1)]], sampler sm [[sampler(0)]]) {
  StrokeOut o;
  float2 q = float2(float(vid & 1), float(vid >> 1)) * 2.0 - 1.0;
  int c = int(iid % 9);                                     // wrapped copies so strokes cross UV seams
  float2 off = float2(float(c % 3 - 1), float(c / 3 - 1));
  if (dot(abs(off), 1.0 - u.wrap) > 0.5) { o.pos = float4(2.0, 2.0, 2.0, 1.0); return o; }
  StrokeV s = S[iid / 9];
  float2 aUV = float2(s.uv); float4 aRnd = float4(s.rnd);
#define nrm(uv) tNrm.sample(sm, (uv), level(0)).xyz
#define pos(uv) tPos.sample(sm, (uv), level(0)).xyz
  float3 Pu = float3(s.Pu), Pv = float3(s.Pv), Pa = float3(s.P), Pc = float3(s.P);
  if (u.dyn > 0.5) {
    float e2 = 2.0 * u.texel;
    Pa = pos(aUV); Pu = (pos(aUV + float2(e2, 0.0)) - pos(aUV - float2(e2, 0.0))) / (2.0 * e2); Pv = (pos(aUV + float2(0.0, e2)) - pos(aUV - float2(0.0, e2))) / (2.0 * e2);
    Pc = float3(aUV.x * u.rest.x, 0.0, aUV.y * u.rest.y);
  }
  float3 N = normalize(nrm(aUV));
  float E = dot(Pu, Pu), F = dot(Pu, Pv), G = dot(Pv, Pv);
  float det = max(E * G - F * F, 1e-9);
#define PINV(d) (float2(G * dot(Pu, d) - F * dot(Pv, d), E * dot(Pv, d) - F * dot(Pu, d)) / det)
  float3 t0 = normalize(Pu - N * dot(N, Pu));
  float3 b0 = cross(N, t0);
  float3 d0 = t0;
  if (aRnd.x < u.diag) {
    // parallel hatching: one shared diagonal, projected onto the surface
    float3x3 rotT = float3x3(u.rotT0.xyz, u.rotT1.xyz, u.rotT2.xyz);
    float3 D = rotT * float3(sin(u.diagAng), cos(u.diagAng), 0.0);
    float3 p = D - N * dot(N, D);
    if (dot(p, p) > 1e-3) d0 = normalize(p);
  } else {
    // follow the form: the tangent direction along which the normal changes least
    float e = 3.0 * u.texel;
    float3 Nu = (nrm(aUV + float2(e, 0.0)) - nrm(aUV - float2(e, 0.0))) / (2.0 * e);
    float3 Nv = (nrm(aUV + float2(0.0, e)) - nrm(aUV - float2(0.0, e))) / (2.0 * e);
    float best = 1e30;
    for (int k = 0; k < 16; k++) {
      float a = float(k) * 3.14159265 / 16.0;
      float3 d = cos(a) * t0 + sin(a) * b0;
      float2 w = PINV(d);
      float m = length(w.x * Nu + w.y * Nv);
      if (m < best) { best = m; d0 = d; }
    }
  }
  float a = (aRnd.y - 0.5) * u.jitter * 3.14159265;
  float3 T = cos(a) * d0 + sin(a) * cross(N, d0);
  float3 B = cross(N, T);
  float hl = 0.5 * u.len * (0.75 + 0.5 * aRnd.z);
  float hw = 0.5 * u.wid * (0.7 + 0.6 * aRnd.w);
  float2 uvT = PINV(T) * hl, uvB = PINV(B) * hw;
  float m = max(length(uvT), length(uvB));
  if (m > 0.3) { uvT *= 0.3 / m; uvB *= 0.3 / m; }
  float2 uv = aUV + off + q.x * uvT + q.y * uvB;
  o.N = N; o.T = T; o.B = B; o.P = Pa; o.q = q;
  o.misc = float2(aRnd.x + aRnd.w * 7.0, hw / hl);
  // one colour per stroke: local colour at the anchor, nudged in value and temperature, with the odd accent touch
  float r1 = fract(aRnd.x * 53.7 + aRnd.y * 11.3), r2 = fract(aRnd.z * 91.1 + aRnd.w * 29.9), r3 = fract(aRnd.y * 71.3 + aRnd.z * 17.7);
  float3 col = objColor(Pc, u);
  if (r3 < 0.12 * u.var) col = mix(col, u.c2.xyz, 0.55);
  col *= 1.0 + 0.3 * u.var * (r1 - 0.5);
  col *= mix(float3(1.0), r2 > 0.5 ? float3(1.12, 1.0, 0.84) : float3(0.86, 0.98, 1.16), u.var * abs(r2 - 0.5) * 1.2);
  o.col = col;
  o.pos = uvPos(uv);
  return o;
#undef nrm
#undef pos
#undef PINV
}
constant float BR = 6.0;
static float hash1(float n) { return fract(sin(n) * 43758.5453123); }
static float hash2(float2 p) { return fract(sin(dot(p, float2(127.1, 311.7))) * 43758.5453123); }
static float vnoise(float x) { float i = floor(x), f = fract(x); f = f * f * (3.0 - 2.0 * f); return mix(hash1(i), hash1(i + 1.0), f); }
static float vnoise2(float2 p) {
  float2 i = floor(p), f = fract(p); f = f * f * (3.0 - 2.0 * f);
  return mix(mix(hash2(i), hash2(i + float2(1, 0)), f.x), mix(hash2(i + float2(0, 1)), hash2(i + float2(1, 1)), f.x), f.y);
}
static float height(float2 q, float seed) { return vnoise2(float2(q.y * BR + seed * 37.0, q.x * 1.3 + seed * 11.0)); }
fragment PaintFrag fsStroke(StrokeOut in [[stage_in]], constant ObjU& u [[buffer(0)]]) {
  float seed = in.misc.x, s = in.q.x, t = in.q.y;
  float endS = 1.0 - 0.33 * vnoise(t * BR + seed * 91.0);
  float sn = abs(s) / endS;
  float body = 1.0 - smoothstep(1.0 - u.soft, 1.0, sn);
  float halfw = mix(1.0, sqrt(max(1.0 - sn * sn, 0.0)), 0.6);
  float side = 1.0 - smoothstep(1.0 - u.soft, 1.0, abs(t) / max(halfw, 1e-3));
  float h = height(in.q, seed);
  float a = body * side * mix(1.0, smoothstep(0.25, 0.6, h + (1.0 - sn) * 0.35), u.dry);
  if (a < 0.003) discard_fragment();
  float3 N = in.N;
  if (u.relief > 0.0) {
    const float e = 0.02;
    float dhs = (height(in.q + float2(e, 0.0), seed) - h) / e, dht = (height(in.q + float2(0.0, e), seed) - h) / e;
    N = normalize(N - u.relief / BR * (dhs * in.misc.y * in.T + dht * in.B));
  }
  PaintFrag o;
  o.n = float4(N * 0.5 + 0.5, a);
  o.c = float4(in.col * (1.0 + 0.12 * u.var * (h - 0.5)), a);
  o.p = float4((in.P - u.bbMin.xyz) / u.bbSize.xyz, a);
  return o;
}

// ── 3) light the scene from the painted maps ──
struct MeshOut { float4 pos [[position]]; float3 wpos; float3 nrm; float2 uv; float2 ao; };
vertex MeshOut vsMesh(uint vid [[vertex_id]], const device MeshV* V [[buffer(0)]], constant SceneU& S [[buffer(1)]], constant MeshU& M [[buffer(2)]]) {
  MeshV v = V[vid]; MeshOut o;
  float4 w = M.model * float4(float3(v.pos), 1.0);
  o.wpos = w.xyz; o.nrm = float3x3(M.model[0].xyz, M.model[1].xyz, M.model[2].xyz) * float3(v.nrm); o.uv = float2(v.uv); o.ao = float2(v.ao);
  o.pos = S.mvp * w;
  return o;
}
// Analytic soft shadow of a sphere (after Inigo Quilez).
static float sphShadow(float3 ro, float3 rd, float4 s, float k) {
  float3 oc = ro - s.xyz; float b = dot(oc, rd), c = dot(oc, oc) - s.w * s.w, h = b * b - c;
  float d = -s.w + sqrt(max(0.0, s.w * s.w - h)), t = -b - sqrt(max(0.0, h));
  return t < 0.0 ? 1.0 : smoothstep(0.0, 1.0, k * d / t);
}
fragment float4 fsMesh(MeshOut in [[stage_in]], constant SceneU& S [[buffer(1)]], constant MeshU& M [[buffer(2)]],
                       constant float4* sph [[buffer(3)]], constant float4* sphCol [[buffer(4)]],
                       texture2d<float> tN [[texture(0)]], texture2d<float> tC [[texture(1)]], texture2d<float> tP [[texture(2)]],
                       sampler smMip [[sampler(0)]], sampler sm [[sampler(1)]]) {
  float3x3 m3 = float3x3(M.model[0].xyz, M.model[1].xyz, M.model[2].xyz);
  float3 Ng = normalize(in.nrm);
  float flip = (M.two > 0.5 && dot(Ng, S.cam.xyz - in.wpos) < 0.0) ? -1.0 : 1.0;      // cloth is seen from both sides
  float3 N = flip * normalize(mix(Ng, m3 * (tN.sample(smMip, in.uv).xyz * 2.0 - 1.0), S.paint));
  float3 alb = pow(tC.sample(smMip, in.uv).rgb, float3(2.2));
  float3 Pp = mix(in.wpos, (M.model * float4(M.bbMin.xyz + tP.sample(sm, in.uv).xyz * M.bbSize.xyz, 1.0)).xyz, S.posQ * S.paint);   // the stroke's anchor position
  float3 L = normalize(S.light.xyz);
  float sh = in.ao.y, ao = mix(1.0, in.ao.x, S.ao * 0.8);              // in.ao: creases and self-shadow of cloth
  float3 bounce = float3(0.0);
  // Every object is stood in for by a few spheres. Each one casts a soft shadow, occludes the sky,
  // and - being lit itself - throws its own colour back onto whatever faces it.
  // (the same sums as the web page's loop, with the terms that are exactly zero or one skipped)
  int o0 = M.own0, o1 = M.own0 + M.ownN;
  for (int j = 0; j < S.numSph; j++) {
    if (j >= o0 && j < o1) continue;
    float4 Sp = sph[j];
    float3 d = Sp.xyz - Pp; float l2 = dot(d, d), dL = dot(d, L), dN = dot(N, d), r2 = Sp.w * Sp.w;
    if (dL > 0.0) {                                                                // in front of me, towards the light: it may shade me
      float perp2 = max(l2 - dL * dL, 0.0);
      if (perp2 < r2 || S.shK * (sqrt(perp2) - Sp.w) < dL) sh = min(sh, sphShadow(Pp, L, Sp, S.shK));
    }
    if (dN > 0.0) {                                                                // in the half of the world I face
      float l = sqrt(l2);
      float ff = r2 / max(l2, r2) * (dN / l);                                      // how much of my view it fills
      ao *= 1.0 - min(S.ao * ff, 0.95);
      float e = max(-dL / l, 0.0) * 0.85 + 0.15;                                   // how lit its near side is
      bounce += sphCol[j].xyz * e * ff;
    }
  }
  float ndl = max(dot(N, L), 0.0);
  float3 key = S.key.xyz * ndl * sh * mix(1.0, in.ao.x, 0.8 * M.two);
  float3 sky = S.sky.xyz * (0.6 + 0.4 * N.y) * ao;
  float3 ground = M.ground.xyz * S.key.xyz * max(L.y, 0.0) * (0.5 - 0.5 * N.y) * 0.2 * mix(1.0, ao, 0.5);   // light coming back up off the cloth / table
  float3 ind = (bounce * S.key.xyz * 0.9 + ground) * S.bounce;
  float3 col;
  if (S.display == 1) col = alb;
  else if (S.display == 2) col = ind * 2.5;
  else if (S.display == 3) col = 0.5 * (key + sky + ind);
  else if (S.display == 4) return float4(N * 0.5 + 0.5, M.id);
  else {
    col = alb * (key + sky + ind);
    float3 H = normalize(L + normalize(S.cam.xyz - in.wpos));
    col += M.spec * pow(max(dot(N, H), 0.0), 40.0) * sh * S.key.xyz * 0.3;
  }
  if (S.display != 1) col *= S.expo;
  float lum = dot(col, float3(0.2126, 0.7152, 0.0722));
  col = max(mix(float3(lum), col, S.sat), 0.0);
  col = clamp(col * (2.51 * col + 0.03) / (col * (2.43 * col + 0.59) + 0.14), 0.0, 1.0);
  return float4(pow(col, float3(1.0 / 2.2)), M.id);
}

// ── 4) finish ──
static float vn(float2 p) {
  float2 i = floor(p), f = fract(p); f = f * f * (3.0 - 2.0 * f);
  return mix(mix(hash2(i), hash2(i + float2(1, 0)), f.x), mix(hash2(i + float2(0, 1)), hash2(i + float2(1, 1)), f.x), f.y);
}
struct PostOut { float4 pos [[position]]; };
vertex PostOut vsPost(uint vid [[vertex_id]]) { float2 p = float2(float((vid << 1) & 2), float(vid & 2)); PostOut o; o.pos = float4(p * 2 - 1, 0, 1); return o; }
fragment float4 fsPost(PostOut in [[stage_in]], texture2d<float> scene [[texture(0)]], sampler sm [[sampler(0)]], constant PostU& u [[buffer(0)]]) {
  // worked out in the web page's coordinates (origin bottom left), sampled in Metal's (origin top left)
  float2 fc = float2(in.pos.x, u.res.y - in.pos.y);
  float2 px = fc / u.px;                                            // points, so the look is independent of the display
  float2x2 R = float2x2(float2(0.80, 0.60), float2(-0.60, 0.80));
  float2 q = R * px;
  float2 w = float2(vn(q * float2(0.035, 0.11)) + 0.5 * vn(q * float2(0.09, 0.3) + 9.0), vn(q * float2(0.035, 0.11) + 41.0) + 0.5 * vn(q * float2(0.09, 0.3) + 77.0)) - 0.75;
  float2 uv = fc / u.res + w * u.wobble * u.px / u.res;
#define at(g) scene.sample(sm, float2((g).x, 1.0 - (g).y))
  float4 c = at(uv);
  float r = u.lineW * u.px * (0.45 + 1.1 * vn(px * 0.02 + 5.0));
  float e = 0.0;
  for (int k = 0; k < 8; k++) {
    float a = float(k) * 0.7853982;
    float id = at(uv + float2(cos(a), sin(a)) * r / u.res).a;
    e += step(0.006, abs(id - c.a));
  }
  e = smoothstep(0.0, 0.6, e / 8.0) * smoothstep(0.22, 0.5, vn(px * 0.03 + 17.0) + 0.25);
  float3 col = mix(c.rgb, float3(0.08, 0.12, 0.30), e * u.outline);
  float g = vn(px * 0.9) * 0.6 + vn(px * 0.31 + 3.0) * 0.4;
  col *= 1.0 + (g - 0.5) * u.grain;
  return float4(col, 1.0);
#undef at
}
