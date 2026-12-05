// The window: a Metal view of the table, and a panel with the cupboard and the settings.
#import <Cocoa/Cocoa.h>
#import <MetalKit/MetalKit.h>
#import <QuartzCore/QuartzCore.h>
#import <ImageIO/ImageIO.h>
#import <UniformTypeIdentifiers/UniformTypeIdentifiers.h>
#include "sim.h"
#include "sound.h"
#include "render.h"
#include "par.h"
#include <random>

bool par::enabled = true;

static NSColor* rgb(int hex, double a = 1) { return [NSColor colorWithSRGBRed:((hex >> 16) & 255) / 255.0 green:((hex >> 8) & 255) / 255.0 blue:(hex & 255) / 255.0 alpha:a]; }
#define C_PANEL rgb(0x211f1e)
#define C_LINE rgb(0x35312e)
#define C_INK rgb(0xe9e3d8)
#define C_DIM rgb(0x9a9187)
#define C_ACC rgb(0xe0a458)
static const double PANEL_W = 310;
// The portrait build (make vertical): a 9:16 window - a painting, the table set up after it, and the panel under them.
#ifndef PORTRAIT
#define PORTRAIT 0
#endif
static bool portrait = PORTRAIT;
static NSImage* painting = nil;
static NSString* paintingName = @"panier_de_pommes";     // (ref/panier_de_pommes.jpg, copied into the app)

// ── the vertical build's heading: edit these freely (then make vertical) ──
static NSString* const HEAD_TITLE = @"Cézanne's Table";
static NSString* const HEAD_ABOUT = @"painted normals + XPBD physics + procedural ASMR sounds";
static NSString* const HEAD_LINK = @"github.com/LingDong-/cezanne-table";
static NSString* const HEAD_WORK = @"Le Panier de pommes";          // under the painting: its title, in italics,
static NSString* const HEAD_BY = @"Paul Cézanne, c. 1893";          // then who painted it and when

// ───────────────────────────── the settings ─────────────────────────────
// dirty: 0 = shading only, 1 = re-bake strokes, 2 = re-scatter strokes + bake, 3 = reallocate maps + everything
enum Kind { GROUP, SELECT, RANGE, CHECK, BUTTON };
struct Spec {
  std::string id, label; Kind kind; double mn = 0, mx = 1, step = 0.01; int dirty = 0; std::string hint; bool open = false;
  double* num = nullptr; bool* flag = nullptr; std::string* str = nullptr;
  std::vector<std::pair<std::string, std::string>> options; std::function<void()> on;
};
static std::vector<Spec> SPECS;
static std::string frameRate = "auto";
static bool autoSlow = false;                  // (auto: dropped to 60 because frames were not keeping up)
static void applyFrameRate();
static void buildSpecs() {
  auto G = [](const char* name, bool open) { Spec s; s.kind = GROUP; s.label = name; s.open = open; SPECS.push_back(s); };
  auto R = [](const char* id, const char* label, double mn, double mx, double step, double* v, int dirty = 0, const char* hint = "", std::function<void()> on = nullptr) {
    Spec s; s.id = id; s.label = label; s.kind = RANGE; s.mn = mn; s.mx = mx; s.step = step; s.num = v; s.dirty = dirty; s.hint = hint; s.on = on; SPECS.push_back(s); };
  auto C = [](const char* id, const char* label, bool* v, int dirty = 0, std::function<void()> on = nullptr, const char* hint = "") {
    Spec s; s.id = id; s.label = label; s.kind = CHECK; s.flag = v; s.dirty = dirty; s.on = on; s.hint = hint; SPECS.push_back(s); };
  auto S = [](const char* id, const char* label, std::string* v, std::vector<std::pair<std::string, std::string>> opts, int dirty = 0, std::function<void()> on = nullptr) {
    Spec s; s.id = id; s.label = label; s.kind = SELECT; s.str = v; s.options = opts; s.dirty = dirty; s.on = on; SPECS.push_back(s); };
  auto B = [](const char* id, const char* label, std::function<void()> on) { Spec s; s.id = id; s.label = label; s.kind = BUTTON; s.on = on; SPECS.push_back(s); };
  std::vector<std::pair<std::string, std::string>> sceneOpts, wallOpts;
  for (auto& s : scenes()) sceneOpts.push_back({s.name, s.name});
  for (auto& w : walls()) wallOpts.push_back({w.first, w.first});

  G("Table", true);
  S("scene", "Arrangement", &P.scene, sceneOpts, 0, [] { loadScene(P.scene); });
  S("wall", "Wall", &P.wall, wallOpts, 0, [] { onWall(P.wall); });
  R("bend", "Cloth stiffness", 0, 1, 0.01, &P.bend, 0, "", [] { PHY.bend = P.bend; wakeAll(); });
  R("memory", "Crease memory", 0, 1, 0.01, &P.memory, 0, "How quickly the linen takes the shape it is left in, so folds you make stay made.", [] { PHY.memory = P.memory; });
  C("better", "Thick cloth", &PHY.betterSelf, 0, [] { wakeAll(); }, "Gives cloth a little thickness, so its folds, cloth put down on it and cloth held in the hand do not slip through. The arrangements still lay out as in the web version. Off: exactly as the web version.");
  C("pause", "Freeze physics", &P.pause);
  B("bump", "Bump the table", [] { bumpTable(); });
  B("clear", "Clear the table", [] { clearAll(); });

  G("Sound", true);
  C("sound", "Sound", &P.sound, 0, [] { SND_enable(P.sound); });
  R("vol", "Volume", 0, 1.25, 0.01, &P.vol, 0, "", [] { SND_set(); });
  R("room", "Room", 0, 1, 0.01, &P.room, 0, "How much of the room is heard around the table. Nothing is recorded: every knock, ring, rumble and rustle is worked out from the collision that caused it. Best on headphones.", [] { SND_set(); });

  G("View", false);
  S("display", "Display", &P.display, {{"final", "Finished painting"}, {"albedo", "Painted local colour only"}, {"bounce", "Bounced colour only (boosted)"}, {"light", "Light without local colour"}, {"normals", "Painted normals"}});
  R("paint", "Painterliness", 0, 1, 0.01, &P.paint, 0, "0 = ordinary smooth normals, 1 = fully brushstroke-sampled normals.");
  S("fps", "Frame rate", &frameRate, {{"auto", "Smooth (120 when it can)"}, {"120", "As the display allows"}, {"60", "60 per second"}}, 0, [] { applyFrameRate(); });

  G("Brushwork", false);
  R("size", "Stroke size", 0.4, 2.5, 0.05, &P.size, 2);
  R("coverage", "Coverage", 1, 7, 0.1, &P.coverage, 2);
  R("diag", "Parallel hatching", 0, 1, 0.01, &P.diag, 1, "Share of strokes laid as parallel diagonal hatching; the rest follow each object's form.");
  R("diagAng", "Hatching angle°", -90, 90, 1, &P.diagAng, 1);
  R("jitter", "Direction jitter", 0, 1, 0.01, &P.jitter, 1);
  R("colVar", "Colour variation", 0, 1.5, 0.01, &P.colVar, 1, "Per-stroke shifts in value and warm/cool temperature, plus accent touches.");
  R("soft", "Edge softness", 0.02, 1, 0.01, &P.soft, 1);
  R("dry", "Dry brush", 0, 1, 0.01, &P.dry, 1);
  R("relief", "Bristle relief", 0, 1.5, 0.01, &P.relief, 1);
  R("posQ", "Patchy shadows", 0, 1, 0.01, &P.posQ, 0, "Shadows and bounce are evaluated at each stroke's anchor position, so their edges break into strokes too.");
  B("reseed", "Repaint (new strokes)", [] { paintSeed = std::random_device()() % 1000000000u; dirtyLevel = std::max(dirtyLevel, 2); });

  G("Light & colour", false);
  R("lightAz", "Light azimuth°", -180, 180, 1, &P.lightAz);
  R("lightEl", "Light elevation°", 5, 89, 1, &P.lightEl);
  C("sway", "Slowly move light", &P.sway);
  R("key", "Key light", 0, 5, 0.05, &P.key);
  R("warm", "Light warmth", 0, 1, 0.01, &P.warm);
  R("amb", "Cool sky fill", 0, 2, 0.01, &P.amb);
  R("cool", "Fill coolness", 0, 1, 0.01, &P.cool);
  R("bounce", "Colour bleeding", 0, 5, 0.05, &P.bounce, 0, "Light bounced between objects, the cloth and the table. Physically ≈1; painters exaggerate it.");
  R("ao", "Contact shading", 0, 1.5, 0.01, &P.ao);
  R("shK", "Shadow sharpness", 1.5, 30, 0.5, &P.shK);
  R("sat", "Saturation", 0.4, 1.8, 0.01, &P.sat);
  R("expo", "Exposure", 0.3, 2, 0.01, &P.expo);

  G("Finish", false);
  R("outline", "Blue contours", 0, 1, 0.01, &P.outline);
  R("lineW", "Contour width", 0.5, 6, 0.1, &P.lineW);
  R("wobble", "Edge wobble (px)", 0, 10, 0.1, &P.wobble);
  R("grain", "Canvas grain", 0, 0.4, 0.01, &P.grain);
  S("quality", "Map resolution", &P.quality, {{"0.5", "Low"}, {"1", "Medium"}, {"1.5", "High"}, {"2", "Very high"}}, 3);
}
static std::string fmt(double v, double step) { char b[32]; if (step >= 1) snprintf(b, 32, "%g", v); else snprintf(b, 32, "%.2f", v); return b; }

// ───────────────────────────── views ─────────────────────────────
@class Canvas;
static Canvas* canvas; static NSScrollView* panelScroll; static NSWindow* window;
static NSScrollView* panelScroll2;                      // (portrait: the settings, beside the cupboard)
static NSImageView *paintingView, *overlayView;         // (portrait: the painting, and the same over the table to compare)
static NSView* guiBox;
static NSTextField *headTitle, *headAbout, *headLink, *headCaption;   // (portrait: the heading)
static NSTextField *sayLabel, *sndLabel, *helpLabel, *statsLabel;
static bool showStats = false, panelHidden = false;
static double gpuMs = 0; static int stressExtra = 0, stressCloths = 0;

static NSTextField* label(NSString* s, NSColor* c, double size, NSFontWeight w = NSFontWeightRegular) {
  NSTextField* t = [NSTextField labelWithString:s]; t.textColor = c; t.font = [NSFont systemFontOfSize:size weight:w];
  t.lineBreakMode = NSLineBreakByTruncatingTail; return t;
}
static NSTextField* wrapLabel(NSString* s, NSColor* c, double size, double width) {
  NSTextField* t = [NSTextField wrappingLabelWithString:s]; t.textColor = c; t.font = [NSFont systemFontOfSize:size];
  t.preferredMaxLayoutWidth = width; t.selectable = NO;
  NSSize sz = [t.cell cellSizeForBounds:NSMakeRect(0, 0, width, 1e4)]; [t setFrameSize:NSMakeSize(width, sz.height)];
  return t;
}
static NSShadow* textShadow(double blur, double a) { NSShadow* s = [NSShadow new]; s.shadowColor = [NSColor colorWithWhite:0 alpha:a]; s.shadowBlurRadius = blur; s.shadowOffset = NSMakeSize(0, -1); return s; }

static void sayMsg(NSString* msg) {
  sayLabel.stringValue = msg; [sayLabel sizeToFit]; sayLabel.alphaValue = 1;
  static int token = 0; int my = ++token;
  dispatch_after(dispatch_time(DISPATCH_TIME_NOW, (int64_t)(2.6 * NSEC_PER_SEC)), dispatch_get_main_queue(), ^{
    if (my != token) return;
    [NSAnimationContext runAnimationGroup:^(NSAnimationContext* c) { c.duration = 0.4; sayLabel.animator.alphaValue = 0; }];
  });
}

// A point in the canvas, from the top left, in points.
static NSPoint canvasPoint(NSEvent* e);
static NSString* shotPath = nil; static int shotFrame = 90; static bool shotQuit = true;     // screenshots: --shot file.png --frames N
static double shotAfter = 0, startTime = 0; static const char* dumpPath = nullptr;     // (--dump state.json at the shot)                                                   // (or --after seconds, in real time)

// ── scripted hands, for trying things out without a mouse: --script tug|carry ──
// They go through the same picking and carrying as the mouse does, at points on the screen.
static std::string script;
static bool project(const double* p, double* cx, double* cy) {      // a point in the room → points in the view
  Basis B = camBasis(); double d[3] = {p[0] - B.e[0], p[1] - B.e[1], p[2] - B.e[2]};
  double x = d[0] * B.r[0] + d[1] * B.r[1] + d[2] * B.r[2], y = d[0] * B.u[0] + d[1] * B.u[1] + d[2] * B.u[2], z = d[0] * B.f[0] + d[1] * B.f[1] + d[2] * B.f[2];
  if (z <= 0) return false;
  double t = std::tan(FOVY / 2); *cx = (x / z / (t * viewW / viewH) + 1) / 2 * viewW; *cy = (1 - y / z / t) / 2 * viewH; return true;
}
static void runScript(int frame) {
  static double sx, sy; static bool on = false;
  auto press = [&](const double* p, bool right) {
    if (!project(p, &sx, &sy)) return;
    double ro[3], rd[3]; rayAt(sx, sy, ro, rd); Hit h;
    if (pick(ro, rd, &h)) { startCarry(h, sx, sy, right && h.body, right ? 0.12 : 0, right); on = true; }
  };
  auto drag = [&](double dx, double dy, bool shift = false) { if (on && carry) moveCarry(sx + dx, sy + dy, shift); };
  auto release = [&] { if (on) { endCarry(); on = false; } };
  if (script == "tug" && !PHY.cloths.empty()) {
    // take the near left corner of the first cloth, lift it and lay it over the far side, then the near right one
    Cloth* c = PHY.cloths[0];
    int f = frame - 200; if (f < 0) return;
    int corner = f < 220 ? c->nx * (c->ny - 1) : c->n - 1;
    int g = f < 220 ? f : f - 220;
    if (g == 0) { double p[3] = {c->x[corner * 3], c->x[corner * 3 + 1], c->x[corner * 3 + 2]}; press(p, false); if (carry) carry->lift = 0.16; }
    if (g > 0 && g <= 100) { double t = g / 100.0; if (carry) carry->lift = 0.16 + 0.9 * std::sin(PI * t); drag((f < 220 ? 1 : -1) * 260 * sstep(0, 1, t), -170 * sstep(0, 1, t)); aimCarry(); }
    if (g == 120) release();
  } else if (script == "carry" && !PHY.bodies.empty()) {
    // pick up the fourth thing, carry it about, turn it, pin it in the air; then take another away
    if (frame == 400) { Body* b = PHY.bodies[std::min<size_t>(3, PHY.bodies.size() - 1)]; press(b->pos, false); }
    if (frame > 400 && frame < 520) drag(200 * std::sin((frame - 400) / 40.0), -60 - 40 * std::cos((frame - 400) / 30.0));
    if (frame > 430 && frame < 480) keyDown[(int)'e'] = true; else keyDown[(int)'e'] = false;
    if (frame == 500 && carry) { carry->lift = 0.8; carry->pin = true; aimCarry(); }
    if (frame == 540) release();
    if (frame == 560 && PHY.bodies.size() > 6) { Body* b = PHY.bodies[6]; press(b->pos, true); }
    if (frame > 560 && frame < 600) drag((frame - 560) * 3.0, 0);
    if (frame == 600 && carry && carry->body) { removeBody(carry->body); on = false; }
  }
}
static bool overCanvas(NSEvent* e);

static void syncPanel();

// ── the canvas ──
@interface Canvas : MTKView <MTKViewDelegate>
- (void)refreshCursor;
@end
@implementation Canvas {
  struct Drag { bool on; double x, y; bool light; } drag;
  id<MTLCommandQueue> queue; dispatch_semaphore_t inFlight;
  double last, acc; int frames; double physMs, fps, fpsT; int fpsN; double cpuMs, slowSince, missT; int missed;
}
- (instancetype)initWithFrame:(NSRect)f device:(id<MTLDevice>)d {
  self = [super initWithFrame:f device:d];
  self.delegate = self; self.colorPixelFormat = MTLPixelFormatBGRA8Unorm; self.framebufferOnly = NO;
  self.preferredFramesPerSecond = 120; self.colorspace = CGColorSpaceCreateWithName(kCGColorSpaceSRGB);
  queue = [d newCommandQueue]; inFlight = dispatch_semaphore_create(3); last = -1; acc = 0; drag.on = false;
  return self;
}
- (BOOL)acceptsFirstResponder { return YES; }
- (BOOL)acceptsFirstMouse:(NSEvent*)e { return YES; }
- (void)resetCursorRects { [self addCursorRect:self.bounds cursor:carry ? NSCursor.closedHandCursor : NSCursor.openHandCursor]; }
- (void)refreshCursor { [self.window invalidateCursorRectsForView:self]; }
- (void)down:(NSEvent*)e right:(bool)right {
  [self.window makeFirstResponder:self];
  NSPoint p = canvasPoint(e); double ro[3], rd[3]; rayAt(p.x, p.y, ro, rd);
  bool shift = e.modifierFlags & NSEventModifierFlagShift; Hit hit; bool got = !shift && pick(ro, rd, &hit);
  if (got && right && hit.body) startCarry(hit, p.x, p.y, true, 0.12, true);
  else if (got && !right) startCarry(hit, p.x, p.y, false, 0, false);
  else { drag.on = true; drag.x = p.x; drag.y = p.y; drag.light = shift || right; }
  [self refreshCursor];
}
- (void)move:(NSEvent*)e {
  NSPoint p = canvasPoint(e);
  if (carry) { moveCarry(p.x, p.y, e.modifierFlags & NSEventModifierFlagShift); return; }
  if (!drag.on) return;
  double dx = p.x - drag.x, dy = p.y - drag.y; drag.x = p.x; drag.y = p.y;
  if (drag.light) {
    double az = P.lightAz + dx * 0.5; az = std::fmod(std::fmod(az + 180, 360) + 360, 360) - 180;
    P.lightAz = jsround(az); P.lightEl = jsround(std::min(89.0, std::max(5.0, P.lightEl - dy * 0.5)));
    P.sway = false; syncPanel();
  } else { cam.az = std::min(1.1, std::max(-1.1, cam.az - dx * 0.006)); cam.el = std::min(1.2, std::max(0.03, cam.el + dy * 0.006)); }
}
- (void)up { drag.on = false; endCarry(); [self refreshCursor]; }
- (void)mouseDown:(NSEvent*)e { [self down:e right:(e.modifierFlags & NSEventModifierFlagControl) != 0]; }
- (void)rightMouseDown:(NSEvent*)e { [self down:e right:true]; }
- (void)mouseDragged:(NSEvent*)e { [self move:e]; }
- (void)rightMouseDragged:(NSEvent*)e { [self move:e]; }
- (void)mouseUp:(NSEvent*)e { [self up]; }
- (void)rightMouseUp:(NSEvent*)e { [self up]; }
- (void)scrollWheel:(NSEvent*)e {
  double dy = -e.scrollingDeltaY * (e.hasPreciseScrollingDeltas ? 1 : 40);      // as a browser's wheel deltaY
  if (carry) { carry->lift = std::min(3.5, std::max(-0.5, carry->lift - dy * 0.0022)); aimCarry(); }
  else cam.dist = std::min(14.0, std::max(2.5, cam.dist * std::exp(dy * 0.001)));
}
- (void)magnifyWithEvent:(NSEvent*)e { cam.dist = std::min(14.0, std::max(2.5, cam.dist * std::exp(-e.magnification))); }

- (void)mtkView:(MTKView*)v drawableSizeWillChange:(CGSize)size {}
- (void)drawInMTKView:(MTKView*)v {
  viewW = self.bounds.size.width; viewH = self.bounds.size.height;
  double now = CACurrentMediaTime(), DT = 1.0 / 60, frame = 1.0 / std::max(30, (int)self.preferredFramesPerSecond), cpu0 = now;
  double rawDt = last < 0 ? 0 : now - last, dtR = std::min(0.1, rawDt); last = now;
  if (std::fabs(dtR - frame) < 0.25 * frame) dtR = frame;     // a steady display: whole frames (a step every frame at 60, every other at 120)
  if (shotPath && !shotAfter) dtR = DT;                       // (screenshots: exactly one step a frame)
  if (!startTime) startTime = now;
  if (!script.empty()) runScript(frames);
  if (!P.pause) {
    acc += dtR; int n = 0; double t0 = CACurrentMediaTime();
    while (acc >= DT - 1e-9 && n < 2) { simStep(); acc -= DT; n++; }
    if (acc > DT) acc = 0;
    if (n) physMs = physMs * 0.9 + 100 * (CACurrentMediaTime() - t0) / n;
  }
  fpsN++; if (now - fpsT > 0.5) { fps = fpsN / (now - fpsT); fpsN = 0; fpsT = now; }
  if (showStats) {
    GfxStats g = gfxStats();
    statsLabel.stringValue = [NSString stringWithFormat:@"%.0f fps · physics %.1f ms · gpu %.1f ms · %d things, %d cloths · %d repaints",
      fps, physMs, gpuMs, (int)PHY.bodies.size(), (int)PHY.cloths.size(), g.bakes];
    [statsLabel sizeToFit]; NSRect f = statsLabel.frame; f.origin = NSMakePoint(self.bounds.size.width - f.size.width - 12, self.bounds.size.height - f.size.height - 8); statsLabel.frame = f;
  }
  dispatch_semaphore_wait(inFlight, DISPATCH_TIME_FOREVER);
  id<MTLCommandBuffer> cb = [queue commandBuffer];
  __block dispatch_semaphore_t sem = inFlight;
  [cb addCompletedHandler:^(id<MTLCommandBuffer> c) {
    double g = (c.GPUEndTime - c.GPUStartTime) * 1000; dispatch_async(dispatch_get_main_queue(), ^{ gpuMs = gpuMs * 0.9 + g * 0.1; });
    dispatch_semaphore_signal(sem);
  }];
  id<CAMetalDrawable> d = self.currentDrawable;
  if (d) {
    gfxFrame(cb, d.texture, self.window.backingScaleFactor, now, P.pause ? 1.0 : std::min(1.0, acc / DT));
    [self maybeShot:cb texture:d.texture];
    [cb presentDrawable:d];
  }
  [cb commit];
  frames++;
  // auto frame rate: 120 while frames keep coming on time, else a steady 60 (and try 120 again when there is room)
  double cpu = (CACurrentMediaTime() - cpu0) * 1000; cpuMs = std::max(cpu, cpuMs * 0.97);
  if (frameRate == "auto" && frames > 30 && !(shotPath && !shotAfter)) {
    if (!autoSlow) {
      if (rawDt > 1.6 * frame) missed++;
      if (now - missT > 1) { if (missed >= 3) { autoSlow = true; applyFrameRate(); slowSince = now; } missed = 0; missT = now; }
    } else if (now - slowSince > 5) {
      if (std::max(cpuMs, gpuMs) < 6.0) { autoSlow = false; applyFrameRate(); missed = 0; missT = now; } else slowSince = now;
    }
  }
}
- (void)maybeShot:(id<MTLCommandBuffer>)cb texture:(id<MTLTexture>)t {
  if (!shotPath || (shotAfter ? CACurrentMediaTime() - startTime < shotAfter : frames != shotFrame)) return;
  int w = (int)t.width, h = (int)t.height;
  id<MTLBuffer> buf = [t.device newBufferWithLength:(size_t)w * h * 4 options:MTLResourceStorageModeShared];
  id<MTLBlitCommandEncoder> b = [cb blitCommandEncoder];
  [b copyFromTexture:t sourceSlice:0 sourceLevel:0 sourceOrigin:MTLOriginMake(0, 0, 0) sourceSize:MTLSizeMake(w, h, 1) toBuffer:buf destinationOffset:0 destinationBytesPerRow:w * 4 destinationBytesPerImage:(size_t)w * h * 4];
  [b endEncoding];
  NSString* path = shotPath; shotPath = nil;
  fprintf(stderr, "shot at frame %d: sim time %.2f s, %zu things, %zu cloths, pause %d; %s\n", frames, simT, PHY.bodies.size(), PHY.cloths.size(), (int)P.pause, SND_status().c_str());
  if (dumpPath) dumpState(dumpPath);
  [cb addCompletedHandler:^(id<MTLCommandBuffer>) {
    dispatch_async(dispatch_get_main_queue(), ^{ [self writeShot:path buffer:buf w:w h:h]; if (shotQuit) [NSApp terminate:nil]; });
  }];
}
- (void)writeShot:(NSString*)path buffer:(id<MTLBuffer>)buf w:(int)w h:(int)h {
  // the whole window, layered by hand: what AppKit draws (panel, background, heading), the Metal image, the painting, and
  // the labels over the table (AppKit's cache leaves out the Metal image and the pictures). tool/vshot.sh takes the real one.
  NSView* root = self.window.contentView; double s = self.window.backingScaleFactor;
  int W = (int)(root.bounds.size.width * s), H = (int)(root.bounds.size.height * s);
  CGColorSpaceRef cs = CGColorSpaceCreateWithName(kCGColorSpaceSRGB);
  CGContextRef ctx = CGBitmapContextCreate(nullptr, W, H, 8, W * 4, cs, kCGImageAlphaPremultipliedFirst | kCGBitmapByteOrder32Little);
  auto rectOf = [&](NSView* v) { NSRect f = [v convertRect:v.bounds toView:root]; return CGRectMake(f.origin.x * s, f.origin.y * s, f.size.width * s, f.size.height * s); };
  auto drawView = [&](NSView* v) {
    NSBitmapImageRep* rep = [v bitmapImageRepForCachingDisplayInRect:v.bounds]; [v cacheDisplayInRect:v.bounds toBitmapImageRep:rep];
    CGContextDrawImage(ctx, rectOf(v), rep.CGImage);
  };
  for (NSView* v in @[statsLabel, sayLabel, helpLabel, sndLabel]) v.needsDisplay = YES;
  [root displayIfNeeded];
  CGContextSetFillColorWithColor(ctx, self.window.backgroundColor.CGColor); CGContextFillRect(ctx, CGRectMake(0, 0, W, H));
  drawView(root);
  CGDataProviderRef dp = CGDataProviderCreateWithData(nullptr, buf.contents, (size_t)w * h * 4, nullptr);
  CGImageRef img = CGImageCreate(w, h, 8, 32, w * 4, cs, kCGImageAlphaNoneSkipFirst | kCGBitmapByteOrder32Little, dp, nullptr, false, kCGRenderingIntentDefault);
  CGContextDrawImage(ctx, rectOf(self), img);
  for (NSImageView* v in @[paintingView ?: [NSNull null], overlayView ?: [NSNull null]]) {
    if ((id)v == [NSNull null] || v.hidden || !v.image) continue;
    CGImageRef p = [v.image CGImageForProposedRect:nullptr context:nil hints:nil];
    CGContextSetAlpha(ctx, v.alphaValue); CGContextDrawImage(ctx, rectOf(v), p); CGContextSetAlpha(ctx, 1);
  }
  for (NSView* v in @[statsLabel, sayLabel, helpLabel, sndLabel]) if (!v.hidden && v.alphaValue > 0) drawView(v);
  CGImageRef out = CGBitmapContextCreateImage(ctx);
  CGImageDestinationRef dst = CGImageDestinationCreateWithURL((__bridge CFURLRef)[NSURL fileURLWithPath:path], (__bridge CFStringRef)UTTypePNG.identifier, 1, nullptr);
  CGImageDestinationAddImage(dst, out, nullptr); CGImageDestinationFinalize(dst);
  CFRelease(dst); CGImageRelease(out); CGImageRelease(img); CGDataProviderRelease(dp); CGContextRelease(ctx); CGColorSpaceRelease(cs);
  fprintf(stderr, "wrote %s\n", path.UTF8String);
}
@end

// ── the panel ──
@interface Flipped : NSView @end
@implementation Flipped
- (BOOL)isFlipped { return YES; }
@end
@interface PanelBG : Flipped @end
@implementation PanelBG
- (void)drawRect:(NSRect)r {        // (only within itself: since macOS 14 what a view draws isn't clipped to it)
  r = NSIntersectionRect(r, self.bounds); [C_PANEL setFill]; NSRectFill(r); [C_LINE setFill]; NSRectFill(NSMakeRect(0, r.origin.y, 1, r.size.height));
}
@end
// (portrait) the strip the two columns of the panel sit in: a line along its top, and one between them
@interface GuiBG : Flipped @end
@implementation GuiBG
- (void)drawRect:(NSRect)r {
  NSRect b = self.bounds; [C_PANEL setFill]; NSRectFill(NSIntersectionRect(r, b));
  [C_LINE setFill]; NSRectFill(NSMakeRect(std::round(b.size.width * 0.5), 0, 1, b.size.height));
}
@end
// (portrait) a picture laid over the table that lets the mouse through to it
@interface Overlay : NSImageView @end
@implementation Overlay
- (NSView*)hitTest:(NSPoint)p { return nil; }
@end

// A cupboard item: click to drop it on the table, or drag it onto the table.
@interface Chip : NSView
@property (nonatomic) const CatalogItem* item;
@end
@implementation Chip {
  bool down, made; NSTrackingArea* ta; bool hover;
}
- (BOOL)isFlipped { return YES; }
- (BOOL)acceptsFirstMouse:(NSEvent*)e { return YES; }
- (void)updateTrackingAreas {
  if (ta) [self removeTrackingArea:ta];
  ta = [[NSTrackingArea alloc] initWithRect:self.bounds options:NSTrackingMouseEnteredAndExited | NSTrackingActiveAlways owner:self userInfo:nil];
  [self addTrackingArea:ta];
}
- (void)mouseEntered:(NSEvent*)e { hover = true; self.needsDisplay = YES; }
- (void)mouseExited:(NSEvent*)e { hover = false; self.needsDisplay = YES; }
- (void)drawRect:(NSRect)r {
  NSRect b = NSInsetRect(self.bounds, 0.5, 0.5);
  NSBezierPath* p = [NSBezierPath bezierPathWithRoundedRect:b xRadius:4 yRadius:4];
  [rgb(0x2c2927) setFill]; [p fill]; [(hover ? C_ACC : C_LINE) setStroke]; [p stroke];
  const float* s = self.item->sw; NSColor* c = [NSColor colorWithSRGBRed:s[0] green:s[1] blue:s[2] alpha:1];
  NSRect dot = NSMakeRect(6, (self.bounds.size.height - 11) / 2, 11, 11);
  NSBezierPath* d = self.item->cloth ? [NSBezierPath bezierPathWithRoundedRect:dot xRadius:1 yRadius:1]
                  : self.item->group == "Vessels" ? [NSBezierPath bezierPathWithRoundedRect:dot xRadius:3 yRadius:4] : [NSBezierPath bezierPathWithOvalInRect:dot];
  [c setFill]; [d fill]; [[NSColor colorWithWhite:0 alpha:0.35] setStroke]; d.lineWidth = 1; [d stroke];
  NSDictionary* at = @{NSFontAttributeName: [NSFont systemFontOfSize:12], NSForegroundColorAttributeName: C_INK};
  NSString* name = [NSString stringWithUTF8String:self.item->name.c_str()];
  [name drawAtPoint:NSMakePoint(23, (self.bounds.size.height - 15) / 2) withAttributes:at];
}
+ (double)widthFor:(const CatalogItem*)it {
  NSDictionary* at = @{NSFontAttributeName: [NSFont systemFontOfSize:12]};
  return ceil([[NSString stringWithUTF8String:it->name.c_str()] sizeWithAttributes:at].width) + 32;
}
- (void)mouseDown:(NSEvent*)e { down = true; made = false; }
- (void)mouseDragged:(NSEvent*)e {
  if (!down) return;
  if (!made && overCanvas(e) && !self.item->cloth) {
    NSPoint c = canvasPoint(e); double pt[3]; planePoint(c.x, c.y, 0, pt);
    Body* o = spawnBody(self.item->key, pt[0], std::max(WALL_Z + 0.3, pt[2])); made = true;
    if (!o) return;
    o->pos[1] = 1.2 + o->def->h0; for (int k = 0; k < 3; k++) o->pp[k] = o->pos[k];
    Hit h; h.body = o; h.p[0] = o->pos[0]; h.p[1] = 0; h.p[2] = o->pos[2];
    startCarry(h, c.x, c.y, false, 0, true);                   // held above the spot the cursor points at
    [NSCursor.closedHandCursor set];
  }
  if (made) { NSPoint c = canvasPoint(e); moveCarry(c.x, c.y, e.modifierFlags & NSEventModifierFlagShift); }
}
- (void)mouseUp:(NSEvent*)e {
  if (!down) return; down = false;
  if (!made) {
    double pt[3];
    if (overCanvas(e)) { NSPoint c = canvasPoint(e); planePoint(c.x, c.y, 0, pt); }
    else { pt[0] = (rndS() - 0.5) * 2.6; pt[1] = 0; pt[2] = 0.15 + (rndS() - 0.5) * 1.3; }
    SpawnOpt o; if (self.item->cloth) { o.hasY = true; o.y = 0.45; o.onTop = true; }
    spawn(self.item->key, std::min(4.5, std::max(-4.5, pt[0])), std::min(1.6, std::max(-1.2, pt[2])), o);
  } else { endCarry(); [canvas refreshCursor]; }
}
@end

// A group's heading: a small triangle and its name; click to fold or unfold.
@interface Disclosure : NSControl
@property (nonatomic, copy) NSString* text;
@property (nonatomic) bool open;
@end
@implementation Disclosure
- (BOOL)isFlipped { return YES; }
- (void)drawRect:(NSRect)r {
  NSBezierPath* p = [NSBezierPath bezierPath]; double x = 1, y = 8.5;
  if (self.open) { [p moveToPoint:NSMakePoint(x, y - 2.5)]; [p lineToPoint:NSMakePoint(x + 7, y - 2.5)]; [p lineToPoint:NSMakePoint(x + 3.5, y + 2.5)]; }
  else { [p moveToPoint:NSMakePoint(x + 1, y - 3.5)]; [p lineToPoint:NSMakePoint(x + 6, y)]; [p lineToPoint:NSMakePoint(x + 1, y + 3.5)]; }
  [p closePath]; [C_ACC setFill]; [p fill];
  [self.text.uppercaseString drawAtPoint:NSMakePoint(x + 12, 1) withAttributes:@{NSFontAttributeName: [NSFont systemFontOfSize:10.5 weight:NSFontWeightSemibold],
    NSForegroundColorAttributeName: C_ACC, NSKernAttributeName: @(0.85)}];
}
- (void)mouseDown:(NSEvent*)e { self.open = !self.open; self.needsDisplay = YES; [self sendAction:self.action to:self.target]; }
- (void)resetCursorRects { [self addCursorRect:self.bounds cursor:NSCursor.pointingHandCursor]; }
@end

// A checkbox in the panel's colours.
@interface Check : NSControl
@property (nonatomic) bool on;
@end
@implementation Check
- (BOOL)isFlipped { return YES; }
- (void)drawRect:(NSRect)r {
  NSRect b = NSMakeRect(0.5, 2.5, 13, 13); NSBezierPath* p = [NSBezierPath bezierPathWithRoundedRect:b xRadius:3 yRadius:3];
  if (self.on) {
    [C_ACC setFill]; [p fill];
    NSBezierPath* t = [NSBezierPath bezierPath]; [t moveToPoint:NSMakePoint(3.5, 9)]; [t lineToPoint:NSMakePoint(6, 11.5)]; [t lineToPoint:NSMakePoint(10.5, 6)];
    t.lineWidth = 1.8; t.lineCapStyle = NSLineCapStyleRound; t.lineJoinStyle = NSLineJoinStyleRound; [rgb(0x211f1e) setStroke]; [t stroke];
  } else { [rgb(0x2c2927) setFill]; [p fill]; [rgb(0x5a534d) setStroke]; [p stroke]; }
}
- (void)mouseDown:(NSEvent*)e { self.on = !self.on; self.needsDisplay = YES; [self sendAction:self.action to:self.target]; }
@end

// The panel's contents, laid out top to bottom; groups fold.
enum { PART_TITLE = 1, PART_SUB = 2, PART_CUPBOARD = 4, PART_SETTINGS = 8, PART_ALL = 15 };
@interface Panel : PanelBG
- (instancetype)initWithFrame:(NSRect)f parts:(int)parts;
- (void)layout2;
- (void)sync;
@end
struct Row { int spec; NSView *a, *b, *c, *hint; };
@implementation Panel {
  std::vector<Row> rows; std::vector<Disclosure*> heads; std::vector<int> groupOf;
  NSView *title, *sub; std::vector<NSTextField*> palHeads; std::vector<Chip*> chips; Disclosure* palHead;
  std::vector<double> rules; int parts; double pw;
}
- (void)drawRect:(NSRect)r {
  [super drawRect:r]; [C_LINE setFill];
  for (double y : rules) NSRectFill(NSMakeRect(12, y, pw - 24, 1));
}
- (Disclosure*)header:(NSString*)t open:(bool)o tag:(int)tag {
  Disclosure* d = [[Disclosure alloc] initWithFrame:NSMakeRect(0, 0, 200, 18)]; d.text = t; d.open = o; d.tag = tag; d.target = self; d.action = @selector(toggle:);
  return d;
}
- (instancetype)initWithFrame:(NSRect)f parts:(int)what {
  self = [super initWithFrame:f]; parts = what; pw = f.size.width;
  double W = pw - 24;
  title = label(@"A table to arrange, after Cézanne", C_INK, pw < 300 ? 13 : 14, NSFontWeightSemibold); [self addSubview:title];
  sub = wrapLabel(@"Drag things from the cupboard onto the table, or click one to drop it. Everything is simulated - fruit rolls and settles into the folds of the cloth, bowls can be filled and carried - everything is painted with brushstroke-sampled normals, and everything sounds like what it is made of.", C_DIM, 12, W);
  [self addSubview:sub];
  title.hidden = !(parts & PART_TITLE); sub.hidden = !(parts & PART_SUB);
  palHead = [self header:@"Cupboard" open:true tag:-1]; [self addSubview:palHead];
  std::string g;
  for (auto& it : catalog()) {
    if (!(parts & PART_CUPBOARD)) break;
    if (it.group != g) { g = it.group; NSTextField* h = label([NSString stringWithUTF8String:g.c_str()], C_DIM, 11, NSFontWeightSemibold); [self addSubview:h]; palHeads.push_back(h); }
    Chip* c = [[Chip alloc] initWithFrame:NSMakeRect(0, 0, [Chip widthFor:&it], 22)]; c.item = &it; [self addSubview:c]; chips.push_back(c);
  }
  palHead.hidden = !(parts & PART_CUPBOARD);
  int group = -1;
  for (int i = 0; i < (int)SPECS.size() && (parts & PART_SETTINGS); i++) {
    Spec& s = SPECS[i];
    if (s.kind == GROUP) { group++; Disclosure* h = [self header:[NSString stringWithUTF8String:s.label.c_str()] open:s.open tag:group]; [self addSubview:h]; heads.push_back(h); groupOf.push_back(-1); continue; }
    groupOf.push_back(group);
    Row r = {i, nil, nil, nil, nil};
    NSString* lab = [NSString stringWithUTF8String:s.label.c_str()];
    if (s.kind == BUTTON) {
      NSButton* b = [NSButton buttonWithTitle:lab target:self action:@selector(act:)]; b.tag = i; b.controlSize = NSControlSizeSmall; b.font = [NSFont systemFontOfSize:12];
      r.b = b;
    } else {
      r.a = label(lab, C_INK, 12);
      if (s.kind == SELECT) {
        NSPopUpButton* p = [NSPopUpButton new]; p.controlSize = NSControlSizeSmall; p.font = [NSFont systemFontOfSize:12]; p.tag = i; p.target = self; p.action = @selector(act:);
        for (auto& o : s.options) { [p addItemWithTitle:[NSString stringWithUTF8String:o.second.c_str()]]; p.lastItem.representedObject = [NSString stringWithUTF8String:o.first.c_str()]; }
        r.b = p;
      } else if (s.kind == CHECK) {
        Check* b = [[Check alloc] initWithFrame:NSMakeRect(0, 0, 16, 18)]; b.tag = i; b.target = self; b.action = @selector(act:); r.b = b;
      } else {
        NSSlider* sl = [NSSlider sliderWithValue:*s.num minValue:s.mn maxValue:s.mx target:self action:@selector(act:)];
        sl.controlSize = NSControlSizeSmall; sl.tag = i; sl.trackFillColor = C_ACC; sl.continuous = YES; r.b = sl;
        NSTextField* o = label(@"", C_DIM, 12); o.alignment = NSTextAlignmentRight; o.font = [NSFont monospacedDigitSystemFontOfSize:12 weight:NSFontWeightRegular]; r.c = o;
      }
    }
    if (!s.hint.empty()) r.hint = wrapLabel([NSString stringWithUTF8String:s.hint.c_str()], C_DIM, 12, W);
    for (NSView* v : {r.a, r.b, r.c, r.hint}) if (v) [self addSubview:v];
    rows.push_back(r);
  }
  [self sync]; [self layout2];
  return self;
}
- (void)toggle:(Disclosure*)d { [self layout2]; }
- (void)act:(NSControl*)c {
  Spec& s = SPECS[c.tag];
  if (s.kind == RANGE) { double v = ((NSSlider*)c).doubleValue; if (s.step > 0) v = s.mn + jsround((v - s.mn) / s.step) * s.step; *s.num = v; }
  else if (s.kind == CHECK) *s.flag = ((Check*)c).on;
  else if (s.kind == SELECT) *s.str = [((NSPopUpButton*)c).selectedItem.representedObject UTF8String];
  dirtyLevel = std::max(dirtyLevel, s.dirty);
  if (s.on) s.on();
  [self sync];
  [self.window makeFirstResponder:canvas];
}
- (void)sync {          // controls ← parameters
  for (Row& r : rows) {
    Spec& s = SPECS[r.spec];
    if (s.kind == RANGE) { ((NSSlider*)r.b).doubleValue = *s.num; ((NSTextField*)r.c).stringValue = [NSString stringWithUTF8String:fmt(*s.num, s.step).c_str()]; }
    else if (s.kind == CHECK) { ((Check*)r.b).on = *s.flag; r.b.needsDisplay = YES; }
    else if (s.kind == SELECT) { NSPopUpButton* p = (NSPopUpButton*)r.b; for (NSMenuItem* it in p.itemArray) if ([it.representedObject isEqualToString:[NSString stringWithUTF8String:s.str->c_str()]]) [p selectItem:it]; }
  }
}
- (void)layout2 {
  if (self.superview) pw = self.superview.bounds.size.width;      // (as wide as the column it is in)
  double x0 = 12, W = pw - 24, y = 12;
  if (parts & PART_TITLE) { title.frame = NSMakeRect(x0, y, W, 18); y += 20; }
  if (parts & PART_SUB) { sub.frame = NSMakeRect(x0, y, W, sub.frame.size.height); y += sub.frame.size.height + 8; } else if (parts & PART_TITLE) y += 4;
  rules.clear(); bool first = true;
  auto head = [&](Disclosure* d) { if (!first || (parts & PART_TITLE)) rules.push_back(y); first = false; y += 7; d.frame = NSMakeRect(x0, y, W, 16); y += 20; };
  if (parts & PART_CUPBOARD) head(palHead);
  bool palOpen = (parts & PART_CUPBOARD) && palHead.open;
  size_t hi = 0; std::string g; double cx = x0;
  for (NSTextField* h : palHeads) h.hidden = !palOpen;
  for (Chip* c : chips) c.hidden = !palOpen;
  if (palOpen) {
    for (size_t k = 0; k < chips.size(); k++) {
      const CatalogItem* it = chips[k].item;
      if (it->group != g) { g = it->group; if (k) y += 28; palHeads[hi++].frame = NSMakeRect(x0, y, W, 15); y += 19; cx = x0; }
      double w = chips[k].frame.size.width;
      if (cx + w > x0 + W) { cx = x0; y += 26; }
      chips[k].frame = NSMakeRect(cx, y, w, 22); cx += w + 4;
    }
    y += 30;
  }
  for (size_t gi = 0, ri = 0; gi < heads.size(); gi++) {
    head(heads[gi]); bool vis = heads[gi].open;
    for (; ri < rows.size() && groupOf[rows[ri].spec] == (int)gi; ri++) {
      Row& r = rows[ri];
      for (NSView* v : {r.a, r.b, r.c, r.hint}) if (v) v.hidden = !vis;
      if (!vis) continue;
      Spec& s = SPECS[r.spec];
      if (s.kind == BUTTON) r.b.frame = NSMakeRect(x0 + 112, y, W - 112, 22);
      else {
        r.a.frame = NSMakeRect(x0, y + 4, 108, 16);
        if (s.kind == RANGE) { r.b.frame = NSMakeRect(x0 + 112, y + 2, W - 112 - 44, 20); r.c.frame = NSMakeRect(x0 + W - 40, y + 4, 40, 16); }
        else if (s.kind == CHECK) r.b.frame = NSMakeRect(x0 + 112, y + 3, 16, 18);
        else r.b.frame = NSMakeRect(x0 + 110, y, W - 108, 22);
      }
      y += 25;
      if (r.hint) { r.hint.frame = NSMakeRect(x0, y, W, r.hint.frame.size.height); y += r.hint.frame.size.height + 6; }
    }
    if (vis) y += 6;
  }
  y += 24;
  NSRect f = self.frame; f.size.width = pw; f.size.height = std::max(y, self.superview ? self.superview.bounds.size.height : y); self.frame = f;
  self.needsDisplay = YES;
}
@end
static Panel *panel, *panel2;                           // (panel2: portrait's settings column)
static void syncPanel() { [panel sync]; [panel2 sync]; }

static void applyFrameRate() {
  NSInteger mx = window.screen ? window.screen.maximumFramesPerSecond : 60;
  bool sixty = frameRate == "60" || (frameRate == "auto" && autoSlow);
  canvas.preferredFramesPerSecond = std::min<NSInteger>(mx, sixty ? 60 : 120);
}
static NSPoint canvasPoint(NSEvent* e) {
  NSPoint p = [canvas convertPoint:e.locationInWindow fromView:nil];
  return NSMakePoint(p.x, canvas.bounds.size.height - p.y);
}
static bool overCanvas(NSEvent* e) {
  NSPoint p = [canvas convertPoint:e.locationInWindow fromView:nil];
  return NSPointInRect(p, canvas.bounds);
}

static NSFont* serifFont(double size, NSFontWeight w) {
  NSFont* f = [NSFont systemFontOfSize:size weight:w];
  NSFontDescriptor* d = [f.fontDescriptor fontDescriptorWithDesign:NSFontDescriptorSystemDesignSerif];
  return d ? [NSFont fontWithDescriptor:d size:size] : f;
}
static void layoutPortrait() {
  // top: a heading, with the painting small in its corner; middle: the table, as wide as the window and framed as the
  // painting; bottom: the panel in two columns. Sizes are for a 594-point wide window, and scale with it.
  NSRect b = window.contentView.bounds; double W = b.size.width, H = b.size.height, k = W / 594;
  double aspect = painting ? painting.size.width / painting.size.height : 1.25;
  double ch = std::round(std::min(W / aspect, 0.5 * H)), cw = std::round(ch * aspect);
  double hh = std::round(std::min(0.42 * W, 0.3 * H)), gh = H - hh - ch;
  canvas.frame = NSMakeRect(std::round((W - cw) / 2), gh, cw, ch); overlayView.frame = canvas.frame;
  guiBox.frame = NSMakeRect(0, 0, W, gh);
  double lw = std::round(W * 0.5);
  panelScroll.frame = NSMakeRect(0, 0, lw, gh); panelScroll2.frame = NSMakeRect(lw + 1, 0, W - lw - 1, gh);
  // the heading: the painting at the right, its caption under it; the title, what it is and the link at the left
  double pad = std::round(20 * k), top = H - pad, capH = std::ceil(15 * k), th = hh - 2 * pad - capH - std::round(5 * k), tw = std::round(th * aspect);
  paintingView.frame = NSMakeRect(W - pad - tw, top - th, tw, th);
  NSFont* cap = [NSFont systemFontOfSize:10.5 * k];
  NSMutableAttributedString* c = [[NSMutableAttributedString alloc] initWithString:HEAD_WORK attributes:@{
    NSFontAttributeName: [NSFontManager.sharedFontManager convertFont:cap toHaveTrait:NSItalicFontMask], NSForegroundColorAttributeName: C_DIM}];
  [c appendAttributedString:[[NSAttributedString alloc] initWithString:[@", " stringByAppendingString:HEAD_BY] attributes:@{NSFontAttributeName: cap, NSForegroundColorAttributeName: C_DIM}]];
  headCaption.attributedStringValue = c; [headCaption sizeToFit];
  double capW = headCaption.frame.size.width, capY = pad - std::round(2 * k);
  headCaption.frame = NSMakeRect(W - pad - capW, H - hh + capY, capW, headCaption.frame.size.height);
  double colW = W - tw - 3 * pad, fs = 38 * k;
  headTitle.font = serifFont(fs, NSFontWeightMedium); [headTitle sizeToFit];
  if (headTitle.frame.size.width > colW) { fs *= colW / headTitle.frame.size.width; headTitle.font = serifFont(fs, NSFontWeightMedium); [headTitle sizeToFit]; }
  headAbout.font = [NSFont monospacedSystemFontOfSize:16 * k weight:NSFontWeightRegular]; headAbout.preferredMaxLayoutWidth = colW;
  NSSize as = [headAbout.cell cellSizeForBounds:NSMakeRect(0, 0, colW, 1e4)];
  headLink.font = [NSFont systemFontOfSize:16 * k weight:NSFontWeightMedium]; [headLink sizeToFit];
  headLink.frame = NSMakeRect(pad, H - hh + capY, std::min(colW, headLink.frame.size.width), headLink.frame.size.height);
  // the title and what it is: halfway between the top and the link (clear of the top edge, which video players may cover)
  double cut = std::round(0.18 * fs), gap = std::round(8 * k), block = headTitle.frame.size.height - cut + gap + as.height;
  double y = std::round((top + NSMaxY(headLink.frame) + block) / 2) - headTitle.frame.size.height + cut;
  headTitle.frame = NSMakeRect(pad - std::round(0.05 * fs), y, colW, headTitle.frame.size.height);
  y -= as.height + gap; headAbout.frame = NSMakeRect(pad, y, colW, as.height);
  NSRect f = sndLabel.frame; f.origin = NSMakePoint(canvas.frame.size.width - f.size.width - 8, 6); sndLabel.frame = f;
  [panel layout2]; [panel2 layout2];
}
static void layoutWindow() {
  if (portrait) { layoutPortrait(); return; }
  NSRect b = window.contentView.bounds; double pw = panelHidden ? 0 : PANEL_W;
  canvas.frame = NSMakeRect(0, 0, b.size.width - pw, b.size.height);
  panelScroll.frame = NSMakeRect(b.size.width - pw, 0, PANEL_W, b.size.height); panelScroll.hidden = panelHidden;
  helpLabel.frame = NSMakeRect(12, canvas.frame.size.height - helpLabel.frame.size.height - 10, helpLabel.frame.size.width, helpLabel.frame.size.height);
  helpLabel.hidden = panelHidden;
  NSRect f = sndLabel.frame; f.origin = NSMakePoint(canvas.frame.size.width - f.size.width - 12, 10); sndLabel.frame = f;
  [panel layout2];
}
@interface Delegate : NSObject <NSApplicationDelegate, NSWindowDelegate> @end
@implementation Delegate
- (BOOL)applicationShouldTerminateAfterLastWindowClosed:(NSApplication*)a { return YES; }
- (void)windowDidResize:(NSNotification*)n { layoutWindow(); }
- (void)windowDidChangeScreen:(NSNotification*)n { applyFrameRate(); }
@end

static NSAttributedString* helpText() {
  NSMutableAttributedString* s = [NSMutableAttributedString new];
  NSDictionary* plain = @{NSFontAttributeName: [NSFont systemFontOfSize:12], NSForegroundColorAttributeName: [NSColor colorWithWhite:1 alpha:0.62], NSShadowAttributeName: textShadow(2, 0.7)};
  NSDictionary* bold = @{NSFontAttributeName: [NSFont systemFontOfSize:12 weight:NSFontWeightSemibold], NSForegroundColorAttributeName: [NSColor colorWithWhite:1 alpha:0.85], NSShadowAttributeName: textShadow(2, 0.7)};
  const char* parts[] = {"*Drag a thing", " to carry it (wheel: higher / lower) · ", "*right-drag", " or Q E R F: turn it · ", "*P", ": pin it where you let go · ", "*Del", ": take it away\n",
                         "*Drag the cloth", " to tug it into folds · drag empty space: look around · shift-drag: move the light · wheel: zoom · ", "*Tab", ": hide the panel"};
  for (const char* p : parts) {
    bool b = p[0] == '*';
    [s appendAttributedString:[[NSAttributedString alloc] initWithString:[NSString stringWithUTF8String:p + (b ? 1 : 0)] attributes:b ? bold : plain]];
  }
  NSMutableParagraphStyle* ps = [NSMutableParagraphStyle new]; ps.lineHeightMultiple = 1.25;
  [s addAttribute:NSParagraphStyleAttributeName value:ps range:NSMakeRange(0, s.length)];
  return s;
}

int main(int argc, const char** argv) {
  @autoreleasepool {
    std::string scene0; int winW = 1500, winH = 900; bool seeded = false, sized = false, overlay = false, printWhere = false;
    for (int i = 1; i < argc; i++) {
      std::string a = argv[i];
      if (a == "--shot" && i + 1 < argc) shotPath = [NSString stringWithUTF8String:argv[++i]];
      else if (a == "--frames" && i + 1 < argc) shotFrame = atoi(argv[++i]);
      else if (a == "--after" && i + 1 < argc) shotAfter = atof(argv[++i]);
      else if (a == "--dump" && i + 1 < argc) dumpPath = argv[++i];
      else if (a == "--keep") shotQuit = false;
      else if (a == "--scene" && i + 1 < argc) scene0 = argv[++i];
      else if (a == "--size" && i + 1 < argc) { sscanf(argv[++i], "%dx%d", &winW, &winH); sized = true; }
      else if (a == "--portrait") portrait = true;
      else if (a == "--overlay") overlay = true;       // (portrait) the painting laid over the table, half see-through
      else if (a == "--where") printWhere = true;      // print where the window is on the screen (x,y,w,h from the top left, for screencapture -R)
      else if (a == "--stats") showStats = true;
      else if (a == "--extra" && i + 1 < argc) stressExtra = atoi(argv[++i]);     // a rain of fruit, to see how it copes
      else if (a == "--cloths" && i + 1 < argc) stressCloths = atoi(argv[++i]);
      else if (a == "--script" && i + 1 < argc) script = argv[++i];
      else if (a == "--no-panel") panelHidden = true;
      else if (a == "--mute") P.sound = false;
      else if (a == "--seed" && i + 1 < argc) { Mulberry r((uint32_t)atoi(argv[++i])); rndS = Mulberry((uint32_t)(int32_t)(r() * 1e9)); seeded = true; }
      else if (a == "--set" && i + 1 < argc) {       // --set id=value, as the web page's query string
        std::string kv = argv[++i]; size_t eq = kv.find('='); if (eq == std::string::npos) continue;
        std::string k = kv.substr(0, eq), v = kv.substr(eq + 1);
        if (SPECS.empty()) buildSpecs();
        for (Spec& s : SPECS) if (s.id == k) { if (s.num) *s.num = atof(v.c_str()); if (s.flag) *s.flag = v == "1" || v == "true"; if (s.str) *s.str = v; }
      }
    }
    if (SPECS.empty()) buildSpecs();
    if (!seeded) { std::random_device rd; rndS = Mulberry(rd()); }
    PHY.bend = P.bend; PHY.memory = P.memory;

    [NSApplication sharedApplication]; [NSApp setActivationPolicy:NSApplicationActivationPolicyRegular];
    Delegate* del = [Delegate new]; NSApp.delegate = del;
    NSMenu* bar = [NSMenu new]; NSMenuItem* appItem = [NSMenuItem new]; [bar addItem:appItem];
    NSMenu* appMenu = [NSMenu new];
    [appMenu addItemWithTitle:@"Enter Full Screen" action:@selector(toggleFullScreen:) keyEquivalent:@"f"].keyEquivalentModifierMask = NSEventModifierFlagCommand | NSEventModifierFlagControl;
    [appMenu addItemWithTitle:@"Quit" action:@selector(terminate:) keyEquivalent:@"q"];
    appItem.submenu = appMenu; NSApp.mainMenu = bar;

    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    NSString* libPath = [[NSBundle mainBundle] pathForResource:@"default" ofType:@"metallib"];
    if (!libPath) libPath = [[[NSString stringWithUTF8String:argv[0]] stringByDeletingLastPathComponent] stringByAppendingPathComponent:@"default.metallib"];
    NSError* err = nil; id<MTLLibrary> lib = [dev newLibraryWithURL:[NSURL fileURLWithPath:libPath] error:&err];
    if (!lib || !gfxInit(dev, lib, MTLPixelFormatBGRA8Unorm)) { fprintf(stderr, "Metal setup failed: %s\n", err.localizedDescription.UTF8String); return 1; }

    if (portrait) {
      NSString* ip = [[NSBundle mainBundle] pathForResource:paintingName ofType:@"jpg"];
      if (!ip) ip = [[[NSString stringWithUTF8String:argv[0]] stringByDeletingLastPathComponent] stringByAppendingPathComponent:@"../../../../ref/panier_de_pommes.jpg"];
      painting = [[NSImage alloc] initWithContentsOfFile:ip];
      if (scene0.empty()) scene0 = "The basket of apples (Cézanne)";
      if (!sized) {                                       // as tall as the screen allows, 9:16
        NSRect vis = NSScreen.mainScreen.visibleFrame; winH = (int)std::min(1056.0, vis.size.height - 40); winW = (int)std::round(winH * 9.0 / 16);
      }
    }
    window = [[NSWindow alloc] initWithContentRect:NSMakeRect(0, 0, winW, winH) styleMask:NSWindowStyleMaskTitled | NSWindowStyleMaskClosable | NSWindowStyleMaskResizable | NSWindowStyleMaskMiniaturizable
                                           backing:NSBackingStoreBuffered defer:NO];
    window.title = portrait ? HEAD_TITLE : @"A table to arrange, after Cézanne"; window.appearance = [NSAppearance appearanceNamed:NSAppearanceNameDarkAqua];
    window.backgroundColor = rgb(0x191817); window.delegate = del; window.minSize = portrait ? NSMakeSize(360, 640) : NSMakeSize(700, 450);
    window.collectionBehavior = NSWindowCollectionBehaviorFullScreenPrimary;
    if (portrait) window.contentAspectRatio = NSMakeSize(9, 16);
    NSView* root = [[NSView alloc] initWithFrame:NSMakeRect(0, 0, winW, winH)]; window.contentView = root;
    canvas = [[Canvas alloc] initWithFrame:NSMakeRect(0, 0, winW - PANEL_W, winH) device:dev]; [root addSubview:canvas];
    auto scroller = [](NSRect f) {
      NSScrollView* v = [[NSScrollView alloc] initWithFrame:f];
      v.hasVerticalScroller = YES; v.drawsBackground = YES; v.backgroundColor = C_PANEL; v.scrollerStyle = NSScrollerStyleOverlay; return v;
    };
    if (portrait) {
      paintingView = [NSImageView imageViewWithImage:painting]; paintingView.imageScaling = NSImageScaleAxesIndependently; [root addSubview:paintingView];
      headTitle = label(HEAD_TITLE, C_INK, 38); headAbout = [NSTextField wrappingLabelWithString:HEAD_ABOUT]; headAbout.textColor = C_DIM; headAbout.selectable = NO;
      headLink = label(HEAD_LINK, C_ACC, 12.5); headCaption = label(@"", C_DIM, 10.5);
      for (NSView* v in @[headTitle, headAbout, headLink, headCaption]) [root addSubview:v];
      overlayView = [Overlay imageViewWithImage:painting]; overlayView.imageScaling = NSImageScaleAxesIndependently; overlayView.alphaValue = 0.5;
      overlayView.hidden = !overlay; [root addSubview:overlayView];
      guiBox = [[GuiBG alloc] initWithFrame:NSMakeRect(0, 0, winW, 300)]; [root addSubview:guiBox];
      panelScroll = scroller(NSMakeRect(0, 0, winW / 2, 300)); panelScroll2 = scroller(NSMakeRect(winW / 2 + 1, 0, winW / 2 - 1, 300));
      panelScroll.drawsBackground = NO; panelScroll2.drawsBackground = NO;
      panel = [[Panel alloc] initWithFrame:NSMakeRect(0, 0, winW / 2, 300) parts:PART_CUPBOARD]; panelScroll.documentView = panel;
      panel2 = [[Panel alloc] initWithFrame:NSMakeRect(0, 0, winW / 2 - 1, 300) parts:PART_SETTINGS]; panelScroll2.documentView = panel2;
      [guiBox addSubview:panelScroll]; [guiBox addSubview:panelScroll2];
    } else {
      panelScroll = scroller(NSMakeRect(winW - PANEL_W, 0, PANEL_W, winH));
      panel = [[Panel alloc] initWithFrame:NSMakeRect(0, 0, PANEL_W, winH) parts:PART_ALL]; panelScroll.documentView = panel; [root addSubview:panelScroll];
    }

    helpLabel = [NSTextField labelWithAttributedString:helpText()]; helpLabel.maximumNumberOfLines = 2; [helpLabel sizeToFit]; [canvas addSubview:helpLabel];
    helpLabel.hidden = portrait;
    sayLabel = label(@"", NSColor.whiteColor, 13); sayLabel.shadow = textShadow(3, 0.8); sayLabel.alphaValue = 0; sayLabel.frame = NSMakeRect(12, 10, 600, 18); [canvas addSubview:sayLabel];
    sndLabel = label(@"", [NSColor colorWithWhite:1 alpha:0.75], 12); sndLabel.shadow = textShadow(3, 0.8); [canvas addSubview:sndLabel];
    statsLabel = label(@"", [NSColor colorWithWhite:1 alpha:0.7], 11); statsLabel.font = [NSFont monospacedDigitSystemFontOfSize:11 weight:NSFontWeightRegular];
    statsLabel.shadow = textShadow(2, 0.8); statsLabel.hidden = !showStats; [canvas addSubview:statsLabel];

    say = [](const std::string& m) { sayMsg([NSString stringWithUTF8String:m.c_str()]); };
    onWall = [](const std::string& name) { gfxSetWall(name); P.wall = name; syncPanel(); };
    onTable = [](const TableLook& t) { gfxSetTable(t); };
    onLook = [] { syncPanel(); };
    layoutWindow(); applyFrameRate();

    [NSEvent addLocalMonitorForEventsMatchingMask:NSEventMaskKeyDown | NSEventMaskKeyUp handler:^NSEvent*(NSEvent* e) {
      NSString* ch = e.charactersIgnoringModifiers.lowercaseString; unichar k = ch.length ? [ch characterAtIndex:0] : 0;
      if (e.modifierFlags & NSEventModifierFlagCommand) return e;
      if (e.type == NSEventTypeKeyUp) { if (k < 256) keyDown[k] = false; return nil; }
      if (k < 256) keyDown[k] = true;
      if (k == '\t' && !portrait) { panelHidden = !panelHidden; layoutWindow(); return nil; }
      if (k == 'o' && portrait) { overlayView.hidden = !overlayView.hidden; return nil; }    // (the painting over the table, to compare)
      if (k == '`') { showStats = !showStats; statsLabel.hidden = !showStats; return nil; }
      if (carry) {
        if (k == 'p') { carry->pin = !carry->pin; sayMsg(carry->pin ? @"It will stay pinned where you let go." : @"Not pinned."); }
        if (k == NSDeleteCharacter || k == NSBackspaceCharacter || k == NSDeleteFunctionKey || k == 'x' || e.keyCode == 117 || e.keyCode == 51) {
          Carry* c = carry.get(); if (c->body) removeBody(c->body); else removeCloth(c->cloth); [canvas refreshCursor];
        }
      }
      return nil;
    }];

    loadScene(!scene0.empty() ? scene0 : P.scene);
    if (stressExtra || stressCloths) {
      static const char* clothKinds[] = {"napkin", "drape", "tablecloth"};
      for (int k = 0; k < stressCloths; k++) { SpawnOpt o; o.hasY = true; o.y = 0.5 + 0.4 * k; spawnCloth(clothKinds[k % 3], -2.5 + 2.5 * (k % 3), 0.1, o); }
      static const char* kinds[] = {"redApple", "yelApple", "grnApple", "orange", "peach", "pear", "lemon", "onion", "egg"};
      for (int k = 0; k < stressExtra; k++) {
        int layer = k / 65, c = k % 65;
        Body* b = spawnBody(kinds[k % 9], -3.3 + 0.55 * (c % 13), -1.2 + 0.55 * (c / 13));
        if (b) b->pos[1] = 3.2 + 0.4 * stressCloths + 0.6 * layer;
      }
    }
    syncPanel();
    if (P.sound) SND_enable(true);
    if (!SND_tap && P.sound) { sndLabel.stringValue = @"Sound could not be started."; [sndLabel sizeToFit]; }
    [window center]; [window makeKeyAndOrderFront:nil]; [window makeFirstResponder:canvas];
    if (printWhere) { NSRect f = window.frame, sc = window.screen.frame; printf("%.0f,%.0f,%.0f,%.0f\n", f.origin.x, sc.size.height - f.origin.y - f.size.height, f.size.width, f.size.height); fflush(stdout); }
    [NSApp activateIgnoringOtherApps:YES];
    [NSApp run];
  }
  return 0;
}
