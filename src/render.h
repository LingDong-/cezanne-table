// The Metal renderer: painted parts, the lit scene, the finishing pass.
#pragma once
#import <Metal/Metal.h>
#include <string>

bool gfxInit(id<MTLDevice> dev, id<MTLLibrary> lib, MTLPixelFormat outFormat);
// Draw one frame into `target` (dpr = pixels per point; now = seconds; alpha: how far from the step before to the last).
void gfxFrame(id<MTLCommandBuffer> cb, id<MTLTexture> target, double dpr, double now, double alpha);
void gfxSetWall(const std::string& name);
struct TableLook;
void gfxSetTable(const TableLook& t);
struct GfxStats { int parts, bakes, strokes, spheres; };
GfxStats gfxStats();
