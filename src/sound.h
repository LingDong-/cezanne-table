// Sound: taps on the solver (what is hitting what) and the instrument that turns them into audio.
#pragma once
#include <string>
#include <vector>
#include <functional>
struct Body;
struct Cloth;

extern bool SND_tap;                         // listening to the solver
// A contact between bodies, as the solver saw it: taken down where it happens (any thread), heard afterwards in order.
struct SndRec { Body *A, *B; double v, j, n, s, x, y, z, nx, ny, nz, vs; };
SndRec SND_prep(Body* A, Body* B, double v, double j, double n, double s, const double* bt);
void SND_commit(const SndRec& r);
void SND_substep();
void SND_step();                             // once per physics step: collisions → messages for the instrument
void SND_gone(Body* b);
void SND_clothGone(Cloth* c);
void SND_thump();

void SND_enable(bool on);                    // start / stop the output device
void SND_set();                              // volume and room from the panel
std::string SND_status();
// Render without a device (tools): the instrument runs on the caller's thread, n samples per call.
void SND_offline(double sampleRate);
void SND_render(float* L, float* R, int n);
