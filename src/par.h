// Parallel loops on Grand Central Dispatch. Used only where the iterations are independent, so results do not
// depend on how the work is split.
#pragma once
#include <dispatch/dispatch.h>
#include <algorithm>

namespace par {
extern bool enabled;
template <class F> void forEach(int n, F&& f) {          // f(i) for i in [0, n)
  if (n <= 0) return;
  if (n == 1 || !enabled) { for (int i = 0; i < n; i++) f(i); return; }
  auto* fp = &f;
  dispatch_apply((size_t)n, DISPATCH_APPLY_AUTO, ^(size_t i) { (*fp)((int)i); });
}
template <class F> void forRange(int n, int grain, F&& f) {   // f(i0, i1) over chunks of [0, n)
  int k = std::max(1, std::min(64, n / std::max(1, grain)));
  forEach(k, [&](int q) { f((int)((long long)n * q / k), (int)((long long)n * (q + 1) / k)); });
}
}
