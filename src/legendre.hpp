#ifndef LEGENDRE_HPP
#define LEGENDRE_HPP

#include <vector>

namespace ASC_ode
{
  // Legendre polynomials P_0, ..., P_n at x by the three-term recurrence
  template <typename T>
  void LegendrePolynomials(int n, T x, std::vector<T>& P)
  {
    if (n < 0) { P.clear(); return; }
    P.resize(n + 1);
    P[0] = T(1.0);
    if (n == 0) return;
    P[1] = x;
    for (int k = 2; k <= n; k++)
      P[k] = (2.0 * k - 1) / k * x * P[k-1] - (k - 1.0) / k * P[k-2];
  }
}

#endif
