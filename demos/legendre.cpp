#include <fstream>
#include <vector>

#include <autodiff.hpp>

using namespace ASC_ode;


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


// writes P_k(x) and P_k'(x) for k <= 5 on [-1, 1], plotted by scripts/plot_legendre.py
int main()
{
  const int n = 5;
  std::ofstream out("output_legendre.csv");
  out << "x";
  for (int k = 0; k <= n; k++) out << ",P" << k;
  for (int k = 0; k <= n; k++) out << ",dP" << k;
  out << "\n";

  std::vector<AutoDiff<1>> P;
  for (int i = 0; i <= 200; i++)
  {
    double x = -1 + i / 100.0;
    LegendrePolynomials(n, AutoDiff<1>(Variable<0>(x)), P);
    out << x;
    for (auto p : P) out << "," << p.value();
    for (auto p : P) out << "," << p.deriv()[0];
    out << "\n";
  }
}
