#include <iostream>
#include <autodiff.hpp>


using namespace ASC_ode;


template <typename T>
T func1 (T x, T y)
{
  return x * sin(y);
}

// uses the additional operators and functions
template <typename T>
T func2 (T x, T y)
{
  return exp(-x) / y + log(x) * cos(y) - 2.0 * x;
}



int main()
{
  double x = 1, y = 2;
  AutoDiff<2> adx = Variable<0>(x);
  AutoDiff<2> ady = Variable<1>(y);

  std::cout << "adx = " << adx << std::endl;
  std::cout << "ady = " << ady << std::endl;

  AutoDiff<2> prod = adx * ady;
  std::cout << "prod = " << prod << std::endl;

  std::cout << "func1(adx, ady) = " << func1(adx, ady) << std::endl;

  double eps = 1e-8;
  std::cout << "numdiff df/dx = " << (func1(x + eps, y) - func1(x-eps, y)) / (2*eps) << std::endl;
  std::cout << "numdiff df/dy = " << (func1(x, y + eps) - func1(x, y-eps)) / (2*eps) << std::endl;

  std::cout << "func2(adx, ady) = " << func2(adx, ady) << std::endl;
  std::cout << "numdiff df/dx = " << (func2(x + eps, y) - func2(x-eps, y)) / (2*eps) << std::endl;
  std::cout << "numdiff df/dy = " << (func2(x, y + eps) - func2(x, y-eps)) / (2*eps) << std::endl;


  {
    // we can do second derivatives:
    AutoDiff<1, AutoDiff<1>> addx{Variable<0>(2)};
    std::cout << "addx = " << addx << std::endl;
    // func = x*x
    // func' = 2*x
    // func'' = 2
    std::cout << "addx*addx = " << addx * addx << std::endl;

    // sin = 0.909, sin' = cos = -0.416, sin'' = -sin = -0.909
    std::cout << "sin(addx) = " << sin(addx) << std::endl;
  }
  return 0;
}