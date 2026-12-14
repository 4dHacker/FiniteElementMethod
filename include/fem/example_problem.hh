#pragma once

#include <cmath>
#include <numbers>

#include "fem/simulation.hh"

namespace fem {
// Example problems for the finite element method.
// f: source term
// u: exact solution
// g: boundary values

// Square: prescribe the exact solution u = sin(pi*x) sin(pi*y). It is zero on
// the square boundary, and f = -Delta(u) for K = 1.
inline const auto f_square = [](double x, double y) {
  return 2.0 * std::numbers::pi * std::numbers::pi * std::sin(std::numbers::pi * x) * std::sin(std::numbers::pi * y);
};
inline const auto u_square = [](double x, double y) {
  return std::sin(std::numbers::pi * x) * std::sin(std::numbers::pi * y);
};
inline const auto g_square = u_square;
// Unit disk: u = 1 - x^2 - y^2 is zero on the circle; -Delta(u) = 4.
inline const auto f_disk = [](double, double) { return 4.0; };
inline const auto u_disk = [](double x, double y) { return 1.0 - x * x - y * y; };
inline const auto g_disk = u_disk;

// L-shaped domain: p vanishes at 0, 1/2, and 1, so u = p(x)p(y) is zero
// along the domain boundary. Choose f = -Delta(u) for K = 1.
inline const auto p = [](double t) { return t * (1.0 - t) * (t - 0.5); };
// p_second is the second derivative of p.
inline const auto p_second = [](double t) { return 3.0 - 6.0 * t; };
inline const auto u_lshape = [](double x, double y) { return p(x) * p(y); };
inline const auto g_lshape = u_lshape;
inline const auto f_lshape = [](double x, double y) {
  return -(p_second(x) * p(y) + p(x) * p_second(y));
};

// Mixed square: u = x with u = 0 on x = 0 and du/dn = 1 on x = 1, 0 on y = 0, 1.
// The Neumann data is h = grad(u) dot n on the Neumann edges (K = 1).
inline const auto f_square_mixed = [](double, double) { return 0.0; };
inline const auto u_square_mixed = [](double x, double) { return x; };
inline const auto g_square_mixed = u_square_mixed;
inline const auto h_square_mixed = [](double x, double) {
  return x == 1.0 ? 1.0 : 0.0;
};

// Mixed square: u = sin(pi*x/2) has u = 0 on x = 0 and zero normal flux
// on x = 1 and the horizontal edges.
inline const auto u_square_mixed_zero_flux = [](double x, double) {
  return std::sin(std::numbers::pi * x / 2.0);
};
inline const auto f_square_mixed_zero_flux = [](double x, double y) {
  return (std::numbers::pi * std::numbers::pi / 4.0) *
         u_square_mixed_zero_flux(x, y);
};
inline const auto g_square_mixed_zero_flux = [](double, double) { return 0.0; };
inline const auto h_square_mixed_zero_flux = [](double, double) { return 0.0; };

// Select the same source, boundary values and diffusion coefficient for both programs.
inline const Problem example_problem{f_lshape, g_lshape, [](double, double) { return 1.0; }};

}
