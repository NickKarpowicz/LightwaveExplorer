#pragma once
#include "Allocation.hpp"
#include "Fourier.hpp"
#include "LightwaveExplorerHelpers.h"
#include "LightwaveExplorerInterfaceClasses.hpp"
#include "LightwaveExplorerUtilities.h"
#include "vpp/vpp.hpp"
#include <concepts>
#include <vpp/buffer_vulkan.hpp>
#include <vpp/device_vulkan.hpp>
#include <vpp/indexing.hpp>

template <std::floating_point F>
bool complex_isnan(const std::complex<F>& x){
    return std::isnan(x.real()) || std::isnan(x.imag());
}

// Calculate the fourier optics propagator (e^ik_z*d)
//  for a given set of values of the maknitude of k, transverse k (dk1, dk2)
//  a reference k0 which defines the speed of the moving frame,
//  and distance d over which to propagate
template <typename real_t>
std::complex<real_t>
fourier_propagator(const std::complex<real_t> k, const real_t dk1, const real_t dk2,
                  const real_t k0, const real_t d) {

  if (isnan(k0) || isnan(dk1) || isnan(dk2) || complex_isnan(k) ||
      k.real() == 0.0f)
    return std::complex<real_t>(0.0f,0.0f);
  if ((std::abs(dk2) < 0.1f * k.real()) &&
      (std::abs(dk1) < 0.1f * k.real())) {
    real_t halfOverKr = (0.5f / k.real()) * (dk1 * dk1 + dk2 * dk2);
    real_t kMoving = k.real() - k0;
    std::complex<real_t> returnVal = std::complex<real_t>(d * k.imag(), d * (halfOverKr - kMoving));
    return complex_isnan(returnVal) ? std::complex<real_t>(0.0f,0.0f) : std::exp(returnVal);
  }
  std::complex<real_t> kz = (std::sqrt(-dk2 * dk2 / (k + std::abs(dk1)) + k -
                                  std::abs(dk1)) *
                      std::sqrt(k + std::abs(dk1)) -
                  k0);
  if (kz.imag() > 0.0f)
    kz = std::complex<real_t>(kz.real(), -kz.imag());
  kz = std::complex<real_t>(d * kz.imag(), -d * kz.real());
  //return std::complex<real_t>(1.0f, 0.0f);
  if (complex_isnan(kz))
    return std::complex<real_t>(0.0f,0.0f);
  return std::exp(kz);
}

// give the Dawson function value at x
// used for Gaussian-based "Sellmeier" equation,
//  as it is the Hilbert transform of the Gaussian function
//  (susceptibility obeys Kramers-Kronig relations)
// based on Rybicki G.B., Computers in Physics, 3,85-87 (1989)
// this is the simplest implementation of the formula he provides,
//  he also suggests speed improvements in case
// evaluation of this becomes a bottleneck
// macro for the two versions because I don't want to lose precision in the
// double version but Intel Xe graphics need the constants as floats, and CUDA
// doesn't work with the
//[[maybe_unused]] attribute... and I don't like compiler warnings.
[[maybe_unused]] static float deviceDawson(const float x) {

  // parameters determining accuracy (higher n, smaller h -> more accurate but
  // slower)
  const int n = 15;
  const float h = 0.3f;

  // series expansion for small x
  if (std::abs(x) < 0.2f) {
    const float x2 = x * x;
    const float x4 = x2 * x2;
    return x * (1.0f - 2.0f * x2 / 3.0f + 4.0f * x4 / 15.0f -
                8.0f * x2 * x4 / 105.0f + (16.0f / 945.0f) * x4 * x4 -
                (32.0f / 10395.0f) * x4 * x4 * x2);
  }

  const int n0 = 2 * (int)(round(0.5f * x / h));
  const float x0 = h * n0;
  const float xp = x - x0;
  float d = 0.0f;
  for (int i = -n; i < n; i++) {
    if (i % 2 != 0) {
      d += std::exp(-(xp - i * h) * (xp - i * h)) / (i + n0);
    }
  }
  return invSqrtPi<float>() * d;
}

[[maybe_unused]] static double deviceDawson(const double x) {

  // parameters determining accuracy (higher n, smaller h -> more accurate but
  // slower)
  const int n = 15;
  const double h = 0.3;

  // series expansion for small x
  if (std::abs(x) < 0.2) {
    const double x2 = x * x;
    const double x4 = x2 * x2;
    return x * (1.0 - 2.0 * x2 / 3.0 + 4.0 * x4 / 15.0 - 8.0 * x2 * x4 / 105.0 +
                (16.0 / 945) * x4 * x4 - (32.0 / 10395) * x4 * x4 * x2);
  }

  const int n0 = 2 * (int)(round(0.5 * x / h));
  const double x0 = h * n0;
  const double xp = x - x0;
  double d = 0.0;
  for (int i = -n; i < n; i++) {
    if (i % 2 != 0) {
      d += std::exp(-(xp - i * h) * (xp - i * h)) / (i + n0);
    }
  }
  return invSqrtPi<double>() * d;
}
// Inner function for the Sellmeier equation to provide the refractive indices
// current equation form:
// n^2 = a[0] //background (high freq) contribution
//       + four resonances, purely real contribution
//       + parametrized low-frequency correction
//       + 2 complex-valued Lorenzian contribution
// inputs:
// a: 22 component array of the coefficients
// ls: lambda^2 (microns^2)
// omega: frequency (rad/s)
// ii: sqrt(-1)
// kL: 3183.9 i.e. (e * e / (epsilon_o * m_e)
template <typename real_t>
std::complex<real_t>
sellmeier_internal(
    real_t ls,
    const real_t omega,
    const GridDescription<real_t>& grid,
    const int eqn,
    const int offset,
    const bool takeSqrt = true) {

  const real_t omega2 = omega * omega;
  real_t realPart;
  std::complex<real_t> compPart;
  switch (eqn) {
  case 0:
    if (ls == -grid.sellmeier_coefficients[offset+3] || ls == -grid.sellmeier_coefficients[offset+6] || ls == -grid.sellmeier_coefficients[offset+9] || ls == -grid.sellmeier_coefficients[offset+12])
      return {};
    realPart = grid.sellmeier_coefficients[offset] + (grid.sellmeier_coefficients[offset+1] + grid.sellmeier_coefficients[offset+2] * ls) / (ls + grid.sellmeier_coefficients[offset+3]) +
               (grid.sellmeier_coefficients[offset+4] + grid.sellmeier_coefficients[offset+5] * ls) / (ls + grid.sellmeier_coefficients[offset+6]) +
               (grid.sellmeier_coefficients[offset+7] + grid.sellmeier_coefficients[offset+8] * ls) / (ls + grid.sellmeier_coefficients[offset+9]) +
               (grid.sellmeier_coefficients[offset+10] + grid.sellmeier_coefficients[offset+11] * ls) / (ls + grid.sellmeier_coefficients[offset+12]) + grid.sellmeier_coefficients[offset+13] * ls +
               grid.sellmeier_coefficients[offset+14] * ls * ls + grid.sellmeier_coefficients[offset+15] * ls * ls * ls;
    compPart = kLorentzian<real_t>() * grid.sellmeier_coefficients[offset+16] /
                   std::complex<real_t>(grid.sellmeier_coefficients[offset+17] - omega2, grid.sellmeier_coefficients[offset+18] * omega) +
               kLorentzian<real_t>() * grid.sellmeier_coefficients[offset+19] /
                   std::complex<real_t>(grid.sellmeier_coefficients[offset+20] - omega2, grid.sellmeier_coefficients[offset+21] * omega);
    return takeSqrt ? std::sqrt(maxN(realPart, 0.9f) + compPart)
                    : maxN(realPart, 0.9f) + compPart;
  case 1:
    // up to 7 Lorentzian lines
    compPart = grid.sellmeier_coefficients[offset+1] / std::complex<real_t>(grid.sellmeier_coefficients[offset+2] - omega2, grid.sellmeier_coefficients[offset+3] * omega) +
               grid.sellmeier_coefficients[offset+4] / std::complex<real_t>(grid.sellmeier_coefficients[offset+5] - omega2, grid.sellmeier_coefficients[offset+6] * omega) +
               grid.sellmeier_coefficients[offset+7] / std::complex<real_t>(grid.sellmeier_coefficients[offset+8] - omega2, grid.sellmeier_coefficients[offset+9] * omega) +
               grid.sellmeier_coefficients[offset+10] / std::complex<real_t>(grid.sellmeier_coefficients[offset+11] - omega2, grid.sellmeier_coefficients[offset+12] * omega) +
               grid.sellmeier_coefficients[offset+13] / std::complex<real_t>(grid.sellmeier_coefficients[offset+14] - omega2, grid.sellmeier_coefficients[offset+15] * omega) +
               grid.sellmeier_coefficients[offset+16] / std::complex<real_t>(grid.sellmeier_coefficients[offset+17] - omega2, grid.sellmeier_coefficients[offset+18] * omega) +
               grid.sellmeier_coefficients[offset+19] / std::complex<real_t>(grid.sellmeier_coefficients[offset+20] - omega2, grid.sellmeier_coefficients[offset+21] * omega);
    compPart *= kLorentzian<real_t>();
    compPart += grid.sellmeier_coefficients[offset];
    return takeSqrt ? std::complex<real_t>(
                          (std::sqrt(compPart)).real(),
                          -std::abs((std::sqrt(compPart)).imag()))
                    : compPart;
  case 2: {
    // Up to 7 complex Gaussian functions
    // the real part is the Hilbert transform of the Gaussian, th
    real_t scaledF;
    compPart = std::complex<real_t>(grid.sellmeier_coefficients[offset], 0.0f);
    for (int i = 0; i < 7; ++i) {
      if (grid.sellmeier_coefficients[offset+3 * i + 1] != 0.0f) {
        scaledF = (omega - grid.sellmeier_coefficients[offset+1 + 3 * i]) / (sqrtTwo<real_t>() * grid.sellmeier_coefficients[offset+2 + 3 * i]);
        compPart +=
            grid.sellmeier_coefficients[offset+3 + 3 * i] *
            std::complex<real_t>(-invSqrtPi<real_t>() * deviceDawson(scaledF),
                          -std::exp(-scaledF * scaledF));
      }
    }
    // always select branch with imaginary part < 0
    return takeSqrt ? std::complex<real_t>(
                          (std::sqrt(compPart)).real(),
                          -std::abs((std::sqrt(compPart)).imag()))
                    : compPart;
  }
  case 100: {
    if (ls == -grid.sellmeier_coefficients[offset+3] || ls == -grid.sellmeier_coefficients[offset+6] || ls == -grid.sellmeier_coefficients[offset+9] || ls == -grid.sellmeier_coefficients[offset+12])
      return {};
  }
    realPart = grid.sellmeier_coefficients[offset] + (grid.sellmeier_coefficients[offset+1] + grid.sellmeier_coefficients[offset+2] * ls) / (ls + grid.sellmeier_coefficients[offset+3]) +
               (grid.sellmeier_coefficients[offset+4] + grid.sellmeier_coefficients[offset+5] * ls) / (ls + grid.sellmeier_coefficients[offset+6]) +
               (grid.sellmeier_coefficients[offset+7] + grid.sellmeier_coefficients[offset+8] * ls) / (ls + grid.sellmeier_coefficients[offset+9]) +
               (grid.sellmeier_coefficients[offset+10] + grid.sellmeier_coefficients[offset+11] * ls) / (ls + grid.sellmeier_coefficients[offset+12]) + grid.sellmeier_coefficients[offset+13] * ls +
               grid.sellmeier_coefficients[offset+14] * ls * ls + grid.sellmeier_coefficients[offset+15] * ls * ls * ls;
    //"real-valued equation has no business being < 1" - causality
    return takeSqrt
               ? std::complex<real_t>(std::sqrt(maxN(realPart, 0.9f)), 0.0f)
               : maxN(realPart, 0.9f);
  default:
    return cOne<std::complex<real_t>>();
  }
  return cOne<std::complex<real_t>>();
}

template <typename real_t>
real_t square(const real_t x) { return x * x; }

// Sellmeier equation for refractive indices
template <typename real_t>
static real_t
sellmeierDevice(std::complex<real_t>& ne, std::complex<real_t>& no, const GridDescription<real_t>& grid,
                const real_t f, const real_t theta, const real_t phi,
                const int type, const int eqn, const bool takeSqrt = true) {

  if (f == 0.0f) {
    ne = cOne<std::complex<real_t>>();
    no = cOne<std::complex<real_t>>();
    return real_t{};
  } // exit immediately for f=0
  real_t ls = 1.0e6f * lightC<real_t>() / f; // wavelength in microns
  ls *= ls;                         // only wavelength^2 is ever used
  const real_t omega = twoPi<real_t>() * maxN(f, -f);

  // option 0: isotropic
  if (type == 0) {
    ne = sellmeier_internal<real_t>(ls, omega, grid, eqn, 0, takeSqrt);
    no = ne;
    return real_t{};
  }

  // option 1: uniaxial
  else if (type == 1) {
    std::complex<real_t> na =
        sellmeier_internal<real_t>(ls, omega, grid, eqn, 0, false);
    std::complex<real_t> nb =
        sellmeier_internal<real_t>(ls, omega, grid, eqn, 22, false);

    real_t cosT = std::cos(theta);
    cosT *= cosT;
    real_t sinT = std::sin(theta);
    sinT *= sinT;
    if (takeSqrt) {
      no = std::sqrt(na);
      ne = std::sqrt((na * nb) / (nb * cosT + na * sinT));
    } else {
      no = na;
      ne = (na * nb) / (nb * cosT + na * sinT);
    }
    return real_t{};
  }
  // option 2: biaxial
  else {
    std::complex<real_t> na =
        sellmeier_internal<real_t>(ls, omega, grid, eqn, 0, false);
    std::complex<real_t> nb =
        sellmeier_internal<real_t>(ls, omega, grid, eqn, 22, false);
    std::complex<real_t> nc =
        sellmeier_internal<real_t>(ls, omega, grid, eqn, 44, false);
    real_t cp = std::cos(phi);
    real_t sp = std::sin(phi);
    real_t ct = std::cos(theta);
    real_t st = std::sin(theta);

    real_t d = (na.real() == nb.real())
                     ? real_t{}
                     : 0.5f * std::atan(
                                  std::sin(2 * phi) * ct /
                                  (((1.0f / nb.real() - 1.0f / nc.real()) /
                                    (1.0f / na.real() - 1.0f / nb.real())) *
                                       st * st -
                                   cp * cp * ct * ct + sp * sp));
    real_t cd = std::cos(d);
    real_t sd = std::sin(d);

    std::complex<real_t> nTop = na * nb * nc;

    ne = nTop / (na * nb * st * st * cd * cd +
                  na * nc * square(sd * cp + sp * cd * ct) +
                  nb * nc * square(sd * sp - cd * cp * ct));

    no = nTop / (na * nb * st * st * sd * sd +
                  na * nc * square(sd * sp * ct - cd * cp) +
                  nb * nc * square(sd * cp * ct + sp * cd));

    if (takeSqrt) {
      ne = std::sqrt(ne);
      no = std::sqrt(no);
    }
    return d;
  }
}

template <std::floating_point deviceFP>
deviceFP find_crystal_index(
    const GridDescription<deviceFP>& grid,
    const int64_t i, std::complex<deviceFP>& n1,
    std::complex<deviceFP>& n2) {

  uint32_t h = 1 + i % (grid.n_freq - 1);
  uint32_t col = i / (grid.n_freq - 1);
  uint32_t k = col / grid.n_space_x;
  uint32_t j = col - k * grid.n_space_x;

  deviceFP f = grid.frequency_step * h;
  deviceFP kx1 =
      (lightC<deviceFP>() / (twoPi<deviceFP>() * f)) *
      (j * grid.dk_x - (j >= (grid.n_space_x / 2)) * (grid.dk_x * grid.n_space_x));
  deviceFP ky1 = grid.is_3d ? (lightC<deviceFP>() / (twoPi<deviceFP>() * f)) *
                                 (k * grid.dk_y - (k >= (grid.n_space_y / 2)) *
                                                     (grid.dk_y * grid.n_space_y))
                           : deviceFP{};
  // alpha is deviation from crystal Theta (x2 polarizations)
  // beta is deviation from crystal Phi
  //

  std::complex<deviceFP> n[4][2]= {
      {std::complex<deviceFP>(0.0f,0.0f), std::complex<deviceFP>(0.0f,0.0f)},
      {std::complex<deviceFP>(0.0f,0.0f), std::complex<deviceFP>(0.0f,0.0f)},
      {std::complex<deviceFP>(0.0f,0.0f), std::complex<deviceFP>(0.0f,0.0f)},
      {std::complex<deviceFP>(0.0f,0.0f), std::complex<deviceFP>(0.0f,0.0f)}};
  std::complex<deviceFP> nW = std::complex<deviceFP>(0.0f,0.0f);
  sellmeierDevice(n[0][0], n[0][1], grid, f,
                  grid.crystal_theta, grid.crystal_phi, grid.crystal_axes,
                  grid.sellmeier_type, true);
  if (grid.crystal_axes == 0) {
    n1 = n[0][0];
    n2 = n[0][1];
    return deviceFP{};
  }

  deviceFP gradient[2][2] = {{0.0f, 0.0f}, {0.0f, 0.0f}};
  deviceFP alpha[2] = {std::asin(kx1 / n[0][0].real()),
                       std::asin(kx1 / n[0][1].real())};
  deviceFP beta[2] = {std::asin(ky1 / n[0][0].real()),
                      std::asin(ky1 / n[0][1].real())};

  deviceFP gradientStep = 1.0e-6f;
  deviceFP gradientFactor = 0.5f / gradientStep;
  int it = 0;
  int maxiter = 64;
  deviceFP gradientTol = 1e-3f;
  // emperical testing:
  //  converges to double precision limit in two iterations for BBO
  //  converges in 32 iterations in BiBO

  deviceFP errArray[4][2] = {{0.0f, 0.0f}, {0.0f, 0.0f}, {0.0f, 0.0f}, {0.0f, 0.0f}};
  if (grid.crystal_axes == 1) {
    maxiter = 64;
    sellmeierDevice(n[0][0], nW, grid, f,
                    grid.crystal_theta + alpha[0] + gradientStep,
                    grid.crystal_phi, grid.crystal_axes, grid.sellmeier_type, true);
    sellmeierDevice(n[1][0], nW, grid, f,
                    grid.crystal_theta + alpha[0] - gradientStep,
                    grid.crystal_phi, grid.crystal_axes, grid.sellmeier_type, true);
    if (complex_isnan(n[0][0]) || complex_isnan(n[1][0])) {
      n1 = std::complex<deviceFP>(0.0f,0.0f);
      n2 = std::complex<deviceFP>(0.0f,0.0f);
      return deviceFP{};
    }
    errArray[0][0] =
        std::sin(alpha[0] + gradientStep) * n[0][0].real() - kx1;
    errArray[1][0] =
        std::sin(alpha[0] - gradientStep) * n[1][0].real() - kx1;
    gradient[0][0] = gradientFactor * (errArray[0][0] - errArray[1][0]);

    for (it = 0; it < maxiter; ++it) {
      if (complex_isnan(n[0][0]) || complex_isnan(n[1][0])) {
        n1 = std::complex<deviceFP>(0.0f,0.0f);
        n2 = std::complex<deviceFP>(0.0f,0.0f);
        return deviceFP{};
      }
      if (std::abs(gradient[0][0]) > gradientTol) {
        alpha[0] -= 0.5f * (errArray[0][0] + errArray[1][0]) / gradient[0][0];
      } else {
        break;
      }

      sellmeierDevice(n[0][0], nW, grid, f,
                      grid.crystal_theta + alpha[0] + gradientStep,
                      grid.crystal_phi, grid.crystal_axes, grid.sellmeier_type, true);
      sellmeierDevice(n[1][0], nW, grid, f,
                      grid.crystal_theta + alpha[0] - gradientStep,
                      grid.crystal_phi, grid.crystal_axes, grid.sellmeier_type, true);
      errArray[0][0] =
          std::sin(alpha[0] + gradientStep) * n[0][0].real() - kx1;
      errArray[1][0] =
          std::sin(alpha[0] - gradientStep) * n[1][0].real() - kx1;
      gradient[0][0] = gradientFactor * (errArray[0][0] - errArray[1][0]);
    }
    sellmeierDevice(n[0][0], nW, grid, f,
                    grid.crystal_theta + alpha[0], grid.crystal_phi,
                    grid.crystal_axes, grid.sellmeier_type, true);
    sellmeierDevice(nW, n[1][1], grid, f,
                    grid.crystal_theta + alpha[1], grid.crystal_phi,
                    grid.crystal_axes, grid.sellmeier_type, true);
    n1 = n[0][0];
    n2 = n[1][1];
    return deviceFP{};
  }

  if (grid.crystal_axes == 2) {
    sellmeierDevice(n[0][0], nW, grid, f,
                    grid.crystal_theta + alpha[0] + gradientStep,
                    grid.crystal_phi + beta[0], grid.crystal_axes,
                    grid.sellmeier_type, true);
    sellmeierDevice(n[1][0], nW, grid, f,
                    grid.crystal_theta + alpha[0] - gradientStep,
                    grid.crystal_phi + beta[0], grid.crystal_axes,
                    grid.sellmeier_type, true);
    sellmeierDevice(n[2][0], nW, grid, f,
                    grid.crystal_theta + alpha[0],
                    grid.crystal_phi + beta[0] + gradientStep, grid.crystal_axes,
                    grid.sellmeier_type, true);
    sellmeierDevice(n[3][0], nW, grid, f,
                    grid.crystal_theta + alpha[0],
                    grid.crystal_phi + beta[0] - gradientStep, grid.crystal_axes,
                    grid.sellmeier_type, true);
    sellmeierDevice(nW, n[0][1], grid, f,
                    grid.crystal_theta + alpha[1] + gradientStep,
                    grid.crystal_phi + beta[1], grid.crystal_axes,
                    grid.sellmeier_type, true);
    sellmeierDevice(nW, n[1][1], grid, f,
                    grid.crystal_theta + alpha[1] - gradientStep,
                    grid.crystal_phi + beta[1], grid.crystal_axes,
                    grid.sellmeier_type, true);
    sellmeierDevice(nW, n[2][1], grid, f,
                    grid.crystal_theta + alpha[1],
                    grid.crystal_phi + beta[1] + gradientStep, grid.crystal_axes,
                    grid.sellmeier_type, true);
    sellmeierDevice(nW, n[3][1], grid, f,
                    grid.crystal_theta + alpha[1],
                    grid.crystal_phi + beta[1] - gradientStep, grid.crystal_axes,
                    grid.sellmeier_type, true);
    if (complex_isnan(n[0][0]) || complex_isnan(n[1][0])) {
      n1 = n[0][0];
      n2 = n[0][1];
      return deviceFP{};
    }
    errArray[0][0] =
        std::sin(alpha[0] + gradientStep) * n[0][0].real() - kx1;
    errArray[1][0] =
        std::sin(alpha[0] - gradientStep) * n[1][0].real() - kx1;
    errArray[2][0] =
        std::sin(beta[0] + gradientStep) * n[2][0].real() - ky1;
    errArray[3][0] =
        std::sin(beta[0] - gradientStep) * n[3][0].real() - ky1;
    errArray[0][1] =
        std::sin(alpha[1] + gradientStep) * n[0][1].real() - kx1;
    errArray[1][1] =
        std::sin(alpha[1] - gradientStep) * n[1][1].real() - kx1;
    errArray[2][1] =
        std::sin(beta[1] + gradientStep) * n[2][1].real() - ky1;
    errArray[3][1] =
        std::sin(beta[1] - gradientStep) * n[3][1].real() - ky1;
    gradient[0][0] = gradientFactor * (errArray[0][0] - errArray[1][0]);
    gradient[1][0] = gradientFactor * (errArray[2][0] - errArray[3][0]);
    gradient[0][1] = gradientFactor * (errArray[0][1] - errArray[1][1]);
    gradient[1][1] = gradientFactor * (errArray[2][1] - errArray[3][1]);

    for (it = 0; it < maxiter; ++it) {
      if (complex_isnan(n[0][0]) || complex_isnan(n[1][0])) {
        n1 = std::complex<deviceFP>(0.0f,0.0f);
        n2 = std::complex<deviceFP>(0.0f,0.0f);
        return deviceFP{};
      }
      if (std::abs(gradient[0][0]) > 1e-2f)
        alpha[0] -= 0.25f * (errArray[0][0] + errArray[1][0]) / gradient[0][0];
      if (std::abs(gradient[1][0]) > 1e-2f)
        beta[0] -= 0.25f * (errArray[2][0] + errArray[3][0]) / gradient[1][0];
      if (std::abs(gradient[0][1]) > 1e-2f)
        alpha[1] -= 0.25f * (errArray[0][1] + errArray[1][1]) / gradient[0][1];
      if (std::abs(gradient[1][1]) > 1e-2f)
        beta[1] -= 0.25f * (errArray[2][1] + errArray[3][1]) / gradient[1][1];

      if (maxN(maxN(std::abs(gradient[0][0]),
                    std::abs(gradient[1][0])),
               maxN(std::abs(gradient[0][1]),
                    std::abs(gradient[1][1]))) < gradientTol)
        break;
      sellmeierDevice(n[0][0], nW, grid, f,
                      grid.crystal_theta + alpha[0] + gradientStep,
                      grid.crystal_phi + beta[0], grid.crystal_axes,
                      grid.sellmeier_type, true);
      sellmeierDevice(n[1][0], nW, grid, f,
                      grid.crystal_theta + alpha[0] - gradientStep,
                      grid.crystal_phi + beta[0], grid.crystal_axes,
                      grid.sellmeier_type, true);
      sellmeierDevice(n[2][0], nW, grid, f,
                      grid.crystal_theta + alpha[0],
                      grid.crystal_phi + beta[0] + gradientStep, grid.crystal_axes,
                      grid.sellmeier_type, true);
      sellmeierDevice(n[3][0], nW, grid, f,
                      grid.crystal_theta + alpha[0],
                      grid.crystal_phi + beta[0] - gradientStep, grid.crystal_axes,
                      grid.sellmeier_type, true);
      sellmeierDevice(nW, n[0][1], grid, f,
                      grid.crystal_theta + alpha[1] + gradientStep,
                      grid.crystal_phi + beta[1], grid.crystal_axes,
                      grid.sellmeier_type, true);
      sellmeierDevice(nW, n[1][1], grid, f,
                      grid.crystal_theta + alpha[1] - gradientStep,
                      grid.crystal_phi + beta[1], grid.crystal_axes,
                      grid.sellmeier_type, true);
      sellmeierDevice(nW, n[2][1], grid, f,
                      grid.crystal_theta + alpha[1],
                      grid.crystal_phi + beta[1] + gradientStep, grid.crystal_axes,
                      grid.sellmeier_type, true);
      sellmeierDevice(nW, n[3][1], grid, f,
                      grid.crystal_theta + alpha[1],
                      grid.crystal_phi + beta[1] - gradientStep, grid.crystal_axes,
                      grid.sellmeier_type, true);
      errArray[0][0] =
          std::sin(alpha[0] + gradientStep) * n[0][0].real() - kx1;
      errArray[1][0] =
          std::sin(alpha[0] - gradientStep) * n[1][0].real() - kx1;
      errArray[2][0] =
          std::sin(beta[0] + gradientStep) * n[2][0].real() - ky1;
      errArray[3][0] =
          std::sin(beta[0] - gradientStep) * n[3][0].real() - ky1;
      errArray[0][1] =
          std::sin(alpha[1] + gradientStep) * n[0][1].real() - kx1;
      errArray[1][1] =
          std::sin(alpha[1] - gradientStep) * n[1][1].real() - kx1;
      errArray[2][1] =
          std::sin(beta[1] + gradientStep) * n[2][1].real() - ky1;
      errArray[3][1] =
          std::sin(beta[1] - gradientStep) * n[3][1].real() - ky1;
      gradient[0][0] = gradientFactor * (errArray[0][0] - errArray[1][0]);
      gradient[1][0] = gradientFactor * (errArray[2][0] - errArray[3][0]);
      gradient[0][1] = gradientFactor * (errArray[0][1] - errArray[1][1]);
      gradient[1][1] = gradientFactor * (errArray[2][1] - errArray[3][1]);
    }
    deviceFP d = sellmeierDevice(
        n[0][0], nW, grid, f, grid.crystal_theta + alpha[0],
        grid.crystal_phi + beta[0], grid.crystal_axes, grid.sellmeier_type, true);
    sellmeierDevice(nW, n[1][1], grid, f,
                    grid.crystal_theta + alpha[1], grid.crystal_phi + beta[1],
                    grid.crystal_axes, grid.sellmeier_type, true);
    n1 = n[0][0];
    n2 = n[1][1];
    return d;
  }
  return deviceFP{};
}
template <std::floating_point F>
struct PrepareCartesianGrids {
  const GridDescription<F>* grid;
  F* biaxial_delta;
  std::complex<F>* propagation_const;
  std::complex<F>* polarization_const;
  std::complex<F>* chi_linear;
  void operator()(const uint32_t local_index) const {
    const uint32_t j = local_index/(grid[0].n_freq-1);       // spatial coordinate
    const uint32_t k = 1 + local_index % (grid[0].n_freq - 1); // temporal                          // coordinate
    const uint32_t i = k + j * grid[0].n_freq;

    // frequency being resolved by current thread
    const F f = k * grid[0].frequency_step;

    // propagation_const[i] = std::complex<F>(1.0f,0.0f);
    // propagation_const[i + grid[0].n_grid_complex] = std::complex<F>(1.0f,0.0f);
    // polarization_const[i] = std::complex<F>(1.0f,0.0f);
    // polarization_const[i + grid[0].n_grid_complex] = std::complex<F>(1.0f,0.0f);
    // return;
    // transverse wavevector being resolved
    const F dk =
        j * grid[0].dk_x -
        (j >= (grid[0].n_space_x / 2)) *
            (grid[0].dk_x * grid[0].n_space_x); // frequency grid in transverse direction
    std::complex<F> n_ext(1.0f, 0.0f);
    std::complex<F> n_ord(1.0f, 0.0f); //FIXME: actually calculate n
//     F d = find_crystal_index(grid[0], local_index, n_ext, n_ord);
//
//     if (grid[0].crystal_axes == 2 && i < grid[0].n_grid_complex)
//       biaxial_delta[i] = d;
//     else biaxial_delta[i]={};
    biaxial_delta[i] = {};
    // if the refractive index was returned weird,
    // then the index isn't valid, so set the propagator to zero for that
    // frequency
    // if (n_ext.real() < 0.9f || n_ord.real() < 0.9f || complex_isnan(n_ext) ||
    //     complex_isnan(n_ord)) {
    //   propagation_const[i] = 0.0f;
    //   propagation_const[i + grid[0].n_grid_complex] = {};
    //   polarization_const[i] = {};
    //   polarization_const[i + grid[0].n_grid_complex] = {};
    //   return;
    // }

    const std::complex<F> k0 = std::complex<F>(twoPi<F>()
        * grid[0].n0.real() * f / lightC<F>(), 0.0f);
    const std::complex<F> ke = twoPi<F>() * n_ext * f / lightC<F>();
    const std::complex<F> ko = twoPi<F>() * n_ord * f / lightC<F>();

    // chi11 factor, also multiplied by -sqrt(-1)!
    const std::complex<F> chi11 = (grid[0].uses_millers_rule)
                                    ? std::complex<F>(chi_linear[k].imag(),
                                                    -chi_linear[k].real())
                                    : cOne<std::complex<F>>();
    const std::complex<F> chi12 = (grid[0].uses_millers_rule)
                                    ? std::complex<F>(chi_linear[k + grid[0].n_grid_complex].imag(),
                                                    -chi_linear[k + grid[0].n_grid_complex].real())
                                    : cOne<std::complex<F>>();

    const std::complex<F> kz1 =
        std::sqrt(ke - dk) * std::sqrt(ke + dk);
    const std::complex<F> kz2 =
        std::sqrt(ko - dk) * std::sqrt(ko + dk);

    // if (kz1.real() > 0.0f && kz2.real() > 0.0f && !complex_isnan(k0) &&
    //     !complex_isnan(kz1) && !complex_isnan(kz2)) {
      propagation_const[i] =
          fourier_propagator(ke, dk, F{}, k0.real(), 0.5f * grid[0].dz);
      propagation_const[i + grid[0].n_grid_complex] =
          fourier_propagator(ko, dk, F{}, k0.real(), 0.5f * grid[0].dz);
      polarization_const[i] =
          std::pow(chi_linear[k] + static_cast<F>(1.0f), (F)0.25f) * chi11 *
          (twoPi<F>() * twoPi<F>() * f * f) /
          ((2.0f * lightC<F>() * lightC<F>() * kz1)) * grid[0].dz;
      polarization_const[i + grid[0].n_grid_complex] =
          std::pow(chi_linear[k + grid[0].n_grid_complex] + static_cast<F>(1.0f), F(0.25f)) * chi12 *
          (twoPi<F>() * twoPi<F>() * f * f) /
          ((2.0f * lightC<F>() * lightC<F>() * kz2)) * grid[0].dz;
    // } else {
    //   propagation_const[i] = {};
    //   propagation_const[i + grid[0].n_grid_complex] = {};
    //   polarization_const[i] = {};
    //   polarization_const[i + grid[0].n_grid_complex] = {};
    // }


    polarization_const[i] = {};
    polarization_const[i + grid[0].n_grid_complex] = {};
    // if (complex_isnan(propagation_const[i]) ||
    //     complex_isnan(propagation_const[i + grid[0].n_grid_complex]) ||
    //     complex_isnan(polarization_const[i]) ||
    //     complex_isnan(polarization_const[i + grid[0].n_grid_complex])) {
    //   propagation_const[i] = {};
    //   propagation_const[i + grid[0].n_grid_complex] = {};
    //   polarization_const[i] = {};
    //   polarization_const[i + grid[0].n_grid_complex] = {};
    // }
  }
};
template struct PrepareCartesianGrids<float>;
template struct PrepareCartesianGrids<double>;

template <std::floating_point deviceFP>
struct GetChiLinearKernel {
  GridDescription<deviceFP>* grid;
  std::complex<deviceFP>* chiLinear;
  deviceFP* inverseChiLinear;
  deviceFP* fieldFactor;
  void operator()(const uint32_t i) const {
    // frequency being resolved by current thread
    const deviceFP f = static_cast<deviceFP>(i) * grid[0].frequency_step;
    std::complex<deviceFP> ne, no;
    if (i < grid[0].n_time / 2) {
      sellmeierDevice(ne, no, grid[0], f, grid[0].crystal_theta,
                      grid[0].crystal_phi, grid[0].crystal_axes, grid[0].sellmeier_type,
                      false); // note: false to applySqrt, so it returns n^2

      chiLinear[i] = ne - static_cast<deviceFP>(1.0f);
      chiLinear[i+grid[0].n_freq] = no - static_cast<deviceFP>(1.0f);
      if (i > 0 && i < (grid[0].n_freq - 1) && chiLinear[i].real() != 0.0f &&
          chiLinear[i+grid[0].n_freq].real() != 0.0f) {
        inverseChiLinear[i] = 1.0f / chiLinear[i].real();
        inverseChiLinear[i+grid[0].n_freq] = 1.0f / chiLinear[i+grid[0].n_freq].real();
      } else {
        inverseChiLinear[i] = {};
        inverseChiLinear[i+grid[0].n_freq] = {};
      }

      fieldFactor[i] =
          std::pow(chiLinear[i].real() + 1.0f, -0.25f);
      // account for the effective field strength in the medium (1/n)
      fieldFactor[i+grid[0].n_freq] =
          std::pow(chiLinear[i+grid[0].n_freq].real() + 1.0f, -0.25f);
      if (grid[0].uses_millers_rule) {
        fieldFactor[i] *= chiLinear[i].real();
        fieldFactor[i+grid[0].n_freq] *= chiLinear[i+grid[0].n_freq].real();
      }
      fieldFactor[i] *= grid[0].fft_normalization;
      fieldFactor[i+grid[0].n_freq] *= grid[0].fft_normalization;
      if (complex_isnan(ne) || complex_isnan(no) ||
          complex_isnan(chiLinear[i]) ||
          complex_isnan(chiLinear[i+grid[0].n_freq]) || std::isnan(fieldFactor[i]) ||
          std::isnan(fieldFactor[i+grid[0].n_freq]) || std::isnan(inverseChiLinear[i]) ||
          std::isnan(inverseChiLinear[i+grid[0].n_freq]) || ne.real() < 0.9f ||
          no.real() < 0.9f || ne.imag() > 0.0f || no.imag() > 0.0f) {
        ne = std::complex<deviceFP>(1.0f,0);
        no = ne;
        fieldFactor[i] = {};
        fieldFactor[i+grid[0].n_freq] = {};
        inverseChiLinear[i] = {};
        inverseChiLinear[i+grid[0].n_freq] = {};
        chiLinear[i] = {};
        chiLinear[i+grid[0].n_freq] = {};
      }
    }

    if (i == 81) {
      std::complex<deviceFP> n0;
      sellmeierDevice(n0, no, grid[0],
                      std::abs(grid[0].frequency_center), grid[0].crystal_theta,
                      grid[0].crystal_phi, grid[0].crystal_axes, grid[0].sellmeier_type);
      grid[0].n0 = no;
      chiLinear[grid[0].n_time / 2] = std::complex<deviceFP>(1.0f,0.0f);
      chiLinear[grid[0].n_time / 2+grid[0].n_freq] = std::complex<deviceFP>(1.0f,0.0f);
      fieldFactor[grid[0].n_time / 2] = {};
      fieldFactor[grid[0].n_time / 2+grid[0].n_freq] = {};
      inverseChiLinear[grid[0].n_time / 2] =
          1.0f / chiLinear[grid[0].n_time / 2].real();
      inverseChiLinear[grid[0].n_time / 2+grid[0].n_freq] =
          1.0f / chiLinear[grid[0].n_time / 2+grid[0].n_freq].real();
    }

    // apply Miller's rule to nonlinear coefficients
    if (!grid[0].uses_millers_rule || i > 80) {
      return;
    }
    deviceFP chi11[7];

    for (int im = (i > 17) * 3; im < 7; ++im) {
      if (grid[0].reference_frequencies[im] == 0.0f) {
        chi11[im] = 100000.0f;
      } else {
        sellmeierDevice(ne, no, grid[0],
                        grid[0].reference_frequencies[im], grid[0].crystal_theta,
                        grid[0].crystal_phi, grid[0].crystal_axes, grid[0].sellmeier_type,
                        false); // note: false to applySqrt, so it returns n^2
        chi11[im] = no.real() - 1.0f;
      }
    }

    // normalize chi2 tensor values
    if (i < 18) {
      grid[0].chi2_tensor[i] /= chi11[0] * chi11[1] * chi11[2];
      if (std::isnan(grid[0].chi2_tensor[i]))
        grid[0].chi2_tensor[i] = {};
    }

    // normalize chi3 tensor values
    grid[0].chi3_tensor[i] /= chi11[3] * chi11[4] * chi11[5] * chi11[6];
    if (std::isnan(grid[0].chi3_tensor[i]))
      grid[0].chi3_tensor[i] = {};
  }
};
template struct GetChiLinearKernel<float>;
template struct GetChiLinearKernel<double>;

template <std::floating_point F>
void prepare_grids(vpp::VulkanDevice& device, Allocation<F, vpp::VulkanBuffer>& allocation){

    device.launch_kernel<1>(GetChiLinearKernel<F>{
        .grid = allocation.grid_device.template as<GridDescription<F>>(),
        .chiLinear = allocation.chi_linear.template as<std::complex<F>>(),
        .inverseChiLinear = allocation.chi_linear_inverse.template as<F>(),
        .fieldFactor = allocation.field_factor.template as<F>()
    },82);
    if(allocation.grid.is_3d){

    }
    else if(allocation.grid.is_cylindric){

    }
    else{
        device.launch_kernel<64>(PrepareCartesianGrids<F>{
            .grid=allocation.grid_device. template as<GridDescription<F>>(),
            .biaxial_delta=allocation.biaxial_delta. template as<F>(),
            .propagation_const=allocation.propagation_const. template as<std::complex<F>>(),
            .polarization_const=allocation.polarization_const. template as<std::complex<F>>(),
            .chi_linear=allocation.chi_linear. template as<std::complex<F>>()},
        allocation.grid.n_grid_real/128);
    }
}

template <std::floating_point deviceFP>
static inline deviceFP laguerre_prefactor(const uint32_t p, const uint32_t l){
    deviceFP product = vPi<deviceFP>();
    for (unsigned int k = 1; k <= l; ++k) {
        product *= static_cast<deviceFP>(p + k);
    }
    return std::sqrt(2.0f/product);
}

template <std::floating_point deviceFP>
static inline deviceFP generalized_laguerre(const deviceFP x, const uint32_t alpha, const uint32_t n){
    switch(n){
        case 0u: return 1.0f;
        case 1u: return static_cast<deviceFP>(1u + alpha) - x;
        case 2u: return 0.5f * (x * x - static_cast<deviceFP>(2u * (alpha + 2u)) * x + static_cast<deviceFP>((alpha + 1u)*(alpha + 2u)));
    }
    deviceFP Lk = static_cast<deviceFP>(1u + alpha) - x;
    deviceFP Lminus = 1.0f;
    const uint32_t alpha_plus_1 = alpha+1u;
    for(uint32_t k = 1; k < n; k++){
        deviceFP Lnext = ((static_cast<deviceFP>(2u * k + alpha_plus_1) - x) * Lk - static_cast<deviceFP>(k + alpha) * Lminus)/static_cast<deviceFP>(k + 1u);
        Lminus = Lk;
        Lk = Lnext;
    }
    return Lk;
}

template <std::floating_point deviceFP>
static inline constexpr deviceFP hermite(const deviceFP x, const uint32_t n){
    switch(n){
        case 0u: return 1.0f;
        case 1u: return x;
        default: {
            deviceFP Hminus = 1.0f;
            deviceFP H = x;
            deviceFP normalization_factor = 1.0f;
            for(uint32_t k = 1; k<n; k++){
                deviceFP Hnext = x * H - static_cast<deviceFP>(k) * Hminus;
                //sqrt outside of loop would be faster but overflows too fast
                normalization_factor *= std::sqrt(static_cast<deviceFP>(k+1u));
                Hminus = H;
                H = Hnext;
            }
            return H/normalization_factor;
        }
    }
}


template <std::floating_point T>
T modulus_squared(const std::complex<T>& x){
    return x.real()*x.real() + x.imag()*x.imag();
}



template<std::floating_point deviceFP>
class BeamGenerationKernel2D {
public:
  std::complex<deviceFP>* field;
  Pulse<deviceFP>* p;
  vpp::Atomic<deviceFP>* pulseSum;
  GridDescription<deviceFP>* grid;
  std::complex<deviceFP>* loadedField;
  deviceFP* materialPhase;
  const bool hasLoadedField;
  void operator()(const uint32_t i) const {
    const uint32_t h = 1 + i % (grid[0].n_freq - 1);
    const uint32_t j = i / (grid[0].n_freq - 1);
    const uint32_t idx = h + j * (grid[0].n_freq);
    const deviceFP f = static_cast<deviceFP>(h) * grid[0].frequency_step;
    const deviceFP f_delta = f - p[0].frequency;
    const deviceFP w = twoPi<deviceFP>() * f_delta;

    // supergaussian pulse spectrum, if no input pulse specified
    std::complex<deviceFP> specfac = std::complex<deviceFP>(
        -std::pow(std::abs(f_delta / p[0].bandwidth), static_cast<deviceFP>(p[0].sgOrder)),
        0.0f);

    specfac = complex_isnan(specfac) ? std::complex<deviceFP>() : specfac;

    // if (std::isnan(materialPhase[h])) {
    //   field[idx] = std::complex<deviceFP>{};
    //   field[idx + grid[0].n_grid_complex] = std::complex<deviceFP>{};
    //   return;
    // }
    std::complex<deviceFP> specphase = std::complex<deviceFP>(
        0.0f,
        -(p[0].cep +
          twoPi<deviceFP>() * f * (p[0].delay - 0.5f * grid[0].dt * grid[0].n_time) +
          0.5f * p[0].gdd * w * w + sixth<deviceFP>() * p[0].tod * w * w * w ));//+materialPhase[h]));
    specfac = std::exp(specfac + specphase);

    //if(i==0) pulseSum[0].add(grid[0].sellmeier_coefficients[0]);
    // if (hasLoadedField) {
    //   specfac = loadedField[h] * std::exp(specphase);
    // }
    std::complex<deviceFP> ne, no;
    sellmeierDevice(ne, no, grid[0], f, grid[0].crystal_theta,
                    grid[0].crystal_phi, grid[0].crystal_axes, grid[0].sellmeier_type);

    // if(complex_isnan(no))pulseSum[0].add(no.real());
    if (complex_isnan(ne) || complex_isnan(no)) {
      field[idx] = std::complex<deviceFP>{};
      field[idx + grid[0].n_grid_complex] = std::complex<deviceFP>{};
      return;
    }
    std::complex<deviceFP> total_field(0.0f, 0.0f);
    deviceFP net_r = 0.0f;
    deviceFP net_weight = 0.0f;
    const deviceFP ko = twoPi<deviceFP>() * no.real() * f / lightC<deviceFP>();
    //int mode_index = 0;
    for(int mode_index = 0; mode_index < p[0].beam_spec.relevant_modes; mode_index++){
        deviceFP f_series = 1e-12f * f_delta;
        deviceFP beamwaist = p[0].beam_spec.waist[mode_index][0] + p[0].beamwaist;
        deviceFP x_offset = p[0].beam_spec.x_offset[mode_index][0] + p[0].x_offset;
        deviceFP z_offset = p[0].beam_spec.z_offset[mode_index][0] + p[0].z_offset;
        deviceFP angle_x = p[0].beam_spec.angle_x[mode_index][0] + p[0].angle_x_offset;
        deviceFP mode_weight = p[0].beam_spec.weight[mode_index];
        deviceFP mode_phase = p[0].beam_spec.phase[mode_index];
        for(int expansion_index = 1; expansion_index < p[0].beam_spec.relevant_expansion; expansion_index++){
            beamwaist += p[0].beam_spec.waist[mode_index][expansion_index] * f_series;
            x_offset += p[0].beam_spec.x_offset[mode_index][expansion_index] * f_series;
            z_offset += p[0].beam_spec.z_offset[mode_index][expansion_index] * f_series;
            angle_x += p[0].beam_spec.angle_x[mode_index][expansion_index] * f_series;
            f_series *= 1e-12f * f_delta;
        }
        const deviceFP zR = vPi<deviceFP>() * beamwaist * beamwaist *
                            no.real() * f / lightC<deviceFP>();

        const deviceFP rB =
            (x_offset - grid[0].dx * (-0.5f * grid[0].n_space_x + (deviceFP)j) -
             0.25f * grid[0].dx);
        const deviceFP r = rB * std::cos(angle_x) -
                           z_offset * std::sin(angle_x);
        const deviceFP z = rB * std::sin(angle_x) +
                           z_offset * std::cos(angle_x);

        const deviceFP wz =
            beamwaist * std::sqrt(1.0f + (z * z / (zR * zR)));
        const deviceFP Rz =
            (z != 0.0f) ? z * (1.0f + (zR * zR / (z * z))) : 1.0e15f;
        const deviceFP phi = std::atan(z / zR);
        std::complex<deviceFP> mode_field =
            std::complex<deviceFP>(0.0f, 1.0f) *
                (ko * (z - z_offset) + ko * r * r / (2.0f * Rz) - phi + mode_phase) -
            r * r / (wz * wz);
        mode_field = complex_isnan(mode_field) ? std::complex<deviceFP>{}
                              : (mode_weight * beamwaist / wz) * std::exp(mode_field);

        switch(p[0].beam_spec.basis){
            // in 2D mode, phi is not calculated or used
            case BeamBasis::laguerre:
                mode_field *=
                    std::pow(std::abs(r) * sqrtTwo<deviceFP>() / wz, static_cast<deviceFP>(std::abs(p[0].beam_spec.upper[mode_index])))
                    * laguerre_prefactor<deviceFP>(p[0].beam_spec.lower[mode_index], static_cast<uint32_t>(abs(p[0].beam_spec.upper[mode_index]))
                    * generalized_laguerre<deviceFP>(2.0f * r * r / (wz * wz), abs(p[0].beam_spec.upper[mode_index]), p[0].beam_spec.lower[mode_index]))
                    * std::exp(std::complex<deviceFP>(0.0f, static_cast<deviceFP>(p[0].beam_spec.upper[mode_index] + 2u * p[0].beam_spec.lower[mode_index])) * phi);
                break;
            case BeamBasis::hermite:
                // in 2D mode, no use of m
                mode_field *= hermite(2.0f * r/wz, p[0].beam_spec.lower[mode_index])
                    * std::exp(std::complex<deviceFP>(0.0f, (p[0].beam_spec.lower[mode_index] + p[0].beam_spec.upper[mode_index]) * phi));
                break;
        }
        total_field += mode_field * p[0].beam_spec.weight[mode_index];
        net_r += r * p[0].beam_spec.weight[mode_index];
        net_weight += p[0].beam_spec.weight[mode_index];
        }
    total_field *= specfac;
    field[idx] = std::complex<deviceFP>(std::cos(p[0].polarizationAngle),
                             -p[0].circularity *
                                 std::sin(p[0].polarizationAngle)) *
               total_field;
    field[idx + grid[0].n_grid_complex] =
        std::complex<deviceFP>(std::sin(p[0].polarizationAngle),
                      p[0].circularity *
                          std::cos(p[0].polarizationAngle)) *
        total_field;
    if (complex_isnan(field[idx]))
      field[idx] = std::complex<deviceFP>{};
    if (complex_isnan(field[idx + grid[0].n_grid_complex]))
      field[idx + grid[0].n_grid_complex] = std::complex<deviceFP>{};
    deviceFP pointEnergy =
        std::abs(net_r/net_weight) *
        (modulus_squared(field[idx]) + modulus_squared(field[idx + grid[0].n_grid_complex]));
    pointEnergy *= 2.0f * vPi<deviceFP>() * lightC<deviceFP>() *
                   eps0<deviceFP>() * grid[0].dx * grid[0].dt;
    // two factors of two cancel here - there should be one for the missing
    // frequency plane, but the sum is over x instead of r
    // accordingly we already multiplied by two
    pulseSum[0].add(pointEnergy);
  }
};
template class BeamGenerationKernel2D<float>;
template class BeamGenerationKernel2D<double>;

template <std::floating_point deviceFP>
struct MaterialPhaseKernel {
  const deviceFP df;
  const deviceFP f0;
  const deviceFP thickness;
  const int sellmeierEquation;
  deviceFP *phase1;
  const GridDescription<deviceFP>* material_grid;
  const GridDescription<deviceFP>* grid;
  void operator()(const uint32_t i) const {
    // frequency being resolved by current thread
    const deviceFP f = i * df;
    // give phase shift relative to group velocity (approximated
    //  with low-order finite difference) so the pulse doesn't move
    std::complex<deviceFP> ne, no, no0, n0p, n0m;
    sellmeierDevice(ne, no, material_grid[0], f, {}, {}, 0.0f,
                                             sellmeierEquation);
    sellmeierDevice(ne, no0, material_grid[0], f0, {}, {}, 0.0f,
                                             sellmeierEquation);
    sellmeierDevice(ne, n0p, material_grid[0], f0 + 1.0e11f, {}, {},
                                             0, sellmeierEquation);
    sellmeierDevice(ne, n0m, material_grid[0], f0 - 1.0e11f, {}, {},
                                             0, sellmeierEquation);
    no0 = no0 + f0 * (n0p - n0m) / deviceFP(2.0e11f);
    phase1[i] = thickness * twoPi<deviceFP>() * f * (no.real() - no0.real()) /
                lightC<deviceFP>();
  }
};
template struct MaterialPhaseKernel<float>;
template struct MaterialPhaseKernel<double>;

template <std::floating_point deviceFP>
struct AddBeamNormalizedKernel {
  deviceFP *rawSum;
  deviceFP* field;
  deviceFP* target_field;
  const deviceFP pulse_energy_over_n_time;
  void operator()(const uint32_t i) const {
    target_field[i] += field[i] * std::sqrt(pulse_energy_over_n_time / rawSum[0]);
  }
};
template struct AddBeamNormalizedKernel<float>;
template struct AddBeamNormalizedKernel<double>;

template <std::floating_point deviceFP>
class MultiplicationKernelFloatByComplex {
public:
  const deviceFP *A;
  const std::complex<deviceFP> *B;
  std::complex<deviceFP> *C;
  const uint32_t n_freq;
  void operator()(const uint32_t i) const {
    const int64_t h = i % n_freq; // temporal coordinate
    C[i] = A[h] * B[i];
  }
};
template struct MultiplicationKernelFloatByComplex<float>;
template struct MultiplicationKernelFloatByComplex<double>;

template<std::floating_point T>
static void add_pulse_to_field_arrays(
		vpp::VulkanDevice& device,
		Pulse<double>& pulse,
		SimulationParameterSet& params,
		Allocation<T, vpp::VulkanBuffer>& alloc,
		const bool use_loaded_field = false,
		const std::complex<double>* loaded_field_in = nullptr) {
		if(pulse.energy==0.0) return;
		device.go();
		device.wait();
		Pulse<T> pulse_dev_type = pulse;
		alloc.pulse_spec.copy_from_vec(std::span{&pulse_dev_type,1});
		auto material_grid = alloc.grid;
		for(int i=0; i<params.crystalDatabase[pulse.phaseMaterial].sellmeierCoefficients.size(); i++){
		    material_grid.sellmeier_coefficients[i] = params.crystalDatabase[pulse.phaseMaterial].sellmeierCoefficients[i];
		}


		alloc.phase.zero();
		alloc.sum.zero();
		alloc.workspace.zero();
		alloc.polarization_time.zero();
		device.go();
		device.wait();
		// device.launch_kernel<1>(MaterialPhaseKernel<T>{
		//     .df = alloc.grid.frequency_step,
		// 	.f0 = static_cast<T>(pulse.frequency),
		// 	.thickness = static_cast<T>(pulse.phaseMaterialThickness),
		// 	.sellmeierEquation = params.crystalDatabase[pulse.phaseMaterial].sellmeierType,
		// 	.phase1 = alloc.phase.template as<T>(),
		// 	.material_grid = alloc.grid_device_b.template as<GridDescription<T>>(),
		// 	.grid = alloc.grid_device.template as<GridDescription<T>>(),
		// },
		// alloc.grid.n_freq);


		//TODO: loaded field

		if(alloc.grid.is_3d){
		    //TODO: 3D version
		} else {
		    device.launch_kernel<64>(BeamGenerationKernel2D<T>{
						.field=alloc.workspace.template as<std::complex<T>>(),
						.p = alloc.pulse_spec.template as<Pulse<T>>(),
						.pulseSum = alloc.sum.template as<vpp::Atomic<T>>(),
						.grid = alloc.grid_device.template as<GridDescription<T>>(),
						.loadedField = alloc.loaded_field.template as<std::complex<T>>(),
						.materialPhase = alloc.phase.template as<T>(),
						.hasLoadedField = false
						},alloc.grid.n_blocks/2);
		}


		device.go();
		device.wait();
		auto pulseres = alloc.sum.template to_vec<float>();
		std::println("coeffs: {}", pulseres[0]);
		alloc.grid_device_b.copy_from_vec(std::span{&material_grid,1});

		alloc.d2z_1d.backward(alloc.workspace, alloc.polarization_time);
		device.launch_kernel<64>(AddBeamNormalizedKernel<T>{
    		    .rawSum = alloc.sum.template as<T>(),
    			.field = alloc.polarization_time.template as<T>(),
                .target_field = alloc.field_time.template as<T>(),
                .pulse_energy_over_n_time = static_cast<T>(pulse.energy/static_cast<double>(alloc.grid.n_time))
    		},
    		alloc.grid.n_blocks*2);

		alloc.d2z.forward(alloc.field_time, alloc.field_freq);
		device.go();
		device.wait();
}

template <std::floating_point F>
static void copy_to_device_buffer(vpp::VulkanBuffer& device_buffer, const double* buffer, const size_t dim){
    if constexpr(std::is_same_v<double,F>){
        device_buffer.copy_from_vec(std::span{buffer, dim});
    }
    else{
        std::vector<F> stage(dim);
        for(size_t i{}; i<dim; i++){
            stage[i] = static_cast<F>(buffer[i]);
        }
        device_buffer.copy_from_vec(stage);
    }
}

template <std::floating_point F>
static void copy_from_device_buffer(vpp::VulkanBuffer& device_buffer, std::complex<double>* buffer, const size_t dim){
    if constexpr(std::is_same_v<std::complex<double>,F>){
        device_buffer.copy_to_vec(std::span{buffer, dim});
    }
    else{
        auto stage = device_buffer.to_vec<std::complex<F>>();
        for(size_t i{}; i<dim; i++){
            buffer[i] = std::complex<double>(static_cast<double>(stage[i].real()), static_cast<double>(stage[i].imag()));
        }
    }
}

template <std::floating_point F>
static void copy_from_device_buffer(vpp::VulkanBuffer& device_buffer, double* buffer, const size_t dim){
    if constexpr(std::is_same_v<double,F>){
        device_buffer.copy_to_vec(std::span{buffer, dim});
    }
    else{
        auto stage = device_buffer.to_vec<F>();
        for(size_t i{}; i<dim; i++){
            buffer[i] = static_cast<double>(stage[i]);
        }
    }
}


template <std::floating_point F, vpp::Device Device>
static void prepare_fields(Device& device, Allocation<F, vpp::VulkanBuffer>& allocation, SimulationParameterSet& params, bool is_follower_in_sequence = false, bool is_reinjecting = false){

		if (!is_follower_in_sequence || is_reinjecting) {
			if (!is_reinjecting) {
			    allocation.field_time.zero();
			}
			else {
			    copy_to_device_buffer<F>(allocation.field_time, params.ExtOut, allocation.grid.n_grid_real * 2);
				allocation.d2z.forward(allocation.field_time, allocation.field_freq);
			}
			if (params.pulse1FileType == 3) {
				//addPreviousGridToFieldArrays(d, d.cParams->loadedFullGrid1);
			}
			else {
			    add_pulse_to_field_arrays(device, params.pulse1, params, allocation);
			}
			if (params.pulse2FileType == 3) {
				//addPreviousGridToFieldArrays(d, d.cParams->loadedFullGrid2);
			}
			else {
			    add_pulse_to_field_arrays(device, params.pulse2, params, allocation);
			}
		}
		else {
    		copy_to_device_buffer<F>(allocation.field_time, params.ExtOut, allocation.grid.n_grid_real * 2);
    		allocation.d2z.forward(allocation.field_time, allocation.field_freq);
		}

		if(params.axesNumber==2){
			// d.deviceLaunch(
			// 	(*sc).Nblock / 2,
			// 	(*sc).Nthread,
			// 	biaxialRotationKernel {d.dParamsDevice,(*sc).gridEFrequency1,true}
			// );
		}

		//Copy the field into the temporary array
		allocation.field_freq_next.copy(allocation.field_freq);

		device.go();
		device.wait();
		//set the propagation grids how they should be at the beginning of the next step
		device.template launch_kernel<2*minGridDimension>(MultiplicationKernelFloatByComplex{
		    .A = allocation.field_factor.template as<F>(),
			.B = allocation.field_freq_next.template as<std::complex<F>>(),
			.C = allocation.workspace.template as<std::complex<F>>()
		}, allocation.grid.n_grid_complex/minGridDimension);
		allocation.workspace.zero();
		return;
}

template <std::floating_point deviceFP>
struct MultiplyByConstantKernelD {
  deviceFP *A;
  const deviceFP val;
  void operator()(const int32_t i) const { A[i] *= val; }
};
template struct MultiplyByConstantKernelD<float>;
template struct MultiplyByConstantKernelD<double>;

template <std::floating_point deviceFP>
struct TotalSpectrumKernel{
    std::complex<deviceFP>* workspace;
    deviceFP* polarization_time;
    GridDescription<deviceFP>* grid;
    void operator()(const uint32_t i) const {
        deviceFP beamCenter1 = 0.0f;
        deviceFP beamCenter2 = 0.0f;
        deviceFP beamTotal1 = 0.0f;
        deviceFP beamTotal2 = 0.0f;

        // find beam centers
        if (grid[0].is_cylindric) {
          beamCenter1 = (grid[0].n_space_x / 2.0f * grid[0].dx) + 0.25f * grid[0].dx;
          beamCenter2 = beamCenter1;
        } else {
          for (uint32_t j=0u; j < grid[0].n_space_x; ++j) {
            deviceFP x = grid[0].dx * j;
            deviceFP a = modulus_squared(workspace[i + j * grid[0].n_freq]);
            beamTotal1 += a;
            beamCenter1 += x * a;
            a = modulus_squared(workspace[i + j * grid[0].n_freq + grid[0].n_grid_complex]);
            beamTotal2 += a;
            beamCenter2 += x * a;
          }
          if (beamTotal1 > 0.0f) {
            beamCenter1 /= beamTotal1;
          }
          if (beamTotal2 > 0.0f) {
            beamCenter2 /= beamTotal2;
          }
        }

        // Integrate total beam power, assuming radially-symmetric beam around
        // the center
        beamTotal1 = 0.0f;
        beamTotal2 = 0.0f;
        for (uint32_t j = 0u; j < grid[0].n_space_x; ++j) {
          deviceFP x = grid[0].dx * j;
          beamTotal1 += std::abs(x - beamCenter1) *
                        modulus_squared(workspace[i + j * grid[0].n_freq]);
          beamTotal2 += std::abs(x - beamCenter2) *
                        modulus_squared(workspace[grid[0].n_grid_complex + i + j * grid[0].n_freq]);
        }

        // put the values into the output spectrum
        polarization_time[i] = beamTotal1;
        polarization_time[i + grid[0].n_freq] = beamTotal2;
        polarization_time[i + 2 * grid[0].n_freq] = beamTotal1 + beamTotal2;
    }
};
template struct TotalSpectrumKernel<float>;
template struct TotalSpectrumKernel<double>;
template <std::floating_point F, vpp::Device Device>
void get_total_spectrum(Device& device, SimulationParameterSet& params, Allocation<F, vpp::VulkanBuffer>& allocation){
    allocation.workspace.zero();
    allocation.d2z_1d.forward(allocation.field_time, allocation.workspace);
    if(params.is3D){
        // TODO: 3D spectrum
    }
    else{
        device.template launch_kernel<1>(TotalSpectrumKernel{
            .workspace=allocation.workspace.template as<std::complex<F>>(),
            .polarization_time=allocation.polarization_time.template as<F>(),
            .grid = allocation.grid_device.template as<GridDescription<F>>()
        },allocation.grid.n_freq);
    }
    device.go();
    device.wait();
    copy_from_device_buffer<F>(allocation.polarization_time, params.totalSpectrum, 3u*allocation.grid.n_freq);
    if (params.runType != RunTypes::counter) {
    		double volumeElement = constProd(lightC<double>(), 2 * eps0<double>())
    				* params.rStep * params.tStep * params.tStep;
    		if(params.is3D){
    			volumeElement *= params.rStep;
    		}
    		else{
    			volumeElement *= vPi<double>();
    		}
    		for (int64_t i = 0; i < 3 * params.Nfreq; i++) {
    			params.totalSpectrum[i] *= volumeElement;
    		}
    	}
}

template <std::floating_point T>
static void
expandCylindricalBeamDevice(const GridDescription<T>* grid, const uint32_t i,
                            T *expandedBeam, const uint32_t expanded_beam_offset, const T *sourceBeam) {
  const uint32_t j = i / grid[0].n_time;     // spatial coordinate
  const uint32_t k = i - j * grid[0].n_time; // temporal coordinate

  // positions on the expanded grid corresponding the the current index
  const uint32_t pos1 = 2 * (grid[0].n_space_x - j - 1) * grid[0].n_time + k;
  const uint32_t pos2 = (2 * j + 1) * grid[0].n_time + k;
  expandedBeam[pos1] = sourceBeam[i];
  expandedBeam[pos2] = sourceBeam[i];
  expandedBeam[pos1 + 2 * grid[0].n_grid_real] = sourceBeam[i+grid[0].n_grid_real];
  expandedBeam[pos2 + 2 * grid[0].n_grid_real] = sourceBeam[i+grid[0].n_grid_real];
}

template <std::floating_point T>
static T lagrangeInterpolation(T x, T *yData) {
  T result = 0.0f;
  for (int i = 0; i < 4; i++) {
    T term = yData[i];
    for (int j = 0; j < 4; j++) {
      if (j != i)
        term *= (x - (j - 1)) / (i - j);
    }
    result += term;
  }
  return result;
}

template <std::floating_point deviceFP>
struct NonlinearPolarizationKernel {
public:
  const GridDescription<deviceFP>* grid;
  const deviceFP* field_time;
  deviceFP* polarization_time;
  deviceFP* radial_laplacian;
  void operator()(const uint32_t i) const {
    const deviceFP Ex = field_time[i];
    const deviceFP Ey = field_time[i + grid[0].n_grid_real];

    if (grid[0].nonlinear_switches.hasChi2 || grid[0].nonlinear_switches.hasChi3) {

      deviceFP P[3]= {0.0f,0.0f,0.0f};

      // rotate field into crystal frame
      const deviceFP E3[3] = {
          grid[0].rotation_forward[0] * Ex + grid[0].rotation_forward[1] * Ey,
          grid[0].rotation_forward[3] * Ex + grid[0].rotation_forward[4] * Ey,
          grid[0].rotation_forward[6] * Ex + grid[0].rotation_forward[7] * Ey};

      // second order nonlinearity, element-by-element in the reduced tensor
      // note that for historical reasons, chi2 is column-order and chi3 is
      // row-order...
      if (grid[0].nonlinear_switches.hasChi2) {
        for (auto a = 0; a < 3; ++a) {
          P[a] += grid[0].chi2_tensor[0 + a] * E3[0] * E3[0];
          P[a] += grid[0].chi2_tensor[3 + a] * E3[1] * E3[1];
          P[a] += grid[0].chi2_tensor[6 + a] * E3[2] * E3[2];
          P[a] += grid[0].chi2_tensor[9 + a] * E3[1] * E3[2];
          P[a] += grid[0].chi2_tensor[12 + a] * E3[0] * E3[2];
          P[a] += grid[0].chi2_tensor[15 + a] * E3[0] * E3[1];
        }
      }

      // resolve the full chi3 matrix when grid[0].nonlinearSwitches[1]==1
      if (grid[0].nonlinear_switches.hasChi3 &&
          !(grid[0].nonlinear_switches.assumeCentrosymmetric)) {
        // loop over tensor element X_abcd
        // i hope the compiler unrolls this, but no way am I writing that out by
        // hand
        for (auto a = 0; a < 3; ++a) {
          for (auto b = 0; b < 3; ++b) {
            for (auto c = 0; c < 3; ++c) {
              for (auto d = 0; d < 3; ++d) {
                P[d] += grid[0].chi3_tensor[a + 3 * b + 9 * c + 27 * d] * E3[a] *
                        E3[b] * E3[c];
              }
            }
          }
        }
      }

      polarization_time[i] = grid[0].rotation_backward[0] * P[0] +
                                      grid[0].rotation_backward[1] * P[1] +
                                      grid[0].rotation_backward[2] * P[2];
      polarization_time[i + grid[0].n_grid_real] = grid[0].rotation_backward[3] * P[0] +
                                      grid[0].rotation_backward[4] * P[1] +
                                      grid[0].rotation_backward[5] * P[2];

      // using only one value of chi3, under assumption of centrosymmetry when
      // nonlinearSwitches[1]==2
      if (grid[0].nonlinear_switches.assumeCentrosymmetric) {
        const deviceFP Esquared = grid[0].chi3_tensor[0] * (Ex * Ex + Ey * Ey);
        polarization_time[i] += Ex * Esquared;
        polarization_time[i + grid[0].n_grid_real] += Ey * Esquared;
      }
    } else {
      const deviceFP Esquared = grid[0].chi3_tensor[0] * (Ex * Ex + Ey * Ey);
      polarization_time[i] = Ex * Esquared;
      polarization_time[i + grid[0].n_grid_real] = Ey * Esquared;
    }
    if (grid[0].is_cylindric)
      expandCylindricalBeamDevice(
          grid, i, radial_laplacian, grid[0].n_grid_real * 4 * grid[0].has_plasma,
          polarization_time);
  }
};
template struct NonlinearPolarizationKernel<float>;
template struct NonlinearPolarizationKernel<double>;


template<std::floating_point deviceFP>
struct rkKernel0 {
  const GridDescription<deviceFP>* grid;
  std::complex<deviceFP>* k1;
  std::complex<deviceFP>* polarization_factor;
  std::complex<deviceFP>* propagation_factor;
  std::complex<deviceFP>* workspace;
  std::complex<deviceFP>* field_freq;
  std::complex<deviceFP>* field_freq_next;
  deviceFP* field_factor;
  void operator()(uint32_t i) const {
    const uint32_t freqIndex =
        1u + i % (grid[0].n_freq - 1u); // frequency coordinate
    uint32_t gridIndex = freqIndex + (i / (grid[0].n_freq - 1)) * (grid[0].n_freq);
    k1[gridIndex] +=
        polarization_factor[gridIndex] * workspace[gridIndex];
    field_freq_next[gridIndex] =
        propagation_factor[gridIndex] *
        propagation_factor[gridIndex] *
        (sixth<deviceFP>() * k1[gridIndex] +
         field_freq[gridIndex]);
    const deviceFP ff = (gridIndex > grid[0].n_grid_complex)
                            ? field_factor[freqIndex+grid[0].n_freq]
                            : field_factor[freqIndex];
    workspace[gridIndex] =
        ff * propagation_factor[gridIndex] *
        (field_freq[gridIndex] + static_cast<deviceFP>(0.5f) * k1[gridIndex]);
    k1[gridIndex] = {};
    if (freqIndex == 1)
      workspace[gridIndex - 1] = {};
  }
};
template struct rkKernel0<float>;
template struct rkKernel0<double>;

template<std::floating_point deviceFP>
struct rkKernel1 {
  const GridDescription<deviceFP>* grid;
  std::complex<deviceFP>* k1;
  std::complex<deviceFP>* polarization_factor;
  std::complex<deviceFP>* propagation_factor;
  std::complex<deviceFP>* workspace;
  std::complex<deviceFP>* field_freq;
  std::complex<deviceFP>* field_freq_next;
  deviceFP* field_factor;
  void operator()(const uint32_t i) const {
    const uint32_t freqIndex =
        1u + i % (grid[0].n_freq - 1u); // frequency coordinate
    uint32_t gridIndex = freqIndex + (i / (grid[0].n_freq - 1)) * (grid[0].n_freq);
    k1[gridIndex] +=
        polarization_factor[gridIndex] * workspace[gridIndex];
    field_freq_next[gridIndex] +=
        propagation_factor[gridIndex] *
        (third<deviceFP>() * k1[gridIndex]);
    const deviceFP ff = (gridIndex > grid[0].n_grid_complex)
                            ? field_factor[freqIndex+grid[0].n_freq]
                            : field_factor[freqIndex];
    workspace[gridIndex] =
        ff *
        (propagation_factor[gridIndex] * field_freq[gridIndex] + static_cast<deviceFP>(0.5f)*k1[gridIndex]);
    k1[gridIndex] = {};
    if (freqIndex == 1)
      workspace[gridIndex - 1] = {};
  }
};
template struct rkKernel1<float>;
template struct rkKernel1<double>;

template<std::floating_point deviceFP>
struct rkKernel2 {
  const GridDescription<deviceFP>* grid;
  std::complex<deviceFP>* k1;
  std::complex<deviceFP>* polarization_factor;
  std::complex<deviceFP>* propagation_factor;
  std::complex<deviceFP>* workspace;
  std::complex<deviceFP>* field_freq;
  std::complex<deviceFP>* field_freq_next;
  deviceFP* field_factor;
  void operator()(uint32_t i) const {
    const uint32_t freqIndex =
        1u + i % (grid[0].n_freq - 1u); // frequency coordinate
    uint32_t gridIndex = freqIndex + (i / (grid[0].n_freq - 1)) * (grid[0].n_freq);
    k1[gridIndex] +=
        polarization_factor[gridIndex] * workspace[gridIndex];
    field_freq_next[gridIndex] +=
        propagation_factor[gridIndex] *
        (third<deviceFP>() * k1[gridIndex]);
    const deviceFP ff = (gridIndex > grid[0].n_grid_complex)
                            ? field_factor[freqIndex+grid[0].n_freq]
                            : field_factor[freqIndex];
    workspace[gridIndex] =
        ff * (propagation_factor[gridIndex] *
        (propagation_factor[gridIndex] * field_freq[gridIndex] + k1[gridIndex]));
    k1[gridIndex] = {};
    if (freqIndex == 1)
      workspace[gridIndex - 1] = {};
  }
};
template struct rkKernel2<float>;
template struct rkKernel2<double>;

template<std::floating_point deviceFP>
struct rkKernel3 {
  const GridDescription<deviceFP>* grid;
  std::complex<deviceFP>* k1;
  std::complex<deviceFP>* polarization_factor;
  std::complex<deviceFP>* propagation_factor;
  std::complex<deviceFP>* workspace;
  std::complex<deviceFP>* field_freq;
  std::complex<deviceFP>* field_freq_next;
  deviceFP* field_factor;
  void operator()(uint32_t i) const {
    const uint32_t freqIndex =
        1u + i % (grid[0].n_freq - 1u); // frequency coordinate
    uint32_t gridIndex = freqIndex + (i / (grid[0].n_freq - 1)) * (grid[0].n_freq);
    k1[gridIndex] +=
        polarization_factor[gridIndex] * workspace[gridIndex];
    field_freq[gridIndex] =
        field_freq_next[gridIndex] +
        sixth<deviceFP>() * k1[gridIndex];
    const deviceFP ff = (gridIndex > grid[0].n_grid_complex)
                            ? field_factor[freqIndex+grid[0].n_freq]
                            : field_factor[freqIndex];
    workspace[gridIndex] =
        ff * field_freq[gridIndex];
    k1[gridIndex] = {};
    if (freqIndex == 1)
      workspace[gridIndex - 1] = {};
  }
};
template struct rkKernel3<float>;
template struct rkKernel3<double>;

template <std::floating_point deviceFP, vpp::Device Device>
static int runRK4Step(
		Device& device,
		SimulationParameterSet& params,
		Allocation<deviceFP, vpp::VulkanBuffer>& allocation,
		const uint8_t stepNumber){


		// Beam with symmetry around z axis:
		// Nonlinear polarization and plasma use expanded grid
		// Radial laplacian uses standard grid
		// two possible FFT shapes (radial Laplacian always performed)
		if(allocation.grid.is_cylindric){
// 			//ifft to time domain
// 			allocation.d2z.backward(allocation.workspace, allocation.field_time);
//
// 			//Nonlinear polarization and plasma current are fft-ed in a batch
// 			//from separate (de-interlaced) time-domain grids.
// 			//assumption: no plasma without other nonlinearities
// 			if(allocation.grid.is_nonlinear){
// 			    device.template launch_kernel<threadsPerBlock>(NonlinearPolarizationKernel<deviceFP>{
// 							.grid=allocation.template as<GridDescription<deviceFP>>(),
// 							.field_time=allocation.field_time.template as<deviceFP>(),
// 							.polarization_time=allocation.polarization_time.template as<deviceFP>(),
// 							.radial_laplacian=allocation.rad_laplacian.template as <deviceFP>()},
// 							allocation.grid.n_blocks);
//
// 							//TODO: Plasma
// 				if((*sH).hasPlasma){
// 					d.deviceLaunch(
// 						(*sH).Nblock,
// 						(*sH).Nthread,
// 						plasmaCurrentKernel_twoStage_A{ sD });
//
// 					//CUDA and other platforms perform very
// 					//differently for different versions of this kernel, use optimum per platform
// 					#ifdef __CUDACC__
// 					d.deviceLaunch(
// 						(unsigned int)(((*sH).Nspace2 * (*sH).Nspace) / minGridDimension),
// 						2 * minGridDimension,
// 						plasmaCurrentKernel_twoStage_B{ sD });
// 					#else
// 					d.deviceLaunch(
// 						(unsigned int)(((*sH).Nspace2 * (*sH).Nspace) / minGridDimension),
// 						minGridDimension,
// 						plasmaCurrentKernel_twoStage_B_simultaneous{ sD });
// 					#endif
//
// 					d.deviceLaunch(
// 						(*sH).Nblock,
// 						(*sH).Nthread,
// 						expandCylindricalBeam{ sD });
// 					d.fft((*sH).gridRadialLaplacian1, (*sH).workspace1, DeviceFFT::D2Z_Polarization);
// 					d.deviceLaunch(
// 						(*sH).Nblock / 2,
// 						(*sH).Nthread,
// 						updateKwithPlasmaKernelCylindric{ sD });
// 				}
//				else{
					// d.fft((*sH).gridRadialLaplacian1, (*sH).workspace1, DeviceFFT::D2Z_Polarization);
					// d.deviceLaunch(
					// 	(*sH).Nblock / 2,
					// 	(*sH).Nthread,
					// 	updateKwithPolarizationKernelCylindric{ sD });
//				}
// 			}
// 			d.deviceLaunch(
// 				(*sH).Nblock,
// 				(*sH).Nthread,
// 				radialLaplacianKernel{ sD });
// 			d.fft((*sH).gridRadialLaplacian1, (*sH).workspace1, DeviceFFT::D2Z);
//
// 			switch (stepNumber) {
// 			case 0:
// 				d.deviceLaunch(
// 					(*sH).Nblock,
// 					(*sH).Nthread,
// 					rkKernel0Cylindric{ sD });
// 				break;
// 			case 1:
// 				d.deviceLaunch(
// 					(*sH).Nblock,
// 					(*sH).Nthread,
// 					rkKernel1Cylindric{ sD });
// 				break;
// 			case 2:
// 				d.deviceLaunch(
// 					(*sH).Nblock,
// 					(*sH).Nthread,
// 					rkKernel2Cylindric{ sD });
// 				break;
// 			case 3:
// 				d.deviceLaunch(
// 					(*sH).Nblock,
// 					(*sH).Nthread,
// 					rkKernel3Cylindric{ sD });
// 				break;
// 			}
// 			return 0;
		}
		// 2D and 3D cartesian
		// Only one type of FFT
		// currently nonlinear polarization and plasma ffts are not batched, could give
		// minor speed boost by combining them, but requires additional memory, so
		// nonlinear polarization and plasma are fft-ed separately to accommodate larger
		// systems.
		else if (allocation.grid.is_nonlinear) {
			//perform inverse FFT to get time-space electric field
			if(allocation.grid.crystal_axes==2){
				//undo delta rotation if biaxial
				// d.deviceLaunch(
				// 	(*sH).Nblock / 2,
				// 	(*sH).Nthread,
				// // 	biaxialRotationKernel {sD,(*sH).workspace1,false}
				// );
			}
			allocation.d2z.backward(allocation.workspace, allocation.field_time);
			//Plasma/multiphoton absorption
			if (allocation.grid.has_plasma) {
				// d.deviceLaunch(
				// 	(*sH).Nblock,
				// 	(*sH).Nthread,
				// 	plasmaCurrentKernel_twoStage_A{ sD });
				// d.deviceLaunch(
				// 	(unsigned int)(((*sH).Nspace2 * (*sH).Nspace) / minGridDimension),
				// 	minGridDimension,
				// 	plasmaCurrentKernel_twoStage_B_simultaneous{ sD });
				// d.fft((*sH).gridPolarizationTime1, (*sH).workspace1, DeviceFFT::D2Z);
				// d.deviceLaunch(
				// 	(*sH).Nblock / 2,
				// 	(*sH).Nthread,
				// 	updateKwithPlasmaKernel{ sD });
			}
			//Nonlinear polarization
			device.template launch_kernel<threadsPerBlock>(NonlinearPolarizationKernel<deviceFP>{
        			.grid=allocation.grid_device.template as<GridDescription<deviceFP>>(),
        			.field_time=allocation.field_time.template as<deviceFP>(),
        			.polarization_time=allocation.polarization_time.template as<deviceFP>(),
        			.radial_laplacian=allocation.rad_laplacian.template as <deviceFP>()},
    			allocation.grid.n_blocks);

			//allocation.d2z.forward(allocation.polarization_time, allocation.workspace);
			allocation.workspace.zero();
			device.go();
			device.wait();
			//rotate nonlinear polarization into the delta frame if biaxial
			// if((*sH).axesNumber==2){
			// 	d.deviceLaunch(
			// 		(*sH).Nblock / 2,
			// 		(*sH).Nthread,
			// 		biaxialRotationKernel {sD,(*sH).workspace1,true}
			// 	);
			// }
		}

		//advance an RK4 step
		switch (stepNumber) {
		case 0:
		    device.template launch_kernel<threadsPerBlock>(rkKernel0<deviceFP>{
    				.grid=allocation.grid_device.template as<GridDescription<deviceFP>>(),
    				.k1=allocation.k.template as<std::complex<deviceFP>>(),
    				.polarization_factor=allocation.polarization_const.template as<std::complex<deviceFP>>(),
    				.propagation_factor=allocation.propagation_const.template as<std::complex<deviceFP>>(),
    				.workspace=allocation.workspace. template as<std::complex<deviceFP>>(),
    				.field_freq=allocation.field_freq. template as<std::complex<deviceFP>>(),
                    .field_freq_next=allocation.field_freq_next.template as<std::complex<deviceFP>>(),
                    .field_factor=allocation.field_factor.template as<deviceFP>()},
				allocation.grid.n_blocks);

			// d.deviceLaunch(
			// 	(*sH).Nblock,
			// 	(*sH).Nthread,
			// 	rkKernel0{ sD });
			break;
		case 1:
            device.template launch_kernel<threadsPerBlock>(rkKernel1<deviceFP>{
                    .grid=allocation.grid_device.template as<GridDescription<deviceFP>>(),
                    .k1=allocation.k.template as<std::complex<deviceFP>>(),
                    .polarization_factor=allocation.polarization_const.template as<std::complex<deviceFP>>(),
                    .propagation_factor=allocation.propagation_const.template as<std::complex<deviceFP>>(),
                    .workspace=allocation.workspace. template as<std::complex<deviceFP>>(),
                    .field_freq=allocation.field_freq. template as<std::complex<deviceFP>>(),
                    .field_freq_next=allocation.field_freq_next.template as<std::complex<deviceFP>>(),
                    .field_factor=allocation.field_factor.template as<deviceFP>()},
                allocation.grid.n_blocks);
			// d.deviceLaunch(
			// 	(*sH).Nblock,
			// 	(*sH).Nthread,
			// 	rkKernel1{ sD });
			break;
		case 2:
            device.template launch_kernel<threadsPerBlock>(rkKernel2<deviceFP>{
                    .grid=allocation.grid_device.template as<GridDescription<deviceFP>>(),
                    .k1=allocation.k.template as<std::complex<deviceFP>>(),
                    .polarization_factor=allocation.polarization_const.template as<std::complex<deviceFP>>(),
                    .propagation_factor=allocation.propagation_const.template as<std::complex<deviceFP>>(),
                    .workspace=allocation.workspace. template as<std::complex<deviceFP>>(),
                    .field_freq=allocation.field_freq. template as<std::complex<deviceFP>>(),
                    .field_freq_next=allocation.field_freq_next.template as<std::complex<deviceFP>>(),
                    .field_factor=allocation.field_factor.template as<deviceFP>()},
                allocation.grid.n_blocks);
			// d.deviceLaunch(
			// 	(*sH).Nblock,
			// 	(*sH).Nthread,
			// 	rkKernel2{ sD });
			break;
		case 3:
            device.template launch_kernel<threadsPerBlock>(rkKernel3<deviceFP>{
                    .grid=allocation.grid_device.template as<GridDescription<deviceFP>>(),
                    .k1=allocation.k.template as<std::complex<deviceFP>>(),
                    .polarization_factor=allocation.polarization_const.template as<std::complex<deviceFP>>(),
                    .propagation_factor=allocation.propagation_const.template as<std::complex<deviceFP>>(),
                    .workspace=allocation.workspace. template as<std::complex<deviceFP>>(),
                    .field_freq=allocation.field_freq. template as<std::complex<deviceFP>>(),
                    .field_freq_next=allocation.field_freq_next.template as<std::complex<deviceFP>>(),
                    .field_factor=allocation.field_factor.template as<deviceFP>()},
                allocation.grid.n_blocks);
			// d.deviceLaunch(
			// 	(*sH).Nblock,
			// 	(*sH).Nthread,
			// 	rkKernel3{ sD });
			break;
		}
		return 0;
	}

template <std::floating_point F, vpp::Device Device>
uint32_t solve_uppe(Device& device, SimulationParameterSet& params, Allocation<F, vpp::VulkanBuffer>& allocation){
    if (params.isFDTD) {
		//return solveFDTD(d, sCPU, 5, 0, 1e-6, 1e-6);
	}
	//prepare the propagation arrays
	prepare_grids(device, allocation);
	device.go();
	device.wait();
	prepare_fields(device, allocation, params);
	//canary pointer was here - better way?

	device.go();
	device.wait();
	//Core propagation loop
	for (int64_t i = 0; i < allocation.grid.n_steps; ++i) {

		//RK4
		runRK4Step(device, params, allocation, 0);
		runRK4Step(device, params, allocation, 1);
		runRK4Step(device, params, allocation, 2);
		runRK4Step(device, params, allocation, 3);

		//periodically check if the simulation diverged or was cancelled
		if (params.cancellationCalled) break;
		//if (i % 10 == 0 && d.isTheCanaryPixelNaN(canaryPointer)) break;
		if (!params.isInFittingMode) params.progressCounter->fetch_add(1u);
		device.go();
		device.wait();
	}

	if (params.isInFittingMode && !params.isInSequence) params.progressCounter->fetch_add(1u);

	if(params.axesNumber==2){
		// d.deviceLaunch(
		// 	d.s->Nblock / 2,
		// 	d.s->Nthread,
		// 	biaxialRotationKernel {d.dParamsDevice,d.s->gridEFrequency1,false}
		// );
	}
	//take final spectra and transfer the results to the CPU
	allocation.d2z.backward(allocation.field_freq, allocation.field_time);
	device.template launch_kernel<minGridDimension>(
	    MultiplyByConstantKernelD<F>{
    	    .A = allocation.field_time.template as<F>(),
    		.val = static_cast<F>(1.0/static_cast<double>(allocation.grid.n_grid_real))
    	},2*allocation.grid.n_grid_real/minGridDimension);
	device.go();
	device.wait();

	//auto workvec = allocation.field_freq.template to_vec<float>();
	//std::println("workspace: {}", workvec);
	std::println("nt: {}, nx: {}, nfreq: {}, ngridc: {}", allocation.grid.n_time, allocation.grid.n_space_x, allocation.grid.n_freq, allocation.grid.n_grid_complex);
	copy_from_device_buffer<F>(allocation.field_time, params.ExtOut, 2*params.Ngrid);
	copy_from_device_buffer<F>(allocation.field_freq, params.EkwOut, static_cast<size_t>(2*params.NgridC));
	get_total_spectrum(device, params, allocation);

	return 0u;
}
