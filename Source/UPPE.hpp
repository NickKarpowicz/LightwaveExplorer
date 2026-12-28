#pragma once
#include "Allocation.hpp"
#include "Fourier.hpp"
#include "LightwaveExplorerInterfaceClasses.hpp"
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

  int64_t h = 1 + i % (grid.n_freq - 1);
  int64_t col = i / (grid.n_freq - 1);
  int64_t k = col / grid.n_space_x;
  int64_t j = col - k * grid.n_space_x;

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
  void operator()(const vpp::Index3D& index) const {
    const uint32_t j = index.y;       // spatial coordinate
    const uint32_t k = index.x+1; // temporal                          // coordinate
    const uint32_t i = k + j * grid[0].n_freq;

    // frequency being resolved by current thread
    const F f = k * grid[0].frequency_step;

    // transverse wavevector being resolved
    const F dk =
        j * grid[0].dk_x -
        (j >= (grid[0].n_space_x / 2)) *
            (grid[0].dk_x * grid[0].n_space_x); // frequency grid in transverse direction
    std::complex<F> n_ext(1.0f, 0.0f);
    std::complex<F> n_ord(1.0f, 0.0f); //FIXME: actually calculate n
    F d = find_crystal_index(grid[0], index.i(), n_ext, n_ord);

    if (grid[0].crystal_axes == 2 && i < grid[0].n_grid_complex)
      biaxial_delta[i] = d;
    // if the refractive index was returned weird,
    // then the index isn't valid, so set the propagator to zero for that
    // frequency
    if (n_ext.real() < 0.9f || n_ord.real() < 0.9f || complex_isnan(n_ext) ||
        complex_isnan(n_ord)) {
      propagation_const[i] = 0.0f;
      propagation_const[uint64_t(i + grid[0].n_grid_complex)] = {};
      polarization_const[i] = {};
      polarization_const[i + grid[0].n_grid_complex] = {};
      return;
    }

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

    if (kz1.real() > 0.0f && kz2.real() > 0.0f && !complex_isnan(k0) &&
        !complex_isnan(kz1) && !complex_isnan(kz2)) {
      propagation_const[i] =
          fourier_propagator(ke, dk, F{}, k0.real(), 0.5f * grid[0].dz);
      propagation_const[i + grid[0].n_grid_complex] =
          fourier_propagator(ko, dk, F{}, k0.real(), 0.5f * grid[0].dz);
      polarization_const[i] =
          std::pow(chi_linear[k] + 1.0f, (F)0.25f) * chi11 *
          (twoPi<F>() * twoPi<F>() * f * f) /
          ((2.0f * lightC<F>() * lightC<F>() * kz1)) * grid[0].dz;
      polarization_const[i + grid[0].n_grid_complex] =
          std::pow(chi_linear[k + grid[0].n_grid_complex] + 1.0f, F(0.25f)) * chi12 *
          (twoPi<F>() * twoPi<F>() * f * f) /
          ((2.0f * lightC<F>() * lightC<F>() * kz2)) * grid[0].dz;
    } else {
      propagation_const[i] = {};
      propagation_const[i + grid[0].n_grid_complex] = {};
      polarization_const[i] = {};
      polarization_const[i + grid[0].n_grid_complex] = {};
    }

    if (complex_isnan(propagation_const[i]) ||
        complex_isnan(propagation_const[i + grid[0].n_grid_complex]) ||
        complex_isnan(polarization_const[i]) ||
        complex_isnan(polarization_const[i + grid[0].n_grid_complex])) {
      propagation_const[i] = {};
      propagation_const[i + grid[0].n_grid_complex] = {};
      polarization_const[i] = {};
      polarization_const[i + grid[0].n_grid_complex] = {};
    }
  }
};
template struct PrepareCartesianGrids<float>;

template <std::floating_point F>
void prepare_grids(vpp::VulkanDevice& device, Allocation<F, vpp::VulkanBuffer>& allocation){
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
struct MaterialPhaseKernel {
  const deviceFP df;
  const int64_t Ntime;
  const GridDescription<deviceFP>* material_grid;
  const GridDescription<deviceFP>* grid;
  const deviceFP f0;
  const deviceFP thickness;
  const int sellmeierEquation;
  deviceFP *phase1;
  void operator()(const int64_t i) const {
    // frequency being resolved by current thread
    const deviceFP f = i * df;
    // give phase shift relative to group velocity (approximated
    //  with low-order finite difference) so the pulse doesn't move
    std::complex<deviceFP> ne, no, no0, n0p, n0m;
    sellmeierDevice(ne, no, material_grid[0], f, {}, {}, 0,
                                             sellmeierEquation);
    sellmeierDevice(ne, no0, material_grid[0], f0, {}, {}, 0,
                                             sellmeierEquation);
    sellmeierDevice(ne, n0p, material_grid[0], f0 + 1.0e11f, {}, {},
                                             0, sellmeierEquation);
    sellmeierDevice(ne, n0m, material_grid[0], f0 - 1.0e11f, {}, {},
                                             0, sellmeierEquation);
    no0 = no0 + f0 * (n0p - n0m) / static_cast<deviceFP>(2.0e11f);
    phase1[i] = thickness * twoPi<deviceFP>() * f * (no.real() - no0.real()) /
                lightC<deviceFP>();
  }
};
template struct MaterialPhaseKernel<float>;
template struct MaterialPhaseKernel<double>;

template<std::floating_point T>
static void add_pulse_to_field_arrays(
		vpp::VulkanDevice& device,
		Pulse<double>& pulse,
		SimulationParameterSet params,
		Allocation<T, vpp::VulkanBuffer>& alloc,
		const bool use_loaded_field = false,
		const std::complex<double>* loaded_field_in = nullptr) {
		if(pulse.energy==0.0) return;
		Pulse<T> pulse_dev_type = pulse;
		vpp::VulkanBuffer pulse_buffer
    		= device.create_buffer_from_vec(
    		std::span{&pulse_dev_type,1});
		auto material_grid = alloc.grid;
		material_grid.sellmeier_coefficients = params.crystalDatabase[pulse.phaseMaterial].sellmeierCoefficients;
		auto material_coeffs = device.create_buffer_from_vec(std::span{&material_grid, 1});
		auto sellmeier_medium = device.create_buffer_from_vec(params.crystalDatabase[params.materialIndex].sellmeierCoefficients);
		auto material_phase = device.create_buffer(alloc.grid.n_freq*sizeof(T));
		material_phase.zero();

		device.launch_kernel<64>(MaterialPhaseKernel<T>{
		    .df = alloc.grid.frequency_step,
			.Ntime = alloc.grid.n_time,
			.material_grid = material_coeffs.as<GridDescription<T>(),
			.f0 = pulse.frequency,
			.thickness = pulse.phaseMaterialThickness,
			.sellmeierEquation = params.crystalDatabase[pulse.phaseMaterial].sellmeierType,
			.phase1 = material_phase.template as<T>()
		});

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

template <std::floating_point F, vpp::Device Device>
static void prepare_fields(Device& device, Allocation<F, vpp::VulkanBuffer>& allocation, SimulationParameterSet& params, bool is_follower_in_sequence = false, bool is_reinjecting = false){

		if (!is_follower_in_sequence || is_reinjecting) {
			if (is_reinjecting) {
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
				// addPulseToFieldArrays(
				// 	d,
				// 	d.cParams->pulse1,
				// 	d.cParams->field1IsAllocated,
				// 	d.cParams->loadedField1);
			}

			if (params.pulse2FileType == 3) {
				//addPreviousGridToFieldArrays(d, d.cParams->loadedFullGrid2);
			}
			else {
				// addPulseToFieldArrays(
				// 	d,
				// 	d.cParams->pulse2,
				// 	d.cParams->field2IsAllocated,
				// 	d.cParams->loadedField2);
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
		allocation.field_freq_next.copy(allocation.field_freq,2*allocation.grid.n_grid_complex*sizeof(std::complex<F>));


		//set the propagation grids how they should be at the beginning of the next step
		// d.deviceLaunch(
		// 	(unsigned int)((*sc).NgridC / minGridDimension),
		// 	2 * minGridDimension,
		// 	multiplicationKernelCompactDoubleVector{
		// 		(*sc).fieldFactor1,
		// 		(*sc).gridEFrequency1Next1,
		// 		(*sc).workspace1,
		// 		scDevice });

		return;
}

template <std::floating_point F, vpp::Device Device>
uint32_t solve_uppe(Device& device, SimulationParameterSet& params, Allocation<F, vpp::VulkanBuffer>& allocation){
    std::println("Got grid description: n_grid_real is {}", allocation.grid.n_grid_real);
    if (params.isFDTD) {
		//return solveFDTD(d, sCPU, 5, 0, 1e-6, 1e-6);
	}
	//prepare the propagation arrays
	prepare_grids(device, allocation);
	prepare_fields(device, allocation, params);
	//canary pointer was here - better way?

	device.go();
	//Core propagation loop
	for (int64_t i = 0; i < allocation.grid.n_steps; ++i) {

		//RK4
		//runRK4Step(d, 0);
		//runRK4Step(d, 1);
		//runRK4Step(d, 2);
		//runRK4Step(d, 3);

		//periodically check if the simulation diverged or was cancelled
		if (params.cancellationCalled) break;
		//if (i % 10 == 0 && d.isTheCanaryPixelNaN(canaryPointer)) break;
		if (!params.isInFittingMode) params.progressCounter->fetch_add(1u);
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
	// d.deviceMemcpy(
	// 	(*sCPU).EkwOut,
	// 	d.s->gridEFrequency1,
	// 	2 * d.s->NgridC * sizeof(std::complex<double>),
	// 	CopyType::ToHost);
	// d.fft(d.s->gridEFrequency1, d.s->gridETime1, DeviceFFT::Z2D);
	// d.deviceLaunch(
	// 	(int)(d.s->Ngrid / minGridDimension),
	// 	2 * minGridDimension,
	// 	multiplyByConstantKernelD{
	// 		d.s->gridETime1,
	// 		static_cast<F>(1.0 / d.s->Ngrid) });
	// d.deviceMemcpy(
	// 	(*sCPU).ExtOut,
	// 	d.s->gridETime1,
	// 	2 * (*sCPU).Ngrid * sizeof(double),
	// 	CopyType::ToHost);
	// getTotalSpectrum(d);

	device.wait();
	return 0u;
}
