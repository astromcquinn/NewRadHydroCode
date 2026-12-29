// The run record's checksum (XXH64 against published test vectors, any
// split of the input) and the RT loss counters: the photons
// cell_radiation_prep clears, the iteration cap of photon_conserve, and
// that lowering the cap is what sets the flag.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "check.hpp"
#include "radray/config.hpp"
#include "radray/constants.hpp"
#include "radray/cosmology.hpp"
#include "radray/kernels/rt_cell.hpp"
#include "radray/provenance.hpp"
#include "radray/rt_rates.hpp"
#include "radray/simulation.hpp"

using namespace radray;

int main() {
  // ---- XXH64, seed 0 ----
  auto hash = [](const std::string& s, std::size_t step) {
    XXH64 x;
    for (std::size_t i = 0; i < s.size(); i += step) x.update(s.data() + i, std::min(step, s.size() - i));
    return x.digest();
  };
  CHECK(hash("", 1) == 0xEF46DB3751D8E999ull);
  CHECK(hash("abc", 3) == 0x44BC2CF5AD770999ull);
  std::string text;
  for (int i = 0; i < 1000; ++i) text += static_cast<char>(i * 37 % 251);
  const std::uint64_t h = hash(text, text.size());
  for (std::size_t step : {1, 7, 31, 32, 33, 500}) CHECK(hash(text, step) == h);
  std::string other = text;
  other[777] ^= 1;
  CHECK(hash(other, other.size()) != h);

  // ---- photons below ngam_min ----
  Units u{};
  u.ngam_min = static_cast<double>(1e-6f);
  rrk::CellData c{};
  const float dep[5] = {5e-7f, 1.0f, 0.0f, 2e-7f, 3e-6f};
  for (int n = 0; n < 5; ++n) c.ngam[n] = dep[n], c.nu[n] = 20 * dep[n];
  c.fHI = 1;
  double tot = 0, drop = 0;
  CHECK(rrk::cell_radiation_prep(rrk::cell_ref(c), u, tot, &drop));
  CHECK(drop == static_cast<double>(dep[0]) + static_cast<double>(dep[3]));
  CHECK(c.ngam[0] == 0 && c.ngam[1] == dep[1] && c.ngam[3] == 0 && c.ngam[4] == dep[4]);

  // ---- the sums: exact, by level volume ----
  RtLossDiag L;
  L.add(1e-7);
  L.add(8e-7, 1);
  CHECK(L.dropped_fx == 2 * static_cast<__int128>(std::floor(std::ldexp(1e-7, RtLossDiag::kFxBits) + 0.5)));

  // ---- the iteration cap: a neutral cell given fewer photons than atoms,
  // at a rate that would ionise all of them ----
  const Config cfg = Config::make(16, 4, 8, 4.0);
  SimClock clk;
  clk.redshift = 10;
  clk.scalefactor = 1 / 11.0;
  calc_sim_var(cfg, clk, u);
  AtomicRates ar;
  calc_atomic_rates(ar, false);
  rrk::PhysCtx X;
  X.u = u;
  X.rates.cool = ar.coef_cool_.data();
  X.rates.alpha = ar.alpha_rec_.data();
  X.rates.gcol = ar.gamma_col_.data();
  X.rates.legacy_physics = false;
  X.dtsec_rt = 3e13;
  double nu[5], sig[3][5];
  for (int q = 0; q < 5; ++q) nu[q] = cp::freq_init[q];
  rrk::photoion_sigma(nu, sig);
  auto run = [&](bool conserve, int iter_max, double& xHI) {
    const double D = u.Dgas_avg;
    const double nH = D * u.rho_unit * cp::XHy / pc::mH_cgs, nHe = D * u.rho_unit * cp::YHe / pc::mHe_cgs;
    float uu[5] = {static_cast<float>(D), 0, 0, 0,
                   static_cast<float>((nH + nHe) * pc::k_cgs * 100 / (cp::gamma_ideal - 1) / u.eden_unit)};
    float ww[4] = {static_cast<float>(D * cp::XHy), static_cast<float>(D * cp::YHe), 0, 0};
    const float gng[5] = {0.3f, 0.1f, 0.05f, 0, 0};
    double nrad[5];
    for (int q = 0; q < 5; ++q) nrad[q] = static_cast<double>(gng[q]) * u.nH_avg * u.vol_rt;
    X.photon_conserve = conserve;
    X.iter_max = iter_max;
    rrk::PhotoStats st;
    CHECK(rrk::photo_gas_cell(uu, ww, nullptr, gng, nu, sig, nrad, X, st) == rrk::kPhotoOK);
    xHI = static_cast<double>(ww[0]) / (D * cp::XHy);
    return st.capped;
  };
  double x3 = 0, xall = 0, xorig = 0;
  CHECK(run(true, 2, x3));                       // stopped early: flagged
  CHECK(!run(true, rrk::kPhotonIterMax, xall));  // converged: not
  CHECK(!run(false, rrk::kPhotonIterMax, xorig));  // the original's 5 iterations are not counted
  std::printf("x_HI: cap 2 %.6f, converged %.6f, original %.6f\n", x3, xall, xorig);
  CHECK(x3 != xall);

  TEST_MAIN_END();
}
