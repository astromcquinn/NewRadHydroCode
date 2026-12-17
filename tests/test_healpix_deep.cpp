// The HEALPix NESTED routines beyond nside = 8192 (ray_lside_max > 13,
// docs/zoom_turbulence.md section 4.4): rrhp::pix2vec_nest64 /
// vec2pix_nest64 with 64-bit pixel indices, the packed (nside, ipix) of
// rrk::RayP, and the ray kernels (split, merge, classify) at levels 14-17.
//   * up to nside = 8192 the 64-bit routines give the 32-bit routines'
//     pixels and vectors bit for bit (so the dispatch pix2vec_nest_any
//     changes nothing there);
//   * at levels 14-17: pix -> vec -> pix round trips over every face, the
//     poles, the face corners and the largest indices; the nested
//     hierarchy (a direction's pixel at level l is 4 x its pixel at l-1 + n;
//     a child's centre lies in its parent, within the parent's pixel
//     size of the parent's centre);
//   * RayP: set_pix / nside() / ipix() round trip; the two words are the
//     original's nside and ipix up to nside = 8192;
//   * split: from nside 4096 down to 2^17 with lside_max = 17 (the
//     daughters' pixels are the children of the parent's pixel, their
//     directions within the parent's pixel, photons conserved); with
//     lside_max = 13 the daughters at 8192 are at the cap and classify
//     removes them (the original); lside_from_radius and merge_finish
//     follow the cap.
// (The comparison with healpy at these depths is healpix_vs_healpy.py.)
#include <cmath>
#include <cstdint>
#include <cstring>
#include <random>

#include "check.hpp"
#include "radray/kernels/healpix_hd.hpp"
#include "radray/kernels/ray_kernels.hpp"

namespace {

double angle(const double a[3], const double b[3]) {
  const double c[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
  const double s = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
  const double d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  return std::atan2(s, d);
}
// the mean pixel spacing, sqrt(4 pi / (12 nside^2)); a pixel's corners lie
// within kRad spacings of its centre everywhere on the sphere (the largest
// pixel radius is about 1.25 spacings, in the polar caps)
double pix_size(int nside) { return std::sqrt(3.14159265358979323846 / 3.0) / nside; }
constexpr double kRad = 1.5;

void test_agree_32(std::mt19937_64& rng) {
  std::normal_distribution<double> g;
  // every pixel at small nside
  for (int l = 0; l <= 5; ++l) {
    const int nside = 1 << l;
    for (int p = 0; p < 12 * nside * nside; ++p) {
      double a[3], b[3];
      rrhp::pix2vec_nest(nside, p, a);
      rrhp::pix2vec_nest64(nside, p, b);
      CHECK(std::memcmp(a, b, sizeof a) == 0);
      CHECK(rrhp::vec2pix_nest64(nside, a) == p);
    }
  }
  for (int l = 0; l <= 13; ++l) {
    const int nside = 1 << l;
    std::uniform_int_distribution<std::int32_t> dist(0, 12 * nside * nside - 1);
    for (int n = 0; n < 20000; ++n) {
      const std::int32_t p = dist(rng);
      double a[3], b[3];
      rrhp::pix2vec_nest(nside, p, a);
      rrhp::pix2vec_nest64(nside, p, b);
      CHECK(std::memcmp(a, b, sizeof a) == 0);
      const double v[3] = {g(rng), g(rng), g(rng)};
      CHECK(rrhp::vec2pix_nest64(nside, v) == rrhp::vec2pix_nest(nside, v));
      // the dispatch
      rrhp::pix2vec_nest_any(nside, p, b);
      CHECK(std::memcmp(a, b, sizeof a) == 0);
      CHECK(rrhp::vec2pix_nest_any(nside, v) == rrhp::vec2pix_nest(nside, v));
    }
  }
}

void check_pixel(int nside, std::int64_t p) {
  const std::int64_t npix = 12 * static_cast<std::int64_t>(nside) * nside;
  CHECK(p >= 0 && p < npix);
  double v[3];
  rrhp::pix2vec_nest64(nside, p, v);
  CHECK(std::fabs(v[0] * v[0] + v[1] * v[1] + v[2] * v[2] - 1) < 1e-14);
  CHECK(rrhp::vec2pix_nest64(nside, v) == p);
  // the parent holds the child's centre, and its centre is within its size
  const std::int64_t parent = p / 4;
  CHECK(rrhp::vec2pix_nest_any(nside / 2, v) == parent);
  double c[3];
  rrhp::pix2vec_nest_any(nside / 2, parent, c);
  CHECK(angle(v, c) < kRad * pix_size(nside / 2));
  // the four children of p: distinct directions inside p
  double sum[3] = {0, 0, 0};
  for (int n = 0; n < 4; ++n) {
    double w[3];
    rrhp::pix2vec_nest64(2 * nside, 4 * p + n, w);
    CHECK(rrhp::vec2pix_nest64(nside, w) == p);
    CHECK(angle(w, v) < pix_size(nside));
    CHECK(angle(w, v) > 0.2 * pix_size(2 * nside));
    for (int d = 0; d < 3; ++d) sum[d] += w[d];
  }
  // their mean direction is the parent's centre to a fraction of the child size
  CHECK(angle(sum, v) < 0.5 * pix_size(2 * nside));
}

void test_deep(std::mt19937_64& rng) {
  std::normal_distribution<double> g;
  for (int l = 14; l <= 17; ++l) {
    const int nside = 1 << l;
    const std::int64_t npface = static_cast<std::int64_t>(nside) * nside;
    const std::int64_t npix = 12 * npface;
    CHECK(npix > (std::int64_t(1) << 31));
    // every face: its first and last pixel, its corners along the two
    // axes (ix or iy = nside - 1: the even or odd bits all set), random ones
    std::uniform_int_distribution<std::int64_t> inface(0, npface - 1);
    const std::int64_t even = 0x5555555555555555LL & (npface - 1), odd = even << 1;
    for (int f = 0; f < 12; ++f) {
      for (std::int64_t q : {std::int64_t(0), npface - 1, even, odd, npface / 2, npface / 2 - 1}) check_pixel(nside, f * npface + q);
      for (int n = 0; n < 4000; ++n) check_pixel(nside, f * npface + inface(rng));
    }
    // random directions, the poles, the axes and the latitudes z = +-2/3
    // where the polar caps meet the equatorial belt
    const double special[][3] = {{0, 0, 1},  {0, 0, -1}, {1, 0, 0},  {0, 1, 0},  {-1, 0, 0},
                                 {0, -1, 0}, {1, 1, 0},  {1e-12, 0, 1}, {0, 1e-9, -1},
                                 {std::sqrt(5.0) / 3, 0, 2.0 / 3}, {0, std::sqrt(5.0) / 3, -2.0 / 3},
                                 {1, 1, 1}, {-1, 1, -1}};
    for (const auto& s : special) {
      const std::int64_t p = rrhp::vec2pix_nest64(nside, s);
      CHECK(p >= 0 && p < npix);
      // the hierarchy down to the 32-bit routine's levels
      std::int64_t q = p;
      for (int m = l - 1; m >= 12; --m) {
        q /= 4;
        CHECK(rrhp::vec2pix_nest_any(1 << m, s) == q);
      }
    }
    for (int n = 0; n < 50000; ++n) {
      const double v[3] = {g(rng), g(rng), g(rng)};
      const std::int64_t p = rrhp::vec2pix_nest64(nside, v);
      CHECK(p >= 0 && p < npix);
      CHECK(rrhp::vec2pix_nest_any(nside / 2, v) == p / 4);
      CHECK(rrhp::vec2pix_nest(8192, v) == p >> (2 * (l - 13)));
      // the direction is within the pixel size of its pixel's centre
      double c[3];
      rrhp::pix2vec_nest64(nside, p, c);
      CHECK(angle(v, c) < kRad * pix_size(nside));
    }
  }
}

void test_pack() {
  for (int l = 0; l <= 19; ++l) {
    const int nside = 1 << l;
    const std::int64_t npix = 12 * static_cast<std::int64_t>(nside) * nside;
    for (std::int64_t p : {std::int64_t(0), std::int64_t(1), npix / 3, npix / 2 + 1, npix - 1}) {
      if (p >= npix) continue;
      rrk::RayP r;
      r.set_pix(nside, p);
      CHECK(r.nside() == nside);
      CHECK(r.ipix() == p);
      CHECK(r.nside_pk > 0);  // a live slot of the serial pool (nside > 0)
      if (l <= 13) {
        // the original's two words
        CHECK(r.nside_pk == nside);
        CHECK(r.ipix_lo == static_cast<std::int32_t>(p));
      }
    }
  }
  rrk::RayP z;
  CHECK(z.nside() == 0 && z.ipix() == 0);
}

rrk::RTP params(int lside_max) {
  rrk::RTP P;
  P.N = 1 << 20;
  P.nrtr = static_cast<double>(P.N);
  P.hrtr = P.nrtr / 2;
  P.seg_min = 1e-6;
  P.ngam_min = 1e-30;
  P.ngam_ray16 = 1e-20;
  P.ngam_ray32 = 1e-20;
  P.lside_max = lside_max;
  return P;
}

void test_kernels(std::mt19937_64& rng) {
  using rrk::RayP;
  CHECK(rrk::lside_from_radius(1e9) == 13);
  CHECK(rrk::lside_from_radius(1e9, 17) == 17);
  for (int l = 3; l < 17; ++l) {
    // just inside / outside the split radius of level l, as the original's
    CHECK(rrk::lside_from_radius(rrk::rmax_from_nside(1 << l) * 0.999, 17) == l);
    CHECK(rrk::lside_from_radius(rrk::rmax_from_nside(1 << l) * 1.001, 17) == l + 1);
    if (l < 13) CHECK(rrk::lside_from_radius(rrk::rmax_from_nside(1 << l) * 1.001) == l + 1);
  }
  const rrk::RTP P17 = params(17), P13 = params(13);
  std::normal_distribution<double> g;
  for (int trial = 0; trial < 300; ++trial) {
    // a never-merged ray at nside 4096 past its split radius; split it
    // down to the cap along one randomly chosen daughter
    const double v0[3] = {g(rng), g(rng), g(rng)};
    int nside = 4096;
    RayP p;
    p.set_pix(nside, rrhp::vec2pix_nest(nside, v0));
    double c[3];
    rrhp::pix2vec_nest(nside, static_cast<std::int32_t>(p.ipix()), c);
    const bool merged = trial % 2 == 1;  // an off-centre direction, as after a merge
    double dir[3] = {c[0], c[1], c[2]};
    if (merged) {
      double nrm = 0;
      for (int d = 0; d < 3; ++d) {
        dir[d] = c[d] + 0.3 * pix_size(nside) * g(rng) / 2;
        nrm += dir[d] * dir[d];
      }
      nrm = std::sqrt(nrm);
      for (int d = 0; d < 3; ++d) dir[d] /= nrm;
      p.set_pix(nside, rrhp::vec2pix_nest(nside, dir));
    }
    p.r = static_cast<float>(rrk::rmax_from_nside(nside) + 0.4);
    p.dr = -0.4f;
    for (int d = 0; d < 3; ++d) {
      p.dx[d] = static_cast<float>(dir[d]);
      p.x[d] = static_cast<float>(1000.5 + 3 * d);
    }
    for (int n = 0; n < rrk::NF; ++n) {
      p.nu[n] = static_cast<float>(rrk::freq_init(n));
      p.ngam[n] = 1.0f + 0.25f * n;
    }
    // the original cap: the daughters at 8192 are deleted by classify
    {
      RayP ch[4];
      rrk::split(p, P13, ch);
      for (const RayP& q : ch) {
        CHECK(q.nside() == 8192);
        CHECK(q.nside_pk == 8192 && q.ipix_lo >= 0);  // the original's words
        CHECK(rrk::classify(q, P13) == rrk::kRemove);
        CHECK(rrk::classify(q, P17) != rrk::kRemove);
      }
      // the same daughters under either cap (the cap is not reached at 17)
      RayP ch17[4];
      rrk::split(p, P17, ch17);
      CHECK(std::memcmp(ch, ch17, sizeof ch) == 0);
    }
    while (nside < (1 << 17)) {
      CHECK(rrk::classify(p, P17) == rrk::kSplit);
      RayP ch[4];
      rrk::split(p, P17, ch);
      const double pdir[3] = {p.dx[0], p.dx[1], p.dx[2]};
      float tot[rrk::NF] = {0, 0, 0, 0, 0};
      double sum[3] = {0, 0, 0};
      for (int n = 0; n < 4; ++n) {
        const RayP& q = ch[n];
        CHECK(q.nside() == 2 * nside);
        const std::int64_t npix = 12 * static_cast<std::int64_t>(2 * nside) * (2 * nside);
        CHECK(q.ipix() >= 0 && q.ipix() < npix);
        const double qd[3] = {q.dx[0], q.dx[1], q.dx[2]};
        CHECK(std::fabs(qd[0] * qd[0] + qd[1] * qd[1] + qd[2] * qd[2] - 1) < 1e-6);
        // the daughter's pixel holds its direction (the float of the double
        // direction the kernel indexed: allow the neighbour at a pixel edge)
        double qc[3];
        rrhp::pix2vec_nest_any(2 * nside, q.ipix(), qc);
        CHECK(angle(qd, qc) < kRad * pix_size(2 * nside));
        // a never-merged ray: the daughters are the children of its pixel
        if (!merged) CHECK(q.ipix() == 4 * p.ipix() + n);
        // within the parent's pixel size of the parent's direction
        CHECK(angle(qd, pdir) < pix_size(nside));
        CHECK(q.dr > 0);
        for (int f = 0; f < rrk::NF; ++f) {
          CHECK(q.ngam[f] == p.ngam[f] / 4);
          tot[f] += q.ngam[f];
        }
        for (int d = 0; d < 3; ++d) sum[d] += qd[d];
      }
      for (int f = 0; f < rrk::NF; ++f) CHECK(tot[f] == p.ngam[f]);  // exact: powers of two
      CHECK(angle(sum, pdir) < 0.5 * pix_size(2 * nside));
      // follow one daughter past its split radius
      p = ch[trial % 4];
      nside *= 2;
      p.r = static_cast<float>(rrk::rmax_from_nside(nside) + 0.4);
      p.dr = -0.4f;
    }
    // at the cap: removed
    CHECK(p.nside() == (1 << 17));
    CHECK(rrk::classify(p, P17) == rrk::kRemove);
  }
  // merge_finish: the merged ray's level follows its radius up to the cap
  {
    const float cc[3] = {1000.5f, 1000.5f, 1000.5f};
    for (double r : {3000.0, 9000.0, 40000.0, 300000.0}) {
      rrk::MergeAcc a;
      for (int m = 0; m < 3; ++m) {
        RayP q;
        const int ns = rrk::nside_from_radius(r, 17);
        const double v[3] = {0.3, -0.5 + 1e-7 * m, 0.81};
        q.set_pix(ns, rrhp::vec2pix_nest_any(ns, v));
        const double nrm = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        for (int d = 0; d < 3; ++d) {
          q.dx[d] = static_cast<float>(v[d] / nrm);
          q.x[d] = 1000.5f;
        }
        q.r = static_cast<float>(r);
        q.dr = static_cast<float>(rrk::rmax_from_nside(ns) - r);
        for (int f = 0; f < rrk::NF; ++f) {
          q.nu[f] = static_cast<float>(rrk::freq_init(f));
          q.ngam[f] = 1e-3f;
        }
        rrk::merge_add(a, q, cc, P17);
      }
      const RayP o17 = rrk::merge_finish(a, cc, P17), o13 = rrk::merge_finish(a, cc, P13);
      CHECK(o17.nside() == rrk::nside_from_radius(r, 17));
      CHECK(o13.nside() == rrk::nside_from_radius(r));
      CHECK(o13.nside() <= 8192);
      const double od[3] = {o17.dx[0], o17.dx[1], o17.dx[2]};
      double oc[3];
      rrhp::pix2vec_nest_any(o17.nside(), o17.ipix(), oc);
      CHECK(angle(od, oc) < kRad * pix_size(o17.nside()));
    }
  }
}

}  // namespace

int main() {
  std::mt19937_64 rng(20261210);
  test_agree_32(rng);
  test_deep(rng);
  test_pack();
  test_kernels(rng);
  TEST_MAIN_END();
}
