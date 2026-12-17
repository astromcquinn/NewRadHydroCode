// The connected components of a level's BoxArray (several zoom regions,
// docs/zoom_turbulence.md 4.2, "Several disjoint regions per level"): used
// by the level solve (one MLMG solve per component, pm_level.cpp), the
// per-region contamination and the zoom diagnostics (hydro_level.cpp).
#pragma once

#include <AMReX_BoxArray.H>
#include <AMReX_Periodicity.H>

#include <numeric>
#include <utility>
#include <vector>

namespace radray::boxcomp {

// Boxes i and j are connected when box i grown by one cell intersects box j
// or a periodic image of it (faces, edges and corners: anything a 27-point
// neighbourhood reaches, so that separate components never share a stencil
// of the 7-point operator or of the coarse-fine interpolation). comp[i] is
// box i's component, the components numbered in the order of their smallest
// box index; returns their count. Depends on the BoxArray only.
inline int components(const amrex::BoxArray& ba, const amrex::Periodicity& per, std::vector<int>& comp) {
  const int n = static_cast<int>(ba.size());
  std::vector<int> root(static_cast<std::size_t>(n));
  std::iota(root.begin(), root.end(), 0);
  auto find = [&](int i) {
    while (root[static_cast<std::size_t>(i)] != i) {
      root[static_cast<std::size_t>(i)] = root[static_cast<std::size_t>(root[static_cast<std::size_t>(i)])];
      i = root[static_cast<std::size_t>(i)];
    }
    return i;
  };
  const std::vector<amrex::IntVect> shifts = per.shiftIntVect();
  std::vector<std::pair<int, amrex::Box>> isects;
  for (int i = 0; i < n; ++i) {
    const amrex::Box g = amrex::grow(ba[i], 1);
    for (const amrex::IntVect& iv : shifts) {
      ba.intersections(g + iv, isects);
      for (const auto& is : isects) {
        const int a = find(i), b = find(is.first);
        if (a != b) root[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
      }
    }
  }
  comp.assign(static_cast<std::size_t>(n), -1);
  std::vector<int> label(static_cast<std::size_t>(n), -1);
  int nc = 0;
  for (int i = 0; i < n; ++i) {
    const int r = find(i);
    if (label[static_cast<std::size_t>(r)] < 0) label[static_cast<std::size_t>(r)] = nc++;
    comp[static_cast<std::size_t>(i)] = label[static_cast<std::size_t>(r)];
  }
  return nc;
}

// The boxes of each component (indices into ba, ascending)
inline std::vector<std::vector<int>> component_boxes(const amrex::BoxArray& ba, const amrex::Periodicity& per) {
  std::vector<int> comp;
  const int nc = components(ba, per, comp);
  std::vector<std::vector<int>> out(static_cast<std::size_t>(nc));
  for (int i = 0; i < static_cast<int>(comp.size()); ++i) out[static_cast<std::size_t>(comp[static_cast<std::size_t>(i)])].push_back(i);
  return out;
}

// A BoxArray of the given boxes of ba
inline amrex::BoxArray subset(const amrex::BoxArray& ba, const std::vector<int>& idx) {
  amrex::BoxList bl;
  for (int i : idx) bl.push_back(ba[i]);
  return amrex::BoxArray(std::move(bl));
}

}  // namespace radray::boxcomp
