/*
  Copyright 2026 Equinor ASA.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/
#ifndef OPM_MECH_SECTOR_HPP
#define OPM_MECH_SECTOR_HPP

#include <opm/common/ErrorMacros.hpp>
#include <opm/simulators/linalg/PropertyTree.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <utility>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

/// A mechanics grid cut out of the deck's corner-point grid and padded, built at
/// run time so that the deck itself carries no padding.
namespace Opm::MechSector
{

struct Grdecl
{
    std::array<int,3> dims{};
    std::vector<double> coord;
    std::vector<double> zcorn;
    std::vector<double> bend;    // per pillar: vertical above bend[2p], below bend[2p+1]; empty: straight
};

/// `cells` cells over `size` metres, each `growth` times the one before, the
/// smallest next to the box. Vertically `depth` (if set) replaces `size`: the
/// padding then reaches that depth in every column. With `first` set, the cell
/// next to the box on that side (low, high) is `first` metres instead: `build`
/// chooses the fewest cells that do it with ratios of at most `growth`, and each
/// side grows by the ratio that fills `reference` metres (`size` if unset).
struct Padding
{
    int cells = 0;
    double size = 0.0;
    double growth = 1.0;
    double depth = std::numeric_limits<double>::quiet_NaN();
    std::array<double,2> first{std::numeric_limits<double>::quiet_NaN(),
                               std::numeric_limits<double>::quiet_NaN()};
    double reference = std::numeric_limits<double>::quiet_NaN();
    bool verticalPillars = false;    // lateral only
    bool sideDirection = false;      // lateral, inclined: one outward direction per side, so pillars cannot cross
};

/// Box columns inactive in every layer of the deck: `Detached` ones (a corner outside
/// the depths of the box's active cells, as exporters' placeholder geometry often is), or
/// `All`, take the geometry of the columns around them; `Keep` leaves them.
enum class InactiveColumns { Keep, Detached, All };

struct Spec
{
    std::array<int,6> box{};    // I1 I2 J1 J2 K1 K2, zero-based, end exclusive
    InactiveColumns inactiveColumns = InactiveColumns::Detached;
    bool boxFromFlow = false;   // box = the flow cells' bounding box plus `margin`
    std::array<int,3> margin{};
    Padding lateral, top, bottom;
    // Lateral `first` per side: I-, I+, J-, J+; NaN for `lateral.cells` and `growth` as given.
    std::array<double,4> lateralFirst{std::numeric_limits<double>::quiet_NaN(),
                                      std::numeric_limits<double>::quiet_NaN(),
                                      std::numeric_limits<double>::quiet_NaN(),
                                      std::numeric_limits<double>::quiet_NaN()};
    bool straighten = false;
    bool bendPillars = false;   // box pillars vertical above and below the box
    std::string dump;           // GRDECL file of the generated grid, if set
    double wedgeMerge = 0.0;    // merge box cells with a corner thinner than this (m) into a neighbour
    double columnMerge = 0.0;   // merge cells outside columnKeep down each column into blocks of this (m)
    std::array<int,6> columnKeep{}; // deck I1 I2 J1 J2 K1 K2, zero-based, end exclusive; empty keeps nothing
    double wellZone = 1000.0;   // parallel: columns this close (m) to a fracturing well stay on its rank
};

/// Vertical pillars through each pillar's point at the box's mean depth; the
/// depths stay. Returns the largest horizontal move of a corner.
inline double straighten(Grdecl& g)
{
    double zref = 0.0;
    for (const double z : g.zcorn) {
        zref += z;
    }
    zref /= g.zcorn.size();
    const auto [zmin, zmax] = std::minmax_element(g.zcorn.begin(), g.zcorn.end());
    double moved = 0.0;
    for (std::size_t p = 0; p < g.coord.size(); p += 6) {
        double* c = &g.coord[p];
        const double dz = c[5] - c[2];
        if (std::abs(dz) < 1e-12) {
            continue;
        }
        const auto at = [c, dz](double z, int a) { return c[a] + (z - c[2])/dz*(c[3 + a] - c[a]); };
        const double x = at(zref, 0), y = at(zref, 1);
        for (const double z : {*zmin, *zmax}) {
            moved = std::max(moved, std::hypot(at(z, 0) - x, at(z, 1) - y));
        }
        c[0] = c[3] = x;
        c[1] = c[4] = y;
    }
    return moved;
}

/// The box cell (I1,J1,K1) sits at `origin` in the result.
struct Result
{
    Grdecl grid;
    std::array<int,3> origin{};
    double moved = 0.0;    // largest corner move by straightening
    int folded = 0;        // columns whose pillars cross or fold within the grid's depths
    int limited = 0;       // pillars whose bend moved to keep bend depths of neighbours close
    int evened = 0;        // pillars whose bend moved to keep a column unfolded
    std::array<int,4> paddingCells{};    // I, J, top, bottom, as built
    std::vector<std::array<int,2>> foldedAt;    // the first folded columns (I, J), zero-based
};

inline std::size_t zIndex(const std::array<int,3>& d, int i, int j, int k,
                          int ci, int cj, int ck)
{
    const std::size_t nx = d[0], ny = d[1];
    return (2*i + ci) + 2*nx*(2*j + cj) + 4*nx*ny*(2*std::size_t(k) + ck);
}

/// The fewest cells, starting at `first` and growing by at most `growth`, that fill `size`.
inline int gradedCells(double first, double growth, double size)
{
    if (!(first > 0.0) || !(size > first)) {
        return 1;
    }
    if (!(growth > 1.0 + 1e-12)) {
        return static_cast<int>(std::ceil(size/first - 1e-9));
    }
    return std::max(1, static_cast<int>(std::ceil(std::log1p(size*(growth - 1.0)/first)
                                                  / std::log(growth) - 1e-9)));
}

/// The ratio g with first*(1 + g + ... + g^(n-1)) = size.
inline double gradedGrowth(double first, int n, double size)
{
    if (n < 2 || !(first > 0.0) || !(size > 0.0)) {
        return 1.0;
    }
    const auto total = [first, n](double g) {
        double s = 0.0, w = 1.0;
        for (int m = 0; m < n; ++m) {
            s += w;
            w *= g;
        }
        return first*s;
    };
    double lo = 1e-6, hi = 1.0;
    if (total(lo) >= size) {
        return lo;
    }
    while (total(hi) < size) {
        hi *= 2.0;
    }
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5*(lo + hi);
        (total(mid) < size ? lo : hi) = mid;
    }
    return 0.5*(lo + hi);
}

/// Cell fractions of the padding on `side` (0 low, 1 high), the first next to the box.
inline std::vector<double> widths(const Padding& p, int side = 0)
{
    std::vector<double> w(p.cells);
    if (p.cells == 0) {
        return w;
    }
    double g = p.growth;
    if (p.first[side] > 0.0) {
        g = gradedGrowth(p.first[side], p.cells, std::isnan(p.reference) ? p.size : p.reference);
    }
    double sum = 0.0;
    for (int m = 0; m < p.cells; ++m) {
        w[m] = std::pow(g, m);
        sum += w[m];
    }
    for (auto& x : w) {
        x /= sum;    // fractions; scaled by the size, or by each column's distance to `depth`
    }
    return w;
}

inline Grdecl extractBox(const Grdecl& in, const std::array<int,6>& b)
{
    Grdecl out;
    out.dims = {b[1] - b[0], b[3] - b[2], b[5] - b[4]};
    const int px = in.dims[0] + 1;
    for (int j = b[2]; j <= b[3]; ++j) {
        for (int i = b[0]; i <= b[1]; ++i) {
            const auto* p = &in.coord[6*(i + px*j)];
            out.coord.insert(out.coord.end(), p, p + 6);
        }
    }
    out.zcorn.resize(8*std::size_t(out.dims[0])*out.dims[1]*out.dims[2]);
    for (int k = 0; k < out.dims[2]; ++k)
    for (int j = 0; j < out.dims[1]; ++j)
    for (int i = 0; i < out.dims[0]; ++i)
    for (int c = 0; c < 8; ++c) {
        const int ci = c & 1, cj = (c >> 1) & 1, ck = c >> 2;
        out.zcorn[zIndex(out.dims, i, j, k, ci, cj, ck)] =
            in.zcorn[zIndex(in.dims, i + b[0], j + b[2], k + b[4], ci, cj, ck)];
    }
    return out;
}

/// Lattice points not in `known`, breadth first from the known ones.
inline std::vector<int> fillOrder(const std::vector<char>& known, int nx, int ny)
{
    std::vector<int> order, front;
    std::vector<char> seen(known);
    for (int p = 0; p < nx*ny; ++p) {
        if (known[p]) {
            front.push_back(p);
        }
    }
    while (!front.empty()) {
        std::vector<int> next;
        for (const int p : front) {
            const int i = p % nx, j = p / nx;
            for (const auto& [di, dj] : {std::pair{1, 0}, {-1, 0}, {0, 1}, {0, -1}}) {
                const int a = i + di, b = j + dj;
                if (a < 0 || a >= nx || b < 0 || b >= ny || seen[a + nx*b]) {
                    continue;
                }
                seen[a + nx*b] = 1;
                next.push_back(a + nx*b);
                order.push_back(a + nx*b);
            }
        }
        front = std::move(next);
    }
    return order;
}

/// f at the points of `order` from the known points: each first the mean of its
/// lattice neighbours set before it, then relaxed to the mean of all of them.
inline void fillLattice(std::vector<double>& f, const std::vector<char>& known,
                        const std::vector<int>& order, int nx, int ny)
{
    std::vector<char> set(known);
    const auto mean = [&](int p) {
        const int i = p % nx, j = p / nx;
        double sum = 0.0;
        int n = 0;
        for (const auto& [di, dj] : {std::pair{1, 0}, {-1, 0}, {0, 1}, {0, -1}}) {
            const int a = i + di, b = j + dj;
            if (a >= 0 && a < nx && b >= 0 && b < ny && set[a + nx*b]) {
                sum += f[a + nx*b];
                ++n;
            }
        }
        return sum/n;
    };
    for (const int p : order) {
        f[p] = mean(p);
        set[p] = 1;
    }
    // Over-relaxed Gauss-Seidel towards the discrete Laplace solution.
    for (int sweep = 0; sweep < 10000; ++sweep) {
        double change = 0.0;
        for (const int p : order) {
            const double v = f[p] + 1.8*(mean(p) - f[p]);
            change = std::max(change, std::abs(v - f[p]));
            f[p] = v;
        }
        if (change < 1e-3) {
            break;
        }
    }
}

/// Box columns of the deck grid `g` that are inactive (`active`, deck ACTNUM) in
/// every layer: those `Detached` (a corner outside the depths of the box's active
/// cells), or `All` of them, get each layer's corner depths, and the pillars only
/// such columns use, interpolated from the columns around. Cells of other columns
/// and the pillars they use stay. Returns the number of columns changed.
inline int repairInactiveColumns(Grdecl& g, const std::vector<int>& active,
                                 const std::array<int,6>& box, InactiveColumns mode)
{
    const auto& d = g.dims;
    const int nx = d[0], ny = d[1], nz = d[2];
    const std::size_t nc = static_cast<std::size_t>(nx)*ny;
    if (mode == InactiveColumns::Keep || active.size() != nc*nz) {
        return 0;
    }
    std::vector<char> dead(nc, 1);
    for (std::size_t c = 0; c < active.size(); ++c) {
        if (active[c] != 0) {
            dead[c % nc] = 0;
        }
    }
    const auto inBox = [&box](int i, int j) {
        return i >= box[0] && i < box[1] && j >= box[2] && j < box[3];
    };
    const auto span = [&](int i, int j) {
        std::array<double,2> s{std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest()};
        for (int k = 0; k < nz; ++k)
        for (int c = 0; c < 8; ++c) {
            const double z = g.zcorn[zIndex(d, i, j, k, c & 1, (c >> 1) & 1, c >> 2)];
            s[0] = std::min(s[0], z);
            s[1] = std::max(s[1], z);
        }
        return s;
    };
    // Depths of the box's active cells.
    double lo = std::numeric_limits<double>::max(), hi = std::numeric_limits<double>::lowest();
    for (int k = 0; k < nz; ++k)
    for (int j = box[2]; j < box[3]; ++j)
    for (int i = box[0]; i < box[1]; ++i) {
        if (active[i + nx*(j + static_cast<std::size_t>(ny)*k)] == 0) {
            continue;
        }
        for (int c = 0; c < 8; ++c) {
            const double z = g.zcorn[zIndex(d, i, j, k, c & 1, (c >> 1) & 1, c >> 2)];
            lo = std::min(lo, z);
            hi = std::max(hi, z);
        }
    }
    if (lo > hi) {
        return 0;    // nothing active to take the geometry from
    }
    std::vector<char> repair(nc, 0);
    int repaired = 0;
    for (int j = box[2]; j < box[3]; ++j)
    for (int i = box[0]; i < box[1]; ++i) {
        if (!dead[i + nx*j]) {
            continue;
        }
        const auto s = span(i, j);
        if (mode == InactiveColumns::All || s[0] < lo || s[1] > hi) {
            repair[i + nx*j] = 1;
            ++repaired;
        }
    }
    if (repaired == 0) {
        return 0;
    }

    // Columns the geometry comes from: kept box columns and active ones around the box,
    // on a lattice of pillars reaching `margin` columns beyond the box.
    const auto source = [&](int i, int j) {
        if (i < 0 || i >= nx || j < 0 || j >= ny) {
            return false;
        }
        const int c = i + nx*j;
        return !repair[c] && (!dead[c] || inBox(i, j));
    };
    const auto replaced = [&](int i, int j) {
        return i < 0 || i >= nx || j < 0 || j >= ny || repair[i + nx*j];
    };
    constexpr int margin = 10;
    const int ox = std::max(0, box[0] - margin), oy = std::max(0, box[2] - margin);
    const int lx = std::min(nx, box[1] + margin) - ox + 1, ly = std::min(ny, box[3] + margin) - oy + 1;
    const int px = nx + 1;
    const auto pillar = [&](int p) { return (p % lx + ox) + px*(p / lx + oy); };
    std::vector<char> knownZ(static_cast<std::size_t>(lx)*ly, 0), knownXY(knownZ);
    for (int p = 0; p < lx*ly; ++p) {
        const int i = p % lx + ox, j = p / lx + oy;
        knownZ[p] = source(i - 1, j - 1) || source(i, j - 1) || source(i - 1, j) || source(i, j);
        // A pillar moves only if nothing but repaired columns uses it.
        knownXY[p] = !(replaced(i - 1, j - 1) && replaced(i, j - 1)
                       && replaced(i - 1, j) && replaced(i, j));
    }
    const auto orderXY = fillOrder(knownXY, lx, ly);
    const auto orderZ = fillOrder(knownZ, lx, ly);
    std::vector<double> f(knownZ.size());
    for (int a6 = 0; a6 < 6; ++a6) {
        for (int p = 0; p < lx*ly; ++p) {
            f[p] = g.coord[6*pillar(p) + a6];
        }
        fillLattice(f, knownXY, orderXY, lx, ly);
        for (const int p : orderXY) {
            g.coord[6*pillar(p) + a6] = f[p];
        }
    }
    for (int k = 0; k < nz; ++k)
    for (int ck = 0; ck < 2; ++ck) {
        for (int p = 0; p < lx*ly; ++p) {
            if (!knownZ[p]) {
                continue;
            }
            double sum = 0.0;
            int n = 0;
            for (int cj = 0; cj < 2; ++cj)
            for (int ci = 0; ci < 2; ++ci) {
                const int i = p % lx + ox - 1 + ci, j = p / lx + oy - 1 + cj;
                if (source(i, j)) {
                    sum += g.zcorn[zIndex(d, i, j, k, 1 - ci, 1 - cj, ck)];
                    ++n;
                }
            }
            f[p] = sum/n;
        }
        fillLattice(f, knownZ, orderZ, lx, ly);
        for (int j = box[2]; j < box[3]; ++j)
        for (int i = box[0]; i < box[1]; ++i) {
            if (!repair[i + nx*j]) {
                continue;
            }
            for (int cj = 0; cj < 2; ++cj)
            for (int ci = 0; ci < 2; ++ci) {
                g.zcorn[zIndex(d, i, j, k, ci, cj, ck)] = f[(i - ox + ci) + lx*(j - oy + cj)];
            }
        }
    }
    // Layers in order down each repaired corner line.
    for (int j = box[2]; j < box[3]; ++j)
    for (int i = box[0]; i < box[1]; ++i) {
        if (!repair[i + nx*j]) {
            continue;
        }
        for (int c = 0; c < 4; ++c) {
            double z = std::numeric_limits<double>::lowest();
            for (int k = 0; k < nz; ++k)
            for (int ck = 0; ck < 2; ++ck) {
                double& v = g.zcorn[zIndex(d, i, j, k, c & 1, c >> 1, ck)];
                v = std::max(v, z);
                z = v;
            }
        }
    }
    return repaired;
}

/// The grid as GRDECL, with one extra integer array per entry of `ints`.
inline void writeGrdecl(const std::string& file, const Grdecl& g, const std::vector<int>& actnum,
                        const std::vector<std::pair<std::string, std::vector<int>>>& ints)
{
    std::ofstream os(file);
    if (!os) {
        OPM_THROW(std::runtime_error, "Cannot write " + file);
    }
    os.precision(10);
    const auto write = [&os](const std::string& name, const auto& v) {
        os << name << "\n";
        for (std::size_t i = 0; i < v.size(); ++i) {
            os << v[i] << ((i % 6 == 5) ? "\n" : " ");
        }
        os << "/\n\n";
    };
    os << "SPECGRID\n" << g.dims[0] << " " << g.dims[1] << " " << g.dims[2] << " 1 F /\n\n";
    write("COORD", g.coord);
    write("ZCORN", g.zcorn);
    write("ACTNUM", actnum);
    for (const auto& [name, v] : ints) {
        write(name, v);
    }
}

inline std::array<double,2> pillarAt(const double* c, double z, const double* bend = nullptr)
{
    if (bend != nullptr) {
        if (bend[0] == bend[0]) {
            z = std::max(z, bend[0]);
        }
        if (bend[1] == bend[1]) {
            z = std::min(z, bend[1]);
        }
    }
    const double dz = c[5] - c[2];
    const double t = std::abs(dz) < 1e-12 ? 0.0 : (z - c[2])/dz;
    return {c[0] + t*(c[3] - c[0]), c[1] + t*(c[4] - c[1])};
}

/// Pad along axis 0 (I) or 1 (J). New pillars are the boundary pillars moved
/// outward horizontally; the boundary layers continue flat, so the faces
/// against the box keep their corners. With vertical pillars, the first one
/// clears the boundary pillar by its full offset anywhere in [zlo, zhi].
inline Grdecl padLateral(const Grdecl& in, int axis, const Padding& pad,
                         double zlo, double zhi)
{
    const std::array<std::vector<double>,2> frac{widths(pad, 0), widths(pad, 1)};
    const int n = pad.cells;
    const auto& d = in.dims;
    Grdecl out;
    out.dims = d;
    out.dims[axis] += 2*n;

    // Distance of new pillar q (outside the box) from the boundary pillar, per side.
    std::array<std::vector<double>,2> dist{std::vector<double>(n + 1, 0.0), std::vector<double>(n + 1, 0.0)};
    for (int side = 0; side < 2; ++side) {
        for (int m = 0; m < n; ++m) {
            dist[side][m + 1] = dist[side][m] + frac[side][m]*pad.size;
        }
    }

    double zref = 0.0;
    for (const double z : in.zcorn) {
        zref += z;
    }
    zref /= in.zcorn.size();

    const int pxIn = d[0] + 1, pxOut = out.dims[0] + 1;
    const auto bendOf = [&in](int p) { return in.bend.empty() ? nullptr : &in.bend[2*p]; };
    out.coord.resize(6*std::size_t(pxOut)*(out.dims[1] + 1));
    if (!in.bend.empty()) {
        out.bend.assign(2*std::size_t(pxOut)*(out.dims[1] + 1),
                        std::numeric_limits<double>::quiet_NaN());
    }

    // Vertical pillars move out along one direction per side, by the side's
    // largest drift, so each padding row is a translate of the box edge.
    std::array<std::array<double,2>,2> sideDir{};
    std::array<double,2> sideDrift{};
    if (pad.verticalPillars && n > 0) {
        const int other = 1 - axis;
        for (int side = 0; side < 2; ++side) {
            const auto pillarOf = [&](int t, int a) {
                std::array<int,2> c{};
                c[axis] = a;
                c[other] = t;
                return c[0] + pxIn*c[1];
            };
            const int edge = side == 0 ? 0 : d[axis], inner = side == 0 ? 1 : d[axis] - 1;
            double ux = 0.0, uy = 0.0;
            for (int t = 0; t <= d[other]; ++t) {
                const int pe = pillarOf(t, edge), pi = pillarOf(t, inner);
                const auto a = pillarAt(&in.coord[6*pe], zref, bendOf(pe));
                const auto b = pillarAt(&in.coord[6*pi], zref, bendOf(pi));
                const double len = std::hypot(a[0] - b[0], a[1] - b[1]);
                if (len > 0.0) {
                    ux += (a[0] - b[0])/len;
                    uy += (a[1] - b[1])/len;
                }
            }
            const double len = std::hypot(ux, uy);
            if (!(len > 0.0)) {
                OPM_THROW(std::runtime_error, "Mechanics padding: no outward direction at the box edge");
            }
            sideDir[side] = {ux/len, uy/len};
            for (int t = 0; t <= d[other]; ++t) {
                const int pe = pillarOf(t, edge);
                const auto a = pillarAt(&in.coord[6*pe], zref, bendOf(pe));
                for (const double z : {zlo, zhi}) {
                    const auto p = pillarAt(&in.coord[6*pe], z, bendOf(pe));
                    sideDrift[side] = std::max(sideDrift[side], (p[0] - a[0])*sideDir[side][0]
                                                              + (p[1] - a[1])*sideDir[side][1]);
                }
            }
        }
    }
    // Inclined pillars with sideDirection: the mean of the per-pillar top-point directions of each side.
    std::array<std::array<double,2>,2> sideDirTop{};
    if (pad.sideDirection && !pad.verticalPillars && n > 0) {
        const int other = 1 - axis;
        for (int side = 0; side < 2; ++side) {
            const int edge = side == 0 ? 0 : d[axis], inner = side == 0 ? 1 : d[axis] - 1;
            double ux = 0.0, uy = 0.0;
            for (int t = 0; t <= d[other]; ++t) {
                std::array<int,2> ce{}, ci{};
                ce[axis] = edge; ce[other] = t;
                ci[axis] = inner; ci[other] = t;
                const double* a = &in.coord[6*(ce[0] + pxIn*ce[1])];
                const double* b = &in.coord[6*(ci[0] + pxIn*ci[1])];
                const double len = std::hypot(a[0] - b[0], a[1] - b[1]);
                if (len > 0.0) {
                    ux += (a[0] - b[0])/len;
                    uy += (a[1] - b[1])/len;
                }
            }
            const double len = std::hypot(ux, uy);
            if (!(len > 0.0)) {
                OPM_THROW(std::runtime_error, "Mechanics padding: no outward direction at the box edge");
            }
            sideDirTop[side] = {ux/len, uy/len};
        }
    }
    for (int pj = 0; pj <= out.dims[1]; ++pj)
    for (int pi = 0; pi <= out.dims[0]; ++pi) {
        std::array<int,2> q{pi, pj};
        std::array<int,2> s = q;
        s[axis] = q[axis] - n;
        double shift = 0.0;
        std::array<int,2> inner = s;
        if (s[axis] < 0) {
            shift = dist[0][-s[axis]];
            s[axis] = 0;
            inner = s; inner[axis] = 1;
        } else if (s[axis] > d[axis]) {
            shift = dist[1][s[axis] - d[axis]];
            s[axis] = d[axis];
            inner = s; inner[axis] = d[axis] - 1;
        }
        const int ps_ = s[0] + pxIn*s[1];
        const double* src = &in.coord[6*ps_];
        double* dst = &out.coord[6*(q[0] + pxOut*q[1])];
        std::copy(src, src + 6, dst);
        if (!in.bend.empty() && !(shift > 0.0 && pad.verticalPillars)) {
            std::copy_n(&in.bend[2*ps_], 2, &out.bend[2*(q[0] + pxOut*q[1])]);
        }
        if (shift > 0.0) {
            const double* nb = &in.coord[6*(inner[0] + pxIn*inner[1])];
            const int pn_ = inner[0] + pxIn*inner[1];
            const auto ps = pillarAt(src, zref, bendOf(ps_)), pn = pillarAt(nb, zref, bendOf(pn_));
            double ux = pad.verticalPillars ? ps[0] - pn[0] : src[0] - nb[0];
            double uy = pad.verticalPillars ? ps[1] - pn[1] : src[1] - nb[1];
            const double len = std::hypot(ux, uy);
            if (!(len > 0.0)) {
                OPM_THROW(std::runtime_error, "Mechanics padding: zero pillar spacing at the box edge");
            }
            if (pad.verticalPillars) {
                const int side = s[axis] == 0 ? 0 : 1;
                const auto& u = sideDir[side];
                dst[0] = dst[3] = ps[0] + (sideDrift[side] + shift)*u[0];
                dst[1] = dst[4] = ps[1] + (sideDrift[side] + shift)*u[1];
            } else if (pad.sideDirection) {
                const auto& u = sideDirTop[s[axis] == 0 ? 0 : 1];
                dst[0] += shift*u[0]; dst[1] += shift*u[1];
                dst[3] += shift*u[0]; dst[4] += shift*u[1];
            } else {
                ux *= shift/len;
                uy *= shift/len;
                dst[0] += ux; dst[1] += uy;
                dst[3] += ux; dst[4] += uy;
            }
        }
    }

    out.zcorn.resize(8*std::size_t(out.dims[0])*out.dims[1]*out.dims[2]);
    for (int k = 0; k < out.dims[2]; ++k)
    for (int j = 0; j < out.dims[1]; ++j)
    for (int i = 0; i < out.dims[0]; ++i) {
        std::array<int,2> c{i, j};
        std::array<int,2> s = c;
        s[axis] = c[axis] - n;
        int corner = -1;    // the boundary corner every padding corner copies
        if (s[axis] < 0) {
            s[axis] = 0; corner = 0;
        } else if (s[axis] >= d[axis]) {
            s[axis] = d[axis] - 1; corner = 1;
        }
        for (int cc = 0; cc < 8; ++cc) {
            std::array<int,3> cn{cc & 1, (cc >> 1) & 1, cc >> 2};
            std::array<int,3> sc = cn;
            if (corner >= 0) {
                sc[axis] = corner;
            }
            out.zcorn[zIndex(out.dims, i, j, k, cn[0], cn[1], cn[2])] =
                in.zcorn[zIndex(d, s[0], s[1], k, sc[0], sc[1], sc[2])];
        }
    }
    return out;
}

/// Per pillar, the shallowest box top and deepest box bottom of the columns
/// around it, where the shared padding layers start. Only the first padding
/// layer follows each column; the layers beyond it are shared by all columns at
/// a pillar, so faults stop there. A pillar bent above (below) the box bends
/// where its shared layers start, so no cell has a kinked edge.
inline std::pair<std::vector<double>, std::vector<double>> paddingSurfaces(const Grdecl& in)
{
    const auto& d = in.dims;
    const int px = d[0] + 1, py = d[1] + 1;
    std::vector<double> topP(px*py, std::numeric_limits<double>::max());
    std::vector<double> botP(px*py, std::numeric_limits<double>::lowest());
    for (int j = 0; j < d[1]; ++j)
    for (int i = 0; i < d[0]; ++i)
    for (int ci = 0; ci < 2; ++ci)
    for (int cj = 0; cj < 2; ++cj) {
        const int p = (i + ci) + px*(j + cj);
        topP[p] = std::min(topP[p], in.zcorn[zIndex(d, i, j, 0, ci, cj, 0)]);
        botP[p] = std::max(botP[p], in.zcorn[zIndex(d, i, j, d[2] - 1, ci, cj, 1)]);
    }
    for (std::size_t p = 0; p < topP.size() && !in.bend.empty(); ++p) {
        if (!std::isnan(in.bend[2*p])) {
            topP[p] = std::min(topP[p], in.bend[2*p]);
        }
        if (!std::isnan(in.bend[2*p + 1])) {
            botP[p] = std::max(botP[p], in.bend[2*p + 1]);
        }
    }
    return {topP, botP};
}

/// Layers above and below that follow the box's top and bottom surfaces.
inline Grdecl padVertical(const Grdecl& in, const Padding& top, const Padding& bottom)
{
    const int nt = top.cells, nb = bottom.cells;
    const auto& d = in.dims;
    Grdecl out;
    out.dims = {d[0], d[1], d[2] + nt + nb};
    out.zcorn.resize(8*std::size_t(out.dims[0])*out.dims[1]*out.dims[2]);

    const auto thickness = [](const Padding& p, double z, bool up) {
        if (std::isnan(p.depth)) {
            return p.size;
        }
        const double t = up ? z - p.depth : p.depth - z;
        if (!(t > 0.0)) {
            OPM_THROW(std::runtime_error, "Mechanics padding: depth " + std::to_string(p.depth)
                      + " is not " + (up ? "above" : "below") + " the box at depth "
                      + std::to_string(z));
        }
        return t;
    };

    const int px = d[0] + 1;
    auto [topP, botP] = paddingSurfaces(in);

    // Boundaries of the shared layers at each pillar: z[m] is the far side of layer m.
    const auto shared = [&](const std::vector<double>& surf, const Padding& pad,
                            const std::vector<double>& f, bool up) {
        std::vector<std::vector<double>> z(surf.size());
        for (std::size_t p = 0; p < surf.size(); ++p) {
            const double t = thickness(pad, surf[p], up);
            double zz = surf[p];
            for (int m = 0; m < pad.cells; ++m) {
                zz += (up ? -1.0 : 1.0)*f[m]*t;
                z[p].push_back(zz);
            }
        }
        return z;
    };
    // With bent pillars the first layer ends where the pillar bends, so each padding
    // cell lies wholly on the slanted or wholly on the vertical part of its pillars;
    // the other layers share the rest.
    const bool healT = !in.bend.empty() && nt > 1, healB = !in.bend.empty() && nb > 1;
    const auto rest = [](const Padding& pad, bool heal) {
        Padding p = pad;
        p.cells -= heal ? 1 : 0;
        return p;
    };
    auto zt = nt > 0 ? shared(topP, rest(top, healT), widths(rest(top, healT)), true)
                     : std::vector<std::vector<double>>{};
    auto zb = nb > 0 ? shared(botP, rest(bottom, healB), widths(rest(bottom, healB)), false)
                     : std::vector<std::vector<double>>{};
    for (std::size_t p = 0; p < topP.size(); ++p) {
        if (healT) {
            zt[p].insert(zt[p].begin(), topP[p]);
        }
        if (healB) {
            zb[p].insert(zb[p].begin(), botP[p]);
        }
    }

    for (int j = 0; j < d[1]; ++j)
    for (int i = 0; i < d[0]; ++i)
    for (int ci = 0; ci < 2; ++ci)
    for (int cj = 0; cj < 2; ++cj) {
        for (int k = 0; k < d[2]; ++k) {
            for (int ck = 0; ck < 2; ++ck) {
                out.zcorn[zIndex(out.dims, i, j, k + nt, ci, cj, ck)] =
                    in.zcorn[zIndex(d, i, j, k, ci, cj, ck)];
            }
        }
        const int p = (i + ci) + px*(j + cj);
        double z = in.zcorn[zIndex(d, i, j, 0, ci, cj, 0)];
        for (int m = 0; m < nt; ++m) {    // m = 0 touches the box
            const int k = nt - 1 - m;
            out.zcorn[zIndex(out.dims, i, j, k, ci, cj, 1)] = z;
            z = zt[p][m];
            out.zcorn[zIndex(out.dims, i, j, k, ci, cj, 0)] = z;
        }
        z = in.zcorn[zIndex(d, i, j, d[2] - 1, ci, cj, 1)];
        for (int m = 0; m < nb; ++m) {
            const int k = nt + d[2] + m;
            out.zcorn[zIndex(out.dims, i, j, k, ci, cj, 0)] = z;
            z = zb[p][m];
            out.zcorn[zIndex(out.dims, i, j, k, ci, cj, 1)] = z;
        }
    }

    // Pillars must span the new depths.
    const auto [zmin, zmax] = std::minmax_element(out.zcorn.begin(), out.zcorn.end());
    out.coord = in.coord;
    out.bend = in.bend;
    for (std::size_t p = 0; p < out.coord.size(); p += 6) {
        double* c = &out.coord[p];
        const double dz = c[5] - c[2];
        if (std::abs(dz) < 1e-12) {
            continue;
        }
        const double z1 = *zmin - 1.0, z2 = *zmax + 1.0;
        const double t1 = (z1 - c[2])/dz, t2 = (z2 - c[2])/dz;
        const std::array<double,6> old{c[0], c[1], c[2], c[3], c[4], c[5]};
        for (int a = 0; a < 3; ++a) {
            c[a] = old[a] + t1*(old[3 + a] - old[a]);
            c[3 + a] = old[a] + t2*(old[3 + a] - old[a]);
        }
    }
    return out;
}

/// Per pillar, the shallowest top and deepest bottom of the columns around it:
/// where padVertical's first layer ends, so the pillars bend on a fault-free surface.
inline std::vector<double> boxBends(const Grdecl& g)
{
    const auto& d = g.dims;
    const int px = d[0] + 1, py = d[1] + 1;
    std::vector<double> b(2*std::size_t(px)*py);
    for (int p = 0; p < px*py; ++p) {
        b[2*p] = std::numeric_limits<double>::max();
        b[2*p + 1] = std::numeric_limits<double>::lowest();
    }
    for (int j = 0; j < d[1]; ++j)
    for (int i = 0; i < d[0]; ++i)
    for (int ci = 0; ci < 2; ++ci)
    for (int cj = 0; cj < 2; ++cj) {
        const int p = (i + ci) + px*(j + cj);
        b[2*p] = std::min(b[2*p], g.zcorn[zIndex(d, i, j, 0, ci, cj, 0)]);
        b[2*p + 1] = std::max(b[2*p + 1], g.zcorn[zIndex(d, i, j, d[2] - 1, ci, cj, 1)]);
    }
    return b;
}

/// Whether column (i, j)'s pillars, between depths z0 and z1, lose the
/// orientation they have at depth zr.
inline bool columnFolds(const Grdecl& g, int i, int j, double z0, double z1, double zr)
{
    const int px = g.dims[0] + 1;
    const std::array<int,4> ring{i + px*j, i + 1 + px*j, i + 1 + px*(j + 1), i + px*(j + 1)};
    const auto corners = [&](double z, std::array<double,4>& cr) {
        std::array<std::array<double,2>,4> p;
        for (int a = 0; a < 4; ++a) {
            p[a] = pillarAt(&g.coord[6*ring[a]], z, g.bend.empty() ? nullptr : &g.bend[2*ring[a]]);
        }
        for (int a = 0; a < 4; ++a) {
            const auto& o = p[a];
            const auto& n = p[(a + 1) % 4];
            const auto& b = p[(a + 3) % 4];
            cr[a] = (n[0] - o[0])*(b[1] - o[1]) - (n[1] - o[1])*(b[0] - o[0]);
        }
    };
    std::array<double,4> ref, cr;
    corners(zr, ref);
    for (int s = 0; s <= 8; ++s) {
        corners(z0 + s*(z1 - z0)/8, cr);
        for (int a = 0; a < 4; ++a) {
            if (cr[a]*ref[0] <= 0.0) {
                return true;
            }
        }
    }
    return false;
}

/// Bend depths of neighbouring pillars (diagonals included) may differ by at most
/// half their horizontal distance over their larger slant, so that above (below)
/// the box no pillar overtakes a neighbour that is already vertical. Each bend
/// stays as deep (shallow) as that allows. Returns the number of bends moved.
inline int limitBendSteps(Grdecl& g)
{
    const auto& d = g.dims;
    const int px = d[0] + 1, py = d[1] + 1, np = px*py;
    const auto slant = [&g](int p) {
        const double* c = &g.coord[6*p];
        const double dz = c[5] - c[2];
        return std::abs(dz) < 1e-12 ? 0.0 : std::hypot(c[3] - c[0], c[4] - c[1])/std::abs(dz);
    };
    int moved = 0;
    for (int e = 0; e < 2; ++e) {
        // Top bends: b = min(b, b_q + L). Bottom bends, negated: the same.
        const double sign = e == 0 ? 1.0 : -1.0;
        std::vector<double> b(np);
        for (int p = 0; p < np; ++p) {
            b[p] = sign*g.bend[2*p + e];
        }
        using Item = std::pair<double,int>;
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;
        for (int p = 0; p < np; ++p) {
            queue.emplace(b[p], p);
        }
        std::vector<char> done(np, 0);
        while (!queue.empty()) {
            const auto [v, p] = queue.top();
            queue.pop();
            if (done[p] || v > b[p]) {
                continue;
            }
            done[p] = 1;
            const int i = p % px, j = p / px;
            for (int dj = -1; dj <= 1; ++dj)
            for (int di = -1; di <= 1; ++di) {
                const int a = i + di, c = j + dj;
                if ((di == 0 && dj == 0) || a < 0 || a >= px || c < 0 || c >= py || done[a + px*c]) {
                    continue;
                }
                const int q = a + px*c;
                const double s = std::max(slant(p), slant(q));
                if (s < 1e-6) {
                    continue;
                }
                const double z = sign*b[p];
                const auto xp = pillarAt(&g.coord[6*p], z), xq = pillarAt(&g.coord[6*q], z);
                const double limit = 0.5*std::hypot(xp[0] - xq[0], xp[1] - xq[1])/s;
                if (b[p] + limit < b[q]) {
                    b[q] = b[p] + limit;
                    queue.emplace(b[q], q);
                }
            }
        }
        for (int p = 0; p < np; ++p) {
            if (sign*b[p] != g.bend[2*p + e]) {
                g.bend[2*p + e] = sign*b[p];
                ++moved;
            }
        }
    }
    return moved;
}

/// Where a column folds above (below) the box because its pillars bend at
/// different depths, bend all four at the shallowest (deepest) of them.
inline int evenBends(Grdecl& g)
{
    const auto& d = g.dims;
    const int px = d[0] + 1;
    std::vector<char> moved(g.bend.size()/2, 0);
    for (bool changed = true; changed;) {
        changed = false;
        for (int j = 0; j < d[1]; ++j)
        for (int i = 0; i < d[0]; ++i) {
            const std::array<int,4> ring{i + px*j, i + 1 + px*j, i + 1 + px*(j + 1), i + px*(j + 1)};
            double top = std::numeric_limits<double>::max(), bot = std::numeric_limits<double>::lowest();
            double hi = top, lo = bot, topMax = bot, botMin = top;
            for (int c = 0; c < 4; ++c) {
                top = std::min(top, g.zcorn[zIndex(d, i, j, 0, c & 1, c >> 1, 0)]);
                bot = std::max(bot, g.zcorn[zIndex(d, i, j, d[2] - 1, c & 1, c >> 1, 1)]);
            }
            for (const int p : ring) {
                hi = std::min(hi, g.bend[2*p]);
                topMax = std::max(topMax, g.bend[2*p]);
                lo = std::max(lo, g.bend[2*p + 1]);
                botMin = std::min(botMin, g.bend[2*p + 1]);
            }
            const double mid = 0.5*(top + bot);
            if (topMax > hi && columnFolds(g, i, j, hi - 1.0, top, mid)) {
                for (const int p : ring) {
                    moved[p] |= g.bend[2*p] != hi;
                    g.bend[2*p] = hi;
                }
                changed = true;
            }
            if (botMin < lo && columnFolds(g, i, j, bot, lo + 1.0, mid)) {
                for (const int p : ring) {
                    moved[p] |= g.bend[2*p + 1] != lo;
                    g.bend[2*p + 1] = lo;
                }
                changed = true;
            }
        }
    }
    return std::count(moved.begin(), moved.end(), 1);
}

/// Columns whose four pillars, taken at the column's own depths, do not keep
/// the orientation they have at the column's mid-depth.
inline int foldedColumns(const Grdecl& g, std::vector<std::array<int,2>>* at = nullptr)
{
    const auto& d = g.dims;
    int folded = 0;
    for (int j = 0; j < d[1]; ++j)
    for (int i = 0; i < d[0]; ++i) {
        double zmin = std::numeric_limits<double>::max(), zmax = std::numeric_limits<double>::lowest();
        for (int k = 0; k < d[2]; ++k)
        for (int c = 0; c < 8; ++c) {
            const double z = g.zcorn[zIndex(d, i, j, k, c & 1, (c >> 1) & 1, c >> 2)];
            zmin = std::min(zmin, z);
            zmax = std::max(zmax, z);
        }
        if (columnFolds(g, i, j, zmin, zmax, 0.5*(zmin + zmax))) {
            ++folded;
            if (at != nullptr && at->size() < 10) {
                at->push_back({i, j});
            }
        }
    }
    return folded;
}

inline Result build(const Grdecl& deck, const Spec& spec)
{
    Result r;
    r.grid = extractBox(deck, spec.box);
    if (spec.straighten) {
        r.moved = straighten(r.grid);
    }
    if (spec.bendPillars) {
        r.grid.bend = boxBends(r.grid);
        r.limited = limitBendSteps(r.grid);
        r.evened = evenBends(r.grid);
    }
    // Graded padding: as many cells as a first cell of `first` growing by at most
    // `growth` needs; vertically over the median distance from the shared layers' start.
    std::array<Padding,2> lateral{spec.lateral, spec.lateral};
    for (int a = 0; a < 2; ++a) {
        const double lo = spec.lateralFirst[2*a], hi = spec.lateralFirst[2*a + 1];
        if (lo > 0.0 && hi > 0.0) {
            lateral[a].first = {lo, hi};
            lateral[a].cells = std::max(gradedCells(lo, spec.lateral.growth, spec.lateral.size),
                                        gradedCells(hi, spec.lateral.growth, spec.lateral.size));
        }
    }
    Padding top = spec.top, bottom = spec.bottom;
    if (top.first[0] > 0.0 || bottom.first[0] > 0.0) {
        const auto [topP, botP] = paddingSurfaces(r.grid);
        const auto median = [](std::vector<double> v) {
            std::nth_element(v.begin(), v.begin() + v.size()/2, v.end());
            return v[v.size()/2];
        };
        const int heal = r.grid.bend.empty() ? 0 : 1;
        for (auto* pad : {&top, &bottom}) {
            if (!(pad->first[0] > 0.0)) {
                continue;
            }
            const bool up = pad == &top;
            std::vector<double> t;
            for (const double z : up ? topP : botP) {
                t.push_back(std::isnan(pad->depth) ? pad->size : (up ? z - pad->depth : pad->depth - z));
            }
            pad->reference = median(t);
            const int n = gradedCells(pad->first[0], pad->growth, pad->reference);
            pad->cells = n + (n > 0 ? heal : 0);
        }
    }
    if (lateral[0].cells > 0 || lateral[1].cells > 0) {
        // Depth range of the finished grid, which the vertical pillars must clear.
        const auto [bmin, bmax] = std::minmax_element(r.grid.zcorn.begin(), r.grid.zcorn.end());
        const auto reach = [](const Padding& p, double z, double sign) {
            return p.cells == 0 ? z : (std::isnan(p.depth) ? z + sign*p.size : p.depth);
        };
        const double zlo = reach(top, *bmin, -1.0), zhi = reach(bottom, *bmax, 1.0);
        r.grid = padLateral(r.grid, 0, lateral[0], zlo, zhi);
        r.grid = padLateral(r.grid, 1, lateral[1], zlo, zhi);
    }
    if (top.cells > 0 || bottom.cells > 0) {
        r.grid = padVertical(r.grid, top, bottom);
    }
    r.origin = {lateral[0].cells, lateral[1].cells, top.cells};
    r.paddingCells = {lateral[0].cells, lateral[1].cells, top.cells, bottom.cells};
    r.folded = foldedColumns(r.grid, &r.foldedAt);
    return r;
}

/// The JSON spec. "box" is I1 I2 J1 J2 K1 K2, one-based and inclusive as in a
/// deck; without it the box is the whole deck grid.
inline Spec readSpec(const std::string& file, const std::array<int,3>& deckDims)
{
    const PropertyTree tree(file);
    Spec spec;
    spec.box = {0, deckDims[0], 0, deckDims[1], 0, deckDims[2]};
    spec.boxFromFlow = tree.get<bool>("box_from_flow", false);
    if (const auto margin = tree.get_child_items_as_vector<int>("margin")) {
        if (margin->size() != 3) {
            OPM_THROW(std::runtime_error, "Mechanics sector: \"margin\" needs three numbers");
        }
        spec.margin = {(*margin)[0], (*margin)[1], (*margin)[2]};
    }
    const auto inactive = tree.get<std::string>("inactive_columns", "detached");
    if (inactive == "keep") {
        spec.inactiveColumns = InactiveColumns::Keep;
    } else if (inactive == "detached") {
        spec.inactiveColumns = InactiveColumns::Detached;
    } else if (inactive == "all") {
        spec.inactiveColumns = InactiveColumns::All;
    } else {
        OPM_THROW(std::runtime_error, "Mechanics sector: \"inactive_columns\" is keep, detached or all");
    }
    spec.straighten = tree.get<bool>("straighten", false);
    spec.bendPillars = tree.get<bool>("bend_pillars", false);
    spec.dump = tree.get<std::string>("dump", "");
    spec.wedgeMerge = tree.get<double>("wedge_merge", 0.0);
    spec.wellZone = tree.get<double>("parallel.well_zone", 1000.0);
    spec.columnMerge = tree.get<double>("column_merge.thickness", 0.0);
    if (const auto keep = tree.get_child_items_as_vector<int>("column_merge.keep")) {
        if (keep->size() != 6) {
            OPM_THROW(std::runtime_error, "Mechanics sector: \"column_merge.keep\" needs six numbers");
        }
        for (int a = 0; a < 3; ++a) {
            const int lo = (*keep)[2*a] - 1, hi = (*keep)[2*a + 1];
            if (lo < 0 || hi > deckDims[a] || lo >= hi) {
                OPM_THROW(std::runtime_error, "Mechanics sector: \"column_merge.keep\" is outside the grid");
            }
            spec.columnKeep[2*a] = lo;
            spec.columnKeep[2*a + 1] = hi;
        }
    }
    if (const auto box = tree.get_child_items_as_vector<int>("box")) {
        if (box->size() != 6) {
            OPM_THROW(std::runtime_error, "Mechanics sector: \"box\" needs six numbers");
        }
        for (int a = 0; a < 3; ++a) {
            const int lo = (*box)[2*a] - 1, hi = (*box)[2*a + 1];
            if (lo < 0 || hi > deckDims[a] || lo >= hi) {
                OPM_THROW(std::runtime_error, "Mechanics sector: \"box\" is outside the grid");
            }
            spec.box[2*a] = lo;
            spec.box[2*a + 1] = hi;
        }
    }
    const auto padding = [&tree](const std::string& name, bool vertical) {
        Padding p;
        if (!tree.get_child_optional(name)) {
            return p;
        }
        p.cells = tree.get<int>(name + ".cells", 0);
        p.size = tree.get<double>(name + (vertical ? ".thickness" : ".width"), 0.0);
        p.growth = tree.get<double>(name + ".growth", 1.0);
        if (vertical && tree.get_child_optional(name + ".depth")) {
            p.depth = tree.get<double>(name + ".depth");
        }
        if (!vertical) {
            p.verticalPillars = tree.get<bool>(name + ".vertical_pillars", false);
            p.sideDirection = tree.get<bool>(name + ".side_direction", false);
        }
        // "first": the cell next to the box [m]; laterally one number or I-, I+, J-, J+.
        // It sets the number of cells, so "cells" is not needed.
        std::array<double,4> first;
        first.fill(std::numeric_limits<double>::quiet_NaN());
        if (const auto list = tree.get_child_items_as_vector<double>(name + ".first"); list && !list->empty()) {
            if (vertical || list->size() != 4) {
                OPM_THROW(std::runtime_error, "Mechanics sector: \"" + name + ".first\" is one number"
                          + (vertical ? "" : " or four (I-, I+, J-, J+)"));
            }
            std::copy(list->begin(), list->end(), first.begin());
        } else if (tree.get_child_optional(name + ".first")) {
            first.fill(tree.get<double>(name + ".first"));
        }
        if (!std::isnan(first[0])) {
            if (!std::all_of(first.begin(), first.end(), [](double f) { return f > 0.0; })
                || !(p.growth >= 1.0) || (!(p.size > 0.0) && std::isnan(p.depth))) {
                OPM_THROW(std::runtime_error, "Mechanics sector: bad \"" + name + ".first\" padding: "
                          "positive sizes, growth >= 1 and a " + (vertical ? "thickness or depth" : "width"));
            }
            p.cells = 1;    // resolved by build()
            p.first = {first[0], vertical ? first[0] : first[1]};
        }
        if (p.cells < 0 || !(p.growth > 0.0)
            || (p.cells > 0 && !(p.size > 0.0) && std::isnan(p.depth))) {
            OPM_THROW(std::runtime_error, "Mechanics sector: bad \"" + name + "\" padding");
        }
        return p;
    };
    spec.lateral = padding("lateral", false);
    if (spec.lateral.first[0] > 0.0) {
        std::array<double,4> f;
        f.fill(spec.lateral.first[0]);
        if (const auto list = tree.get_child_items_as_vector<double>("lateral.first"); list && list->size() == 4) {
            std::copy(list->begin(), list->end(), f.begin());
        }
        spec.lateralFirst = f;
    }
    spec.top = padding("top", true);
    spec.bottom = padding("bottom", true);
    return spec;
}

} // namespace Opm::MechSector

#endif // OPM_MECH_SECTOR_HPP
