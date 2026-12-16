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

#include <config.h>
#include <opm/geomech/MechSector.hpp>

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

using namespace Opm::MechSector;

namespace {
void require(bool condition, const std::string& message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

// 4x4x2 columns on 100 m pillars, layers 1000-1050-1100 m. The middle 2x2 columns
// are inactive in both layers and sit at `zDead`; their shared pillar is moved away.
Grdecl deck(double zDead)
{
    Grdecl g;
    g.dims = {4, 4, 2};
    for (int j = 0; j <= 4; ++j)
    for (int i = 0; i <= 4; ++i) {
        const double x = 100.0*i, y = 100.0*j;
        g.coord.insert(g.coord.end(), {x, y, 0.0, x, y, 3000.0});
    }
    g.coord[6*(2 + 5*2)] = 9999.0;
    g.coord[6*(2 + 5*2) + 3] = 9999.0;
    g.zcorn.resize(8*4*4*2);
    for (int k = 0; k < 2; ++k)
    for (int j = 0; j < 4; ++j)
    for (int i = 0; i < 4; ++i)
    for (int c = 0; c < 8; ++c) {
        const bool dead = i >= 1 && i <= 2 && j >= 1 && j <= 2;
        const double z = (dead ? zDead : 1000.0) + 50.0*(k + (c >> 2));
        g.zcorn[zIndex(g.dims, i, j, k, c & 1, (c >> 1) & 1, c >> 2)] = z;
    }
    return g;
}

std::vector<int> actnum()
{
    std::vector<int> a(4*4*2, 1);
    for (int k = 0; k < 2; ++k)
    for (int j = 1; j <= 2; ++j)
    for (int i = 1; i <= 2; ++i) {
        a[i + 4*(j + 4*k)] = 0;
    }
    return a;
}

void detachedColumnsTakeTheirNeighboursGeometry()
{
    const auto before = deck(100.0);
    auto g = before;
    const int n = repairInactiveColumns(g, actnum(), {0, 4, 0, 4, 0, 2}, InactiveColumns::Detached);
    require(n == 4, "the 4 detached columns are repaired, got " + std::to_string(n));
    for (int k = 0; k < 2; ++k)
    for (int j = 0; j < 4; ++j)
    for (int i = 0; i < 4; ++i)
    for (int c = 0; c < 8; ++c) {
        const auto z = zIndex(g.dims, i, j, k, c & 1, (c >> 1) & 1, c >> 2);
        require(std::abs(g.zcorn[z] - (1000.0 + 50.0*(k + (c >> 2)))) < 1e-9,
                "every corner on its layer's depth");
    }
    for (std::size_t p = 0; p < g.coord.size(); ++p) {
        const double expected = (p == 6*(2 + 5*2) || p == 6*(2 + 5*2) + 3) ? 200.0 : before.coord[p];
        require(std::abs(g.coord[p] - expected) < 1e-9, "only the inactive columns' own pillar moves");
    }
    std::cout << "detached: depths and pillar from the columns around\n";
}

void inactiveColumnsInPlaceStay()
{
    auto g = deck(1000.0);
    require(repairInactiveColumns(g, actnum(), {0, 4, 0, 4, 0, 2}, InactiveColumns::Detached) == 0,
            "inactive columns at their neighbours' depths stay");
    require(repairInactiveColumns(g, actnum(), {0, 4, 0, 4, 0, 2}, InactiveColumns::All) == 4,
            "\"all\" repairs them anyway");
    auto h = deck(100.0);
    require(repairInactiveColumns(h, actnum(), {0, 4, 0, 4, 0, 2}, InactiveColumns::Keep) == 0,
            "\"keep\" changes nothing");
    std::cout << "in place: kept unless \"all\"\n";
}

// As outside FLUXNUM in a USEFLUX sector: an inactive column in place beside
// detached ones keeps its geometry and lends it to them.
void inactiveColumnInPlaceBesideDetachedStays()
{
    auto g = deck(100.0);
    for (int k = 0; k < 2; ++k)
    for (int c = 0; c < 8; ++c) {
        g.zcorn[zIndex(g.dims, 2, 2, k, c & 1, (c >> 1) & 1, c >> 2)] = 1000.0 + 50.0*(k + (c >> 2));
    }
    const auto before = g;
    require(repairInactiveColumns(g, actnum(), {0, 4, 0, 4, 0, 2}, InactiveColumns::Detached) == 3,
            "only the 3 detached columns are repaired");
    for (int k = 0; k < 2; ++k)
    for (int c = 0; c < 8; ++c) {
        const auto z = zIndex(g.dims, 2, 2, k, c & 1, (c >> 1) & 1, c >> 2);
        require(g.zcorn[z] == before.zcorn[z], "the column in place keeps its depths");
    }
    require(g.coord == before.coord, "pillars of the column in place stay");
    std::cout << "in place beside detached: kept\n";
}

void specReadsInactiveColumns()
{
    const auto file = std::filesystem::temp_directory_path()
        / ("test_mech_sector_geometry_" + std::to_string(::getpid()) + ".json");
    const auto read = [&file](const std::string& json) {
        std::ofstream(file) << json;
        return readSpec(file.string(), {1, 1, 1}).inactiveColumns;
    };
    const auto byDefault = read("{}");
    const auto keep = read(R"({"inactive_columns": "keep"})");
    bool refused = false;
    try {
        read(R"({"inactive_columns": "some"})");
    } catch (const std::exception&) {
        refused = true;
    }
    std::filesystem::remove(file);
    require(byDefault == InactiveColumns::Detached && keep == InactiveColumns::Keep && refused,
            "inactive_columns is read, default detached, unknown values refused");
    std::cout << "spec: inactive_columns read, default detached\n";
}

// Two 12 m wide columns on pillars slanting 1.1 m per m of depth. The east pillar
// sits 30 m deeper, so bent at the box tops the middle pillar, still slanting
// above it, overtakes the east one: the second column folds.
void bendStepsAreLimited()
{
    Grdecl g;
    g.dims = {2, 1, 1};
    for (int j = 0; j <= 1; ++j)
    for (int i = 0; i <= 2; ++i) {
        const double x = 12.0*i, y = 100.0*j;
        g.coord.insert(g.coord.end(), {x + 1.1*2000.0, y, 0.0, x - 1.1*1000.0, y, 3000.0});
    }
    g.zcorn.resize(8*2);
    for (int i = 0; i < 2; ++i)
    for (int c = 0; c < 8; ++c) {
        const int ci = c & 1, ck = c >> 2;
        const double top = (i + ci == 2) ? 2230.0 : 2200.0;
        g.zcorn[zIndex(g.dims, i, 0, 0, ci, (c >> 1) & 1, ck)] = ck ? 2300.0 : top;
    }
    g.bend = boxBends(g);
    require(foldedColumns(g) == 1, "pillars bent at the box tops fold the second column");
    const int moved = limitBendSteps(g);
    require(moved == 2 && foldedColumns(g) == 0, "limited bend steps leave no fold");
    for (int j = 0; j <= 1; ++j) {
        require(std::abs(g.bend[2*(2 + 3*j)] - (2200.0 + 0.5*12.0/std::hypot(1.1, 0.0))) < 1e-6,
                "the east pillars bend half a column width over the slant below their neighbours");
    }
    std::cout << "bend steps limited: no fold\n";
}

// With bent pillars the first padding layer spans from the box top to where each
// pillar bends, so no padding cell straddles a bend.
void firstPaddingLayerEndsAtTheBend()
{
    Grdecl deck;
    deck.dims = {2, 1, 1};
    for (int j = 0; j <= 1; ++j)
    for (int i = 0; i <= 2; ++i) {
        const double x = 12.0*i, y = 100.0*j;
        deck.coord.insert(deck.coord.end(), {x + 1.1*2000.0, y, 0.0, x - 1.1*1000.0, y, 3000.0});
    }
    deck.zcorn.resize(8*2);
    for (int i = 0; i < 2; ++i)
    for (int c = 0; c < 8; ++c) {
        const int ci = c & 1, ck = c >> 2;
        // Column 1 sits 30 m deeper at its east pillars: a step of 30 m at the middle pillar.
        const double top = (i == 1 && ci == 1) ? 2230.0 : 2200.0;
        deck.zcorn[zIndex(deck.dims, i, 0, 0, ci, (c >> 1) & 1, ck)] = ck ? 2300.0 : top;
    }
    Spec spec;
    spec.box = {0, 2, 0, 1, 0, 1};
    spec.bendPillars = true;
    spec.top.cells = 2;
    spec.top.depth = 370.0;
    spec.top.growth = 1.5;
    const auto r = build(deck, spec);
    const auto& g = r.grid;
    for (int i = 0; i < 2; ++i)
    for (int c = 0; c < 4; ++c) {
        const int ci = c & 1, cj = c >> 1;
        const int p = (i + ci) + 3*cj;
        require(g.zcorn[zIndex(g.dims, i, 0, 1, ci, cj, 0)] == g.bend[2*p],
                "the first padding layer ends at the pillar's bend");
        require(g.zcorn[zIndex(g.dims, i, 0, 1, ci, cj, 1)] == g.zcorn[zIndex(g.dims, i, 0, 2, ci, cj, 0)],
                "and starts at the box top");
        require(g.zcorn[zIndex(g.dims, i, 0, 0, ci, cj, 0)] == 370.0, "the second reaches the depth");
    }
    require(r.folded == 0, "no column folds");
    std::cout << "first padding layer ends at the bend\n";
}
// "first": the padding cell next to the box has that size on each side, the
// cells grow by at most "growth", and the padding still ends at its width or depth.
void gradedPaddingStartsAtFirst()
{
    Grdecl deck;
    deck.dims = {2, 2, 1};
    for (int j = 0; j <= 2; ++j)
    for (int i = 0; i <= 2; ++i) {
        const double x = 100.0*i, y = 100.0*j;
        deck.coord.insert(deck.coord.end(), {x, y, 0.0, x, y, 3000.0});
    }
    deck.zcorn.resize(8*4);
    for (std::size_t c = 0; c < deck.zcorn.size(); ++c) {
        deck.zcorn[c] = c < 16 ? 1000.0 : 1100.0;
    }
    Spec spec;
    spec.box = {0, 2, 0, 2, 0, 1};
    spec.lateral.size = 1000.0;
    spec.lateral.growth = 1.5;
    spec.lateral.cells = 1;
    spec.lateralFirst = {10.0, 20.0, 100.0, 100.0};
    spec.top.first = {5.0, 5.0};
    spec.top.depth = 370.0;
    spec.top.growth = 1.5;
    spec.top.cells = 1;
    spec.bottom.first = {5.0, 5.0};
    spec.bottom.size = 400.0;
    spec.bottom.growth = 1.5;
    spec.bottom.cells = 1;
    const auto r = build(deck, spec);
    const auto& g = r.grid;
    const auto [ni, nj, nt, nb] = r.paddingCells;
    require(ni == gradedCells(10.0, 1.5, 1000.0) && nj == gradedCells(100.0, 1.5, 1000.0)
            && nt == gradedCells(5.0, 1.5, 630.0) && nb == gradedCells(5.0, 1.5, 400.0),
            "the fewest cells that start at first and grow by at most growth");
    require(g.dims[0] == 2 + 2*ni && g.dims[1] == 2 + 2*nj && g.dims[2] == 1 + nt + nb,
            "the padded dimensions");
    const int px = g.dims[0] + 1;
    const auto x = [&](int pi) { return g.coord[6*pi]; };
    const auto y = [&](int pj) { return g.coord[6*(px*pj) + 1]; };
    const auto sizes = [](const std::vector<double>& b) {    // b from the box outwards
        std::vector<double> w;
        for (std::size_t m = 1; m < b.size(); ++m) {
            w.push_back(std::abs(b[m] - b[m - 1]));
        }
        return w;
    };
    const auto check = [](const std::vector<double>& w, double first, double total, const std::string& what) {
        require(std::abs(w.front() - first) < 1e-6*total, what + ": the first cell has size first");
        double sum = 0.0;
        for (std::size_t m = 0; m < w.size(); ++m) {
            sum += w[m];
            require(m == 0 || w[m] <= 1.5*w[m - 1]*(1.0 + 1e-9), what + ": growth at most 1.5");
        }
        require(std::abs(sum - total) < 1e-6*total, what + ": fills the padding");
    };
    std::vector<double> lo, hi, south;
    for (int m = 0; m <= ni; ++m) {
        lo.push_back(x(ni - m));
        hi.push_back(x(ni + 2 + m));
    }
    for (int m = 0; m <= nj; ++m) {
        south.push_back(y(nj - m));
    }
    check(sizes(lo), 10.0, 1000.0, "I-");
    check(sizes(hi), 20.0, 1000.0, "I+");
    check(sizes(south), 100.0, 1000.0, "J-");
    std::vector<double> up, down;
    for (int k = nt; k >= 0; --k) {
        up.push_back(g.zcorn[zIndex(g.dims, ni, nj, std::max(k - 1, 0), 0, 0, k > 0 ? 1 : 0)]);
    }
    for (int k = nt + 1; k <= nt + 1 + nb; ++k) {
        down.push_back(g.zcorn[zIndex(g.dims, ni, nj, k - 1, 0, 0, 1)]);
    }
    check(sizes(up), 5.0, 630.0, "top");
    check(sizes(down), 5.0, 400.0, "bottom");

    const auto file = std::filesystem::temp_directory_path()
        / ("test_mech_sector_graded_" + std::to_string(::getpid()) + ".json");
    const auto read = [&file](const std::string& json) {
        std::ofstream(file) << json;
        return readSpec(file.string(), {1, 1, 1});
    };
    const auto one = read(R"({"lateral": {"width": 1000, "first": 50, "growth": 1.4},
                              "top": {"depth": 370, "first": 3, "growth": 1.4}})");
    const auto four = read(R"({"lateral": {"width": 1000, "first": [10, 20, 30, 40], "growth": 1.4}})");
    bool refused = false;
    try {
        read(R"({"top": {"depth": 370, "first": [3, 4]}})");
    } catch (const std::exception&) {
        refused = true;
    }
    std::filesystem::remove(file);
    require(one.lateralFirst == std::array<double,4>{50.0, 50.0, 50.0, 50.0} && one.top.first[0] == 3.0
            && four.lateralFirst == std::array<double,4>{10.0, 20.0, 30.0, 40.0} && refused,
            "first is read: one number, or four laterally");
    std::cout << "graded padding starts at first\n";
}
} // namespace

int main()
{
    try {
        detachedColumnsTakeTheirNeighboursGeometry();
        inactiveColumnsInPlaceStay();
        inactiveColumnInPlaceBesideDetachedStays();
        specReadsInactiveColumns();
        bendStepsAreLimited();
        firstPaddingLayerEndsAtTheBend();
        gradedPaddingStartsAtFirst();
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
    std::cout << "passed\n";
    return 0;
}
