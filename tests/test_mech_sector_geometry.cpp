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

} // namespace

int main()
{
    try {
        detachedColumnsTakeTheirNeighboursGeometry();
        inactiveColumnsInPlaceStay();
        inactiveColumnInPlaceBesideDetachedStays();
        specReadsInactiveColumns();
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
    std::cout << "passed\n";
    return 0;
}
