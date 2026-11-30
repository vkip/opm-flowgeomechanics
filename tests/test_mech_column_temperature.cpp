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
#include <opm/geomech/MechColumnTemperature.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

using Opm::MechColumnTemperature;

namespace {
void require(bool condition, const std::string& message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

bool close(double a, double b, double tol = 1e-12)
{
    return std::abs(a - b) <= tol * std::max(1.0, std::abs(b));
}

// A column behind a 10 m x 10 m face at (x, y, 0), its normal pointing up
// (-z, depth growing downwards), its temperature change falling linearly
// from -10 K at the face to nothing 20 m on.
MechColumnTemperature::Column column(double x, double y, double tilt = 0.0)
{
    MechColumnTemperature::Column c;
    c.centre = {x, y, 0.0};
    c.normal = {std::sin(tilt), 0.0, -std::cos(tilt)};
    c.area = 100.0;
    c.expansion = 1.0e-5;
    c.distance = {0.0, 20.0};
    c.deltaT = {-10.0, 0.0};
    return c;
}

// Axis-aligned box cells: centre and 8 corners.
void addBox(std::vector<std::array<double, 3>>& centres, std::vector<std::array<double, 3>>& corners,
            const std::array<double, 3>& lo, const std::array<double, 3>& hi)
{
    centres.push_back({0.5*(lo[0] + hi[0]), 0.5*(lo[1] + hi[1]), 0.5*(lo[2] + hi[2])});
    for (int c = 0; c < 8; ++c) {
        corners.push_back({(c & 1) ? hi[0] : lo[0], (c & 2) ? hi[1] : lo[1], (c & 4) ? hi[2] : lo[2]});
    }
}
} // namespace

int main()
{
    try {
        const std::vector<MechColumnTemperature::Column> columns{column(5.0, 5.0), column(15.0, 5.0)};
        std::vector<std::array<double, 3>> centres, corners;
        // Above the first face, 0-10 m up; above the second, 10-30 m up; below
        // both, which is inside the flow grid's side; and beside them both.
        addBox(centres, corners, {0, 0, -10}, {10, 10, 0});
        addBox(centres, corners, {10, 0, -30}, {20, 10, -10});
        addBox(centres, corners, {0, 0, 0}, {10, 10, 10});
        addBox(centres, corners, {40, 0, -10}, {50, 10, 0});
        const std::vector<char> wanted{1, 1, 1, 1};

        MechColumnTemperature map;
        map.map(centres, corners, 8, wanted, columns);
        require(map.column(0) == 0 && map.column(1) == 1, "cells above the faces find their columns");
        require(map.column(2) == -1, "a cell behind the face's back has no column");
        require(map.column(3) == -1, "a cell beside every face has no column");

        // Means over the extents: -10 + 5*0.5 over 0-10 m, and over 10-30 m
        // the 10-20 m part only, -2.5 over 10 of 20 m.
        require(close(map.deltaT(0, columns), -7.5), "mean over 0-10 m: " + std::to_string(map.deltaT(0, columns)));
        require(close(map.deltaT(1, columns), -1.25), "mean over 10-30 m: " + std::to_string(map.deltaT(1, columns)));
        require(map.deltaT(3, columns) == 0.0, "no change without a column");

        // A face tilted by 30 degrees still finds a cell far along its normal.
        const std::vector<MechColumnTemperature::Column> tilted{column(5.0, 5.0, 0.5236)};
        std::vector<std::array<double, 3>> farCentre, farCorners;
        const double d = 200.0;
        const std::array<double, 3> at{5.0 + d*std::sin(0.5236), 5.0, -d*std::cos(0.5236)};
        addBox(farCentre, farCorners, {at[0] - 1, at[1] - 1, at[2] - 1}, {at[0] + 1, at[1] + 1, at[2] + 1});
        MechColumnTemperature tiltedMap;
        tiltedMap.map(farCentre, farCorners, 8, {1}, tilted);
        require(tiltedMap.column(0) == 0 && close(tiltedMap.distance(0), d, 1e-9),
                "a tilted face finds a cell 200 m along its normal");

        std::cout << "MechColumnTemperature: all checks passed\n";
        return 0;
    }
    catch (const std::exception& e) {
        std::cerr << "MechColumnTemperature: " << e.what() << '\n';
        return 1;
    }
}
