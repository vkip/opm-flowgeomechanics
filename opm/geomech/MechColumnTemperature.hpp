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

#ifndef OPM_MECH_COLUMN_TEMPERATURE_HPP
#define OPM_MECH_COLUMN_TEMPERATURE_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <tuple>
#include <vector>

namespace Opm
{

/// Temperature changes for the mechanics cells beyond the flow grid, from the
/// flow run's heat-loss columns.
///
/// A heat-loss column stands for the rock behind a boundary face of the flow
/// grid, along the face's outward normal; a mechanics grid that reaches beyond
/// the flow grid, a sector's margin and padding, has cells in that rock. Each
/// such cell lies behind the column whose face its centre projects onto, and
/// takes the column's mean temperature change over the cell's extent along
/// the face's normal, as a flow cell's is the mean over its volume. A cell
/// behind no face, beyond an edge or a corner of the flow grid, takes none,
/// nor does the part of a cell further from the face than the column reaches.
class MechColumnTemperature
{
public:
    struct Column
    {
        std::array<double, 3> centre{};   //!< Of the face [m].
        std::array<double, 3> normal{};   //!< Unit, out of the flow grid.
        double area = 0.0;                //!< Of the face [m2].
        double expansion = 0.0;           //!< Linear thermal expansion of the boundary cell's rock [1/K].
        std::vector<double> distance;     //!< From the face, increasing [m].
        std::vector<double> deltaT;       //!< Temperature change at those distances [K].
    };

    /// Find the column each wanted cell lies behind. A cell's centre projects
    /// onto a face if it is in front of it and its distance from the face's
    /// centre across the normal is at most the face's width, the square root
    /// of its area; of several, the nearest across, then along, the normal.
    /// \p cellCorners holds each cell's corners, \p cornersPerCell of them.
    void map(const std::vector<std::array<double, 3>>& cellCentres,
             const std::vector<std::array<double, 3>>& cellCorners,
             const std::size_t cornersPerCell,
             const std::vector<char>& wanted,
             const std::vector<Column>& columns)
    {
        column_.assign(cellCentres.size(), -1);
        distance_.assign(cellCentres.size(), 0.0);
        extent_.assign(cellCentres.size(), {0.0, 0.0});

        // Faces bucketed by the axis their normal is closest to, on a grid in
        // the other two coordinates as coarse as the widest face, so that a
        // cell need only look in its own bucket and the eight around it; and
        // further, where the faces tilt, by as far as a cell's projection onto
        // them drifts across over its distance from them.
        std::array<double, 3> bucket{};
        std::array<double, 3> tilt{};
        std::array<double, 3> lowest{};
        std::array<double, 3> highest{};
        lowest.fill(std::numeric_limits<double>::max());
        highest.fill(std::numeric_limits<double>::lowest());
        for (const auto& c : columns) {
            const int axis = dominantAxis_(c.normal);
            bucket[axis] = std::max(bucket[axis], std::sqrt(c.area));
            tilt[axis] = std::max(tilt[axis], std::sqrt(std::max(0.0, 1.0 - c.normal[axis]*c.normal[axis])));
            lowest[axis] = std::min(lowest[axis], c.centre[axis]);
            highest[axis] = std::max(highest[axis], c.centre[axis]);
        }
        std::array<std::map<std::pair<long, long>, std::vector<int>>, 3> buckets;
        for (std::size_t k = 0; k < columns.size(); ++k) {
            const int axis = dominantAxis_(columns[k].normal);
            buckets[axis][key_(columns[k].centre, axis, bucket[axis])].push_back(static_cast<int>(k));
        }

        for (std::size_t m = 0; m < cellCentres.size(); ++m) {
            if (!wanted[m]) {
                continue;
            }
            const auto& y = cellCentres[m];
            auto best = std::make_tuple(std::numeric_limits<double>::max(),
                                        std::numeric_limits<double>::max(), -1);
            for (int axis = 0; axis < 3; ++axis) {
                if (!(bucket[axis] > 0.0)) {
                    continue;
                }
                const auto [a, b] = key_(y, axis, bucket[axis]);
                const double far = std::max(std::abs(y[axis] - lowest[axis]), std::abs(y[axis] - highest[axis]));
                const long reach = 1 + static_cast<long>(std::ceil(far*tilt[axis]/bucket[axis]));
                for (long da = -reach; da <= reach; ++da) {
                    for (long db = -reach; db <= reach; ++db) {
                        const auto it = buckets[axis].find({a + da, b + db});
                        if (it == buckets[axis].end()) {
                            continue;
                        }
                        for (const int k : it->second) {
                            const auto& c = columns[k];
                            std::array<double, 3> v{y[0] - c.centre[0], y[1] - c.centre[1], y[2] - c.centre[2]};
                            const double along = v[0]*c.normal[0] + v[1]*c.normal[1] + v[2]*c.normal[2];
                            if (!(along > 0.0)) {
                                continue;
                            }
                            double across = 0.0;
                            for (int i = 0; i < 3; ++i) {
                                const double w = v[i] - along*c.normal[i];
                                across += w*w;
                            }
                            across = std::sqrt(across);
                            if (across > std::sqrt(c.area)) {
                                continue;
                            }
                            best = std::min(best, std::make_tuple(across, along, k));
                        }
                    }
                }
            }
            const int k = std::get<2>(best);
            column_[m] = k;
            distance_[m] = std::get<1>(best);
            if (k < 0) {
                continue;
            }
            // The cell's extent along the normal, from its corners.
            const auto& c = columns[k];
            auto& [near, far] = extent_[m];
            near = std::numeric_limits<double>::max();
            far = std::numeric_limits<double>::lowest();
            for (std::size_t i = 0; i < cornersPerCell; ++i) {
                const auto& x = cellCorners[m*cornersPerCell + i];
                const double d = (x[0] - c.centre[0])*c.normal[0] + (x[1] - c.centre[1])*c.normal[1]
                    + (x[2] - c.centre[2])*c.normal[2];
                near = std::min(near, d);
                far = std::max(far, d);
            }
            near = std::max(near, 0.0);
        }
    }

    /// The column cell \p m lies behind, or -1.
    int column(std::size_t m) const { return column_[m]; }

    /// How far behind the column's face cell \p m lies [m].
    double distance(std::size_t m) const { return distance_[m]; }

    /// The cell's extent along the normal of the face it lies behind [m].
    std::pair<double, double> extent(std::size_t m) const { return extent_[m]; }

    /// The temperature change of cell \p m [K]: the mean of its column's over
    /// its extent.
    double deltaT(std::size_t m, const std::vector<Column>& columns) const
    {
        const int k = column_[m];
        if (k < 0) {
            return 0.0;
        }
        const auto [near, far] = extent_[m];
        if (!(far > near)) {
            return interpolate(columns[k], distance_[m]);
        }
        return integrate(columns[k], near, far) / (far - near);
    }

    /// The integral of the column's temperature change from \p a to \p b,
    /// a <= b [K m].
    static double integrate(const Column& c, double a, double b)
    {
        if (c.distance.empty()) {
            return 0.0;
        }
        b = std::min(b, c.distance.back());
        double sum = 0.0;
        // Constant between the face and the first point.
        if (a < c.distance.front()) {
            const double end = std::min(b, c.distance.front());
            sum += c.deltaT.front() * std::max(0.0, end - a);
            a = c.distance.front();
        }
        for (std::size_t j = 1; j < c.distance.size() && a < b; ++j) {
            const double lo = std::max(a, c.distance[j - 1]);
            const double hi = std::min(b, c.distance[j]);
            if (hi > lo) {
                sum += 0.5 * (interpolate(c, lo) + interpolate(c, hi)) * (hi - lo);
            }
        }
        return sum;
    }

    static double interpolate(const Column& c, const double d)
    {
        if (c.distance.empty() || d > c.distance.back()) {
            return 0.0;
        }
        const auto upper = std::lower_bound(c.distance.begin(), c.distance.end(), d);
        if (upper == c.distance.begin()) {
            return c.deltaT.front();
        }
        const auto j = static_cast<std::size_t>(upper - c.distance.begin());
        const double w = (d - c.distance[j - 1]) / (c.distance[j] - c.distance[j - 1]);
        return (1.0 - w)*c.deltaT[j - 1] + w*c.deltaT[j];
    }

private:
    static int dominantAxis_(const std::array<double, 3>& n)
    {
        const std::array<double, 3> a{std::abs(n[0]), std::abs(n[1]), std::abs(n[2])};
        return static_cast<int>(std::max_element(a.begin(), a.end()) - a.begin());
    }

    static std::pair<long, long> key_(const std::array<double, 3>& x, const int axis, const double size)
    {
        const int a = (axis + 1) % 3;
        const int b = (axis + 2) % 3;
        return {static_cast<long>(std::floor(x[a] / size)), static_cast<long>(std::floor(x[b] / size))};
    }

    std::vector<int> column_;
    std::vector<double> distance_;
    std::vector<std::pair<double, double>> extent_;
};

} // namespace Opm

#endif // OPM_MECH_COLUMN_TEMPERATURE_HPP
