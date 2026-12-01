// Coordinates and normal captured from mortar condition pair 1520 / 565.
#pragma once

#include <array>

#include "geometries/quadrilateral_3d_4.h"
#include "utilities/geometrical_projection_utilities.h"
#include "utilities/mortar_utilities.h"

namespace MortarMembershipProbe
{
using namespace Kratos;
using Vec = array_1d<double, 3>;
using Quad = Quadrilateral3D4<Point>;

inline const std::array<Vec, 4> Slave{{
    Vec{42.3782779395, 45.3793037804, 7.1689599137},
    Vec{43.196976717, 44.6601897937, 6.7336345541},
    Vec{43.9240029239, 43.8614255276, 7.2948638587},
    Vec{43.0225798454, 44.7662224809, 8.5335210878},
}};
inline const std::array<Vec, 4> Master{{
    Vec{42.9516518166, 44.0528079779, 6.2606318268},
    Vec{44.0403821971, 42.6719736706, 8.0709146812},
    Vec{42.4702349132, 44.4196266417, 9.1832233266},
    Vec{41.881538211, 44.9923806461, 7.1478584236},
}};
inline const Vec SlaveNormalVec{-0.6993537415712305, -0.7143142066097422, -0.025681868814685888};
inline const Vec MasterNormalVec{-0.7251300354250524, -0.6878151785610426, -0.0331166403112302};

inline Quad::PointsArrayType Points(const std::array<Vec, 4>& rCoordinates)
{
    Quad::PointsArrayType points;
    for (const auto& r_point : rCoordinates) {
        points.push_back(Kratos::make_shared<Point>(r_point));
    }
    return points;
}

inline std::pair<Quad, Point> CapturedProjection()
{
    const auto& r_origin = Slave[0];
    auto relative = Slave;
    for (auto& r_point : relative) {
        r_point -= r_origin;
    }
    const Quad local(Points(relative));
    const Point center = local.Center();
    Vec xi = relative[2] - relative[0];
    xi /= norm_2(xi);
    Vec eta;
    MathUtils<double>::CrossProduct(eta, SlaveNormalVec, xi);
    const auto project = [&](const Vec& rPoint) {
        double distance;
        auto point = GeometricalProjectionUtilities::FastProject(
            center, Point(rPoint), SlaveNormalVec, distance);
        MortarUtilities::RotatePoint(point, center, xi, eta, false);
        return point;
    };
    for (auto& r_point : relative) {
        r_point = project(r_point).Coordinates();
    }
    return {Quad(Points(relative)), project(Master[0] - r_origin)};
}
}
