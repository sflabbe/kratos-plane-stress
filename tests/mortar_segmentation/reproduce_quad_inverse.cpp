// Standalone Core diagnostic. Link to the pinned libKratosCore.
#include <cmath>
#include <iomanip>
#include <iostream>

#include "projected_quad_fixture.h"

int main()
{
    using namespace MortarMembershipProbe;
    const auto [quad, point] = CapturedProjection();
    const Vec u = quad[0].Coordinates();
    const Vec v = quad[1].Coordinates();
    const Vec w = quad[2].Coordinates();
    const Vec t = quad[3].Coordinates();

    // P(xi, eta) = a + b*xi + c*eta + d*xi*eta.
    const Vec a = 0.25 * (u + v + w + t);
    const Vec b = 0.25 * (-u + v + w - t);
    const Vec c = 0.25 * (-u - v + w + t);
    const Vec d = 0.25 * (u - v + w - t);
    const auto det = [](const Vec& rU, const Vec& rV) {
        return rU[0] * rV[1] - rU[1] * rV[0];
    };
    const Vec q = point.Coordinates() - a;
    // Eliminate eta using det(q - b*xi, c + d*xi) == 0.
    const double A = -det(b, d);
    const double B = det(q, d) - det(b, c);
    const double C = det(q, c);
    const double discriminant = B * B - 4.0 * A * C;
    const double uu = b[0]*b[0] + b[1]*b[1];
    const double vv = c[0]*c[0] + c[1]*c[1];
    const double uv = b[0]*c[0] + b[1]*c[1];
    const double spread = std::hypot(uu - vv, 2.0 * uv);
    const double condition = std::sqrt((uu + vv + spread) / (uu + vv - spread));
    Vec natural, reconstructed;
    const bool inside = quad.IsInside(point.Coordinates(), natural);
    quad.GlobalCoordinates(reconstructed, natural);
    const double residual = norm_2(reconstructed - point.Coordinates());

    std::cout << std::setprecision(17) << "projected nodes";
    for (const auto& r_node : quad) {
        std::cout << ' ' << r_node.Coordinates();
    }
    std::cout << "\nquery " << point.Coordinates()
              << "\ncenter Jacobian condition " << condition << "\ncorner determinants";
    for (const double xi : {-1.0, 1.0}) {
        for (const double eta : {-1.0, 1.0}) {
            std::cout << ' ' << det(b + eta*d, c + xi*d);
        }
    }
    std::cout << "\nquadratic coefficients " << A << ' ' << B << ' ' << C
              << "\ndiscriminant " << discriminant
              << "\nIsInside " << inside << "\nnatural coordinates " << natural
              << "\nphysical reconstruction error " << residual << '\n';
    return discriminant < 0 && inside && residual > 0.1 ? 0 : 1;
}
