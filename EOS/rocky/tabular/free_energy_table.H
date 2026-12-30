#ifndef ROCKY_FREE_ENERGY_TABLE_H
#define ROCKY_FREE_ENERGY_TABLE_H

#include "../free_energy.H"
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace rocky::free_energy {

struct grid {
    amrex::Real rho_min, rho_max, T_min, T_max;
    int nrho, nT; // node counts, including endpoints
};

struct sample {
    contributions_t parts;
    int phase = 0;
    bool flat = false;
};

namespace detail {
using amrex::Real;

// Derivatives with respect to unit cell coordinates, through order
// two in each variable. Adjacent patches share all nine entries.
struct node {
    Real d[contributions_t::count][3][3]{};
    int phase = 0;
    bool usable = false;
    bool cell_ok = true; // cell with this node as its lower left corner
};

// Quintic Hermite basis for endpoint value, slope and curvature.
// Evaluate the opposite endpoint by reflection.
struct basis {
    Real b[3][3]; // derivative order, endpoint datum
    AMREX_GPU_HOST_DEVICE
    basis(Real x, int end)
    {
        const Real sign = end ? -1 : 1;
        const Real u = end ? 1-x : x;
        const Real v = 1-u;
        b[0][0] = v*v*v*(1+3*u+6*u*u);
        b[0][1] = sign*u*v*v*v*(1+3*u);
        b[0][2] = u*u*v*v*v/2;
        b[1][0] = -sign*30*u*u*v*v;
        b[1][1] = v*v*(1+2*u-15*u*u);
        b[1][2] = sign*u*v*v*(2-5*u)/2;
        b[2][0] = -60*u*v*(1-2*u);
        b[2][1] = -sign*12*u*v*(3-5*u);
        b[2][2] = v*(1-8*u+10*u*u);
    }
};
// One contribution, four corners. Keep this fixed-size calculation
// independent of the storage layout of the surrounding table.
using derivatives = Real[3][3];

AMREX_GPU_HOST_DEVICE inline free_energy_t
interpolate(const derivatives& ll, const derivatives& lr,
            const derivatives& ul, const derivatives& ur,
            bool cold, Real x, Real y, Real dx, Real dy, Real rho, Real T)
{
    const derivatives* data[] = {&ll, &lr, &ul, &ur};
    const Real origin = ll[0][0];
    Real a[3][3]{};
    for (int iy = 0; iy < (cold ? 1 : 2); ++iy) {
        const detail::basis by(y, iy);
        for (int ix = 0; ix < 2; ++ix) {
            const auto& n = *data[2*iy+ix];
            const detail::basis bx(x, ix);
            for (int p = 0; p <= 2; ++p) {
                for (int l = 0; l <= (cold ? 0 : 2); ++l) {
                    Real row = 0;
                    for (int m = 0; m <= 2; ++m) {
                        row += bx.b[p][m]*(n[m][l] - (m == 0 && l == 0 ? origin : 0));
                    }
                    if (cold) {
                        a[p][0] += row;
                        continue;
                    }
                    for (int q = 0; q <= 2-p; ++q) {
                        a[p][q] += row*by.b[q][l];
                    }
                }
            }
        }
    }
    // x = log(rho), y = log(T). Undo the grid scaling before
    // transforming the gradient and Hessian to physical units.
    const Real fx = a[1][0]/dx;
    const Real fy = a[0][1]/dy;
    const Real fxx = a[2][0]/(dx*dx);
    const Real fyy = a[0][2]/(dy*dy);
    return {origin+a[0][0], fx/rho, fy/T, (fxx-fx)/rho/rho,
                          a[1][1]/dx/dy/rho/T, (fyy-fy)/T/T};
}
} // namespace detail

// Non-owning. A miss leaves the output untouched, allowing the caller
// to fall back to the original model without extrapolating.
struct table_view {
    grid bounds;
    amrex::Real dx, dy;
    const detail::node* nodes;

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    bool lookup(amrex::Real rho, amrex::Real T, sample& out) const
    {
        using amrex::Real;
        const auto& g = bounds;
        if (!(rho >= g.rho_min && rho <= g.rho_max && T >= g.T_min && T <= g.T_max)) {
            return false;
        }
        const Real x = (std::log(rho)-std::log(g.rho_min))/dx;
        const Real y = (std::log(T)-std::log(g.T_min))/dy;
        const int i = x >= g.nrho-1 ? g.nrho-2 : static_cast<int>(x);
        const int j = y >= g.nT-1 ? g.nT-2 : static_cast<int>(y);
        const auto k = static_cast<std::size_t>(j)*g.nrho+i;
        if (!nodes[k].cell_ok) { return false; }
        const int phase = nodes[k].phase;
        for (int iy = 0; iy < 2; ++iy) {
            for (int ix = 0; ix < 2; ++ix) {
                const auto& n = nodes[k+iy*g.nrho+ix];
                if (!n.usable || n.phase != phase) { return false; }
            }
        }
        contributions_t parts{};
        for (int c = 0; c < contributions_t::count; ++c) {
            // The cold curve depends only on density. Interpolating it
            // in T would introduce spurious heat capacities. Subtract
            // the local energy zero before differentiating each patch.
            const bool cold = c == contributions_t::cold;
            parts.term[c] = detail::interpolate(nodes[k].d[c], nodes[k+1].d[c],
                                        nodes[k+g.nrho].d[c], nodes[k+g.nrho+1].d[c],
                                        cold, x-i, y-j, dx, dy, rho, T);
        }
        const auto f = parts.total();
        if (!(2*f.dfdr+rho*f.d2fdr2 > 0 && f.d2fdT2 < 0 && std::isfinite(f.f) &&
              std::isfinite(f.dfdr) && std::isfinite(f.dfdT) && std::isfinite(f.d2fdr2) &&
              std::isfinite(f.d2fdrdT) && std::isfinite(f.d2fdT2))) { return false; }
        out = {parts, phase};
        return true;
    }
};

class table {
    using Real = amrex::Real;
    grid g;
    Real dx, dy;
    std::vector<detail::node> nodes;

    // Compare in thermal and mechanical units so pressure and energy
    // zero crossings do not make the error test singular.
    static bool accurate(const sample& s, const sample& ref, Real r, Real t, Real tol)
    {
        if (ref.flat || ref.phase != s.phase) { return false; }
        const auto a = s.parts.total();
        const auto b = ref.parts.total();
        const Real thermal = -t*t*b.d2fdT2;
        const Real stiffness = r*(2*b.dfdr+r*b.d2fdr2);
        if (!(thermal > 0 && stiffness > 0)) { return false; }
        const Real limit = tol*(thermal+stiffness);
        return std::abs(a.f-b.f) <= limit &&
               r*std::abs(a.dfdr-b.dfdr) <= limit &&
               t*std::abs(a.dfdT-b.dfdT) <= limit &&
               std::abs(r*(2*a.dfdr+r*a.d2fdr2)-stiffness) <= limit &&
               r*t*std::abs(a.d2fdrdT-b.d2fdrdT) <= tol*std::sqrt(thermal)*std::sqrt(thermal+stiffness) &&
               t*t*std::abs(a.d2fdT2-b.d2fdT2) <= tol*thermal;
    }

    // Fourth-order derivative at each of the five possible positions
    // in a five-point stencil, including one-sided boundary stencils.
    static constexpr int weights[5][5] = {
        {-25,48,-36,16,-3}, {-3,-10,18,-6,1}, {1,-8,0,8,-1},
        {-1,6,-18,10,3}, {3,-16,36,-48,25}
    };

public:
    // make_row(T) returns a callable rho -> sample. Expensive phase
    // solves can thus be shared by all densities on an isotherm.
    template <typename Rows>
    table(grid bounds, const Rows& make_row, Real tolerance = Real(1.e-4)) : g(bounds)
    {
        if (!(tolerance > 0 && std::isfinite(tolerance) && g.nrho >= 5 && g.nT >= 5 && g.rho_min > 0 && g.rho_max > g.rho_min &&
              g.T_min > 0 && g.T_max > g.T_min && std::isfinite(g.rho_max) &&
              std::isfinite(g.T_max))) {
            throw std::invalid_argument("invalid Helmholtz grid");
        }
        dx = (std::log(g.rho_max)-std::log(g.rho_min))/(g.nrho-1);
        dy = (std::log(g.T_max)-std::log(g.T_min))/(g.nT-1);
        if (!(dx > 0 && dy > 0)) { throw std::invalid_argument("unresolved Helmholtz grid"); }
        nodes.resize(static_cast<std::size_t>(g.nrho)*g.nT);
        auto at = [&](int i, int j) -> detail::node& {
            return nodes[static_cast<std::size_t>(j)*g.nrho+i];
        };
        auto coord = [](Real lo, Real hi, Real step, int i, int count) {
            return i == 0 ? lo : (i == count-1 ? hi : std::exp(std::log(lo)+i*step));
        };
        for (int j = 0; j < g.nT; ++j) {
            const Real T = coord(g.T_min, g.T_max, dy, j, g.nT);
            const auto row = make_row(T);
            for (int i = 0; i < g.nrho; ++i) {
                const Real r = coord(g.rho_min, g.rho_max, dx, i, g.nrho);
                const sample s = row(r);
                const auto a = s.parts.total();
                auto& n = at(i,j);
                n.phase = s.phase;
                n.usable = !s.flat && a.d2fdT2 < 0 && 2*a.dfdr+r*a.d2fdr2 > 0;
                for (int c = 0; c < contributions_t::count; ++c) {
                    const auto& term = s.parts.term[c];
                    n.d[c][0][0] = term.f;
                    n.d[c][1][0] = dx*r*term.dfdr;
                    n.d[c][0][1] = dy*T*term.dfdT;
                    n.d[c][2][0] = dx*dx*r*(term.dfdr+r*term.d2fdr2);
                    n.d[c][1][1] = dx*dy*r*T*term.d2fdrdT;
                    n.d[c][0][2] = dy*dy*T*(term.dfdT+T*term.d2fdT2);
                }
            }
        }
        // Complete the three missing mixed derivatives using only
        // original Hessian entries. Never cross a known phase boundary.
        std::vector<bool> valid(nodes.size());
        for (int j = 0; j < g.nT; ++j) {
            const int y = std::clamp(j-2, 0, g.nT-5);
            for (int i = 0; i < g.nrho; ++i) {
                const int x = std::clamp(i-2, 0, g.nrho-5);
                auto& n = at(i,j);
                bool ok = true;
                for (int l = 0; l < 5; ++l) {
                    const Real wy = weights[j-y][l]/Real(12);
                    for (int c = 1; c < contributions_t::count; ++c) {
                        n.d[c][2][1] += wy*at(i,y+l).d[c][2][0];
                        n.d[c][1][2] += weights[i-x][l]/Real(12)*at(x+l,j).d[c][0][2];
                    }
                    for (int m = 0; m < 5; ++m) {
                        const auto& other = at(x+m,y+l);
                        ok = ok && other.usable && other.phase == n.phase;
                        for (int c = 1; c < contributions_t::count; ++c) {
                            n.d[c][2][2] += wy*weights[i-x][m]/12*other.d[c][1][1];
                        }
                    }
                }
                valid[static_cast<std::size_t>(j)*g.nrho+i] = ok;
            }
        }
        for (std::size_t k = 0; k < nodes.size(); ++k) { nodes[k].usable = valid[k]; }

        // Stable interpolation can still be inaccurate across rapid
        // crossovers. Check four off-node points against the same EOS.
        // This is a resolution diagnostic, not a uniform error bound.
        const auto v = view();
        for (int j = 0; j < g.nT-1; ++j) {
            for (Real u : {Real(0.25), Real(0.75)}) {
                const Real t = std::exp(std::log(g.T_min)+(j+u)*dy);
                const auto row = make_row(t);
                for (int i = 0; i < g.nrho-1; ++i) {
                    for (Real w : {Real(0.25), Real(0.75)}) {
                        const Real r = std::exp(std::log(g.rho_min)+(i+w)*dx);
                        sample s{};
                        if (!v.lookup(r,t,s) || !accurate(s, row(r), r, t, tolerance)) {
                            at(i,j).cell_ok = false;
                            break;
                        }
                    }
                }
            }
        }
    }

    [[nodiscard]] table_view view() const & { return {g, dx, dy, nodes.data()}; }
    table_view view() const && = delete;
};

} // namespace rocky::free_energy
#endif
