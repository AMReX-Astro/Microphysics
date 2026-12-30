#ifndef ROCKY_ANNDPR_H
#define ROCKY_ANNDPR_H
// M-ANEOS mechanical port. See license.txt and README.md.

namespace rocky {
inline void Engine::anndpr(Real *t, Real *rho, Real *p, Real *e, Real *s, Real *cv, Real *dpt, Real *dpr,
                    int *imat)
{

    Real d_tmp1{};
    Real pcn{}, pcp{};
    d_tmp1 = *rho * 1.0009999999999999;
    aneos1(t, &d_tmp1, &pcp, e, s, cv, dpt, dpr, imat);
    d_tmp1 = *rho * .999;
    aneos1(t, &d_tmp1, &pcn, e, s, cv, dpt, dpr, imat);
    aneos1(t, rho, p, e, s, cv, dpt, dpr, imat);
    *dpr = (pcp - pcn) / (*rho * .002);
    return;
}
} // namespace rocky
#endif
