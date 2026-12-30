// M-ANEOS mechanical port. See license.txt and README.md.
#include "engine.H"
namespace rocky
{
void Engine::andeby(Real *theta, Real *tk, Real *d, Real *d2, Real *ds)
{

    int i_tmp1{};
    Real d_tmp1{};
    int i{}, n{};
    Real x{}, x2{}, x3{}, exx{};
    x = *theta / *tk;
    exx = exp(-x);
    if (x > .1) {
        goto L5;
    }
    x2 = x * x;
    *d = 1. - x * .375 + x2 * (.05 - x2 * 5.952380953e-4);
    goto L25;
L5:
    if (x - 7.25 <= 0.) {
        goto L10;
    } else {
        goto L13;
    }
L10:
    *d = ((((x * .0946173 - 4.432582) * x + 85.07724) * x - 800.6087) * x + 3953.632) /
           ((((x + 15.121491) * x + 143.155337) * x + 682.0012) * x + 3953.632);
    goto L25;
L13:
    n = (int)(25. / x);
    *d = 0.;
    if (n <= 0) {
        goto L20;
    }
    *d2 = 1.;
    i_tmp1 = n;
    for (i = 1; i <= i_tmp1; ++i) {
        *ds = (Real)i;
        *d2 *= exx;
        x3 = *ds * x;
        d_tmp1 = *ds, d_tmp1 *= d_tmp1;
        *d += *d2 * (x3 * (x3 * (x3 + 3.) + 6.) + 6.) / (d_tmp1 * d_tmp1);
    }
L20:
    d_tmp1 = x;
    *d = (6.493939402 - *d) * 3. / (d_tmp1 * (d_tmp1 * d_tmp1));
L25:
    *d2 = log(1. - exx);
    *ds = (*d - x * (exx / (1. - exx))) * 3.;
    return;
}
} // namespace rocky
