// M-ANEOS mechanical port. See license.txt and README.md.
#include "engine.H"
namespace rocky
{
void Engine::anei3(Real *arg, Real *exparg, Real *ans)
{

    Real ce[5] = {.99999193, -.24991055, .05519968, -.00976004, .00107857};
    int i{};
    Real x1{}, expin{};
    if (*arg > 1.) {
        goto L20;
    }
    expin = -.57721566 - log(*arg);
    x1 = 1.;
    for (i = 1; i <= 5; ++i) {
        x1 = *arg * x1;
        expin += x1 * ce[i - 1];
    }
    goto L40;
L20:
    if (*arg < 100.) {
        goto L30;
    }
    expin = 0.;
    goto L40;
L30:
    expin = *exparg *
            (((((*arg + 8.5733287) * *arg + 18.059017) * *arg + 8.6347609) * *arg + .26777373) /
             (*arg * ((((*arg + 9.5733223) * *arg + 25.632956) * *arg + 21.099653) * *arg + 3.9584969)));
L40:
    *ans = (*exparg - *arg * (*exparg - *arg * expin)) * .5;
    return;
}
} // namespace rocky
