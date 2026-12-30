// M-ANEOS mechanical port. See license.txt and README.md.
#ifndef ROCKY_ENGINE_H
#define ROCKY_ENGINE_H
#include "rocky_types.H"
#include "special_functions.H"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace rocky
{
using amrex::Real;
static_assert(sizeof(Real)==8, "The rocky reference implementation requires double precision");
using std::abs;
using std::exp;
using std::log;
using std::max;
using std::min;
using std::sqrt;
// Each member groups one upstream COMMON block. Array subscripts are zero-based,
// but the stored offsets and loop counters retain their Fortran conventions.
struct Workspace {
    struct {
        Real ack[990], zzs[300], cot[300], fni[300], rct[11], tct[11], rsol[1000], rvap[1000],
            ttwo[1000], saver[92], bolts, eip[4370];
        int locsv[11], lockp[11], lockpl[11], notrad;
    } anes;
    struct {
        Real tmc[10000], rsmc[10000], rlmc[10000];
        int numtmc[10], melt_curve_table;
    } melttrans;
    struct {

        int numhpp[10], numphase;
    } hpptrans;
    struct {
        Real zb[92], zrat;
    } anzb;
    struct {
        Real cmlt7, ack46;
    } fnes;
    struct {
        int nporfe[10];
    } tpmeos;
    struct {
        Real rhomph[10], rhompl[10];
        int ipeos;
    } mixcon;
    struct {
        Real sqts[64];
        int ipsqts;
    } anesqt;
    struct {
        Real gamma, psi, theta;
    } anedis;
    struct {
        int kexprt;
    } kexarp;
    struct {
        int noeosu;
    } anest;
    struct {
        Real crhs2p, crls2p, zbar, fkros;
    } ane2;
    struct {
        Real pm, em, sm, cvm, dpdtm, dpdrm;
    } bnes;
    struct {
        Real tevx, rhox, abarx, zbarm, t32x, fnx, pe, ee, se, cve, dpte, dpre;
        int nmatsx, iizx;
    } aneel;
    struct {
        Real zltomf;
    } anzltf;
    struct {
        Real w, y, alfa, beta, dadt, dadr, dbdt, zz, et, sn, cvn, en, pn, pm, em, sm, cvm, ec, pc, rho0,
            rho00, zvib, smlt, cvmlt, emlt, pmlt, h1, h2;
    } angelx;
    struct {
        Real fm1, fm2;
    } mix;
    struct {
        Real p1, e1, s1, g1, p2, e2, s2, g2, psi1, psi2;
    } cnes;
    struct {
        Real rcrit[10], tcrit[10], rnorm[10], tnorm[10], rzero[10];
    } tables;
};
struct Engine {
    Workspace state{};
    Material material;
    const Ionization ionization;
    explicit Engine(Material id, Ionization model);
    Result evaluate(Real rho, Real temperature);
    void load_material(Real *ui, Real *z, Real *x);
    void aneos2(int *igk, int *num, int *izetl);
    Result aneosv(Real rho, Real temp);
    void aneos1(Real *t, Real *rho, Real *p, Real *e, Real *s, Real *cv, Real *dpdt, Real *dpdr, int *l);
    void anelsm(Real *t, Real *rho, Real *rl, Real *rs, int *l, int *ierr);
    void ane2ph(Real *t, Real *r__, int *mat, Real *p, Real *e, Real *s, Real *cv, Real *dpdt,
                Real *dpdr, int *loc, int *kpa);
    void ane2ph_melt(Real *t, Real *rho, int *mat, Real *p, Real *e, Real *s, Real *cv, Real *dpdt,
                     Real *dpdr, int *loc, int *kpa);
    void ionization_eos();
    void anmaxw(Real *t, Real *rl, Real *rv, int *l, int *mat, int *ierr);
    void anphas(int *mat, int *it, int *ikpn);
    void anndpr(Real *t, Real *rho, Real *p, Real *e, Real *s, Real *cv, Real *dpt, Real *dpr,
                int *imat);
    void anphtr(Real *c__, Real *tgam);
};
} // namespace rocky

#include "ane2ph.H"
#include "anelsm.H"
#include "aneos1.H"
#include "aneos2.H"
#include "aneosv.H"
#include "ionization.H"
#include "anmaxw.H"
#include "anndpr.H"
#include "anphas.H"
#include "anphtr.H"
#include "materials.H"
#include "evaluate.H"
#endif
