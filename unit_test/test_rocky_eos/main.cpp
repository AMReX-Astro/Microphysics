#include <AMReX_Print.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuLaunch.H>
#include <eos.H>
#include "tabular/table_io.H"
#include <unit_test.H>

using amrex::Real;

struct diagnostic_state : eos_extra_t {
    Real g{};
    bool converged{};
};

template <class State>
void check_reduced(int index, Real rho, Real T)
{
    State q{};
    q.xn[index] = 1;
    q.rho = rho;
    q.T = T;
    eos(eos_input_rt, q);
    const Real e = q.e;
    q.T = 0;
    eos(eos_input_re, q);
    AMREX_ALWAYS_ASSERT(std::abs(q.T/T-1) < 2.e-8 && std::abs(q.e-e) <= 2.e-8*T*q.cv);
}

template <typename Backend>
void check_material(rocky::Material id, const Backend& model)
{
    const auto& data = rocky::model_data_view();
    const int index = id == rocky::Material::forsterite ? data.mantle_index : data.core_index;
    AMREX_ALWAYS_ASSERT(is_input_valid(eos_input_rt) && is_input_valid(eos_input_re) && is_input_valid(eos_input_rp));
    AMREX_ALWAYS_ASSERT(!is_input_valid(eos_input_tp) && !is_input_valid(eos_input_sh));
    check_reduced<eos_re_t>(index, 3, 800);
    check_reduced<eos_rep_t>(index, 1, 9000);
    check_reduced<eos_rh_t>(index, 8, 2500);
    check_reduced<eos_re_extra_t>(index, 2, 4000);
    check_reduced<eos_rep_extra_t>(index, 0.001, 20000);
    const auto& limits = id == rocky::Material::forsterite ? rocky::mantle_limits : rocky::core_limits;
    const Real triple = limits.triple_T*rocky::kelvin_per_ev;
    Real worst = 0;
    int count = 0;
    for (const Real t : {250., 298., 500., triple-0.01, triple+0.01, 3000., 6000.,
                         7500., 11000., 17500., 30000., 45000.}) {

        for (const Real r : {1.e-6, 0.001, 0.1, 0.8, 2.8, 3.22, 4., 7., 7.51, 10., 15.}) {
            const auto ref = model.evaluate(r,t);
            diagnostic_state q{};
            q.xn[index] = 1;
            q.rho = r;
            q.T = t;
            eos(eos_input_rt, q);
            AMREX_ALWAYS_ASSERT(q.converged && q.p == ref.p && q.e == ref.e && q.s == ref.s);
            AMREX_ALWAYS_ASSERT(q.cs == ref.cs && q.cv == ref.cv && q.dpdr == ref.dpdr);
            AMREX_ALWAYS_ASSERT(q.dpdT == ref.dpdT && q.dpde == q.dpdT/q.cv);
            AMREX_ALWAYS_ASSERT(std::abs(q.g-(q.h-t*q.s)) < 1.e-12*(std::abs(q.h)+t*q.cv));
            AMREX_ALWAYS_ASSERT(q.dpdA == 0 && q.dedZ == 0);
            if (ref.dpdr == 0) { AMREX_ALWAYS_ASSERT(std::isinf(q.cp)); }
            for (const auto input : {eos_input_re, eos_input_rp}) {
                for (const Real guess : {250., 45000.}) {
                    q.T = guess;
                    q.e = ref.e;
                    q.p = ref.p;
                    eos(input, q);
                    const Real err = std::abs(q.T/t-1);
                    if (!(q.converged && err < 2.e-8)) {
                        amrex::Print() << "rho " << r << " T " << t << " guess " << guess << " err " << err << "\n";
                        amrex::Abort("rocky temperature round trip failed");
                    }
                    worst = std::max(worst, err);
                    ++count;
                }
            }
        }
    }
    diagnostic_state q{};
    q.xn[index] = 1;
    q.rho = 1;
    const auto cold = model.evaluate(q.rho, triple-1.e-7);
    const auto hot = model.evaluate(q.rho, triple+1.e-7);
    AMREX_ALWAYS_ASSERT(hot.e > cold.e);
    for (const Real fraction : {0.1, 0.5, 0.9}) {
        const Real e = std::lerp(cold.e, hot.e, fraction);
        q.e = e;
        q.T = 300;
        eos(eos_input_re, q);
        AMREX_ALWAYS_ASSERT(std::abs(q.T/triple-1) < 1.e-12 && q.cs == 0 && q.dpde == 0 && q.dpdr_e == 0);
        AMREX_ALWAYS_ASSERT(std::abs(q.e-e) < 1.e-12*std::abs(e));
        AMREX_ALWAYS_ASSERT(std::abs(q.s/std::lerp(cold.s, hot.s, fraction)-1) < 1.e-8);
    }
    for (const Real sign : {-1., 1.}) {
        q.e = sign*1.e30;
        q.T = 4000;
        eos(eos_input_re, q);
        AMREX_ALWAYS_ASSERT(q.T == (sign < 0 ? EOSData::mintemp() : EOSData::maxtemp()));
        AMREX_ALWAYS_ASSERT(q.e == model.evaluate(q.rho, q.T).e);
    }
    amrex::Print() << spec_names_cxx[index] << " " << count
                   << " energy and pressure round trips, max relative temperature error " << worst << "\n";
}

diagnostic_state mixed(Real rho, Real t, Real x)
{
    const auto& data = rocky::model_data_view();
    diagnostic_state q{};
    q.xn[data.mantle_index] = x;
    q.xn[data.core_index] = 1-x;
    q.rho = rho;
    q.T = t;
    eos(eos_input_rt,q);
    return q;
}

// Restrict a stationary contact to one finite-volume cell. Equal
// pressure and temperature should survive averaging mass, species
// densities and internal energy density, even across a phase boundary.
void check_contact(const diagnostic_state& left, const diagnostic_state& right)
{
    AMREX_ALWAYS_ASSERT(std::abs(right.p/left.p - 1) < 1.e-10);
    for (const Real weight : {0.001, 0.1, 0.5, 0.999}) {
        const Real ml = (1-weight)*left.rho;
        const Real mr = weight*right.rho;
        diagnostic_state q{};
        q.rho = ml + mr;
        for (int n = 0; n < NumSpec; ++n) {
            q.xn[n] = (ml*left.xn[n] + mr*right.xn[n])/q.rho;
        }
        const Real energy = (ml*left.e + mr*right.e)/q.rho;
        const Real entropy = (ml*left.s + mr*right.s)/q.rho;
        q.e = energy;
        q.T = 8000;
        eos(eos_input_re, q);
        AMREX_ALWAYS_ASSERT(std::abs(q.T/left.T - 1) < 2.e-8);
        AMREX_ALWAYS_ASSERT(std::abs(q.e-energy) < 2.e-8*q.cv*q.T);
        AMREX_ALWAYS_ASSERT(std::abs(q.s-entropy) < 2.e-8*q.cv);
        AMREX_ALWAYS_ASSERT(std::abs(q.p/left.p - 1) < 5.e-6);
        AMREX_ALWAYS_ASSERT(q.cs > 0 && q.dpdr == 0);
    }
}

void check_surface_cells()
{
    // Both densities lie on the cold solid-vapor tie line.
    check_contact(mixed(3.2, 300, 1), mixed(2.e-6, 300, 1));

    // Match the pressure of coexisting liquid and vapor forsterite
    // with a pure alloy gas. The averaged cell needs both tracers.
    const auto mantle = mixed(2, 3000, 1);
    Real lo = 1.e-6;
    Real hi = 1.e-4;
    for (int i = 0; i < 48; ++i) {
        const Real rho = (lo+hi)/2;
        if (mixed(rho, mantle.T, 0).p < mantle.p) {
            lo = rho;
        } else {
            hi = rho;
        }
    }
    check_contact(mantle, mixed(hi, mantle.T, 0));
}

template <typename Backend>
void check_mixtures(const Backend& mantle, const Backend& core)
{
    const auto& data = rocky::model_data_view();
    // A trace rock subsystem can have a partial density far below
    // the bulk density floor. Check the internal solver directly.
    {
        constexpr Real rho = 1.e-114;
        constexpr Real T = 2000;
        const auto z = rocky::mixture<rocky::Hybrid::View>{
            0.5, 0.5, data.models.mantle, data.models.core}.evaluate(rho, T);
        const auto a = mantle.evaluate(z.mantle_rho, T);
        const auto b = core.evaluate(z.core_rho, T);
        // Differentiate the additive specific volume at fixed composition.
        const Real ra = rho/z.mantle_rho;
        const Real rb = rho/z.core_rho;
        const Real wa = 0.5*ra*ra/a.dpdr;
        const Real wb = 0.5*rb*rb/b.dpdr;
        const Real dpdr = 1/(wa+wb);
        const Real dpdT = (wa*a.dpdT+wb*b.dpdT)*dpdr;
        const auto q = rocky::equilibrium_result(z, rho, T);
        AMREX_ALWAYS_ASSERT(!z.flat && q.cs > 0);
        AMREX_ALWAYS_ASSERT(std::abs(q.dpdr/dpdr-1) < 1.e-12);
        AMREX_ALWAYS_ASSERT(std::abs(q.dpdT/dpdT-1) < 1.e-12);
    }

    Real worst = 0;
    int count = 0;
    for (const Real x : {1.e-14, 0.1, 0.5, 0.9, 1-1.e-14}) {
        for (const Real t : {250., 800., 1800., 2200., 4000., 7000., 15000., 45000.}) {
            for (const Real r : {1.e-6, 0.001, 1., 3.22, 5., 8., 15.}) {
                const auto q = mixed(r,t,x);
                const auto z = rocky::mixture<rocky::Hybrid::View>{
                    x,1-x,data.models.mantle,data.models.core}.evaluate(r,t);
                const auto a = mantle.evaluate(z.mantle_rho,t);
                const auto b = core.evaluate(z.core_rho,t);
                const Real noise = 1.e-12*(a.p+b.p+z.mantle_rho*a.dpdr+z.core_rho*b.dpdr);
                AMREX_ALWAYS_ASSERT(std::abs(a.p-b.p) <= noise);
                AMREX_ALWAYS_ASSERT(std::abs(r*(x/z.mantle_rho+(1-x)/z.core_rho)-1) < 1.e-12);
                AMREX_ALWAYS_ASSERT(std::abs(q.e-x*a.e-(1-x)*b.e) < 1.e-11*(std::abs(q.e)+t*q.cv));
                AMREX_ALWAYS_ASSERT(q.cv > 0 && q.dpdr >= 0 && q.cs > 0);
                for (const auto mode : {eos_input_re, eos_input_rp}) {
                    auto trial = q;
                    trial.T = t < 4000 ? 30000 : 300;
                    eos(mode, trial);
                    const Real err = std::abs(trial.T/t-1);
                    if (!(err < 2.e-8)) {
                        amrex::Print() << "mixed error " << err << " x " << x << " T " << t
                                       << " rho " << r << " mode " << mode << "\n";
                        amrex::Abort("rocky mixture round trip failed");
                    }
                    worst = std::max(worst,err);
                    ++count;
                }
            }
        }
    }
    // Both components are too abundant to be entirely vapor. The
    // component with higher saturation pressure sets the common pressure.
    for (Real t : {674., 680., 690., 700.}) {
        const auto q = mixed(3.4687326110301941, t, 0.84635697928660547);
        const auto psat = std::max(mantle.evaluate(1., t).p, core.evaluate(1., t).p);
        AMREX_ALWAYS_ASSERT(std::abs(q.p/psat - 1) < 1.e-9);
    }

    // A trace of unsaturated vapor cannot support a compressed partner
    // below its saturation pressure, even if the pressure residual is
    // smaller than roundoff on the dense branch. Test either ordering.
    {
        constexpr Real rho = 2;
        constexpr Real T = 376.45677728270635;
        constexpr Real trace = 7.821352845637197e-75;
        const auto psat = mantle.evaluate(rho, T).p;
        for (bool reverse : {false, true}) {
            const auto& a = data.models.mantle;
            const auto& b = data.models.core;
            const rocky::mixture<rocky::Hybrid::View> model{
                reverse ? trace : 1, reverse ? 1 : trace,
                reverse ? b : a, reverse ? a : b};
            const auto z = model.evaluate(rho, T);
            AMREX_ALWAYS_ASSERT(z.flat);
            AMREX_ALWAYS_ASSERT(std::abs(rho*rho*z.energy.dfdr/psat - 1) < 1.e-9);
        }
    }

    // A Newton step on a stiff branch can be tiny while the target
    // pressure is still far away on the vapor coexistence curve.
    const auto vapor = mixed(3.2576495854805398, 1724.9590014101746, 0.88557790867833974);
    for (Real guess : {300., 2500., 10000.}) {
        auto q = vapor;
        q.T = guess;
        eos(eos_input_rp, q);
        AMREX_ALWAYS_ASSERT(std::abs(q.T/vapor.T - 1) < 2.e-8);
        AMREX_ALWAYS_ASSERT(std::abs(q.p/vapor.p - 1) < 2.e-8);
    }

    // Advection without a species floor can leave a nonzero trace
    // whose mass fraction is much smaller than the vapor density ratio.
    for (int trace : {data.mantle_index, data.core_index}) {
        diagnostic_state q{};
        q.xn[data.mantle_index] = 1;
        q.xn[data.core_index] = 1;
        q.xn[trace] = 1.e-290;
        q.rho = 1.e-6;
        q.T = 300;
        eos(eos_input_rt, q);
        const auto ref = trace == data.mantle_index ? core.evaluate(q.rho, q.T)
                                                       : mantle.evaluate(q.rho, q.T);
        AMREX_ALWAYS_ASSERT(std::abs(q.p/ref.p - 1) < 1.e-9);
        AMREX_ALWAYS_ASSERT(std::abs(q.cs/ref.cs - 1) < 1.e-9);
        AMREX_ALWAYS_ASSERT(std::isfinite(q.dedA) && std::isfinite(q.dpdA));
        q.T = 3000;
        eos(eos_input_re, q);
        AMREX_ALWAYS_ASSERT(std::abs(q.T/300 - 1) < 2.e-8);
    }
    // The first state occurred in a head-on impact. A very narrow
    // silicate melt interval can defeat both bracketing and a Newton
    // convergence check based solely on the temperature increment.
    const auto check_melt = [&data](Real rho, Real core_fraction, Real target) {
        const auto solve = [&](Real r, Real guess) {
            diagnostic_state q{};
            q.rho = r;
            q.xn[data.mantle_index] = 1 - core_fraction;
            q.xn[data.core_index] = core_fraction;
            q.e = target;
            q.T = guess;
            eos(eos_input_re, q);
            AMREX_ALWAYS_ASSERT(std::abs(q.e/target - 1) < 1.e-8);
            AMREX_ALWAYS_ASSERT(std::abs(q.T - 2163) < 1.e-3);
            AMREX_ALWAYS_ASSERT(q.cs > 0 && std::isfinite(q.cv));
            return q;
        };

        // The alloy gas still carries a pressure response. Difference
        // pressure at fixed energy to test the recovered stiffness.
        constexpr Real step = 1.e-4;
        const auto left = solve(rho*(1-step), 300);
        const auto right = solve(rho*(1+step), 300);
        const Real stiffness = (right.p-left.p)/(2*step*rho);
        for (const Real guess : {300., 2163., 30000.}) {
            const auto q = solve(rho, guess);
            AMREX_ALWAYS_ASSERT(std::abs(q.dpdr_e/stiffness-1) < 1.e-5);
        }
    };
    check_melt(1.3836836868505981e-5, 0.00086349295551394996, 30668226878.160686);
    check_melt(1.e-3, 0.001, 2.95e10);

    // A trace of alloy gas puts the silicate melt within a few ulps
    // of the initial temperature. Check recovery at this impact state.
    {
        diagnostic_state q{};
        q.rho = 2.6950467484945952;
        q.xn[data.core_index] = 1.2016410487189012e-8;
        q.xn[data.mantle_index] = 1 - q.xn[data.core_index];
        q.e = 37154109534.477394;
        const Real target = q.e;
        q.T = 2162.9999898352839;
        eos(eos_input_re, q);
        AMREX_ALWAYS_ASSERT(std::abs(q.e/target - 1) < 1.e-8);
        AMREX_ALWAYS_ASSERT(q.cs > 0 && std::isfinite(q.cv));
    }

    // At these intersections two separate tie lines share a
    // pressure. Both materials can exchange volume at constant T,p.
    for (const auto& [r,t] : {std::pair{3.,2162.999996928369},
                              std::pair{9.2,5893.130061849948}}) {
        const auto cold = mixed(r,t-1.e-7,0.5);
        const auto hot = mixed(r,t+1.e-7,0.5);
        AMREX_ALWAYS_ASSERT(hot.e-cold.e > 1.e4);
        auto q = cold;
        q.e = (cold.e+hot.e)/2;
        q.T = 9000;
        eos(eos_input_re,q);
        AMREX_ALWAYS_ASSERT(std::abs(q.T-t) < 1.e-7 && q.cs == 0);
        AMREX_ALWAYS_ASSERT(std::abs(q.s-(cold.s+hot.s)/2) < 1.e-8*std::abs(q.s));
    }
    // Differentiate equilibrated states so these tests include the
    // response of the component volumes, including on a tie line.
    constexpr Real h = 1.e-5;
    constexpr Real x = 0.4;
    for (Real r : {0.1, 5., 9.}) {
        for (Real t : {1200., 4000., 18000.}) {
            const auto q = mixed(r,t,x);
            const auto rm = mixed(r*(1-h),t,x);
            const auto rp = mixed(r*(1+h),t,x);
            const auto tm = mixed(r,t*(1-h),x);
            const auto tp = mixed(r,t*(1+h),x);
            const auto xm = mixed(r,t,x-h);
            const auto xp = mixed(r,t,x+h);
            const auto dx = composition_derivatives(q);
            const Real scale = q.cs*q.cs+t*q.cv;
            const auto check = [](Real a, Real b, Real unit) {
                AMREX_ALWAYS_ASSERT(std::abs(a-b) < 2.e-6*(unit+std::abs(b)));
            };
            check((rp.p-rm.p)/(2*h*r), q.dpdr, scale);
            check((tp.p-tm.p)/(2*h*t), q.dpdT, r*scale/t);
            check((rp.e-rm.e)/(2*h*r), q.dedr, scale/r);
            check((tp.e-tm.e)/(2*h*t), q.cv, q.cv);
            check((rp.s-rm.s)/(2*h*r), -q.dpdT/(r*r), scale/(r*t));
            check((xp.p-xm.p)/(2*h), dx.dpdX[data.mantle_index]-dx.dpdX[data.core_index], r*scale);
            check((xp.e-xm.e)/(2*h), dx.dedX[data.mantle_index]-dx.dedX[data.core_index], scale);
        }
    }
    amrex::Print() << count << " mixed inversions, max relative temperature error " << worst << "\n";
}

void compare_hybrid(const rocky::Hybrid& hybrid, const rocky::Analytic& analytic)
{
    Real worst = 0;
    int hits = 0;
    for (int j = 0; j < 333; ++j) {
        const Real t = 250*std::pow(180., (j+0.23)/333);
        const auto a = analytic.isotherm(t);
        const auto h = hybrid.isotherm(t);
        for (int i = 0; i < 180; ++i) {
            const Real r = 1.e-6*std::pow(1.5e7, (i+0.73)/180);
            const auto ref = a.evaluate(r);
            const auto q = rocky::equilibrium_result(h.helmholtz_free_energy(r),r,t);
            AMREX_ALWAYS_ASSERT(q.phase == ref.phase);
            const Real scale = ref.cs*ref.cs + t*ref.cv;
            worst = std::max({worst, std::abs(q.cv/ref.cv-1), std::abs(q.cs/ref.cs-1),
                              std::abs(q.p-ref.p)/(r*scale), std::abs(q.e-ref.e)/scale,
                              std::abs(q.dpdr-ref.dpdr)/scale, std::abs(q.dpdT-ref.dpdT)*t/(r*scale)});
            rocky::free_energy_t f{};
            if (h.view.lookup(r,t/rocky::kelvin_per_ev,f)) { ++hits; }
        }
    }
    amrex::Print() << hits << " electronic lookup hits, worst scaled hybrid error " << worst << "\n";
    AMREX_ALWAYS_ASSERT(hits > 30000 && worst < 1.e-3);
}

// Run the public driver on a heterogeneous batch, including analytic
// fallback, two-phase states and pressure-balanced mixtures. Use the
// same target values on host and device for the inverse problems.
void check_parallel()
{
    const auto& data = rocky::model_data_view();
    constexpr int count = 384;
    std::vector<eos_t> states(count);
    amrex::Gpu::NonManagedDeviceVector<eos_t> device_states(count);
    std::vector<eos_t> expected(count);
    auto* q = device_states.data();
    for (int i = 0; i < count; ++i) {
        const Real x = Real(i % 5)/4;
        auto& s = expected[i];
        s.xn[data.mantle_index] = x;
        s.xn[data.core_index] = 1-x;
        s.rho = 1.e-5*std::pow(1.4e6, Real((i*37)%97)/96);
        s.T = 350*std::pow(120., Real((i*53)%89)/88);
        eos(eos_input_rt,s);
    }
    for (auto input : {eos_input_rt, eos_input_re, eos_input_rp}) {
        for (int i = 0; i < count; ++i) {
            const auto& a = expected[i];
            auto& b = states[i];
            b = eos_t{};
            b.xn[data.mantle_index] = a.xn[data.mantle_index];
            b.xn[data.core_index] = a.xn[data.core_index];
            b.rho = a.rho;
            b.T = input == eos_input_rt ? a.T : 5000;
            if (input == eos_input_re) { b.e = a.e; }
            if (input == eos_input_rp) { b.p = a.p; }
        }
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, states.begin(), states.end(), device_states.begin());
        amrex::ParallelFor(count, [=] AMREX_GPU_DEVICE (int i) noexcept {
            eos(input,q[i]);
        });
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, device_states.begin(), device_states.end(), states.begin());
        for (int i = 0; i < count; ++i) {
            const auto& a = expected[i];
            const auto& b = states[i];
            const Real scale = a.cs*a.cs+a.T*a.cv;
            AMREX_ALWAYS_ASSERT(std::abs(b.T/a.T-1) < 3.e-8);
            AMREX_ALWAYS_ASSERT(std::abs(b.p-a.p) < 1.e-7*a.rho*scale);
            AMREX_ALWAYS_ASSERT(std::abs(b.e-a.e) < 1.e-7*scale);
            AMREX_ALWAYS_ASSERT(std::abs(b.cv/a.cv-1) < 2.e-6);
            AMREX_ALWAYS_ASSERT(std::abs(b.cs/a.cs-1) < 2.e-6);
            AMREX_ALWAYS_ASSERT(std::abs(b.dpdr-a.dpdr) < 2.e-6*scale);
            AMREX_ALWAYS_ASSERT(std::abs(b.dpdT-a.dpdT)*a.T < 2.e-6*a.rho*scale);
        }
    }
    amrex::Print() << 3*count << " parallel EOS comparisons passed\n";
}

void check_regularization()
{
    constexpr Real rho = 2;
    constexpr Real T = 2000;
    constexpr Real R = 5.e-4;
    const auto base = mixed(rho, T, 1);
    const Real triple = rocky::mantle_limits.triple_T * rocky::kelvin_per_ev;
    const Real e = 0.5 * (mixed(rho, triple-0.01, 1).e + mixed(rho, triple+0.01, 1).e);

    eos_rp::set_rocky_regularization(R);
    const auto q = mixed(rho, T, 1);
    AMREX_ALWAYS_ASSERT(q.e == base.e && q.cv == base.cv && q.dedr == base.dedr);
    AMREX_ALWAYS_ASSERT(q.p == base.p + rho*R*T && q.dpdr == R*T);
    AMREX_ALWAYS_ASSERT(q.dpdT == base.dpdT + rho*R);
    AMREX_ALWAYS_ASSERT(std::abs(q.s - base.s + R*std::log(rho)) < 1.e-8);
    AMREX_ALWAYS_ASSERT(q.h == base.h + R*T && q.dhdT == base.dhdT + R);
    AMREX_ALWAYS_ASSERT(std::abs(q.g - (q.h - T*q.s)) < 1.e-12*std::abs(q.h));
    AMREX_ALWAYS_ASSERT(std::abs(q.cs*q.cs - q.dpdr_e - q.dpde*q.p/(rho*rho)) < 1.e-12);
    AMREX_ALWAYS_ASSERT(std::abs(q.gam1*q.p/rho - q.cs*q.cs) < 1.e-12);

    // The added pressure dominates the vapor pressure at low T.
    auto cold = mixed(rho, 300, 1);
    cold.T = 5000;
    eos(eos_input_rp, cold);
    AMREX_ALWAYS_ASSERT(std::abs(cold.T/300 - 1) < 2.e-8);

    auto latent = q;
    latent.e = e;
    eos(eos_input_re, latent);
    AMREX_ALWAYS_ASSERT(std::abs(latent.T/triple - 1) < 1.e-12 && latent.dpde == 0);
    AMREX_ALWAYS_ASSERT(latent.dpdr_e == R*latent.T);
    AMREX_ALWAYS_ASSERT(std::abs(latent.cs*latent.cs - R*latent.T) < 1.e-12);
    AMREX_ALWAYS_ASSERT(std::abs(latent.gam1*latent.p/rho - R*latent.T) < 1.e-12);
    check_parallel();

    eos_rp::set_rocky_regularization(0);
    const auto restored = mixed(rho, T, 1);
    AMREX_ALWAYS_ASSERT(restored.p == base.p && restored.e == base.e && restored.cs == base.cs);
}

int main(int argc, char** argv)
{
    amrex::Initialize(argc, argv);
    init_unit_test();
    eos_init();
    const Real requested = eos_rp::rocky_regularization();
    eos_rp::set_rocky_regularization(0);
    const auto& data = rocky::model_data_view();
    auto check = [](const auto& backend) {
        check_material(rocky::Material::forsterite, backend.mantle);
        check_material(rocky::Material::Fe85Si15, backend.core);
        check_mixtures(backend.mantle, backend.core);
    };
    using rocky::Material;
    const rocky::materials<rocky::Analytic> analytic{rocky::Analytic(Material::forsterite),
                                                   rocky::Analytic(Material::Fe85Si15)};
    AMREX_ALWAYS_ASSERT((data.models.mantle.electrons.nodes != nullptr) == eos_rp::rocky_use_tables());
    if (eos_rp::rocky_use_tables()) {
        // Compare the host views against independently loaded host storage.
        rocky::materials<rocky::Hybrid> tables{rocky::Hybrid(Material::forsterite),
                                               rocky::Hybrid(Material::Fe85Si15)};
        rocky::table_io::load(eos_rp::rocky_table_file(),tables.mantle,tables.core);
        compare_hybrid(tables.mantle, analytic.mantle);
        compare_hybrid(tables.core, analytic.core);
        check(tables);
    } else {
        check(analytic);
    }
    check_surface_cells();
    check_parallel();
    check_regularization();
    eos_rp::set_rocky_regularization(requested);
    if (requested > 0) { check_parallel(); }
    eos_finalize();
    // Reinitialization must replace both views, including clearing
    // table pointers when switching back to analytic evaluation.
    if (eos_rp::rocky_use_tables()) {
        eos_rp::set_rocky_use_tables(false);
        eos_init();
        AMREX_ALWAYS_ASSERT(data.models.mantle.electrons.nodes == nullptr);
        AMREX_ALWAYS_ASSERT(data.models.core.electrons.nodes == nullptr);
        check_parallel();
        eos_finalize();
    }
    amrex::Finalize();
}
