#include "control/estimator.hpp"
#include "force_models.hpp" // GRAVITY
#include <algorithm>
#include <cmath>
#include <optional>

namespace BSIM {

namespace {

// ground speed in the denominators (div by 0)
double safe_Vg(double Vg) { return std::max(Vg, 1.0); }

// measured angle moved by 2 pi so it's within pi of the predicted one,
// otherwise bad for the EKF (fun one to figure out)
double unwrap_near(double measured, double predicted) {
    return predicted + wrap_angle(measured - predicted);
}

// the pressure sensors inverted, eqns 8.6 and 8.7 (from the models in 7.9 and 7.10)
double h_from_pres(double P_abs, double rho) { return P_abs / (rho * GRAVITY); }
double Va_from_pres(double P_diff, double rho) {
    return std::sqrt(2.0 * std::max(P_diff, 0.0) / rho);
}
} // namespace

// --- attitude ekf (section 8.6) ---
AttState att_f(const AttState &x, const AttInputs &u) {
    const double sp = std::sin(x(0)), cp = std::cos(x(0)), tt = std::tan(x(1));
    return AttState(u.p + (u.q * sp + u.r * cp) * tt, u.q * cp - u.r * sp);
}

// df/dx as in section 8.6
EstMatrix<2, 2> att_df_dx(const AttState &x, const AttInputs &u) {
    const double sp = std::sin(x(0)), cp = std::cos(x(0));
    const double tt = std::tan(x(1)), ct = std::cos(x(1));
    EstMatrix<2, 2> A;
    A << (u.q * cp - u.r * sp) * tt, (u.q * sp + u.r * cp) / (ct * ct), //
        -u.q * sp - u.r * cp, 0.0;
    return A;
}

Vector3d att_h(const AttState &x, const AttInputs &u) {
    // eqn 8.24 with udot = vdot = wdot = 0 and (u, v, w) = Va (cos(theta), 0, sin(theta)),
    // which is eqn 2.7 with alpha = theta and beta = 0
    const double sp = std::sin(x(0)), cp = std::cos(x(0));
    const double st = std::sin(x(1)), ct = std::cos(x(1));
    const double g = GRAVITY, Va = u.Va;
    return Vector3d(u.q * Va * st + g * st,                      //
                    u.r * Va * ct - u.p * Va * st - g * ct * sp, //
                    -u.q * Va * ct - g * ct * cp);
}

// dh/dx as given in section 8.6
EstMatrix<3, 2> att_dh_dx(const AttState &x, const AttInputs &u) {
    const double sp = std::sin(x(0)), cp = std::cos(x(0));
    const double st = std::sin(x(1)), ct = std::cos(x(1));
    const double g = GRAVITY, Va = u.Va;
    EstMatrix<3, 2> C;
    C << 0.0, u.q * Va * ct + g * ct,                               //
        -g * ct * cp, -u.r * Va * st - u.p * Va * ct + g * st * sp, //
        g * ct * sp, (u.q * Va + g * cp) * st;
    return C;
}

// --- gps smoothing ekf (section 8.7) ---
namespace {
// eqn 8.25 (from 5.9)
double psi_dot(const NavInputs &u) {
    return (u.q * std::sin(u.phi) + u.r * std::cos(u.phi)) / std::cos(u.theta);
}
} // namespace

NavState nav_f(const NavState &x, const NavInputs &u) {
    const double Vg = safe_Vg(x(2)), chi = x(3), wn = x(4), we = x(5), psi = x(6);
    const double pd = psi_dot(u);

    NavState xd = NavState::Zero();
    xd(0) = x(2) * std::cos(chi);
    xd(1) = x(2) * std::sin(chi);

    // pn_dot and pe_dot above assume gamma = 0
    // Vg_dot is eqn 7.21 differentiated with wind and airspeed const
    xd(2) = u.Va * pd * (we * std::cos(psi) - wn * std::sin(psi)) / Vg;
    // chi_dot from coordinated turn (eqn 5.15)
    xd(3) = GRAVITY / Vg * std::tan(u.phi) * std::cos(chi - psi);
    xd(6) = pd;
    return xd;
}

// df/dx as given in section 8.7
EstMatrix<7, 7> nav_df_dx(const NavState &x, const NavInputs &u) {
    const double Vg = safe_Vg(x(2)), chi = x(3), wn = x(4), we = x(5), psi = x(6);
    const double pd = psi_dot(u);
    const double cc = std::cos(chi), sc = std::sin(chi), cs = std::cos(psi), ss = std::sin(psi);
    const double Vg_dot = u.Va * pd * (we * cs - wn * ss) / Vg;
    const double chi_dot = GRAVITY / Vg * std::tan(u.phi) * std::cos(chi - psi);
    const double dchi = GRAVITY / Vg * std::tan(u.phi) * std::sin(chi - psi);

    EstMatrix<7, 7> A = EstMatrix<7, 7>::Zero();
    A(0, 2) = cc;
    A(0, 3) = -x(2) * sc;
    A(1, 2) = sc;
    A(1, 3) = x(2) * cc;
    A(2, 2) = -Vg_dot / Vg;
    A(2, 4) = -pd * u.Va * ss / Vg;
    A(2, 5) = pd * u.Va * cs / Vg;
    A(2, 6) = -pd * u.Va * (wn * cs + we * ss) / Vg;
    A(3, 2) = -chi_dot / Vg;
    A(3, 3) = -dchi;
    A(3, 6) = dchi;
    return A;
}

// gps plus the wind triangle (eqn 2.9 with gamma = gamma_a = 0) pseudo measurements, section 8.7
StateVector<6> nav_h_gps(const NavState &x, const NavInputs &u) {
    const double Vg = x(2), chi = x(3), psi = x(6);
    StateVector<6> h;
    h << x(0), x(1), Vg, chi,                             //
        u.Va * std::cos(psi) + x(4) - Vg * std::cos(chi), //
        u.Va * std::sin(psi) + x(5) - Vg * std::sin(chi);
    return h;
}

// dh/dx as given in section 8.7
EstMatrix<6, 7> nav_dh_gps(const NavState &x, const NavInputs &u) {
    const double Vg = x(2), chi = x(3), psi = x(6);
    EstMatrix<6, 7> C = EstMatrix<6, 7>::Zero();
    C.block<4, 4>(0, 0).setIdentity();
    C.row(4) << 0, 0, -std::cos(chi), Vg * std::sin(chi), 1, 0, -u.Va * std::sin(psi);
    C.row(5) << 0, 0, -std::sin(chi), -Vg * std::cos(chi), 0, 1, u.Va * std::cos(psi);
    return C;
}

// --- estimator ---
namespace {
ControlState make_state(const AttState &att, const NavState &nav, double h, double Va,
                        const Vector3d &gyro) {
    ControlState s;
    s.pn = nav(0);
    s.pe = nav(1);
    s.h = h;
    s.Va = Va;
    s.phi = att(0);
    s.theta = att(1);
    s.psi = nav(6);
    s.Vg = nav(2);
    s.chi = nav(3);
    s.p = gyro.x();
    s.q = gyro.y();
    s.r = gyro.z();
    return s;
}
} // namespace

void FixedWingEstimator::reset() {
    xhat = {};
    att.setZero();
    P_att.setZero();
    nav.setZero();
    P_nav.setZero();
    abs_pres = {};
    diff_pres = {};
    t_analog = t_gps = -1.0;
    initialised = false;
}

void FixedWingEstimator::initialise(const SensorReadings &y) {
    const EstimatorParams &k = params;
    t_analog = y.t_analog;
    t_gps = y.t_gps;

    abs_pres.tau = k.tau_abs_pres;
    diff_pres.tau = k.tau_diff_pres;
    abs_pres.reset(y.abs_pres);
    diff_pres.reset(y.diff_pres);
    const double h = h_from_pres(y.abs_pres, k.rho);
    const double Va = Va_from_pres(y.diff_pres, k.rho);

    // roll and pitch from gravity dir in the accels, eqns 8.8 and 8.9 (section 8.3)
    const Vector3d f = y.accel;
    att(0) = std::atan2(-f.y(), -f.z());
    att(1) = std::asin(std::clamp(f.x() / GRAVITY, -1.0, 1.0));
    P_att = Eigen::Vector2d::Constant(std::pow(10.0 * DEG, 2)).asDiagonal();

    // position and velocity straight from gps.
    // section 8.7 only measures gps and the wind triangle
    // (book says x_hat = 0 but that blows up cuz of 1/Vg so this just a "random" init value)
    // this is just some fake initial data
    const double Vg = y.gps_Vg, chi = y.gps_course;
    nav << y.gps_pos.x(), y.gps_pos.y(), Vg, chi, 0.0, 0.0, chi;

    StateVector<7> P0;
    P0 << 25.0, 25.0, 1.0, std::pow(5.0 * DEG, 2), 25.0, 25.0, std::pow(20.0 * DEG, 2);
    P_nav = P0.asDiagonal();

    xhat = make_state(att, nav, h, Va, y.gyro);
    initialised = true;
}

const ControlState &FixedWingEstimator::update(const SensorReadings &y) {
    if (!initialised) {
        // needs a reading and a gps to start from
        if (y.t_analog >= 0.0 && y.t_gps >= 0.0) {
            initialise(y);
        }
        return xhat;
    }

    if (y.t_analog == t_analog) {
        return xhat;
    }

    const double dt = y.t_analog - t_analog;
    t_analog = y.t_analog;
    const EstimatorParams &k = params;

    // --- pressure sensors, eqns 8.6 and 8.7 ---
    const double h = h_from_pres(abs_pres.step(y.abs_pres, dt), k.rho);
    const double Va = Va_from_pres(diff_pres.step(y.diff_pres, dt), k.rho);

    // --- attitude, section 8.6 with algorithm 2 ---
    const AttInputs ua{y.gyro.x(), y.gyro.y(), y.gyro.z(), Va};
    const EstMatrix<2, 2> Q_att = EstMatrix<2, 2>::Identity() * k.q_att * k.q_att;
    const EstMatrix<3, 3> R_accel = EstMatrix<3, 3>::Identity() * k.sigma_accel * k.sigma_accel;
    continuous_discrete_ekf(att, P_att, ua, att_f, att_df_dx, Q_att, dt, k.N,
                            std::optional<Vector3d>(y.accel), att_h, att_dh_dx, R_accel);
    att(0) = wrap_angle(att(0));

    // --- position, course, wind and heading, section 8.7 with algorithm 2 ---
    // phi and theta come from the attitude ekf
    const NavInputs un{Va, y.gyro.y(), y.gyro.z(), att(0), att(1)};

    StateVector<7> q_nav;
    q_nav << k.q_pos, k.q_pos, k.q_Vg, k.q_chi, k.q_wind, k.q_wind, k.q_psi;
    const EstMatrix<7, 7> Q_nav = q_nav.cwiseProduct(q_nav).asDiagonal();

    std::optional<StateVector<6>> y_gps;
    if (y.t_gps != t_gps) {
        t_gps = y.t_gps;
        StateVector<6> m;
        m << y.gps_pos.x(), y.gps_pos.y(), y.gps_Vg, unwrap_near(y.gps_course, nav(3)), 0.0, 0.0;
        y_gps = m;
    }

    StateVector<6> r_gps;
    r_gps << k.sigma_gps_pos, k.sigma_gps_pos, k.sigma_gps_Vg, k.sigma_gps_Vg / safe_Vg(nav(2)),
        k.sigma_wind, k.sigma_wind;
    const EstMatrix<6, 6> R_gps = r_gps.cwiseProduct(r_gps).asDiagonal();

    // prediction over dt
    continuous_discrete_ekf(nav, P_nav, un, nav_f, nav_df_dx, Q_nav, dt, k.N, y_gps, nav_h_gps,
                            nav_dh_gps, R_gps);
    nav(3) = wrap_angle(nav(3));
    nav(6) = wrap_angle(nav(6));

    xhat = make_state(att, nav, h, Va, y.gyro);
    return xhat;
}

} // namespace BSIM
