#pragma once
#include "air_system.hpp" // RHO_DEFAULT
#include "control/autopilots/autopilot.hpp"
#include "control/blocks.hpp"
#include "estimation.hpp"
#include "sensors.hpp"
#include <Eigen/Dense>

namespace BSIM {

// --- fixed wing state estimator ---
// chapter 8 from beard and mclain
//
// turns the sensor readings into "ControlState" which is what the controllers use
//
//      p, q, r  the gyros directly (ik section 8.3 lowpasses but the noise is small
//      h, Va   low passed pressure sensors inverted (eqns 8.6 and 8.7) phi, theta  2
//      pn, pe, Vg, chi, wn, we, psi 7 state gps smoothing ekf, from section 8.7
//
// alpha and beta aren't measured
//
// both filters are algorithm 2 (continuous_discrete_ekf in estimation.hpp)
using AttState = StateVector<2>; // [phi, theta]
using NavState = StateVector<7>; // [pn, pe, Vg, chi, wn, we, psi]

// inputs attitude ekf propagates with
struct AttInputs {
    double p = 0.0, q = 0.0, r = 0.0, Va = 0.0;
};

// inputs the gps smoothing ekf propagates with (attitude comes from the attitude ekf)
struct NavInputs {
    double Va = 0.0, q = 0.0, r = 0.0, phi = 0.0, theta = 0.0;
};

// --- models ---
// section 8.6, x = (phi, theta), u = (p, q, r, Va)
// f:
//  phi_dot = p + q sin(phi) tan(theta) + r cos(phi) tan(theta),
//  theta_dot = q cos(phi) - r sin(phi)
AttState att_f(const AttState &x, const AttInputs &u);
EstMatrix<2, 2> att_df_dx(const AttState &x, const AttInputs &u);
// h (what accels shld read)
// eqn 8.24 with u = Va cos(theta), v = 0, w = Va sin(theta)
Vector3d att_h(const AttState &x, const AttInputs &u);
EstMatrix<3, 2> att_dh_dx(const AttState &x, const AttInputs &u);

// section 8.7, x = (pn, pe, Vg, chi, wn, we, psi), u = (Va, q, r, phi, theta)
// f:
//  gamma = 0 kinematics,
//  Vg_dot from differentiating eqn 7.21,
//  chi_dot from eqn 5.15,
//  constant wind and psi_dot from eqn 8.25
NavState nav_f(const NavState &x, const NavInputs &u);
EstMatrix<7, 7> nav_df_dx(const NavState &x, const NavInputs &u);
// h: gps [pn, pe, Vg, chi] + the wind triangle pseudo measurements [y_wind_n, y_wind_e]
StateVector<6> nav_h_gps(const NavState &x, const NavInputs &u);
EstMatrix<6, 7> nav_dh_gps(const NavState &x, const NavInputs &u);

// --- tuning ---
struct EstimatorParams {
    double rho = RHO_DEFAULT; // density used to invert the pressure sensors
    int N = 2;                // euler steps per sample in the prediction

    // pressure low pass time constants
    double tau_abs_pres = 0.2;
    double tau_diff_pres = 0.1;

    // attitude ekf
    // (Q/R defaults tuned w test_autopilots_fly_on_estimate, thats claude unfortunately)
    double q_att = 0.5 * DEG;
    double sigma_accel = 4.0;

    // gps smoothing ekf process noise stds (per sqrt(s))
    double q_pos = 0.1, q_Vg = 0.5, q_chi = 2.0 * DEG, q_wind = 0.05, q_psi = 2.0 * DEG;
    // measurement noise stds (the gps course std comes from sigma_gps_Vg / Vg, like eqn 7.24)
    double sigma_gps_pos = 2.0, sigma_gps_Vg = 0.1;
    double sigma_wind = 0.5; // wind triangle pseudo measurement
};

struct FixedWingEstimator {
    EstimatorParams params;
    ControlState xhat; // latest estimate

    AttState att = AttState::Zero();
    EstMatrix<2, 2> P_att = EstMatrix<2, 2>::Zero();
    NavState nav = NavState::Zero();
    EstMatrix<7, 7> P_nav = EstMatrix<7, 7>::Zero();

    LowPass abs_pres, diff_pres;

    // last used sample times for each group
    double t_analog = -1.0, t_gps = -1.0;
    bool initialised = false;

    // runs one step if there's a new analog sample
    const ControlState &update(const SensorReadings &y);

    bool ready() const { return initialised; }

    void reset();

private:
    void initialise(const SensorReadings &y);
};

} // namespace BSIM
