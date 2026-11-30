#include "atmosphere.hpp"
#include "body_system.hpp"
#include "control/autopilots/autopilot.hpp"
#include "control/autopilots/lateral_autopilot.hpp"
#include "control/autopilots/longitudinal_autopilot.hpp"
#include "control/blocks.hpp"
#include "control/estimator.hpp"
#include "control/scvx/scvx.hpp"
#include "control/solvers/conic.hpp"
#include "control/solvers/problem_builder.hpp"
#include "craft.hpp"
#include "dynamics.hpp"
#include "force_models/fixed_wing_model.hpp"
#include "force_models/tvc_model.hpp"
#include "frames.hpp"
#include "sensors.hpp"
#include "tables.hpp"
#include "trim.hpp"
#include "world.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <numbers>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

// moving forward i'm having claude generate the tests, in the interest of time
// however, i do go through the tests, and some of them are my own suggestions
static int g_checks = 0;
static int g_failures = 0;

// these i had claude generate for me
#define CHECK(cond)                                                                                \
    do {                                                                                           \
        ++g_checks;                                                                                \
        if (!(cond)) {                                                                             \
            ++g_failures;                                                                          \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                            \
        }                                                                                          \
    } while (0)

#define CHECK_NEAR(a, b, tol)                                                                      \
    do {                                                                                           \
        ++g_checks;                                                                                \
        const double a_ = (a), b_ = (b);                                                           \
        if (!(std::abs(a_ - b_) <= (tol))) {                                                       \
            ++g_failures;                                                                          \
            std::printf("FAIL %s:%d: %s = %.17g, expected %.17g\n", __FILE__, __LINE__, #a, a_,    \
                        b_);                                                                       \
        }                                                                                          \
    } while (0)

#define CHECK_VEC_NEAR(a, b, tol)                                                                  \
    do {                                                                                           \
        ++g_checks;                                                                                \
        const Eigen::Vector3d a_ = (a), b_ = (b);                                                  \
        if (!((a_ - b_).norm() <= (tol))) {                                                        \
            ++g_failures;                                                                          \
            std::printf("FAIL %s:%d: %s = [%.12g %.12g %.12g], expected [%.12g %.12g %.12g]\n",    \
                        __FILE__, __LINE__, #a, a_.x(), a_.y(), a_.z(), b_.x(), b_.y(), b_.z());   \
        }                                                                                          \
    } while (0)

constexpr double pi = std::numbers::pi;

// the full inertia matrix from the packed [Jx, Jy, Jz, Jxz]
// with Jxy = Jyz = 0 from symmetry about the x-z plane
static Eigen::Matrix3d inertia_matrix(const Eigen::Vector4d &J) {
    Eigen::Matrix3d M;
    M << J(0), 0, -J(3), 0, J(1), 0, -J(3), 0, J(2);
    return M;
}

// a body with the zagi's mass properties whose forces and moments are set by each test
// (no gravity unless a test adds it)
struct TestBody : BSIM::Body {
    std::function<Eigen::Vector3d(const BSIM::Body &, const BSIM::AircraftState &)> get_forces;
    std::function<Eigen::Vector3d(const BSIM::Body &, const BSIM::AircraftState &)> get_moments;

    TestBody() {
        m = 1.56;
        J << 0.1147, 0.0576, 0.1712, 0.0015;
    }

    BSIM::Wrench wrench(const BSIM::AircraftState &x, const BSIM::AirState &) const override {
        BSIM::Wrench w;
        if (get_forces)
            w.F = get_forces(*this, x);
        if (get_moments)
            w.M = get_moments(*this, x);
        return w;
    }
};

// a system holding one zagi at rest, level, at the origin
// tests read and write the body through *sys.bodies[0]
static BSIM::UAVBodySystem make_zagi_system() {
    BSIM::UAVBodySystem sys;
    sys.bodies.push_back(std::make_unique<TestBody>());
    return sys;
}

// the test body inside a system made by make_zagi_system
static TestBody &test_body(BSIM::UAVBodySystem &sys) {
    return static_cast<TestBody &>(*sys.bodies[0]);
}

// ---- frames (euler) ----
static void test_rotation_is_orthonormal() {
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> ang(-pi, pi);
    double worst_orth = 0.0, worst_det = 0.0;
    for (int i = 0; i < 1000; ++i) {
        const Eigen::Matrix3d R = BSIM::rotation_euler(ang(rng), ang(rng) / 2.0, ang(rng));
        worst_orth = std::max(worst_orth, (R * R.transpose() - Eigen::Matrix3d::Identity()).norm());
        worst_det = std::max(worst_det, std::abs(R.determinant() - 1.0));
    }
    CHECK_NEAR(worst_orth, 0.0, 1e-12);
    CHECK_NEAR(worst_det, 0.0, 1e-12);
}

// rotation_euler() is R_v^b (NED -> body) so the body axes in NED are the columns of the transpose
static void test_rotation_sign_conventions() {
    const Eigen::Vector3d nose = BSIM::rotation_euler(0, 0, pi / 2).transpose().col(0);
    CHECK_VEC_NEAR(nose, Eigen::Vector3d(0, 1, 0), 1e-12); // psi = 90 deg means nose points east

    const Eigen::Vector3d nose_pitched = BSIM::rotation_euler(0, pi / 6, 0).transpose().col(0);
    CHECK(nose_pitched.z() < 0.0); // theta > 0 means nose up (NED d is down)

    const Eigen::Vector3d right_wing = BSIM::rotation_euler(pi / 6, 0, 0).transpose().col(1);
    CHECK(right_wing.z() > 0.0); // phi > 0 meaning the right wing down
}

// at phi = theta = 0 the Euler rates equal the body rates
static void test_euler_rates_identity_when_level() {
    const Eigen::Matrix3d E = BSIM::body_rates_to_euler_rates(0.0, 0.0);
    CHECK_NEAR((E - Eigen::Matrix3d::Identity()).norm(), 0.0, 1e-15);
}

// ---- frames (quaternion) ----
// rotation(e) is R_b^v, so for the same attitude it has to be the transpose of eqn 2.5
static void test_quat_rotation_matches_euler() {
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> ang(-pi, pi);
    double worst = 0.0;
    for (int i = 0; i < 1000; ++i) {
        const double phi = ang(rng), theta = ang(rng) / 2.0, psi = ang(rng);
        const Eigen::Matrix3d R_q = BSIM::rotation(BSIM::euler_to_quat(phi, theta, psi));
        const Eigen::Matrix3d R_e = BSIM::rotation_euler(phi, theta, psi).transpose();
        worst = std::max(worst, (R_q - R_e).norm());
    }
    CHECK_NEAR(worst, 0.0, 1e-12);
}

// euler -> quat -> euler gives back the same angles (away from theta = +-90 deg)
static void test_quat_euler_round_trip() {
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> ang(-pi, pi);
    double worst = 0.0;
    for (int i = 0; i < 1000; ++i) {
        const Eigen::Vector3d euler(ang(rng), 0.99 * ang(rng) / 2.0, ang(rng));
        const Eigen::Vector3d back =
            BSIM::quat_to_euler(BSIM::euler_to_quat(euler.x(), euler.y(), euler.z()));
        worst = std::max(worst, (back - euler).norm());
    }
    CHECK_NEAR(worst, 0.0, 1e-9);
}

// quat_rate (B.5) has to agree with eqn 3.16: moving the euler angles at the 3.16 rates should
// move the quaternion at quat_rate (central difference)
static void test_quat_rate_matches_euler_rates() {
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> ang(-pi, pi);
    std::uniform_real_distribution<double> rate(-2.0, 2.0);
    double worst = 0.0;
    for (int i = 0; i < 1000; ++i) {
        const Eigen::Vector3d euler(ang(rng), 0.8 * ang(rng) / 2.0, ang(rng));
        const Eigen::Vector3d w(rate(rng), rate(rng), rate(rng));
        const Eigen::Vector3d euler_dot = BSIM::body_rates_to_euler_rates(euler.x(), euler.y()) * w;

        const double h = 1e-6;
        const Eigen::Vector3d ep = euler + h * euler_dot, em = euler - h * euler_dot;
        const Eigen::Vector4d fd = (BSIM::euler_to_quat(ep.x(), ep.y(), ep.z()) -
                                    BSIM::euler_to_quat(em.x(), em.y(), em.z())) /
                                   (2.0 * h);
        const Eigen::Vector4d e = BSIM::euler_to_quat(euler.x(), euler.y(), euler.z());
        worst = std::max(worst, (fd - BSIM::quat_rate(e, w)).norm());
    }
    CHECK_NEAR(worst, 0.0, 1e-8);
}

// ---- dynamics ----
// if u have zero body rates, v_dot = f / m
static void test_constant_force_gives_linear_velocity() {
    auto sys = make_zagi_system();
    const double a = 2.0;
    test_body(sys).get_forces = [a](const BSIM::Body &body, const BSIM::AircraftState &) {
        return Eigen::Vector3d(body.m * a, 0, 0);
    };

    const double dt = 1e-3;
    for (int i = 0; i < 1000; ++i)
        sys.step(dt);

    const BSIM::Body &b = *sys.bodies[0];
    CHECK_VEC_NEAR(b.state.vel(), Eigen::Vector3d(a * 1.0, 0, 0), 1e-12); // u = a t after 1 s
    CHECK_NEAR(b.state.pos().x(), 0.5 * a, 1e-9); // x = a t^2 / 2 (rk4 is exact for this)
    CHECK_NEAR(b.state.pos().y(), 0.0, 1e-15);
    CHECK_NEAR(b.state.pos().z(), 0.0, 1e-15);
}

// position rates are R_b^v [u v w]^T, and its yawed 90 deg and flying forward
// along the body x axis, the craft must move east
static void test_yawed_forward_flight_moves_east() {
    auto sys = make_zagi_system();
    BSIM::Body &b = *sys.bodies[0];
    b.state.quat() = BSIM::euler_to_quat(0, 0, pi / 2);
    b.state.vel() = Eigen::Vector3d(10.0, 0, 0);

    const double dt = 1e-3;
    for (int i = 0; i < 1000; ++i)
        sys.step(dt);

    CHECK_VEC_NEAR(b.state.pos(), Eigen::Vector3d(0, 10.0, 0), 1e-9); // 10 m east after 1 s
}

// if you start from rest the gyro terms should vanish, so w_dot = J^-1*tau.
// this checks gamma, gamma_3, gamma_4, gamma_8 (eqn. 3.13) and the 1/Jy term against
// J.inverse()
static void test_angular_accel_from_rest_matches_Jinv() {
    auto sys = make_zagi_system();
    const BSIM::Body &b = *sys.bodies[0];
    const Eigen::Vector3d moment(0.3, -0.2, 0.1);

    const BSIM::StateVector<13> x_dot =
        sys.derivatives(b, b.state, Eigen::Vector3d::Zero(), moment);

    const Eigen::Vector3d expected = inertia_matrix(b.J).inverse() * moment;
    CHECK_VEC_NEAR(x_dot.segment<3>(BSIM::IDX::RATES), expected, 1e-12);
}

// eqn 3.10 is J * w_dot = m - w x (J*w).
// with no applied moment w_dot should equal J^-1 (-w x J*w).
// this checks gamma_1, gamma_2, gamma_5, gamma_6, gamma_7 (eqn. 3.13)
static void test_gyroscopic_terms_match_vector_form() {
    auto sys = make_zagi_system();
    BSIM::Body &b = *sys.bodies[0];
    const Eigen::Vector3d w0(0.5, -0.3, 0.8);
    b.state.rates() = w0;

    const BSIM::StateVector<13> x_dot =
        sys.derivatives(b, b.state, Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero());

    const Eigen::Matrix3d J = inertia_matrix(b.J);
    const Eigen::Vector3d expected = J.inverse() * (-w0.cross(J * w0));
    CHECK_VEC_NEAR(x_dot.segment<3>(BSIM::IDX::RATES), expected, 1e-12);
}

// v_dot = -w x v (eqn 3.15) with no forces
static void test_coriolis_term_matches_vector_form() {
    auto sys = make_zagi_system();
    BSIM::Body &b = *sys.bodies[0];
    const Eigen::Vector3d w0(0.5, -0.3, 0.8), v0(12.0, 1.0, -2.0);
    b.state.rates() = w0;
    b.state.vel() = v0;

    const BSIM::StateVector<13> x_dot =
        sys.derivatives(b, b.state, Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero());

    CHECK_VEC_NEAR(x_dot.segment<3>(BSIM::IDX::VEL), -w0.cross(v0), 1e-12);
}

// with Jxz 0 a pure roll moment shouldn't give any yaw rates
static void test_roll_yaw_coupling() {
    for (const double Jxz : {0.0, 0.0015}) {
        auto sys = make_zagi_system();
        TestBody &b = test_body(sys);
        b.J.w() = Jxz;
        b.get_moments = [](const BSIM::Body &, const BSIM::AircraftState &) {
            return Eigen::Vector3d(0.1, 0, 0);
        };

        for (int i = 0; i < 100; ++i)
            sys.step(1e-3);

        if (Jxz == 0.0)
            CHECK(b.state.rates().z() == 0.0);
        else
            CHECK(std::abs(b.state.rates().z()) > 1e-6);
    }
}

// a torque free body keeps its rotational energy 1/2 w^T J w and the size of its angular momentum
// |J w|, so this checks the gyro terms and the rk4 together over a long run
static void test_torque_free_conserves_energy_and_momentum() {
    auto sys = make_zagi_system();
    BSIM::Body &b = *sys.bodies[0];
    b.state.rates() = Eigen::Vector3d(0.5, -0.3, 0.8);

    const Eigen::Matrix3d J = inertia_matrix(b.J);
    auto energy = [&J](const Eigen::Vector3d &w) { return 0.5 * w.dot(J * w); };
    const double E0 = energy(b.state.rates()), H0 = (J * b.state.rates()).norm();

    for (int i = 0; i < 10000; ++i)
        sys.step(1e-3);

    CHECK_NEAR(energy(b.state.rates()) / E0, 1.0, 1e-9);
    CHECK_NEAR((J * b.state.rates()).norm() / H0, 1.0, 1e-9);
}

// the attitude quaternion stays unit length while tumbling
static void test_quat_stays_unit() {
    auto sys = make_zagi_system();
    BSIM::Body &b = *sys.bodies[0];
    b.state.rates() = Eigen::Vector3d(1.0, -2.0, 0.5);

    for (int i = 0; i < 5000; ++i)
        sys.step(1e-2);

    CHECK_NEAR(b.state.quat().norm(), 1.0, 1e-12);
}

// the whole point of the quaternions, pitching straight up through theta = 90 deg (where 3.16
// blows up) has to work. with only q nonzero the gyro terms are all zero so q stays constant,
// and after pi/2 seconds at 1 rad/s the nose points straight up (-d in NED)
static void test_pitch_through_vertical() {
    auto sys = make_zagi_system();
    BSIM::Body &b = *sys.bodies[0];
    b.state.rates() = Eigen::Vector3d(0, 1.0, 0);

    const int n = 1000;
    const double dt = (pi / 2.0) / n;
    for (int i = 0; i < n; ++i)
        sys.step(dt);

    const Eigen::Vector3d nose = BSIM::rotation(b.state.quat()).col(0);
    CHECK_VEC_NEAR(nose, Eigen::Vector3d(0, 0, -1), 1e-9);

    // and keep going past vertical, it should end up upside down facing south after pi seconds
    for (int i = 0; i < n; ++i)
        sys.step(dt);

    const Eigen::Vector3d nose_over = BSIM::rotation(b.state.quat()).col(0);
    CHECK_VEC_NEAR(nose_over, Eigen::Vector3d(-1, 0, 0), 1e-9);
}

// ---- bodies ----
// with no keyboard input the drone only feels gravity, straight down the body z axis when level
// and along -x when pitched straight up
static void test_drone_gravity_only() {
    const BSIM::Drone d;

    const BSIM::Wrench level = d.wrench(BSIM::AircraftState(), {});
    CHECK_VEC_NEAR(level.F, Eigen::Vector3d(0, 0, d.m * 9.81), 1e-12);
    CHECK_VEC_NEAR(level.M, Eigen::Vector3d::Zero(), 1e-15);

    BSIM::AircraftState pitched;
    pitched.quat() = BSIM::euler_to_quat(0, pi / 2, 0);
    CHECK_VEC_NEAR(d.wrench(pitched, {}).F, Eigen::Vector3d(-d.m * 9.81, 0, 0), 1e-12);
}

// ---- fixed wing force models ----
// air data in still air with the body level, so the ground velocity is the air velocity
static BSIM::AirData still_air_data(const Eigen::Vector3d &vel_b) {
    return BSIM::air_data(vel_b, Eigen::Vector4d(1, 0, 0, 0), BSIM::AirState());
}

// forward along x gives no alpha or beta, tilting the velocity down body z gives alpha, and at rest
// everything is 0 (not nan)
static void test_air_data() {
    const BSIM::AirData fwd = still_air_data(Eigen::Vector3d(10, 0, 0));
    CHECK_NEAR(fwd.Va, 10.0, 1e-12);
    CHECK_NEAR(fwd.alpha, 0.0, 1e-15);
    CHECK_NEAR(fwd.beta, 0.0, 1e-15);

    const BSIM::AirData pitched = still_air_data(Eigen::Vector3d(10, 0, 10 * std::tan(0.1)));
    CHECK_NEAR(pitched.alpha, 0.1, 1e-12);

    const BSIM::AirData slipping = still_air_data(Eigen::Vector3d(10, 10 * std::tan(0.2), 0));
    CHECK_NEAR(slipping.beta, 0.2, 1e-12);

    const BSIM::AirData rest = still_air_data(Eigen::Vector3d::Zero());
    CHECK(rest.Va == 0.0 && rest.alpha == 0.0 && rest.beta == 0.0);
}

// well below stall the blended lift is the linear lift, past stall it drops off
static void test_lift_stall() {
    const BSIM::FixedWingParams p = BSIM::generate_zagi_flying_wing().params;

    for (const double alpha : {-0.1, 0.0, 0.05, 0.15})
        CHECK_NEAR(BSIM::lift_coefficient(p, alpha), p.CL0 + p.CL_alpha * alpha, 1e-6);

    CHECK(BSIM::lift_coefficient(p, 0.7) < BSIM::lift_coefficient(p, 0.3));
}

// well below stall the blended drag is the polar, well past stall it's the flat plate drag
static void test_drag_stall() {
    const BSIM::FixedWingParams p = BSIM::generate_zagi_flying_wing().params;
    const double AR = p.b * p.b / p.S;

    for (const double alpha : {-0.1, 0.0, 0.05, 0.15}) {
        const double CL = p.CL0 + p.CL_alpha * alpha;
        CHECK_NEAR(BSIM::drag_coefficient(p, alpha), p.CD_p + CL * CL / (pi * p.e * AR), 1e-6);
    }

    for (const double alpha : {-1.2, 1.2, pi / 2}) {
        const double s = std::sin(alpha);
        CHECK_NEAR(BSIM::drag_coefficient(p, alpha), 2.0 * s * s * std::abs(s), 1e-6);
    }
}

// longitudinal force at q = de = 0 has to be lift and drag rotated by alpha
static void test_longitudinal_is_rotated_lift_drag() {
    const BSIM::FixedWingParams p = BSIM::generate_zagi_flying_wing().params;
    const double alpha = 0.12;
    const BSIM::AirData air{15.0, alpha, 0.0};

    const double qbar_S = 0.5 * air.rho * air.Va * air.Va * p.S;
    const double L = qbar_S * BSIM::lift_coefficient(p, alpha);
    const double D = qbar_S * BSIM::drag_coefficient(p, alpha);

    const BSIM::Wrench w = BSIM::longitudinal_aero(p, air, 0.0, 0.0);
    CHECK_NEAR(w.F.x(), -D * std::cos(alpha) + L * std::sin(alpha), 1e-12);
    CHECK_NEAR(w.F.z(), -D * std::sin(alpha) - L * std::cos(alpha), 1e-12);
    CHECK(w.F.z() < 0.0); // lift points up (-d)
}

// cm_alpha < 0 so more alpha should pitch the nose back down (static stability)
static void test_pitch_stability() {
    const BSIM::FixedWingParams p = BSIM::generate_zagi_flying_wing().params;
    const double m0 = BSIM::longitudinal_aero(p, {15.0, 0.0, 0.0}, 0.0, 0.0).M.y();
    const double m1 = BSIM::longitudinal_aero(p, {15.0, 0.1, 0.0}, 0.0, 0.0).M.y();
    CHECK(m1 < m0);
}

// with no sideslip, roll or yaw rate, aileron or rudder there's nothing lateral
static void test_lateral_symmetry() {
    const BSIM::FixedWingParams p = BSIM::generate_zagi_flying_wing().params;
    const BSIM::Wrench w =
        BSIM::lateral_aero(p, {15.0, 0.1, 0.0}, Eigen::Vector3d(0, 0.3, 0), 0, 0);
    CHECK_VEC_NEAR(w.F, Eigen::Vector3d::Zero(), 1e-15);
    CHECK_VEC_NEAR(w.M, Eigen::Vector3d::Zero(), 1e-15);
}

// static thrust is 1/2 rho S_prop C_prop k_motor^2 dt^2 and it hits zero when Va = k_motor dt
static void test_propulsion() {
    const BSIM::FixedWingParams p = BSIM::generate_zagi_flying_wing().params;
    const BSIM::AirData rest{0.0, 0.0, 0.0};
    CHECK_NEAR(BSIM::propulsion(p, rest, 1.0).F.x(),
               0.5 * rest.rho * p.S_prop * p.C_prop * p.k_motor * p.k_motor, 1e-12);
    CHECK_NEAR(BSIM::propulsion(p, {0.5 * p.k_motor, 0.0, 0.0}, 0.5).F.x(), 0.0, 1e-12);
}

// at rest (even spinning) the zagi only feels gravity, and nothing is nan
static void test_zagi_at_rest_is_gravity_only() {
    BSIM::FixedWing zagi = BSIM::generate_zagi_flying_wing();
    zagi.state.rates() = Eigen::Vector3d(1.0, -0.5, 0.3);
    zagi.controls = {0.1, -0.1, 0.0, 0.0};

    const BSIM::Wrench w = zagi.wrench(zagi.state, {});
    CHECK_VEC_NEAR(w.F, Eigen::Vector3d(0, 0, zagi.m * 9.81), 1e-12);
    CHECK_VEC_NEAR(w.M, Eigen::Vector3d::Zero(), 1e-12);
}

// flying it through the rk4 for a few seconds shouldn't blow up
static void test_zagi_flies_without_nan() {
    BSIM::UAVBodySystem sys;
    auto zagi = std::make_unique<BSIM::FixedWing>(BSIM::generate_zagi_flying_wing());
    zagi->state.vel() = Eigen::Vector3d(15.0, 0, 0);
    zagi->controls.dt = 0.8;
    BSIM::FixedWing &b = *zagi;
    sys.bodies.push_back(std::move(zagi));

    for (int i = 0; i < 3000; ++i)
        sys.step(1e-3);

    CHECK(b.state.state.allFinite());
}

// ---- wind ----
// the wind is taken off the ground velocity, steady wind rotated into the body and gusts as they
// are
static void test_air_data_with_wind() {
    // flying north at 10 m/s ground speed into a 5 m/s headwind (wind blowing south) is 15 m/s
    // airspeed
    BSIM::AirState head;
    head.wind_i = Eigen::Vector3d(-5, 0, 0);
    const Eigen::Vector4d level(1, 0, 0, 0);
    CHECK_NEAR(BSIM::air_data(Eigen::Vector3d(10, 0, 0), level, head).Va, 15.0, 1e-12);

    // yawed 90 deg (nose east) the same wind comes from the left (north), so relative to the air
    // the body is slipping left (v_r < 0) and beta < 0
    const Eigen::Vector4d east = BSIM::euler_to_quat(0, 0, pi / 2);
    const BSIM::AirData cross = BSIM::air_data(Eigen::Vector3d(10, 0, 0), east, head);
    CHECK_NEAR(cross.Va, std::sqrt(125.0), 1e-12);
    CHECK_NEAR(cross.beta, -std::atan2(5.0, 10.0), 1e-12);

    // an upward gust in body z (w_g < 0) gives the wing more alpha
    BSIM::AirState gust;
    gust.gust_b = Eigen::Vector3d(0, 0, -1.0);
    CHECK_NEAR(BSIM::air_data(Eigen::Vector3d(10, 0, 0), level, gust).alpha, std::atan2(1.0, 10.0),
               1e-12);

    // density is passed straight through
    BSIM::AirState thin;
    thin.rho = 1.0;
    CHECK_NEAR(BSIM::air_data(Eigen::Vector3d(10, 0, 0), level, thin).rho, 1.0, 0.0);
}

// the standard deviation of each gust channel over a long run
static Eigen::Vector3d gust_std(double Va, double dt, double T) {
    BSIM::DrydenGust g;
    std::mt19937 rng(1);
    const int n = static_cast<int>(T / dt);
    Eigen::Vector3d sum = Eigen::Vector3d::Zero(), sum_sq = Eigen::Vector3d::Zero();
    for (int i = 0; i < n; ++i) {
        const Eigen::Vector3d x = g.step(Va, dt, rng);
        sum += x;
        sum_sq += x.cwiseProduct(x);
    }
    const Eigen::Vector3d mean = sum / n;
    return (sum_sq / n - mean.cwiseProduct(mean)).cwiseSqrt();
}

// the dryden filters are normalised so each gust comes out with rms sigma, and the sqrt(dt) noise
// scaling means that doesn't change with the step size
// (10000 s is about 1000 correlation times for u, so the estimate is good to a few percent)
static void test_dryden_gust_rms() {
    const BSIM::DrydenParams p;
    const Eigen::Vector3d sigma(p.sigma_u, p.sigma_v, p.sigma_w);
    for (const double dt : {0.02, 0.01})
        CHECK_VEC_NEAR(gust_std(20.0, dt, 10000.0).cwiseQuotient(sigma), Eigen::Vector3d::Ones(),
                       0.08);
}

// with turbulence off and no wind the world has to fly the exact same trajectory as the bodies
// stepping on their own
static void test_world_calm_matches_body_system() {
    auto make_zagi = []() {
        auto z = std::make_unique<BSIM::FixedWing>(BSIM::generate_zagi_flying_wing());
        z->state.vel() = Eigen::Vector3d(15.0, 0, 0);
        z->controls = {-0.1, 0.02, 0.0, 0.8};
        return z;
    };

    BSIM::UAVBodySystem sys;
    sys.bodies.push_back(make_zagi());
    BSIM::World world;
    world.atmosphere.turbulence = false;
    world.bodies.bodies.push_back(make_zagi());

    for (int i = 0; i < 2000; ++i) {
        sys.step(1e-3);
        world.step(1e-3);
    }

    CHECK((sys.bodies[0]->state.state - world.bodies.bodies[0]->state.state).norm() == 0.0);
}

// with turbulence on the world still flies without nans, and actually gets bumped around
static void test_world_turbulent_flight() {
    BSIM::World world;
    auto zagi = std::make_unique<BSIM::FixedWing>(BSIM::generate_zagi_flying_wing());
    zagi->state.vel() = Eigen::Vector3d(15.0, 0, 0);
    zagi->controls.dt = 0.8;
    BSIM::FixedWing &b = *zagi;
    world.bodies.bodies.push_back(std::move(zagi));

    for (int i = 0; i < 3000; ++i)
        world.step(1e-3);

    CHECK(b.state.state.allFinite());
    CHECK(b.air.gust_b.norm() > 0.0);
}

// ---- sensors ----
// all the noise and biases off so the readings should be exactly the truth
static BSIM::SensorParams ideal_sensors() {
    BSIM::SensorParams p;
    p.sigma_gyro = p.sigma_accel = p.sigma_abs_pres = p.sigma_diff_pres = p.sigma_mag = 0.0;
    p.beta_abs_pres = p.beta_diff_pres = p.beta_mag = 0.0;
    p.sigma_gps = Eigen::Vector3d::Zero();
    p.sigma_gps_V = 0.0;
    return p;
}

// mean and std of a stream of samples
struct Stats {
    double sum = 0.0, sum_sq = 0.0;
    int n = 0;
    void add(double x) {
        sum += x;
        sum_sq += x * x;
        ++n;
    }
    double mean() const { return sum / n; }
    double std() const { return std::sqrt(sum_sq / n - mean() * mean()); }
};

// 7.3 (forces) needs to give the same specific force as 7.1 (state derivatives)
// this js uses a zagi with some bank, pitch, and rotation with some sideslip
static void test_specific_force_matches_state_derivatives() {
    BSIM::FixedWing zagi = BSIM::generate_zagi_flying_wing();
    zagi.state.quat() = BSIM::euler_to_quat(0.4, 0.15, -0.7);
    zagi.state.vel() = Eigen::Vector3d(17.0, 1.5, 1.2);
    zagi.state.rates() = Eigen::Vector3d(0.3, -0.2, 0.15);
    zagi.controls = {-0.1, 0.05, 0.0, 0.8};

    const BSIM::AircraftState &x = zagi.state;
    const BSIM::Wrench w = zagi.wrench(x, {});
    BSIM::UAVBodySystem sys;
    const BSIM::StateVector<13> x_dot = sys.derivatives(zagi, x, w.F, w.M);

    const double u = x.vel().x(), v = x.vel().y(), wv = x.vel().z();
    const double p = x.rates().x(), q = x.rates().y(), r = x.rates().z();
    const Eigen::Vector3d euler = BSIM::quat_to_euler(x.quat());
    const double phi = euler.x(), theta = euler.y(), g = BSIM::GRAVITY;

    // eqn 7.1 without the noise
    const Eigen::Vector3d a(
        x_dot(BSIM::VEL) + q * wv - r * v + g * std::sin(theta),
        x_dot(BSIM::VEL + 1) + r * u - p * wv - g * std::cos(theta) * std::sin(phi),
        x_dot(BSIM::VEL + 2) + p * v - q * u - g * std::cos(theta) * std::cos(phi));

    CHECK_VEC_NEAR(BSIM::specific_force(w, zagi.m, x.quat()), a, 1e-10);
}

// in free fall the accelerometer shld read nothing, but if it's held up against gravity it should
// read -g on the axis pointing down
static void test_specific_force_free_fall_and_hover() {
    BSIM::Drone d;
    const Eigen::Vector4d level(1, 0, 0, 0);
    CHECK_VEC_NEAR(BSIM::specific_force(BSIM::gravity(d.m, level), d.m, level),
                   Eigen::Vector3d::Zero(), 1e-12);

    // zero net force (eg sitting on a table) is the same reading for any attitude, -R^T [0 0 g]
    const Eigen::Vector4d tilted = BSIM::euler_to_quat(0.3, -0.2, 1.0);
    const Eigen::Vector3d expect =
        -BSIM::rotation(tilted).transpose() * Eigen::Vector3d(0, 0, 9.81);
    CHECK_VEC_NEAR(BSIM::specific_force(BSIM::Wrench(), d.m, tilted), expect, 1e-12);
    CHECK_VEC_NEAR(BSIM::specific_force(BSIM::Wrench(), d.m, level), Eigen::Vector3d(0, 0, -9.81),
                   1e-12);
}

// simple calcs for what the pressure should be given airspeed, rho and alt
static void test_pressure_models() {
    CHECK_NEAR(BSIM::abs_pressure(1.2682, 100.0), 1.2682 * 9.81 * 100.0, 1e-9);
    CHECK_NEAR(BSIM::abs_pressure(1.2682, 0.0), 0.0, 0.0);
    CHECK_NEAR(BSIM::diff_pressure(1.2682, 20.0), 0.5 * 1.2682 * 400.0, 1e-9);
}

// rotating provo's magnetic field (7.4) into the body and tilt compensating it has to give back
// psi - declination for any roll and pitch
static void test_magnetic_heading_tilt_compensation() {
    const Eigen::Vector3d m_i(21053.0, 4520.0, 47689.0); // nT, north east down
    const double declination = std::atan2(m_i.y(), m_i.x());
    CHECK_NEAR(declination, 12.12 * BSIM::DEG, 0.01 * BSIM::DEG);

    std::mt19937 rng(3);
    std::uniform_real_distribution<double> angle(-1.2, 1.2);
    // check over a couple different tilt angles
    for (int i = 0; i < 50; ++i) {
        const double phi = angle(rng), theta = angle(rng), psi = 2.5 * angle(rng);
        const Eigen::Vector3d m_b =
            BSIM::rotation(BSIM::euler_to_quat(phi, theta, psi)).transpose() * m_i;
        const double psi_m = BSIM::magnetic_heading(m_b, phi, theta);
        CHECK_NEAR(BSIM::wrap_angle(psi_m + declination - psi), 0.0, 1e-12);
    }
}

// the gauss-markov process should settle to sigma / sqrt(1 - e^(-2*k*Ts)), and with table 7.2 that
// should be the 4.7 m and 9.2 m bias sizes from 7.5.2 (the book quotes 9.4 m for altitude)
static void test_gauss_markov() {
    CHECK_NEAR(BSIM::gauss_markov_std(1.0 / 1100.0, 1.0, 0.21), 4.7, 0.3);
    CHECK_NEAR(BSIM::gauss_markov_std(1.0 / 1100.0, 1.0, 0.40), 9.4, 0.05);

    // a shorter time constant  (rather than 1100s xD) so a long run covers lots of correlation
    // times
    const double k = 0.1, Ts = 1.0, sigma = 0.4;
    std::mt19937 rng(5);
    Stats s;
    double nu = 0.0;
    for (int i = 0; i < 200000; ++i) {
        nu = BSIM::gauss_markov(nu, k, Ts, sigma, rng);
        s.add(nu);
    }
    CHECK_NEAR(s.std() / BSIM::gauss_markov_std(k, Ts, sigma), 1.0, 0.03);
    CHECK_NEAR(s.mean(), 0.0, 0.1);
}

static void test_ground_speed_course() {
    const Eigen::Vector2d east = BSIM::ground_speed_course(Eigen::Vector3d(0, 15, -2));
    CHECK_NEAR(east.x(), 15.0, 1e-12); // climbing doesn't count
    CHECK_NEAR(east.y(), pi / 2, 1e-12);
    const Eigen::Vector2d sw = BSIM::ground_speed_course(Eigen::Vector3d(-3, -4, 0));
    CHECK_NEAR(sw.x(), 5.0, 1e-12);
    CHECK_NEAR(sw.y(), std::atan2(-4.0, -3.0), 1e-12);
}

// a zagi with an empty sensor object in the world
static BSIM::FixedWing &add_zagi(BSIM::World &world, const BSIM::SensorParams &params) {
    auto zagi = std::make_unique<BSIM::FixedWing>(BSIM::generate_zagi_flying_wing());
    zagi->state.pos() = Eigen::Vector3d(10, -5, -30);
    zagi->state.quat() = BSIM::euler_to_quat(0.2, 0.05, pi / 2); // nose east
    zagi->state.vel() = Eigen::Vector3d(15.0, 0.5, 1.0);
    zagi->controls = {-0.1, 0.0, 0.0, 0.8};
    zagi->sensors.params = params;
    BSIM::FixedWing &b = *zagi;
    world.bodies.bodies.push_back(std::move(zagi));
    return b;
}

// with the noise off every reading should be the model applied to the true state
static void test_ideal_sensors_read_truth() {
    BSIM::World world;
    world.atmosphere.turbulence = false;
    world.atmosphere.wind_i = Eigen::Vector3d(-3, 2, 0);
    BSIM::FixedWing &b = add_zagi(world, ideal_sensors());

    world.step(0.01);

    const BSIM::AircraftState &x = b.state;
    const BSIM::SensorReadings &y = b.sensors.y;
    CHECK_VEC_NEAR(y.gyro, x.rates(), 1e-15);
    CHECK_VEC_NEAR(y.accel, BSIM::specific_force(b.wrench(x, b.air), b.m, x.quat()), 1e-12);
    CHECK_NEAR(y.abs_pres, b.air.rho * 9.81 * -x.pos().z(), 1e-9);
    const double Va = BSIM::air_data(x.vel(), x.quat(), b.air).Va;
    CHECK_NEAR(y.diff_pres, 0.5 * b.air.rho * Va * Va, 1e-9);
    CHECK_NEAR(y.compass, BSIM::quat_to_euler(x.quat()).z(), 1e-12);
    CHECK_VEC_NEAR(y.gps_pos, Eigen::Vector3d(x.pos().x(), x.pos().y(), -x.pos().z()), 1e-12);

    const Eigen::Vector3d vel_i = BSIM::rotation(x.quat()) * x.vel();
    CHECK_NEAR(y.gps_Vg, vel_i.head<2>().norm(), 1e-12);
    CHECK_NEAR(y.gps_course, std::atan2(vel_i.y(), vel_i.x()), 1e-12);
    CHECK(std::abs(y.gps_course - pi / 2) < 0.2); // heading east so roughly east

    // the wind changes the airspeed (and so diff_pres) but not what gps sees, which is ground speed
    CHECK(std::abs(Va - x.vel().norm()) > 1.0);
}

// each sensor group samples at its own rate
// for analog 2s at 100Hz is 200 analog samples
// the compass is at 8Hz, it samples on the first step then every 0.125s
// the gps is at 1Hz, it samples on the first step then every 1s
static void test_sensor_sample_rates() {
    BSIM::World world;
    world.atmosphere.turbulence = false;
    BSIM::FixedWing &b = add_zagi(world, BSIM::SensorParams());

    int n_analog = 0, n_compass = 0, n_gps = 0;
    BSIM::SensorReadings last = b.sensors.y;
    for (int i = 0; i < 200; ++i) {
        world.step(0.01);
        const BSIM::SensorReadings &y = b.sensors.y;
        n_analog += y.t_analog != last.t_analog;
        n_compass += y.t_compass != last.t_compass;
        n_gps += y.t_gps != last.t_gps;

        // an unsampled reading shouldn't change between samples
        if (y.t_gps == last.t_gps)
            CHECK(y.gps_pos == last.gps_pos);
        last = y;
    }
    CHECK(n_analog == 200);
    CHECK(n_compass == 17);
    CHECK(n_gps == 3);
}

// a drone hovering still at 20 m
// the readings should scatter around with truth + bias from the appendix H standard deviations
static void test_sensor_noise_statistics() {
    BSIM::World world;
    world.atmosphere.turbulence = false;
    auto drone = std::make_unique<BSIM::Drone>();
    drone->state.pos() = Eigen::Vector3d(0, 0, -20);
    drone->state.quat() = BSIM::euler_to_quat(0, 0, 0.5);
    drone->input.F = Eigen::Vector3d(0, 0, -drone->m * 9.81); // holds it up still
    BSIM::Drone &d = *drone;
    world.bodies.bodies.push_back(std::move(drone));

    const BSIM::SensorParams p;
    Stats gyro, accel_z, abs_pres, diff_pres, compass;
    double t_compass = -1.0;
    for (int i = 0; i < 20000; ++i) {
        world.step(0.01);
        const BSIM::SensorReadings &y = d.sensors.y;
        gyro.add(y.gyro.y());
        accel_z.add(y.accel.z());
        abs_pres.add(y.abs_pres);
        diff_pres.add(y.diff_pres);
        if (y.t_compass != t_compass) {
            compass.add(y.compass);
            t_compass = y.t_compass;
        }
    }

    // makes sure it really did stay still
    CHECK_VEC_NEAR(d.state.pos(), Eigen::Vector3d(0, 0, -20), 1e-9);

    CHECK_NEAR(gyro.mean(), 0.0, 0.05 * p.sigma_gyro);
    CHECK_NEAR(gyro.std() / p.sigma_gyro, 1.0, 0.05);
    CHECK_NEAR(accel_z.mean(), -9.81, 0.05 * p.sigma_accel);
    CHECK_NEAR(accel_z.std() / p.sigma_accel, 1.0, 0.05);
    CHECK_NEAR(abs_pres.mean(), d.air.rho * 9.81 * 20.0 + p.beta_abs_pres, 0.05 * p.sigma_abs_pres);
    CHECK_NEAR(abs_pres.std() / p.sigma_abs_pres, 1.0, 0.05);
    CHECK_NEAR(diff_pres.mean(), p.beta_diff_pres, 0.05 * p.sigma_diff_pres); // still air, Va = 0
    CHECK_NEAR(diff_pres.std() / p.sigma_diff_pres, 1.0, 0.05);
    CHECK_NEAR(compass.mean(), 0.5 + p.beta_mag, 0.1 * p.sigma_mag);
    CHECK_NEAR(compass.std() / p.sigma_mag, 1.0, 0.1);

    // 200 s of gps is a fraction of the 1100 s time constant, so the error is mostly the bias it
    // started with, so this js checks its a sensible size
    CHECK((d.sensors.y.gps_pos - Eigen::Vector3d(0, 0, 20)).norm() < 50.0);
}

// ---- control ----
static void test_saturate_and_rate_limit() {
    CHECK_NEAR(BSIM::saturate(2.0, 0.0, 1.0), 1.0, 0.0);
    CHECK_NEAR(BSIM::saturate(-0.5, 0.0, 1.0), 0.0, 0.0);
    CHECK_NEAR(BSIM::saturate(0.3, 0.0, 1.0), 0.3, 0.0);

    // 2 per second over 0.1 s can only move 0.2 either way
    CHECK_NEAR(BSIM::rate_limit(1.0, 0.0, 2.0, 0.1), 0.2, 1e-15);
    CHECK_NEAR(BSIM::rate_limit(-1.0, 0.0, 2.0, 0.1), -0.2, 1e-15);
    CHECK_NEAR(BSIM::rate_limit(0.05, 0.0, 2.0, 0.1), 0.05, 1e-15);
}

// a 100 Hz clock should sample 100 times a second whether the sim steps at Ts or faster
// (over [0, 1) since the first sample is at t = 0)
static void test_sample_clock() {
    for (const double dt : {0.01, 0.001, 0.004}) {
        BSIM::SampleClock clock{0.01};
        int n = 0;
        const int steps = static_cast<int>(std::round(1.0 / dt));
        for (int i = 0; i < steps; ++i)
            n += clock.ready(i * dt);
        CHECK(n == 100);
    }
}

// the trapezoid rule is exact for a ramp, and the derivative should converge to the slope
static void test_integrator_and_differentiator() {
    const double dt = 0.01;
    BSIM::Integrator integ;
    BSIM::Differentiator diff;
    for (int i = 0; i <= 100; ++i) {
        integ.step(3.0 * i * dt, dt);
        diff.step(3.0 * i * dt, dt);
    }
    CHECK_NEAR(integ.y, 1.5, 1e-12); // integral of 3t from 0 to 1
    CHECK_NEAR(diff.y, 3.0, 1e-6);   // 1 s is 20 time constants of the filter

    // an angle going round through +-pi at 1 rad/s should still differentiate to 1
    BSIM::Differentiator ang;
    ang.wrap = true;
    for (int i = 0; i <= 200; ++i)
        ang.step(BSIM::wrap_angle(2.5 + i * dt), dt);
    CHECK_NEAR(ang.y, 1.0, 1e-6);
}

// a low pass with a step gets to 1 - 1/e after one time constant, and should be 1 at steady state
static void test_low_pass() {
    BSIM::LowPass lp;
    lp.tau = 0.5;
    const double dt = 0.001;
    lp.step(0.0, dt); // primes at 0 so the step comes after
    for (int i = 0; i < 500; ++i)
        lp.step(1.0, dt);
    CHECK_NEAR(lp.y, 1.0 - std::exp(-1.0), 1e-3);
    for (int i = 0; i < 10000; ++i)
        lp.step(1.0, dt);
    CHECK_NEAR(lp.y, 1.0, 1e-9);
}

// commanding 179 deg while at -179 deg should be a 2 deg error not 358
static void test_pid_wraps_angles() {
    BSIM::PID pid;
    pid.params = {.kp = 1.0, .wrap = true};
    CHECK_NEAR(pid.update(179.0 * BSIM::DEG, -179.0 * BSIM::DEG, 0.01), -2.0 * BSIM::DEG, 1e-12);
}

// a big step into a saturated pi on an pure integrator, without anti-windup the integrator
// should build up the entire time
static double windup_overshoot(BSIM::AntiWindup aw) {
    BSIM::PID pid;
    pid.params = {.kp = 1.0, .ki = 1.0, .lo = -1.0, .hi = 1.0, .anti_windup = aw, .Tt = 0.2};
    double x = 0.0, x_max = 0.0;
    const double dt = 0.01;
    // 120 s since without anti-windup it takes a long time to unwind and settle
    for (int i = 0; i < 12000; ++i) {
        x += dt * pid.update(10.0, x, dt);
        x_max = std::max(x_max, x);
    }
    CHECK_NEAR(x, 10.0, 1e-3); // all of them get there eventually (we hope)
    return x_max - 10.0;
}

static void test_pid_anti_windup() {
    const double none = windup_overshoot(BSIM::AntiWindup::None);
    const double clamp = windup_overshoot(BSIM::AntiWindup::Clamp);
    CHECK(none > 5.0);
    CHECK(clamp < 0.5);
}

// flying north at 15 m/s ground speed through a crosswind from the east, the nose points into the
// wind but the course should still be north
static void test_true_control_state() {
    BSIM::AircraftState x;
    x.pos() = Eigen::Vector3d(5, -3, -40);
    const double crab = std::atan2(4.0, 15.0); // nose turned east into the wind
    x.quat() = BSIM::euler_to_quat(0, 0, crab);
    x.vel() = BSIM::rotation(x.quat()).transpose() * Eigen::Vector3d(15, 0, 0);
    BSIM::AirState air;
    air.wind_i = Eigen::Vector3d(0, -4, 0); // blowing west

    const BSIM::ControlState s = BSIM::true_control_state(x, air);
    CHECK_NEAR(s.h, 40.0, 1e-12);
    CHECK_NEAR(s.chi, 0.0, 1e-12);
    CHECK_NEAR(s.Vg, 15.0, 1e-12);
    CHECK_NEAR(s.psi, crab, 1e-12);
    CHECK_NEAR(s.Va, std::sqrt(15.0 * 15.0 + 16.0), 1e-12);
}

// the autopilot runs on its clock and holds control outputs in between
struct CountingAutopilot : BSIM::Autopilot {
    int n = 0;
    BSIM::FixedWingControls update(const BSIM::AutopilotCommands &,
                                   const BSIM::ControlState &) override {
        ++n;
        return {.dt = 0.01 * n};
    }
    void reset() override { n = 0; }
};

static void test_autopilot_holds_between_samples() {
    CountingAutopilot ap;
    ap.clock.Ts = 0.05;
    for (int i = 0; i < 100; ++i)
        ap.step(i * 0.01, {}, {});
    CHECK(ap.n == 20);
    CHECK_NEAR(ap.controls.dt, 0.2, 1e-12);
}

// ---- lateral autopilot ----
// todo: write tests for this

// ---- state estimation (chapter 8) ----
// central difference jacobian of any of the estimator models
template <int NO, int NX, class F, class U>
static Eigen::Matrix<double, NO, NX> fd_jacobian(F f, const BSIM::StateVector<NX> &x, const U &u) {
    Eigen::Matrix<double, NO, NX> J;
    const double eps = 1e-6;

    for (int i = 0; i < NX; ++i) {
        BSIM::StateVector<NX> xp = x, xm = x;
        xp(i) += eps;
        xm(i) -= eps;
        J.col(i) = (f(xp, u) - f(xm, u)) / (2.0 * eps);
    }
    return J;
}

// the jacobians written in sections 8.6 and 8.7 against the finite differences
static void test_estimator_jacobians() {
    const BSIM::AttState xa(0.3, -0.15);
    const BSIM::AttInputs ua{0.2, -0.1, 0.4, 17.0};
    CHECK((BSIM::att_df_dx(xa, ua) - (fd_jacobian<2>(BSIM::att_f, xa, ua))).cwiseAbs().maxCoeff() <
          1e-6);
    CHECK((BSIM::att_dh_dx(xa, ua) - (fd_jacobian<3>(BSIM::att_h, xa, ua))).cwiseAbs().maxCoeff() <
          1e-6);

    BSIM::NavState xn;
    xn << 10.0, -20.0, 16.0, 0.7, 2.0, -3.0, 0.5;
    const BSIM::NavInputs un{18.0, 0.05, 0.3, 0.4, 0.1};
    CHECK((BSIM::nav_df_dx(xn, un) - (fd_jacobian<7>(BSIM::nav_f, xn, un))).cwiseAbs().maxCoeff() <
          1e-6);
    CHECK((BSIM::nav_dh_gps(xn, un) - (fd_jacobian<6>(BSIM::nav_h_gps, xn, un)))
              .cwiseAbs()
              .maxCoeff() < 1e-6);
}

// sports drone flying both autopilots on the estimate alone (noisy sensors + wind + turb.)
// just holds a course then turns, and starts w trim
// the estimate should track the truth, and the truth should end up where it was told to go so
static void test_autopilots_fly_on_estimate() {
    BSIM::World world;
    world.atmosphere.wind_i = Eigen::Vector3d(3.0, -2.0, 0.0);
    auto plane = std::make_unique<BSIM::FixedWing>(BSIM::generate_sport_drone());
    BSIM::FixedWing &b = *plane;
    world.bodies.bodies.push_back(std::move(plane));

    const double Va = 18.0, h_c = 50.0;
    const BSIM::LongitudinalTrim trim = BSIM::trim_longitudinal(b, Va);
    b.trim = trim.controls;
    b.controls = b.trim;
    b.state = trim.state(Eigen::Vector3d(0, 0, -h_c));
    b.state.quat() = BSIM::euler_to_quat(0.0, trim.theta(), 3.0); // heading nearly south

    const double Ts = b.sensors.params.Ts;
    BSIM::LongitudinalAutopilot lon;
    lon.clock.Ts = Ts;
    lon.set_trim(trim);
    BSIM::LateralDesignParams d;
    d.da_max = 20.0 * BSIM::DEG;
    d.e_phi_max = 80.0 * BSIM::DEG;
    d.zeta_phi = 1.4;
    d.ki_phi = 0.1;
    d.W_chi = 12.0;
    d.zeta_chi = 1.0;
    d.Vg = Va;
    d.phi_max = 30.0 * BSIM::DEG;
    d.dr_max = 30.0 * BSIM::DEG;
    d.e_beta_max = 10.0 * BSIM::DEG;
    d.zeta_beta = 0.9;
    BSIM::LateralAutopilot lat;
    lat.clock.Ts = Ts;
    lat.design(b.params, b.m, b.J, BSIM::RHO_DEFAULT, Va, d);

    BSIM::FixedWingEstimator est;
    est.params.rho = world.atmosphere.rho;

    double chi_c = 3.0;
    double max_phi_err = 0.0, max_theta_err = 0.0, max_chi_err = 0.0, max_Va_err = 0.0;
    double max_pos_err = 0.0;

    for (int i = 0; i < 9000; ++i) {
        const double t = i * Ts;

        if (t >= 30.0)
            chi_c = BSIM::wrap_angle(3.0 + pi / 2);
        if (est.ready()) {
            lat.step(t, chi_c, est.xhat, b.controls);
            lon.step(t, h_c, Va, est.xhat, b.controls);
        }

        world.step(Ts);
        const BSIM::ControlState &e = est.update(b.sensors.y);

        const BSIM::ControlState s = BSIM::true_control_state(b.state, b.air);
        if (t > 15.0) { // after the filters have settled
            max_phi_err = std::max(max_phi_err, std::abs(e.phi - s.phi));
            max_theta_err = std::max(max_theta_err, std::abs(e.theta - s.theta));
            max_chi_err = std::max(max_chi_err, std::abs(BSIM::wrap_angle(e.chi - s.chi)));
            max_Va_err = std::max(max_Va_err, std::abs(e.Va - s.Va));
            max_pos_err = std::max(max_pos_err, std::hypot(e.pn - s.pn, e.pe - s.pe));
        }
    }
    const BSIM::ControlState s = BSIM::true_control_state(b.state, b.air);
    const BSIM::ControlState &e = est.xhat;
    std::printf("  estimator: max err phi %.2f theta %.2f chi %.2f deg, Va %.2f m/s, pos %.2f m\n"
                "  end: chi %.1f (cmd %.1f) deg, h %.1f m (h_hat %.1f), wind_hat (%.2f, %.2f)\n",
                max_phi_err / BSIM::DEG, max_theta_err / BSIM::DEG, max_chi_err / BSIM::DEG,
                max_Va_err, max_pos_err, s.chi / BSIM::DEG, chi_c / BSIM::DEG, s.h, e.h, est.nav(4),
                est.nav(5));

    CHECK(est.ready());
    CHECK(b.state.state.allFinite());
    CHECK(max_phi_err < 5.0 * BSIM::DEG);
    CHECK(max_theta_err < 5.0 * BSIM::DEG);
    CHECK(max_chi_err < 10.0 * BSIM::DEG);
    CHECK(max_Va_err < 1.5);
    CHECK(max_pos_err < 15.0);
    CHECK(std::abs(BSIM::wrap_angle(s.chi - chi_c)) < 5.0 * BSIM::DEG);
    CHECK(std::abs(BSIM::wrap_angle(e.chi - s.chi)) < 3.0 * BSIM::DEG);
    // the abs pressure sensor's 125 Pa calibration error is about 10 m of altitude
    CHECK(std::abs(e.h - h_c) < 5.0);
    CHECK(std::abs(s.h - h_c) < 15.0);
    CHECK_NEAR(est.nav(4), 3.0, 1.0);
    CHECK_NEAR(est.nav(5), -2.0, 1.0);
}

// ---- spacecraft ----
// these i actually wrote myself
// a system with just this spacecraft in it
// static BSIM::SpacecraftBodySystem spacecraft_system(BSIM::Spacecraft s) {
//     BSIM::SpacecraftBodySystem sys;
//     sys.bodies.push_back(std::make_unique<BSIM::Spacecraft>(std::move(s)));
//     return sys;
// }
//
// // steps a system for T seconds at dt (the last step is shortened to land on T exactly)
// template <class Sys> static void run_for(Sys &sys, double T, double dt) {
//     double t = 0.0;
//     while (t < T) {
//         sys.step(dt);
//         t += dt;
//     }
// }
//
// // specific orbital energy, v^2/2 + U (this is a conserved quantity)
// static double orbital_energy(const BSIM::SpacecraftState &x, bool j2) {
//     return 0.5 * x.vel().squaredNorm() + BSIM::gravity_potential(x.pos(), j2);
// }
//
// // the analytic gravity has to be minus the gradient of the potential
// // (ie are the J2 derivatives correct)
// static void test_gravity_is_gradient_of_potential() {
//     const Eigen::Vector3d r(1e6, 16, 1e6); // random
//     const double h = 1.0;
//     Eigen::Vector3d grad;
//     // little central finite difference
//     for (int i = 0; i < 3; ++i) {
//         Eigen::Vector3d dr = Eigen::Vector3d::Zero();
//         dr(i) = h;
//         grad(i) = (BSIM::gravity_potential(r + dr, true) - BSIM::gravity_potential(r - dr, true))
//         /
//                   (2.0 * h);
//     }
//     const Eigen::Vector3d a = BSIM::two_body_gravity(r) + BSIM::j2_gravity(r);
//     CHECK_VEC_NEAR(a, -grad, 1e-6 * a.norm());
//     // and j2 is supposed to be a small correction, (like 1e-3 of point mass gravity)
//     CHECK(BSIM::j2_gravity(r).norm() / BSIM::two_body_gravity(r).norm() < 3e-3);
// }
//
// // with point mass gravity a circular orbit comes back to where it started after one period, and
// // energy and angular momentum stay constant
// static void test_circular_orbit() {
//     BSIM::Spacecraft s = BSIM::generate_cubesat();
//     s.env.j2 = false;
//     auto sys = spacecraft_system(std::move(s));
//     BSIM::SpacecraftState &x = sys.bodies[0]->state;
//
//     const Eigen::Vector3d r0 = x.pos();
//     const double E0 = orbital_energy(x, false);
//     const Eigen::Vector3d l0 = x.pos().cross(x.vel());
//
//     const double T = 2.0 * pi * std::sqrt(std::pow(r0.norm(), 3) / BSIM::MU_EARTH);
//     CHECK_NEAR(T / 60.0, 94.6, 0.05); // 500 km
//
//     run_for(sys, T, 1.0);
//
//     CHECK((x.pos() - r0).norm() < 1.0);
//     CHECK_NEAR(orbital_energy(x, false) / E0, 1.0, 1e-10);
//     CHECK((x.pos().cross(x.vel()) - l0).norm() / l0.norm() < 1e-10);
// }
//
// static void test_cubesat_full_orbit() {
//     auto sys = spacecraft_system(BSIM::generate_cubesat());
//     const BSIM::SpacecraftState &x = sys.bodies[0]->state;
//     run_for(sys, 6000, 1.0);
//     CHECK(x.state.allFinite());
//     CHECK(x.rates().norm() > 0.0);
//     CHECK_NEAR(x.pos().norm(), BSIM::R_EARTH + 500.0e3,
//                20.0e3); // J2 would make the radius wobble a lil
// }
//
// --- solvers ---
// min 1/2 |z|^2 - z1 - z2 with z1 - z2 = 0.2 and z1 + z2 <= 1, answer (0.6, 0.4)
// a plain qp through clarabel, as one zero cone row and one nonnegative row
static void test_conic_qp() {
    using namespace BSIM::Solvers;
    ConicProblem p;
    p.P = Eigen::MatrixXd::Identity(2, 2).sparseView();
    p.q = Eigen::Vector2d(-1.0, -1.0);
    Eigen::MatrixXd A(2, 2);
    A << 1, -1, 1, 1;
    p.A = A.sparseView();
    p.b = Eigen::Vector2d(0.2, 1.0);
    p.n_eq = 1;
    p.n_ineq = 1;

    const ConicResult r = solve_conic(p);
    CHECK(r.status == ConicStatus::Solved);
    CHECK_NEAR(r.x(0), 0.6, 1e-7);
    CHECK_NEAR(r.x(1), 0.4, 1e-7);
    // stationarity: x + q + A' y = 0 -> y = (-0.1, 0.5)
    // the inequality is active so its multiplier is positive (an equality's can be either sign)
    CHECK_NEAR(r.y(0), -0.1, 1e-6);
    CHECK_NEAR(r.y(1), 0.5, 1e-6);
}

// max z1 + z2 inside the unit circle -> (1, 1)/sqrt2, needs the second order cone
static void test_conic_second_order_cone() {
    using namespace BSIM::Solvers;
    ConicProblem p;
    p.P.resize(2, 2); // no quadratic term, it's an socp
    p.q = Eigen::Vector2d(-1.0, -1.0);
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(3, 2);
    A.bottomRows(2) = -Eigen::MatrixXd::Identity(2, 2); // b - A z = (1, z1, z2)
    p.A = A.sparseView();
    p.b = Eigen::Vector3d(1.0, 0.0, 0.0);
    p.soc = {3};

    const ConicResult r = solve_conic(p);
    CHECK(r.status == ConicStatus::Solved);
    CHECK_NEAR(r.x(0), 1.0 / std::sqrt(2.0), 1e-7);
    CHECK_NEAR(r.x(1), 1.0 / std::sqrt(2.0), 1e-7);
}

// the same qp as test_conic_qp, but written with the problem builder
static void test_problem_builder_qp() {
    using namespace BSIM::Solvers;
    ProblemBuilder pb;
    const Var z = pb.add_var(2);
    pb.add_quadratic(z, Eigen::MatrixXd::Identity(2, 2), Eigen::Vector2d(1.0, 1.0)); // |z - 1|^2
    pb.add_eq({{Eigen::RowVector2d(1, -1), z}}, Eigen::VectorXd::Constant(1, 0.2));
    pb.add_le({{Eigen::RowVector2d(1, 1), z}}, Eigen::VectorXd::Constant(1, 1.0));

    const ConicResult r = pb.solve();
    CHECK(r.ok());
    CHECK_NEAR(pb.value(r, z)(0), 0.6, 1e-7);
    CHECK_NEAR(pb.value(r, z)(1), 0.4, 1e-7);
}

// --- scvx (once again unfortunately ai generated, got labs rn -.-)---
// the worked example: 2d point mass with quadratic drag, min effort, round obstacle
// xi = [rx ry vx vy], u = [ax ay]
struct DragPointMass : BSIM::SCvx::OCP {
    double cd = 0.05;
    Eigen::Vector2d c{0.0, -0.4}; // obstacle centre
    double R = 2.0, delta = 0.05;

    DragPointMass() {
        n_xi = 4;
        n_u = 2;
    }

    // F = (v, u - cd |v| v)
    Eigen::VectorXd F(double /*t*/, const Eigen::VectorXd &xi,
                      const Eigen::VectorXd &u) const override {
        const Eigen::Vector2d v = xi.tail<2>();
        Eigen::VectorXd out(4);
        out << v, u - cd * v.norm() * v;
        return out;
    }
    BSIM::SCvx::Jacobians F_jac(double /*t*/, const Eigen::VectorXd &xi,
                                const Eigen::VectorXd & /*u*/) const override {
        const Eigen::Vector2d v = xi.tail<2>();
        const double speed = v.norm();
        BSIM::SCvx::Jacobians J{Eigen::MatrixXd::Zero(4, 4), Eigen::MatrixXd::Zero(4, 2)};
        J.dx.topRightCorner(2, 2).setIdentity(); // r' = v
        if (speed > 1e-12) {                     // dv'/dv = -cd (|v| I + v v' / |v|)
            J.dx.bottomRightCorner(2, 2) =
                -cd * (speed * Eigen::Matrix2d::Identity() + v * v.transpose() / speed);
        }
        J.du.bottomRows(2).setIdentity(); // dv'/du = I
        return J;
    }

    // L = |u|^2
    double L(double /*t*/, const Eigen::VectorXd & /*xi*/,
             const Eigen::VectorXd &u) const override {
        return u.squaredNorm();
    }
    BSIM::SCvx::Jacobians L_jac(double /*t*/, const Eigen::VectorXd & /*xi*/,
                                const Eigen::VectorXd &u) const override {
        return {Eigen::MatrixXd::Zero(1, 4), 2.0 * u.transpose()};
    }

    // g = R + delta - |r - c| <= 0
    Eigen::VectorXd g(double /*t*/, const Eigen::VectorXd &xi,
                      const Eigen::VectorXd & /*u*/) const override {
        return Eigen::VectorXd::Constant(1, R + delta - (xi.head<2>() - c).norm());
    }
    BSIM::SCvx::Jacobians g_jac(double /*t*/, const Eigen::VectorXd &xi,
                                const Eigen::VectorXd & /*u*/) const override {
        const Eigen::Vector2d d = xi.head<2>() - c;
        BSIM::SCvx::Jacobians J{Eigen::MatrixXd::Zero(1, 4), Eigen::MatrixXd::Zero(1, 2)};
        J.dx.leftCols(2) = -d.transpose() / d.norm();
        return J;
    }
};

// no obstacle, but r has to stay on the curve r_y = a sin(k (r_x + 5)), to check h
struct PathFollow : DragPointMass {
    double a = 1.0;
    double k = std::numbers::pi / 10.0;

    Eigen::VectorXd g(double /*t*/, const Eigen::VectorXd & /*xi*/,
                      const Eigen::VectorXd & /*u*/) const override {
        return Eigen::VectorXd(0);
    }
    BSIM::SCvx::Jacobians g_jac(double /*t*/, const Eigen::VectorXd & /*xi*/,
                                const Eigen::VectorXd & /*u*/) const override {
        return {Eigen::MatrixXd(0, 4), Eigen::MatrixXd(0, 2)};
    }

    // h = r_y - a sin(k (r_x + 5)) == 0
    Eigen::VectorXd h(double /*t*/, const Eigen::VectorXd &xi,
                      const Eigen::VectorXd & /*u*/) const override {
        return Eigen::VectorXd::Constant(1, xi(1) - a * std::sin(k * (xi(0) + 5.0)));
    }
    BSIM::SCvx::Jacobians h_jac(double /*t*/, const Eigen::VectorXd &xi,
                                const Eigen::VectorXd & /*u*/) const override {
        BSIM::SCvx::Jacobians J{Eigen::MatrixXd::Zero(1, 4), Eigen::MatrixXd::Zero(1, 2)};
        J.dx(0, 0) = -a * k * std::cos(k * (xi(0) + 5.0));
        J.dx(0, 1) = 1.0;
        return J;
    }
};

// tracking a moving reference (paper section 4), with a little effort cost, for the nmpc
struct Tracking : DragPointMass {
    double w_u = 0.01;
    Eigen::Vector2d ref(double t) const {
        return t < 6.0 ? Eigen::Vector2d(-5.0 + 10.0 * t / 6.0, 0.0) : Eigen::Vector2d(5.0, 0.0);
    }
    double L(double t, const Eigen::VectorXd &xi, const Eigen::VectorXd &u) const override {
        return (xi.head<2>() - ref(t)).squaredNorm() + w_u * u.squaredNorm();
    }
    BSIM::SCvx::Jacobians L_jac(double t, const Eigen::VectorXd &xi,
                                const Eigen::VectorXd &u) const override {
        BSIM::SCvx::Jacobians J{Eigen::MatrixXd::Zero(1, 4), 2.0 * w_u * u.transpose()};
        J.dx.leftCols(2) = 2.0 * (xi.head<2>() - ref(t)).transpose();
        return J;
    }
};

// settings and straight line guess from the worked example (rest -> 10/6 m/s -> rest, no control)
static BSIM::SCvx::Settings worked_example_settings() {
    BSIM::SCvx::Settings s;
    s.u_norm_max = 5.0;
    s.xi_h = Eigen::VectorXd::Zero(4);
    s.xi_h << 5, 0, 0, 0;
    s.fix_terminal = {0, 1, 2, 3};
    s.substeps = 200;
    return s;
}

static BSIM::SCvx::Trajectory straight_line_guess(int N) {
    BSIM::SCvx::Trajectory Z;
    for (int k = 0; k < N; k++) {
        Eigen::VectorXd x = Eigen::VectorXd::Zero(6);
        x(0) = -5.0 + 10.0 * k / (N - 1);
        x(2) = (k == 0 || k == N - 1) ? 0.0 : 10.0 / 6.0;
        Z.x.push_back(x);
        Z.u.push_back(Eigen::VectorXd::Zero(2));
    }
    return Z;
}

// f_jac against central finite differences of f, with both g and h switched on
static void test_scvx_f_jac_matches_finite_differences() {
    using namespace BSIM::SCvx;
    struct Both : PathFollow {
        Eigen::VectorXd g(double t, const Eigen::VectorXd &xi,
                          const Eigen::VectorXd &u) const override {
            return DragPointMass::g(t, xi, u);
        }
        Jacobians g_jac(double t, const Eigen::VectorXd &xi,
                        const Eigen::VectorXd &u) const override {
            return DragPointMass::g_jac(t, xi, u);
        }
    } p;
    Eigen::VectorXd x(6), u(2);
    x << -1.0, 0.2, 1.3, -0.4, 0.0, 0.0; // inside the obstacle so g is active
    u << 0.3, -0.8;
    const Jacobians J = f_jac(p, 0.0, x, u);
    const double e = 1e-6;
    for (int i = 0; i < 6; i++) {
        const Eigen::VectorXd d = Eigen::VectorXd::Unit(6, i) * e;
        const Eigen::VectorXd fd = (f(p, 0.0, x + d, u) - f(p, 0.0, x - d, u)) / (2 * e);
        CHECK((fd - J.dx.col(i)).cwiseAbs().maxCoeff() < 1e-6);
    }
    for (int i = 0; i < 2; i++) {
        const Eigen::VectorXd d = Eigen::VectorXd::Unit(2, i) * e;
        const Eigen::VectorXd fd = (f(p, 0.0, x, u + d) - f(p, 0.0, x, u - d)) / (2 * e);
        CHECK((fd - J.du.col(i)).cwiseAbs().maxCoeff() < 1e-6);
    }
}

// the worked example page: defects 8.43 7.41 9.89 3.56 for the first iterations, effort 8.16,
// and the obstacle is cleared everywhere (not just at the nodes)
static void test_scvx_worked_example() {
    using namespace BSIM::SCvx;
    DragPointMass p;
    const Settings s = worked_example_settings();
    const Trajectory guess = straight_line_guess(s.N);
    const Result r = solve(p, s, 0.0, guess.x[0].head(4), guess);

    CHECK(r.history.size() >= 4);
    CHECK_NEAR(r.history[0].defect, 8.4292, 1e-3);
    CHECK_NEAR(r.history[1].defect, 7.4075, 1e-3);
    CHECK_NEAR(r.history[2].defect, 9.8874, 1e-3);
    CHECK_NEAR(r.history[3].defect, 3.5625, 1e-3);
    CHECK_NEAR(r.Z.x.back()(il(p)), 8.1568, 1e-3); // l_N, the effort
    CHECK(r.defect < 1e-5);                        // the plan obeys the real dynamics
    CHECK((r.Z.x.back().head(4) - s.xi_h).norm() < 1e-6);

    // fly the plan finely and check the clearance in between the nodes
    Eigen::VectorXd x = r.Z.x[0];
    double worst = 1e9;
    const int n = 3000;
    const double h = s.t_h / n;
    for (int i = 0; i < n; i++) {
        const double t = i * h;
        auto rate = [&](double tt, const Eigen::VectorXd &xx) {
            return f(p, tt, xx, control_at(r.Z, 0.0, s.dt(), tt));
        };
        const Eigen::VectorXd k1 = rate(t, x), k2 = rate(t + h / 2, x + h / 2 * k1),
                              k3 = rate(t + h / 2, x + h / 2 * k2), k4 = rate(t + h, x + h * k3);
        x += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
        worst = std::min(worst, (x.head<2>() - p.c).norm() - p.R);
    }
    CHECK(worst > 0.0);
    std::printf("scvx worked example: %zu iterations, effort %.4f, worst clearance %+.1f cm\n",
                r.history.size(), r.Z.x.back()(il(p)), 100 * worst);
}

// h == 0 path constraint: starting off the curve, the plan ends up following it
static void test_scvx_path_following_h() {
    using namespace BSIM::SCvx;
    PathFollow p;
    const Settings s = worked_example_settings();
    const Trajectory guess = straight_line_guess(s.N);
    const Result r = solve(p, s, 0.0, guess.x[0].head(4), guess);

    CHECK(r.defect < 1e-5);
    // y_N is the integral of h^2, (16c) lets it grow by at most eps per sub-interval
    CHECK(r.Z.x.back()(iy(p)) <= (s.N - 1) * s.eps + 1e-9);

    Eigen::VectorXd x = r.Z.x[0];
    double worst_h = 0.0;
    const int n = 3000;
    const double h = s.t_h / n;
    for (int i = 0; i < n; i++) {
        const double t = i * h;
        auto rate = [&](double tt, const Eigen::VectorXd &xx) {
            return f(p, tt, xx, control_at(r.Z, 0.0, s.dt(), tt));
        };
        const Eigen::VectorXd k1 = rate(t, x), k2 = rate(t + h / 2, x + h / 2 * k1),
                              k3 = rate(t + h / 2, x + h / 2 * k2), k4 = rate(t + h, x + h * k3);
        x += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
        worst_h = std::max(worst_h, std::abs(p.h(t + h, x.head(4), Eigen::VectorXd::Zero(2))(0)));
    }
    CHECK(worst_h < 0.03);
    std::printf("scvx path following: worst |h| between nodes %.3f m\n", worst_h);
}

// algorithm 1: the model thinks cd = 0.05 but the real plant has cd = 0.2.
// replanning from the measured state every dt has to get it to (5, 0) round the obstacle anyway
static void test_scvx_nmpc_with_model_error() {
    using namespace BSIM::SCvx;
    Tracking model, plant;
    plant.cd = 0.2;
    Settings s;
    s.t_h = 3.0;
    s.u_norm_max = 5.0;
    const int K = 1;
    const double dt_mpc = K * s.dt();

    Eigen::VectorXd xi(4);
    xi << -5, 0, 0, 0;
    Trajectory Z;
    for (int k = 0; k < s.N; k++) {
        Eigen::VectorXd x = Eigen::VectorXd::Zero(6);
        x.head(4) = xi;
        Z.x.push_back(x);
        Z.u.push_back(Eigen::VectorXd::Zero(2));
    }

    double worst = 1e9;
    for (double tc = 0.0; tc <= 10.0 + 1e-9; tc += dt_mpc) {
        s.j_max = tc == 0.0 ? 40 : 10; // converge properly the first time, then warm started
        const Result res = solve(model, s, tc, xi, Z);
        CHECK(res.history.back().status == BSIM::Solvers::ConicStatus::Solved ||
              res.history.back().status == BSIM::Solvers::ConicStatus::AlmostSolved);

        // apply the plan to the real plant for dt_mpc
        Eigen::VectorXd x = Eigen::VectorXd::Zero(6);
        x.head(4) = xi;
        const int n = 50;
        const double h = dt_mpc / n;
        for (int i = 0; i < n; i++) {
            const double t = tc + i * h;
            auto rate = [&](double tt, const Eigen::VectorXd &xx) {
                return f(plant, tt, xx, control_at(res.Z, tc, s.dt(), tt));
            };
            const Eigen::VectorXd k1 = rate(t, x), k2 = rate(t + h / 2, x + h / 2 * k1),
                                  k3 = rate(t + h / 2, x + h / 2 * k2),
                                  k4 = rate(t + h, x + h * k3);
            x += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
            worst = std::min(worst, (x.head<2>() - plant.c).norm() - plant.R);
        }
        xi = x.head(4);
        Z = warm_start(model, s, tc, res.Z, K);
    }
    CHECK(worst > 0.0);
    CHECK((xi.head<2>() - Eigen::Vector2d(5, 0)).norm() < 0.05);
    CHECK(xi.tail<2>().norm() < 0.05);
    std::printf("scvx nmpc: worst clearance %+.1f cm, final position error %.3f m\n", 100 * worst,
                (xi.head<2>() - Eigen::Vector2d(5, 0)).norm());
}

// --- lookup tables ---
// hits the values at the breakpoints, linear in between, and held flat past the ends
static void test_lookup1() {
    const std::vector<double> x{0.0, 1.0, 3.0}, y{2.0, 4.0, 0.0};
    CHECK_NEAR(BSIM::lookup1(x, y, 0.0), 2.0, 1e-15);
    CHECK_NEAR(BSIM::lookup1(x, y, 1.0), 4.0, 1e-15);
    CHECK_NEAR(BSIM::lookup1(x, y, 3.0), 0.0, 1e-15);
    CHECK_NEAR(BSIM::lookup1(x, y, 0.5), 3.0, 1e-15);
    CHECK_NEAR(BSIM::lookup1(x, y, 2.0), 2.0, 1e-15);
    CHECK_NEAR(BSIM::lookup1(x, y, -5.0), 2.0, 1e-15);
    CHECK_NEAR(BSIM::lookup1(x, y, 10.0), 0.0, 1e-15);

    // one breakpoint is just a constant
    const std::vector<double> x1{1.0}, y1{7.0};
    CHECK_NEAR(BSIM::lookup1(x1, y1, -3.0), 7.0, 1e-15);
}

// bilinear is exact on a plane, so z = 2x + 3y + 1 should come back everywhere inside,
// and z is column major (z[i + nx*j] at (x[i], y[j]))
static void test_lookup2() {
    const std::vector<double> x{0.0, 1.0, 2.5}, y{-1.0, 0.0, 2.0, 3.0};
    std::vector<double> z(x.size() * y.size());
    for (std::size_t i = 0; i < x.size(); i++) {
        for (std::size_t j = 0; j < y.size(); j++) {
            z[i + x.size() * j] = 2.0 * x[i] + 3.0 * y[j] + 1.0;
        }
    }
    const BSIM::Table2D t(x, y, z);
    CHECK_NEAR(t(0.3, 1.7), 2.0 * 0.3 + 3.0 * 1.7 + 1.0, 1e-12);
    CHECK_NEAR(t(2.0, -0.5), 2.0 * 2.0 + 3.0 * -0.5 + 1.0, 1e-12);
    CHECK_NEAR(t(1.0, 2.0), 2.0 * 1.0 + 3.0 * 2.0 + 1.0, 1e-12);
    // clamped in both directions past the corner
    CHECK_NEAR(t(9.0, 9.0), 2.0 * 2.5 + 3.0 * 3.0 + 1.0, 1e-12);
    CHECK_NEAR(t(-9.0, -9.0), 2.0 * 0.0 + 3.0 * -1.0 + 1.0, 1e-12);
}

static bool throws_invalid(const std::function<void()> &f) {
    try {
        f();
    } catch (const std::invalid_argument &) {
        return true;
    }
    return false;
}

static void test_tables_reject_bad_breakpoints() {
    CHECK(throws_invalid([] { BSIM::Table1D({0.0, 0.0, 1.0}, {1.0, 2.0, 3.0}); }));
    CHECK(throws_invalid([] { BSIM::Table1D({0.0, 1.0}, {1.0}); }));
    CHECK(throws_invalid([] { BSIM::Table1D({}, {}); }));
    CHECK(throws_invalid([] { BSIM::Table2D({0.0, 1.0}, {0.0, 1.0}, {1.0, 2.0, 3.0}); }));
}

// writes a csv with a header, a comment and a blank line and reads it back
static void test_load_tables_from_csv() {
    const std::string dir = std::filesystem::temp_directory_path().string();
    const std::string p1 = dir + "/bsim_table1d_test.csv";
    const std::string p2 = dir + "/bsim_table2d_test.csv";
    {
        std::ofstream f(p1);
        f << "mach, cd\n# a comment\n0.0, 0.45\n\n0.8, 0.47\n1.2, 0.60\n";
    }
    {
        std::ofstream f(p2);
        f << "mach\\alpha, 0.0, 0.1\n0.0, 1.0, 2.0\n1.0, 3.0, 4.0\n2.0, 5.0, 6.0\n";
    }

    const BSIM::Table1D cd = BSIM::load_table1d(p1);
    CHECK(cd.x.size() == 3);
    CHECK_NEAR(cd(1.0), 0.535, 1e-12);

    const BSIM::Table2D t = BSIM::load_table2d(p2);
    CHECK(t.x.size() == 3 && t.y.size() == 2);
    CHECK_NEAR(t(1.0, 0.1), 4.0, 1e-12);  // straight off a breakpoint
    CHECK_NEAR(t(1.5, 0.05), 4.5, 1e-12); // middle of the bottom right square

    std::filesystem::remove(p1);
    std::filesystem::remove(p2);
}

// --- isa ---
static void test_isa_sea_level() {
    const BSIM::Atmosphere atm = BSIM::isa(0.0);
    CHECK_NEAR(atm.T, 288.15, 1e-12);
    CHECK_NEAR(atm.p, 101325.0, 1e-9);
    CHECK_NEAR(atm.rho, 1.225, 1e-6);
    CHECK_NEAR(atm.a, 340.294, 1e-3);
}

// against the 1976 us standard atmosphere tables (geometric altitude)
static void test_isa_matches_standard_tables() {
    const BSIM::Atmosphere a9 = BSIM::isa(9000.0);
    CHECK_NEAR(a9.T, 229.733, 1e-3);
    CHECK_NEAR(a9.p, 30800.0, 5.0);
    CHECK_NEAR(a9.rho, 0.46706, 1e-4);
    CHECK_NEAR(a9.a, 303.85, 0.01);

    // tropopause (geopotential) and the layer bases
    CHECK_NEAR(BSIM::isa_geopotential(11000.0).T, 216.65, 1e-9);
    CHECK_NEAR(BSIM::isa_geopotential(11000.0).p, 22632.06, 0.05);
    CHECK_NEAR(BSIM::isa_geopotential(20000.0).p, 5474.89, 0.05);
    CHECK_NEAR(BSIM::isa_geopotential(32000.0).T, 228.65, 1e-9);
}

// no jumps at the layer boundaries, and density always falls going up
static void test_isa_is_continuous() {
    for (double H : {11000.0, 20000.0}) {
        const BSIM::Atmosphere lo = BSIM::isa_geopotential(H - 1e-6);
        const BSIM::Atmosphere hi = BSIM::isa_geopotential(H + 1e-6);
        CHECK_NEAR(lo.T, hi.T, 1e-6);
        CHECK_NEAR(lo.p, hi.p, 1e-4);
    }
    double rho_prev = BSIM::isa(-500.0).rho;
    bool falling = true;
    for (double h = 0.0; h <= 32000.0; h += 250.0) {
        const double rho = BSIM::isa(h).rho;
        falling = falling && rho < rho_prev;
        rho_prev = rho;
    }
    CHECK(falling);
}

// --- rocket (ai generated) ---
using BSIM::Rocket;
using BSIM::RocketAir;
using BSIM::RocketControls;
using BSIM::RocketEnvironment;
using BSIM::RocketParams;
using BSIM::RocketState;
using BSIM::RocketTerms;
using RocketVec = BSIM::StateVector<RocketState::SIZE>;

static constexpr double R_DEG = std::numbers::pi / 180.0;

static RocketAir rocket_vacuum() {
    RocketAir a;
    a.rho = 0.0;
    a.p = 0.0;
    return a;
}

static RocketState rocket_rk4(const RocketParams &p, const RocketEnvironment &env,
                              const RocketControls &u, const RocketAir &air, const RocketState &x,
                              double t, double dt) {
    auto f = [&](const RocketState &s, double tt) {
        return BSIM::rocket_derivatives(p, env, u, air, s, tt);
    };
    auto at = [](const RocketState &s, const RocketVec &d, double h) {
        RocketState y = s;
        y.state += h * d;
        return y;
    };
    const RocketVec k1 = f(x, t);
    const RocketVec k2 = f(at(x, k1, dt / 2), t + dt / 2);
    const RocketVec k3 = f(at(x, k2, dt / 2), t + dt / 2);
    const RocketVec k4 = f(at(x, k3, dt), t + dt);

    RocketState out = x;
    out.state += dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    out.quat().normalize();
    return out;
}

static void test_rocket_axial_multiplier_matches_openrocket() {
    using BSIM::axial_drag_multiplier;
    CHECK_NEAR(axial_drag_multiplier(0.0), 1.0, 1e-12);
    CHECK_NEAR(axial_drag_multiplier(17 * R_DEG), 1.3, 1e-12);
    CHECK_NEAR(axial_drag_multiplier(90 * R_DEG), 0.0, 1e-12);

    const double h = 1e-6;
    CHECK_NEAR(axial_drag_multiplier(17 * R_DEG - h), axial_drag_multiplier(17 * R_DEG + h), 1e-9);
    CHECK_NEAR((axial_drag_multiplier(h) - axial_drag_multiplier(0.0)) / h, 0.0, 1e-4);
    CHECK_NEAR((axial_drag_multiplier(90 * R_DEG) - axial_drag_multiplier(90 * R_DEG - h)) / h, 0.0,
               1e-4);

    CHECK_NEAR(axial_drag_multiplier((17.0 + 0.5 * 73.0) * R_DEG), 1.3 * 0.125 * 2.5, 1e-12);
}

static void test_rocket_axial_tail_first_is_flat_plate() {
    const RocketParams p = BSIM::generate_example_rocket().params;

    CHECK_NEAR(BSIM::rocket_CA(p, 0.1, false, 90 * R_DEG - 1e-9), 0.0, 1e-6);
    CHECK_NEAR(BSIM::rocket_CA(p, 0.1, false, 90 * R_DEG + 1e-9), 0.0, 1e-6);

    CHECK(BSIM::rocket_CA(p, 0.1, false, 120 * R_DEG) < 0.0);
    CHECK_NEAR(BSIM::rocket_CA(p, 0.1, false, 180 * R_DEG), -p.CD_flat * p.A_base / p.A_ref(),
               1e-12);
}

static void test_rocket_base_drag_drops_while_burning() {
    const RocketParams p = BSIM::generate_example_rocket().params;
    const double coast = BSIM::rocket_CD0(p, 0.5, false);
    const double burn = BSIM::rocket_CD0(p, 0.5, true);
    CHECK_NEAR(coast - burn, BSIM::base_drag_coefficient(0.5) * p.A_motor / p.A_ref(), 1e-12);
}

static void test_rocket_cd0_matches_openrocket_total() {
    const RocketParams p = BSIM::generate_example_rocket().params;
    CHECK_NEAR(BSIM::rocket_CD0(p, 0.3, false), 0.348, 2e-3);
    CHECK_NEAR(BSIM::rocket_CD0(p, 1.1, false), 0.481, 2e-3);
    CHECK_NEAR(BSIM::rocket_CD0(p, 2.0, false), 0.252, 2e-3);
}

static void test_rocket_mass_properties() {
    const RocketParams p = BSIM::generate_example_rocket().params;

    const auto empty = BSIM::rocket_mass_properties(p, p.m_dry);
    CHECK_NEAR(empty.m, p.m_dry, 1e-12);
    CHECK_NEAR(empty.x_cm, p.x_dry, 1e-12);
    CHECK_NEAR(empty.It, p.It_dry, 1e-12);

    const auto full = BSIM::rocket_mass_properties(p, p.m_dry + 60.0);
    const auto half = BSIM::rocket_mass_properties(p, p.m_dry + 30.0);
    CHECK(full.x_cm < half.x_cm && half.x_cm < empty.x_cm);

    const BSIM::Matrix3d Jd = BSIM::rocket_J_dot(p, p.m_dry + 30.0, -1.0);
    CHECK(Jd(1, 1) < 0.0);
    CHECK_NEAR(Jd(0, 0), 0.0, 1e-9);

    RocketParams s;
    s.m_dry = 10.0;
    s.It_dry = 1.0;
    s.propellant.push_back({.kind = BSIM::PropellantStore::Kind::Solid,
                            .share = 1.0,
                            .x = 0.0,
                            .R = 0.05,
                            .rho = 1800.0,
                            .L = 0.5});
    const double Ri = 0.02;
    const double m_g = 1800.0 * std::numbers::pi * 0.5 * (0.05 * 0.05 - Ri * Ri);
    const auto g = BSIM::rocket_mass_properties(s, s.m_dry + m_g);
    CHECK_NEAR(g.Ix, 0.5 * m_g * (0.05 * 0.05 + Ri * Ri), 1e-9);
    CHECK_NEAR(g.It, 1.0 + m_g * ((0.05 * 0.05 + Ri * Ri) / 4.0 + 0.25 / 12.0), 1e-9);
}

static void test_rocket_thrust_with_altitude_and_curve() {
    RocketParams p = BSIM::generate_example_rocket().params;
    RocketControls u;
    u.throttle = 1.0;

    const auto sl = BSIM::rocket_engine(p, u, 0.0, p.m_dry + 30.0, 0.0, 101325.0);
    const auto vac = BSIM::rocket_engine(p, u, 0.0, p.m_dry + 30.0, 0.0, 0.0);
    CHECK_NEAR(vac.T - sl.T, 101325.0 * p.engine.A_e, 1e-9);
    CHECK_NEAR(sl.m_dot_e, vac.m_dot_e, 1e-12);
    CHECK_NEAR(vac.m_dot_e, p.engine.T_vac_max / (BSIM::ISA_G0 * p.engine.Isp_vac), 1e-12);

    u.throttle = 0.5 * p.engine.throttle_min;
    CHECK(BSIM::rocket_engine(p, u, 0.0, p.m_dry + 30.0, 0.0, 0.0).T == 0.0);
    u.throttle = 1.0;
    CHECK(BSIM::rocket_engine(p, u, 0.0, p.m_dry, 0.0, 0.0).T == 0.0);

    p.engine.kind = BSIM::RocketEngine::Kind::ThrustCurve;
    p.engine.thrust_curve = BSIM::Table1D({0.0, 1.0, 2.0}, {1000.0, 1000.0, 0.0});
    p.engine.c_eff = 2000.0;
    u.t_ignition = 10.0;
    const auto c = BSIM::rocket_engine(p, u, 10.5, p.m_dry + 30.0, 0.0, 50000.0);
    CHECK_NEAR(c.T, 1000.0 + (101325.0 - 50000.0) * p.engine.A_e, 1e-9);
    CHECK_NEAR(c.m_dot_e, 0.5, 1e-12);
    CHECK(BSIM::rocket_engine(p, u, 9.9, p.m_dry + 30.0, 0.0, 0.0).T == 0.0);
    CHECK(BSIM::rocket_engine(p, u, 12.1, p.m_dry + 30.0, 0.0, 0.0).T == 0.0);
}

static void test_rocket_tsiolkovsky() {
    Rocket r = BSIM::generate_example_rocket();
    RocketEnvironment env;
    env.gravity = false;
    env.aero = false;
    RocketControls u = r.controls();
    u.throttle = 1.0;
    const RocketAir air = rocket_vacuum();

    const double m0 = r.state.mass();
    const double m_dot = r.params.engine.T_vac_max / (BSIM::ISA_G0 * r.params.engine.Isp_vac);
    const double t_burn = (m0 - r.params.m_dry) / m_dot;
    const int n = 4000;
    const double dt = t_burn / n;

    RocketState x = r.state;
    for (int i = 0; i < n; i++) {
        x = rocket_rk4(r.params, env, u, air, x, i * dt, dt);
    }

    const double dv = BSIM::ISA_G0 * r.params.engine.Isp_vac * std::log(m0 / r.params.m_dry);
    CHECK_NEAR(x.vel().norm(), dv, 1e-3 * dv);
    CHECK_VEC_NEAR(x.vel().normalized(), Eigen::Vector3d(0.0, 0.0, -1.0), 1e-9);
    CHECK_NEAR(x.mass(), r.params.m_dry, 1e-6);
}

static void test_rocket_tvc_moment_signs() {
    Rocket r = BSIM::generate_example_rocket();
    RocketEnvironment env;
    env.gravity = false;
    RocketControls u = r.controls();
    u.throttle = 1.0;
    const RocketAir air = rocket_vacuum();

    RocketTerms T;
    u.gimbal_p = 2.0 * R_DEG;
    RocketVec xd = BSIM::rocket_derivatives(r.params, env, u, air, r.state, 0.0, &T);
    const double l_g = T.mp.x_cm - r.params.engine.x_G;
    CHECK(xd(BSIM::IDX::RATES + 1) > 0.0);
    CHECK_NEAR(T.engine.wrench.M.y(), T.engine.T * l_g * std::sin(u.gimbal_p), 1e-9);
    // (the inertia with the swung engine where it is, J(m, delta), not just J(m))
    const Eigen::Vector3d M_T(0.0, T.engine.T * l_g * std::sin(u.gimbal_p), 0.0);
    CHECK_NEAR(xd(BSIM::IDX::RATES + 1), T.J().ldlt().solve(M_T).y(), 1e-9);
    CHECK_NEAR(xd(BSIM::IDX::RATES + 1), T.engine.T * l_g * std::sin(u.gimbal_p) / T.mp.It, 1e-4);

    u.gimbal_p = 0.0;
    u.gimbal_y = 2.0 * R_DEG;
    xd = BSIM::rocket_derivatives(r.params, env, u, air, r.state, 0.0, &T);
    CHECK(xd(BSIM::IDX::RATES + 2) > 0.0);
    CHECK_NEAR(T.engine.wrench.M.z(), T.engine.T * l_g * std::sin(u.gimbal_y), 1e-9);
    CHECK_NEAR(T.engine.wrench.M.x(), 0.0, 1e-12);
}

// --- gimbal dynamics (the swinging nozzle in tvc_model.hpp, TVC notes section 09) ---
// I_twd from the notes' linear check: N's transverse inertia about the pivot plus the transport
// term
static double rocket_I_twd(const RocketParams &p, double x_cm) {
    const BSIM::RocketEngine &e = p.engine;
    return e.I_nt + e.m_n * e.l_n * e.l_n + e.m_n * e.l_n * (x_cm - e.x_G);
}

// nothing swinging, or no mass to swing, adds nothing
static void test_rocket_gimbal_massless_or_still_adds_nothing() {
    Rocket r = BSIM::generate_example_rocket();
    RocketEnvironment env;
    RocketControls u = r.controls();
    u.throttle = 1.0;
    u.gimbal_p = 3.0 * R_DEG;
    r.state.rates() << 0.2, -0.1, 0.3;
    RocketTerms T;

    // engine swung but not moving: only the inertia changes
    BSIM::rocket_derivatives(r.params, env, u, rocket_vacuum(), r.state, 0.0, &T);
    CHECK_NEAR(T.gimbal.M_twd.norm() + T.gimbal.M_exit.norm() + T.gimbal.H_rel.norm(), 0.0, 1e-12);
    CHECK(T.gimbal.dJ.norm() > 0.0);

    // massless nozzle, moving: only the exhaust being thrown sideways
    RocketParams p = r.params;
    p.engine.m_n = 0.0;
    u.gimbal_p_dot = 0.5;
    u.gimbal_p_ddot = 20.0;
    BSIM::rocket_derivatives(p, env, u, rocket_vacuum(), r.state, 0.0, &T);
    CHECK_NEAR((T.gimbal.M() - T.gimbal.M_exit).norm(), 0.0, 1e-12);
    CHECK_NEAR(T.gimbal.dJ.norm(), 0.0, 1e-12);
    CHECK(T.gimbal.M_exit.norm() > 0.0);
}

// notes step 7: pitch plane, no rotation, small angle, B_yp = -I_twd so the reaction is +I_twd ddot
static void test_rocket_gimbal_tail_wags_dog() {
    Rocket r = BSIM::generate_example_rocket();
    RocketEnvironment env;
    RocketControls u = r.controls();
    RocketTerms T;
    u.gimbal_p_ddot = 40.0;
    u.gimbal_y_ddot = -25.0;
    BSIM::rocket_derivatives(r.params, env, u, rocket_vacuum(), r.state, 0.0, &T);
    const double I_twd = rocket_I_twd(r.params, T.mp.x_cm);
    CHECK_NEAR(T.gimbal.B(1, 0), -I_twd, 1e-12);
    CHECK_NEAR(T.gimbal.M_twd.y(), I_twd * 40.0, 1e-9);
    CHECK_NEAR(T.gimbal.M_twd.z(), I_twd * -25.0, 1e-9);
    CHECK_NEAR(T.gimbal.M_twd.x(), 0.0, 1e-12);
    // and it beats the thrust moment above w_twd = sqrt(T l_g / I_twd)
    CHECK(I_twd > 1.0 && I_twd < 10.0);
}

// rolling at p while swinging in pitch gives a yaw moment of 2 I_twd p delta_p_dot and no roll
// (the two coriolis halves together, notes section 09, for a slender N)
static void test_rocket_gimbal_coriolis_coupling() {
    Rocket r = BSIM::generate_example_rocket();
    r.params.engine.I_na = 0.0;
    RocketEnvironment env;
    RocketControls u = r.controls();
    RocketTerms T;
    const double p_roll = 0.7, rate = 1.3;
    r.state.rates() << p_roll, 0.0, 0.0;
    u.gimbal_p_dot = rate;
    BSIM::rocket_derivatives(r.params, env, u, rocket_vacuum(), r.state, 0.0, &T);
    const double I_twd = rocket_I_twd(r.params, T.mp.x_cm);
    CHECK_NEAR(T.gimbal.M_cor.z(), 2.0 * I_twd * p_roll * rate, 1e-6);
    CHECK_NEAR(T.gimbal.M_cor.x(), 0.0, 1e-9);
}

// with nothing outside acting on it, swinging the engine about can't change the total angular
// momentum R (J(delta) w + B delta_dot), so this checks J_dot, B_dot and the coriolis terms
static void test_rocket_gimbal_conserves_angular_momentum() {
    Rocket r = BSIM::generate_example_rocket();
    RocketEnvironment env;
    env.gravity = env.aero = false;
    const RocketAir air = rocket_vacuum();
    RocketControls u0 = r.controls();
    u0.throttle = 0.0;

    // the gimbal swung about by hand: delta = A sin(W t + phase) on each axis
    auto controls_at = [&](double t) {
        RocketControls u = u0;
        u.gimbal_p = 0.12 * std::sin(3.0 * t);
        u.gimbal_p_dot = 0.36 * std::cos(3.0 * t);
        u.gimbal_p_ddot = -1.08 * std::sin(3.0 * t);
        u.gimbal_y = 0.09 * std::sin(5.0 * t + 0.4);
        u.gimbal_y_dot = 0.45 * std::cos(5.0 * t + 0.4);
        u.gimbal_y_ddot = -2.25 * std::sin(5.0 * t + 0.4);
        return u;
    };
    auto H_inertial = [&](const RocketState &s, double t) {
        RocketTerms T;
        BSIM::rocket_derivatives(r.params, env, controls_at(t), air, s, t, &T);
        return Eigen::Vector3d(BSIM::rotation(s.quat()) * (T.J() * s.rates() + T.gimbal.H_rel));
    };

    RocketState s = r.state;
    s.rates() << 0.4, 0.2, -0.3;
    const Eigen::Vector3d H0 = H_inertial(s, 0.0);
    const double dt = 1e-3;
    double t = 0.0;
    for (int k = 0; k < 2000; k++) {
        auto f = [&](const RocketState &x, double tt) {
            return BSIM::rocket_derivatives(r.params, env, controls_at(tt), air, x, tt);
        };
        auto at = [](const RocketState &x, const RocketVec &d, double h) {
            RocketState y = x;
            y.state += h * d;
            return y;
        };
        const RocketVec k1 = f(s, t);
        const RocketVec k2 = f(at(s, k1, dt / 2), t + dt / 2);
        const RocketVec k3 = f(at(s, k2, dt / 2), t + dt / 2);
        const RocketVec k4 = f(at(s, k3, dt), t + dt);
        s.state += dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        s.quat().normalize();
        t += dt;
    }
    CHECK_NEAR((H_inertial(s, t) - H0).norm() / H0.norm(), 0.0, 1e-7);
}

// holding the engine while the core pitches: the servo has to swing N with it, I_twd q_dot
// (thrust runs through the pivot, so on its own it puts no load on the hinge)
static void test_rocket_hinge_torque() {
    Rocket r = BSIM::generate_example_rocket();
    RocketEnvironment env;
    env.gravity = false;
    RocketControls u = r.controls();
    u.throttle = 1.0;
    RocketTerms T;

    BSIM::rocket_derivatives(r.params, env, u, rocket_vacuum(), r.state, 0.0, &T);
    CHECK_NEAR(T.hinge.norm(), 0.0, 1e-9); // straight thrust, nothing turning

    u.gimbal_p = 2.0 * R_DEG;
    const RocketVec xd =
        BSIM::rocket_derivatives(r.params, env, u, rocket_vacuum(), r.state, 0.0, &T);
    const double q_dot = xd(BSIM::IDX::RATES + 1);
    const double I_twd = rocket_I_twd(r.params, T.mp.x_cm);
    CHECK(q_dot > 0.0);
    CHECK_NEAR(T.hinge.x() / (-I_twd * q_dot), 1.0, 0.01);
    CHECK_NEAR(T.hinge.y(), 0.0, 1e-9);
}

// --- hydraulic tvc (force_models/tvc_model.hpp), numbers from the Ember TVC actuator notes ---
static BSIM::TvcParams tvc_example() {
    return BSIM::tvc_params_for(BSIM::generate_example_rocket().params.engine);
}

// runs the actuator for T seconds at a 1 ms outer step, returns delta_p every step
static std::vector<double> tvc_run(const BSIM::TvcParams &p, BSIM::TvcState &s,
                                   const BSIM::TvcInputs &in, double T, double dt = 1e-3) {
    std::vector<double> dp;
    for (int i = 0; i < static_cast<int>(std::round(T / dt)); i++) {
        s = BSIM::tvc_step(p, s, in, dt);
        dp.push_back(s(0));
    }
    return dp;
}

// sections 03-04: straight length, moment arms, which piston does what, and the arm changing
static void test_tvc_kinematics_match_notes() {
    const BSIM::TvcParams p = tvc_example();
    const BSIM::TvcKinematics k0 = BSIM::tvc_kinematics(p, Eigen::Vector2d::Zero());
    for (int i = 0; i < 4; i++) {
        CHECK_NEAR(k0.l(i), 0.2657, 1e-4);
    }
    BSIM::Matrix42d J_notes;
    J_notes << 0, -0.126, 0.126, 0, 0, 0.126, -0.126, 0;
    CHECK_NEAR((k0.J - J_notes).cwiseAbs().maxCoeff(), 0.0, 1e-3);

    // pitched 8 deg: arms 117 and 135 mm, and the yaw pistons shorten 0.55 mm
    const BSIM::TvcKinematics k8 = BSIM::tvc_kinematics(p, Eigen::Vector2d(8 * R_DEG, 0));
    CHECK_NEAR(k8.J(1, 0), 0.117, 2e-3);
    CHECK_NEAR(-k8.J(3, 0), 0.135, 2e-3);
    CHECK_NEAR(k0.l(0) - k8.l(0), 0.55e-3, 0.05e-3);
    CHECK_NEAR(k0.l(2) - k8.l(2), 0.55e-3, 0.05e-3);
}

// l_dot = J delta_dot, against finite differences of the lengths themselves
static void test_tvc_jacobian_matches_finite_difference() {
    const BSIM::TvcParams p = tvc_example();
    const Eigen::Vector2d d(6 * R_DEG, -4 * R_DEG);
    const BSIM::TvcKinematics k = BSIM::tvc_kinematics(p, d);
    const double h = 1e-7;
    for (int j = 0; j < 2; j++) {
        Eigen::Vector2d e = Eigen::Vector2d::Zero();
        e(j) = h;
        const Eigen::Vector4d fd =
            (BSIM::tvc_kinematics(p, d + e).l - BSIM::tvc_kinematics(p, d - e).l) / (2 * h);
        CHECK_NEAR((fd - k.J.col(j)).norm(), 0.0, 1e-8);
    }
}

// section 10: four lengths back to two angles, a few gauss newton steps
static void test_tvc_forward_kinematics() {
    const BSIM::TvcParams p = tvc_example();
    const Eigen::Vector2d d(9 * R_DEG, 7 * R_DEG);
    double res = 1.0;
    const Eigen::Vector2d back = BSIM::tvc_forward_kinematics(p, BSIM::tvc_kinematics(p, d).l,
                                                              Eigen::Vector2d::Zero(), 4, &res);
    CHECK_NEAR((back - d).norm(), 0.0, 1e-10);
    CHECK_NEAR(res, 0.0, 1e-12);
}

// section 08 figure 11: an 8 deg step slews at the valves' flow limit, v0 / arm = 91 deg/s, and
// lands on it. against 150 N m it slows to about 60 deg/s and settles short (load droop, 7.7 deg)
static void test_tvc_step_slew_and_droop() {
    const BSIM::TvcParams p = tvc_example();
    auto slew = [](const std::vector<double> &dp, double dt) {
        double fastest = 0.0;
        for (size_t i = 1; i < dp.size(); i++) {
            fastest = std::max(fastest, (dp[i] - dp[i - 1]) / dt);
        }
        return fastest / R_DEG;
    };
    BSIM::TvcInputs in;
    in.delta_cmd << 8 * R_DEG, 0.0;

    BSIM::TvcState s = BSIM::tvc_rest();
    const std::vector<double> light = tvc_run(p, s, in, 0.4);
    CHECK_NEAR(slew(light, 1e-3), 91.0, 6.0);
    CHECK_NEAR(light.back() / R_DEG, 8.0, 0.05);

    in.load << -150.0, 0.0;
    s = BSIM::tvc_rest();
    const std::vector<double> loaded = tvc_run(p, s, in, 0.6);
    CHECK_NEAR(slew(loaded, 1e-3), 60.0, 8.0);
    CHECK(loaded.back() / R_DEG < 7.95 && loaded.back() / R_DEG > 7.4);
}

// figure 12: kick the held nozzle, it rings at the oil spring's frequency, about 92 Hz
static void test_tvc_oil_spring_rings_near_92_hz() {
    const BSIM::TvcParams p = tvc_example();
    BSIM::TvcState s = BSIM::tvc_rest();
    BSIM::TvcInputs in;
    in.load << 200.0, 0.0;
    s = BSIM::tvc_step(p, s, in, 0.5e-3);
    in.load.setZero();
    // the rate swings back and forth at the ringing frequency, time two successive reversals
    const double dt = 2e-5;
    std::vector<double> rate;
    for (int i = 0; i < 1500; i++) {
        s = BSIM::tvc_step(p, s, in, dt);
        rate.push_back(s(2));
    }
    std::vector<double> flips;
    for (size_t i = 1; i < rate.size() && flips.size() < 3; i++) {
        if ((rate[i - 1] < 0.0) != (rate[i] < 0.0)) {
            flips.push_back(i * dt);
        }
    }
    CHECK(flips.size() >= 3);
    if (flips.size() >= 3) {
        CHECK_NEAR(1.0 / (flips[2] - flips[0]), 92.0, 12.0); // a full period is two reversals
    }
}

static void test_rocket_jet_damping_and_J_dot() {
    Rocket r = BSIM::generate_example_rocket();
    RocketEnvironment env;
    env.gravity = false;
    RocketControls u = r.controls();
    u.throttle = 1.0;
    const RocketAir air = rocket_vacuum();

    const double q = 0.5;
    r.state.rates() = Eigen::Vector3d(0.0, q, 0.0);

    RocketTerms T;
    const RocketVec xd = BSIM::rocket_derivatives(r.params, env, u, air, r.state, 0.0, &T);
    const double m_dot_e = T.engine.m_dot_e;
    const double l_e = T.mp.x_cm - (r.params.engine.x_G - r.params.engine.L_n);

    CHECK_NEAR(T.M_jet.y(), -m_dot_e * l_e * l_e * q, 1e-9);
    CHECK_NEAR(T.M_J_dot.y(), -T.J_dot(1, 1) * q, 1e-12);
    CHECK(T.M_J_dot.y() > 0.0);

    CHECK_VEC_NEAR(T.F_cor, Eigen::Vector3d(0.0, 0.0, -2.0 * m_dot_e * l_e * q), 1e-9);

    CHECK_NEAR(xd(BSIM::IDX::RATES + 1), (T.M_jet.y() + T.M_J_dot.y()) / T.mp.It, 1e-12);

    env.jet_damping = false;
    env.J_dot = false;
    env.coriolis = false;
    const RocketVec off = BSIM::rocket_derivatives(r.params, env, u, air, r.state, 0.0);
    CHECK_NEAR(off(BSIM::IDX::RATES + 1), 0.0, 1e-12);
}

static RocketParams rocket_cylinder(int n) {
    RocketParams p;
    p.d = 0.3;
    p.C_dc = 1.1;
    const double dx = 8.0 / n;
    for (int i = 0; i < n; i++) {
        p.slices.push_back({.x = -4.0 + (i + 0.5) * dx, .d = 0.3, .dx = dx});
    }
    return p;
}

static void test_rocket_crossflow_damping_matches_openrocket() {
    const RocketParams p = rocket_cylinder(800);
    BSIM::RocketAirData ad;
    ad.rho = 1.225;

    const double expected = 0.275 * 1.225 * 0.15 * (std::pow(4.0, 4) + std::pow(4.0, 4));
    const BSIM::Wrench up = BSIM::rocket_crossflow(p, ad, Eigen::Vector3d(0.0, 1.0, 0.0), 0.0);
    CHECK_NEAR(up.M.y(), -expected, 1e-3 * expected);
    CHECK_NEAR(up.F.z(), 0.0, 1e-9);

    const BSIM::Wrench yaw = BSIM::rocket_crossflow(p, ad, Eigen::Vector3d(0.0, 0.0, -1.0), 0.0);
    CHECK_NEAR(yaw.M.z(), expected, 1e-3 * expected);
}

static void test_rocket_crossflow_without_rotation_is_body_lift() {
    const RocketParams p = rocket_cylinder(80);
    BSIM::RocketAirData ad;
    ad.rho = 1.225;
    ad.v_r = Eigen::Vector3d(50.0, 3.0, 4.0);

    const BSIM::Wrench w = BSIM::rocket_crossflow(p, ad, Eigen::Vector3d::Zero(), 0.0);
    const double k = -0.5 * 1.225 * 1.1 * (8.0 * 0.3) * 5.0;
    CHECK_VEC_NEAR(w.F, Eigen::Vector3d(0.0, k * 3.0, k * 4.0), 1e-9);
    CHECK_VEC_NEAR(w.M, Eigen::Vector3d::Zero(), 1e-9);
}

static void test_rocket_grid_fins() {
    const RocketParams p = BSIM::generate_example_rocket().params;
    const double x_cm = BSIM::rocket_mass_properties(p, p.m_dry + 60.0).x_cm;
    BSIM::RocketAirData ad;
    ad.rho = 1.225;
    ad.v_r = Eigen::Vector3d(50.0, 0.0, 0.0);
    RocketControls u;
    u.grid_fins_deployed = true;

    u.fins = {5 * R_DEG, 5 * R_DEG, 5 * R_DEG, 5 * R_DEG};
    BSIM::Wrench w = BSIM::rocket_grid_fins(p, u, ad, Eigen::Vector3d::Zero(), x_cm);
    CHECK(w.M.x() < 0.0);
    CHECK_NEAR(w.F.y(), 0.0, 1e-9);
    CHECK_NEAR(w.F.z(), 0.0, 1e-9);
    CHECK_NEAR(w.M.y(), 0.0, 1e-9);
    CHECK_NEAR(w.M.z(), 0.0, 1e-9);

    u.fins = {5 * R_DEG, 0.0, -5 * R_DEG, 0.0};
    w = BSIM::rocket_grid_fins(p, u, ad, Eigen::Vector3d::Zero(), x_cm);
    CHECK(w.M.y() > 0.0);
    CHECK_NEAR(w.M.x(), 0.0, 1e-9);

    ad.v_r = Eigen::Vector3d(-50.0, 0.0, 0.0);
    const BSIM::Wrench back = BSIM::rocket_grid_fins(p, u, ad, Eigen::Vector3d::Zero(), x_cm);
    CHECK_NEAR(back.M.y(), -w.M.y(), 1e-9);
}

static void test_rocket_grid_fins_stowed_until_deployed() {
    Rocket r = BSIM::generate_example_rocket();
    const double x_cm = BSIM::rocket_mass_properties(r.params, r.state.mass()).x_cm;
    BSIM::RocketAirData ad;
    ad.rho = 1.225;
    ad.v_r = Eigen::Vector3d(50.0, 2.0, 3.0);
    const Eigen::Vector3d w(0.1, 0.2, 0.3);
    RocketControls u;
    u.fins = {5 * R_DEG, 0.0, -5 * R_DEG, 0.0};

    BSIM::Wrench f = BSIM::rocket_grid_fins(r.params, u, ad, w, x_cm);
    CHECK_VEC_NEAR(f.F, Eigen::Vector3d::Zero(), 0.0);
    CHECK_VEC_NEAR(f.M, Eigen::Vector3d::Zero(), 0.0);

    u.grid_fins_deployed = true;
    f = BSIM::rocket_grid_fins(r.params, u, ad, w, x_cm);
    CHECK(f.F.norm() > 0.0);

    r.commands.fins = {10 * R_DEG, 10 * R_DEG, 10 * R_DEG, 10 * R_DEG};
    for (int i = 0; i < 100; i++) {
        r.step_actuators(0.01);
    }
    CHECK_NEAR(r.controls().fins[0], 0.0, 1e-12);

    r.commands.grid_fins_deployed = true;
    for (int i = 0; i < 100; i++) {
        r.step_actuators(0.01);
    }
    CHECK_NEAR(r.controls().fins[0], 10 * R_DEG, 1e-3);
}

static void test_rocket_on_pad_engine_off_falls() {
    const Rocket r = BSIM::generate_example_rocket();
    const RocketVec xd =
        BSIM::rocket_derivatives(r.params, r.env, r.controls(), RocketAir{}, r.state, 0.0);

    CHECK_VEC_NEAR(Eigen::Vector3d(xd.segment<3>(BSIM::IDX::VEL)),
                   Eigen::Vector3d(0.0, 0.0, BSIM::ISA_G0), 1e-12);
    CHECK_VEC_NEAR(Eigen::Vector3d(xd.segment<3>(BSIM::IDX::RATES)), Eigen::Vector3d::Zero(),
                   1e-12);
    CHECK_NEAR(xd(BSIM::ROCKET_IDX::R_MASS), 0.0, 1e-12);

    const BSIM::Matrix3d R = BSIM::rotation(r.state.quat());
    CHECK_VEC_NEAR(Eigen::Vector3d(R * Eigen::Vector3d::UnitX()), Eigen::Vector3d(0.0, 0.0, -1.0),
                   1e-12);
}

static void test_rocket_torque_free_conserves_momentum() {
    Rocket r = BSIM::generate_example_rocket();
    RocketEnvironment env;
    env.gravity = false;
    const RocketControls u = r.controls();
    const RocketAir air = rocket_vacuum();

    r.state.rates() = Eigen::Vector3d(2.0, 0.3, -0.1);
    const auto mp = BSIM::rocket_mass_properties(r.params, r.state.mass());
    auto H = [&](const RocketState &s) -> Eigen::Vector3d {
        return BSIM::rotation(s.quat()) * mp.J() * s.rates();
    };
    const Eigen::Vector3d H0 = H(r.state);

    RocketState x = r.state;
    const double dt = 1e-3;
    for (int i = 0; i < 5000; i++) {
        x = rocket_rk4(r.params, env, u, air, x, i * dt, dt);
    }
    CHECK_VEC_NEAR(H(x), H0, 1e-7 * H0.norm());
}

static void test_rocket_example_lifts_off() {
    Rocket r = BSIM::generate_example_rocket();
    r.commands.throttle = 1.0;
    r.commands.gimbal_p = 1.0 * R_DEG;
    r.commands.fins = {2 * R_DEG, 0.0, -2 * R_DEG, 0.0};
    RocketAir air;

    const double dt = 0.01;
    for (int i = 0; i < 300; i++) {
        r.step_actuators(dt);
        r.state = rocket_rk4(r.params, r.env, r.controls(), air, r.state, i * dt, dt);
    }

    CHECK(r.state.state.allFinite());
    CHECK(-r.state.pos().z() > 10.0);
    CHECK(r.state.mass() < r.params.m_dry + 60.0);
    CHECK_NEAR(r.state.quat().norm(), 1.0, 1e-12);
    CHECK_NEAR(r.controls().gimbal_p, 1.0 * R_DEG, 1e-3);
}

int main() {
    test_rotation_is_orthonormal();
    test_rotation_sign_conventions();
    test_euler_rates_identity_when_level();
    test_quat_rotation_matches_euler();
    test_quat_euler_round_trip();
    test_quat_rate_matches_euler_rates();
    test_constant_force_gives_linear_velocity();
    test_yawed_forward_flight_moves_east();
    test_angular_accel_from_rest_matches_Jinv();
    test_gyroscopic_terms_match_vector_form();
    test_coriolis_term_matches_vector_form();
    test_roll_yaw_coupling();
    test_torque_free_conserves_energy_and_momentum();
    test_quat_stays_unit();
    test_pitch_through_vertical();
    test_drone_gravity_only();
    test_air_data();
    test_lift_stall();
    test_drag_stall();
    test_longitudinal_is_rotated_lift_drag();
    test_pitch_stability();
    test_lateral_symmetry();
    test_propulsion();
    test_zagi_at_rest_is_gravity_only();
    test_zagi_flies_without_nan();
    test_air_data_with_wind();
    test_dryden_gust_rms();
    test_world_calm_matches_body_system();
    test_world_turbulent_flight();
    test_specific_force_matches_state_derivatives();
    test_specific_force_free_fall_and_hover();
    test_pressure_models();
    test_magnetic_heading_tilt_compensation();
    test_gauss_markov();
    test_ground_speed_course();
    test_ideal_sensors_read_truth();
    test_sensor_sample_rates();
    test_sensor_noise_statistics();
    test_saturate_and_rate_limit();
    test_sample_clock();
    test_integrator_and_differentiator();
    test_low_pass();
    test_pid_wraps_angles();
    test_pid_anti_windup();
    test_true_control_state();
    test_autopilot_holds_between_samples();
    test_estimator_jacobians();
    test_autopilots_fly_on_estimate();
    // test_gravity_is_gradient_of_potential();
    // test_circular_orbit();
    // test_cubesat_full_orbit();
    test_conic_qp();
    test_conic_second_order_cone();
    test_problem_builder_qp();
    test_scvx_f_jac_matches_finite_differences();
    test_scvx_worked_example();
    test_scvx_path_following_h();
    test_scvx_nmpc_with_model_error();
    test_lookup1();
    test_lookup2();
    test_tables_reject_bad_breakpoints();
    test_load_tables_from_csv();
    test_isa_sea_level();
    test_isa_matches_standard_tables();
    test_isa_is_continuous();
    test_rocket_axial_multiplier_matches_openrocket();
    test_rocket_axial_tail_first_is_flat_plate();
    test_rocket_base_drag_drops_while_burning();
    test_rocket_cd0_matches_openrocket_total();
    test_rocket_mass_properties();
    test_rocket_thrust_with_altitude_and_curve();
    test_rocket_tsiolkovsky();
    test_rocket_tvc_moment_signs();
    test_rocket_gimbal_massless_or_still_adds_nothing();
    test_rocket_gimbal_tail_wags_dog();
    test_rocket_gimbal_coriolis_coupling();
    test_rocket_gimbal_conserves_angular_momentum();
    test_rocket_hinge_torque();
    test_tvc_kinematics_match_notes();
    test_tvc_jacobian_matches_finite_difference();
    test_tvc_forward_kinematics();
    test_tvc_step_slew_and_droop();
    test_tvc_oil_spring_rings_near_92_hz();
    test_rocket_jet_damping_and_J_dot();
    test_rocket_crossflow_damping_matches_openrocket();
    test_rocket_crossflow_without_rotation_is_body_lift();
    test_rocket_grid_fins();
    test_rocket_grid_fins_stowed_until_deployed();
    test_rocket_on_pad_engine_off_falls();
    test_rocket_torque_free_conserves_momentum();
    test_rocket_example_lifts_off();

    std::printf("%d/%d passed\n (pray its all right xD)", g_checks - g_failures, g_checks);
    return g_failures == 0 ? 0 : 1;
}
