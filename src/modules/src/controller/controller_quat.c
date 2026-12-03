// Quaternion-based AE483 controller and observer.
//
// Same LQR structure as controller_ae483.c (motor lag states tau_x, tau_y and
// integral action e_x, e_y, e_z), with the attitude described by the unit
// quaternion q = (q_w, q_x, q_y, q_z) (Hamilton, scalar first, body -> world)
// instead of yaw, pitch, roll. Equations of motion (quat_controller.ipynb):
//
//   p_dot = R(q) v
//   q_dot = 1/2 q (x) [0, w]        (component form: q_w_dot = -1/2 (q_x w_x + q_y w_y + q_z w_z), ...)
//   v_dot = v x w + R(q)^T [0, 0, -g] + [0, 0, f_z / m]
//   w_dot = J^-1 (tau - w x J w)
//
// The LQR is designed on the vector part (q_x, q_y, q_z), with q_w fixed by
// |q| = 1. Near hover q_v ~= (phi, theta, psi) / 2, so with Q weights four
// times the Euler ones the gains on q_v are exactly twice the Euler gains on
// the angles and the two controllers are the same linear controller. What the
// quaternion adds is how the errors are formed away from hover:
//
//  - attitude error q_e = q_des^-1 (x) q, sign chosen so q_e,w >= 0: the
//    error is the shortest rotation (no +/-180 deg yaw wrap, no unwinding of
//    extra turns, no gimbal singularity), and yaw setpoints are honored
//  - the yaw error is limited to +/- yaw_err_max, so a large yaw error (as a
//    weak motor's drag-torque imbalance can cause) cannot saturate motors
//    needed for roll and pitch
//  - position and integral errors are rotated into the current heading frame,
//    so the roll/pitch position loop stays correct at any yaw
//  - f_z is divided by R33 = cos(tilt) so vertical thrust is kept when tilted
//  - velocity from the default observer is rotated into the body frame with
//    R(q)^T, using the quaternion the Kalman filter estimates directly
//
// Fault-tolerant extensions (ae483qp.yaw_last, .dob, .lag_rot; all on by
// default; quad_sim.py mirrors them):
//
//  - yaw-last allocation: roll/pitch torque and thrust are allocated first and
//    the yaw torque is clipped to whatever the motor limits leave. Without it,
//    a motor weaker than its hover limit (hover command / 65535) loses roll or
//    pitch and crashes. With it, the drone keeps its tilt and position and
//    spins up about z instead, which lowers the limit to the point where the
//    other diagonal pair saturates (about 0.41-0.56 instead of 0.67-0.84 on
//    the lab08 drone). The spin keeps accelerating unless aerodynamic yaw
//    damping balances it, so flights in that regime must be short.
//  - with yaw_last, the tilt error is formed in the current heading frame
//    (q_des yawed to psi) and the yaw error separately, so a large or growing
//    yaw error does not rotate the roll/pitch feedback
//  - disturbance observer: the body torque deficit tau_model - tau_measured,
//    with tau_model the torque the (clipped) commands should produce after the
//    motor lag and tau_measured = J dw/dt + w x J w, is low-pass filtered
//    (tau_d) and added to the roll/pitch torque commands. This is the fault
//    residual used directly for control: a weak motor's torque deficit is
//    body-fixed, which the world-frame position integrator cannot cancel once
//    the drone spins (it orbits instead)
//  - lag rotation: the roll/pitch torque command is rotated by -w_z tau_m so it
//    points where it should once the motor lag has passed
//
// The custom observer propagates the full nonlinear kinematics above with the
// gyro and accelerometer, and corrects with the constant gains L designed in
// quat_observer.ipynb (parameters l_<state>_<output>).

#include "controller_quat.h"
#include "controller_ae483.h"
#include "stabilizer_types.h"
#include "log.h"
#include "param.h"
#include "num.h"
#include "math3d.h"
#include "motor_fdi.h"
#include "observer_mocap.h"

// Measurements
static float n_x = 0.0f;
static float n_y = 0.0f;
static float r = 0.0f;
static float a_z = 0.0f;

// Constants
static const float k_flow = 4.09255568f;
static const float g = 9.81f;
static const float J_x = 0.000282f;
static const float J_y = 0.000252f;
static const float J_z = 0.000366f;
static const float dt = 0.002f;           // 500 Hz
static const float p_z_min = 0.1f;        // smallest height used to predict flow

// State (from the custom observer or from the default observer)
static float p_x = 0.0f;
static float p_y = 0.0f;
static float p_z = 0.0f;
static float q_w = 1.0f;
static float q_x = 0.0f;
static float q_y = 0.0f;
static float q_z = 0.0f;
static float v_x = 0.0f;
static float v_y = 0.0f;
static float v_z = 0.0f;
static float w_x = 0.0f;
static float w_y = 0.0f;
static float w_z = 0.0f;
static float tau_x = 0.0f;
static float tau_y = 0.0f;
static float w_x_old = 0.0f;
static float w_y_old = 0.0f;
static float psi = 0.0f;                  // yaw of q (rad, for the heading frame and logging)

// Errors used by the control law
static float qe_x = 0.0f;                 // attitude error (vector part of q_des^-1 (x) q)
static float qe_y = 0.0f;
static float qe_z = 0.0f;
static float ep_x = 0.0f;                 // position error in the heading frame
static float ep_y = 0.0f;
static float e_x_w = 0.0f;                // integrated position error (world frame)
static float e_y_w = 0.0f;
static float e_x = 0.0f;                  // integrated position error (heading frame)
static float e_y = 0.0f;
static float e_z = 0.0f;

// Measurement errors (C x + D u - y)
static float n_x_err = 0.0f;
static float n_y_err = 0.0f;
static float r_err = 0.0f;

// Inputs
static float tau_x_cmd = 0.0f;
static float tau_y_cmd = 0.0f;
static float tau_z = 0.0f;
static float f_z = 0.0f;

// Desired position and yaw
static float p_x_des = 0.0f;
static float p_y_des = 0.0f;
static float p_z_des = 0.0f;
static float psi_des = 0.0f;

// Motor power command
static uint16_t m_1 = 0;
static uint16_t m_2 = 0;
static uint16_t m_3 = 0;
static uint16_t m_4 = 0;

// Settings (group ae483qp - not gains, so not sent by set_gains)
static float yaw_err_max = 30.0f;         // deg, limit on the yaw error
static uint8_t tilt_comp = 1;             // 1 = divide f_z by cos(tilt)
static uint8_t yaw_last = 1;              // 1 = give up yaw torque first when motors saturate
static uint8_t dob = 1;                   // 1 = cancel the measured body torque deficit
static float tau_d = 0.1f;                // s, disturbance observer filter
static float mot_lag = 0.036f;            // s, motor lag (disturbance observer model, lag rotation)
static float lag_rot = 1.0f;              // gain on the -w_z mot_lag rotation of the torque command (0 = off)

// Fault-tolerant extensions: state
static float d_hat_x = 0.0f;              // filtered torque deficit (N m), added to tau_x_cmd
static float d_hat_y = 0.0f;
static float tau_mod_x = 0.0f;            // torque the commands should produce, after the motor lag
static float tau_mod_y = 0.0f;
static float tau_z_alloc = 0.0f;          // yaw torque actually allocated

// Gains (these are set by flight.py from gains_quat.json - do not edit the values here)
static float eq_tau_x_cmd = 0.0f;
static float k_tau_x_cmd_p_y = 0.0f;
static float k_tau_x_cmd_q_x = 0.0f;
static float k_tau_x_cmd_v_y = 0.0f;
static float k_tau_x_cmd_w_x = 0.0f;
static float k_tau_x_cmd_tau_x = 0.0f;
static float k_tau_x_cmd_e_y = 0.0f;
static float eq_tau_y_cmd = 0.0f;
static float k_tau_y_cmd_p_x = 0.0f;
static float k_tau_y_cmd_q_y = 0.0f;
static float k_tau_y_cmd_v_x = 0.0f;
static float k_tau_y_cmd_w_y = 0.0f;
static float k_tau_y_cmd_tau_y = 0.0f;
static float k_tau_y_cmd_e_x = 0.0f;
static float eq_tau_z = 0.0f;
static float k_tau_z_q_z = 0.0f;
static float k_tau_z_w_z = 0.0f;
static float eq_f_z = 0.0f;
static float k_f_z_p_z = 0.0f;
static float k_f_z_v_z = 0.0f;
static float k_f_z_e_z = 0.0f;

// Observer gains L (set by flight.py from gains_quat.json, written by quat_observer.ipynb)
static float l_q_y_n_x = 0.0f;
static float l_v_x_n_x = 0.0f;
static float l_q_x_n_y = 0.0f;
static float l_v_y_n_y = 0.0f;
static float l_p_z_r = 0.0f;
static float l_v_z_r = 0.0f;

static void resetObserver(void)
{
  p_x = 0.0f;
  p_y = 0.0f;
  p_z = 0.0f;
  q_w = 1.0f;
  q_x = 0.0f;
  q_y = 0.0f;
  q_z = 0.0f;
  v_x = 0.0f;
  v_y = 0.0f;
  v_z = 0.0f;
  mocapObserverReset();
}

// State from the motion capture observer (observer_mocap.c), which estimates
// yaw, pitch, roll (ZYX) and body velocity; q is the same attitude.
static void stateFromMocapObserver(void)
{
  mocapObserverUpdate(w_x, w_y, w_z, a_z, dt);
  const mocapObserverState_t *o = mocapObserverState();
  p_x = o->p_x;
  p_y = o->p_y;
  p_z = o->p_z;
  const float cy = cosf(0.5f * o->psi), sy = sinf(0.5f * o->psi);
  const float cp = cosf(0.5f * o->theta), sp = sinf(0.5f * o->theta);
  const float cr = cosf(0.5f * o->phi), sr = sinf(0.5f * o->phi);
  q_w = cy * cp * cr + sy * sp * sr;
  q_x = cy * cp * sr - sy * sp * cr;
  q_y = cy * sp * cr + sy * cp * sr;
  q_z = sy * cp * cr - cy * sp * sr;
  v_x = o->v_x;
  v_y = o->v_y;
  v_z = o->v_z;
}

static void normalizeQuaternion(void)
{
  const float n = sqrtf(q_w * q_w + q_x * q_x + q_y * q_y + q_z * q_z);
  if (n > 1e-6f) {
    q_w /= n;
    q_x /= n;
    q_y /= n;
    q_z /= n;
  } else {
    q_w = 1.0f;
    q_x = 0.0f;
    q_y = 0.0f;
    q_z = 0.0f;
  }
}

// q <- q (x) [d_w, d_x, d_y, d_z]
static void rotateBy(float d_w, float d_x, float d_y, float d_z)
{
  const float a_w = q_w * d_w - q_x * d_x - q_y * d_y - q_z * d_z;
  const float a_x = q_w * d_x + q_x * d_w + q_y * d_z - q_z * d_y;
  const float a_y = q_w * d_y - q_x * d_z + q_y * d_w + q_z * d_x;
  const float a_z_ = q_w * d_z + q_x * d_y - q_y * d_x + q_z * d_w;
  q_w = a_w;
  q_x = a_x;
  q_y = a_y;
  q_z = a_z_;
}

static void observerUpdate(void)
{
  // Rotation matrix R(q) (body -> world)
  const float R11 = 1.0f - 2.0f * (q_y * q_y + q_z * q_z);
  const float R12 = 2.0f * (q_x * q_y - q_w * q_z);
  const float R13 = 2.0f * (q_x * q_z + q_w * q_y);
  const float R21 = 2.0f * (q_x * q_y + q_w * q_z);
  const float R22 = 1.0f - 2.0f * (q_x * q_x + q_z * q_z);
  const float R23 = 2.0f * (q_y * q_z - q_w * q_x);
  const float R31 = 2.0f * (q_x * q_z - q_w * q_y);
  const float R32 = 2.0f * (q_y * q_z + q_w * q_x);
  const float R33 = 1.0f - 2.0f * (q_x * q_x + q_y * q_y);

  // C x + D u - y, using the nonlinear measurement model at the current
  // estimate (flow scales with 1 / height, range with 1 / cos(tilt))
  const float h = fmaxf(p_z, p_z_min);
  n_x_err = k_flow * (v_x / h - w_y) - n_x;
  n_y_err = k_flow * (v_y / h + w_x) - n_y;
  r_err = p_z / fmaxf(R33, 0.5f) - r;

  // Position: p_dot = R(q) v
  const float pd_x = R11 * v_x + R12 * v_y + R13 * v_z;
  const float pd_y = R21 * v_x + R22 * v_y + R23 * v_z;
  const float pd_z = R31 * v_x + R32 * v_y + R33 * v_z;

  // Velocity: v_dot = v x w + R^T [0, 0, -g] + [0, 0, a_z]
  const float vd_x = (v_y * w_z - v_z * w_y) - g * R31;
  const float vd_y = (v_z * w_x - v_x * w_z) - g * R32;
  const float vd_z = (v_x * w_y - v_y * w_x) - g * R33 + a_z;

  p_x += dt * pd_x;
  p_y += dt * pd_y;
  p_z += dt * (pd_z - l_p_z_r * r_err);
  v_x += dt * (vd_x - l_v_x_n_x * n_x_err);
  v_y += dt * (vd_y - l_v_y_n_y * n_y_err);
  v_z += dt * (vd_z - l_v_z_r * r_err);

  // Attitude: q <- q (x) exp(1/2 w dt), then the correction to the vector
  // part (in the body frame), then renormalize
  const float wn = sqrtf(w_x * w_x + w_y * w_y + w_z * w_z);
  const float half = 0.5f * wn * dt;
  const float s = (wn > 1e-9f) ? sinf(half) / wn : 0.5f * dt;
  rotateBy(cosf(half), s * w_x, s * w_y, s * w_z);
  rotateBy(1.0f, -dt * l_q_x_n_y * n_y_err, -dt * l_q_y_n_x * n_x_err, 0.0f);
  normalizeQuaternion();
}

static void stateFromDefaultObserver(const state_t *state)
{
  p_x = state->position.x;
  p_y = state->position.y;
  p_z = state->position.z;
  // Not adjusted for the legacy pitch sign (unlike state->attitude), so this is
  // already the AE483 body frame. Use the named members: in quaternion_t, q0
  // is an alias of x, not of w.
  q_w = state->attitudeQuaternion.w;
  q_x = state->attitudeQuaternion.x;
  q_y = state->attitudeQuaternion.y;
  q_z = state->attitudeQuaternion.z;
  normalizeQuaternion();

  // v (body) = R(q)^T v (world)
  const float R11 = 1.0f - 2.0f * (q_y * q_y + q_z * q_z);
  const float R12 = 2.0f * (q_x * q_y - q_w * q_z);
  const float R13 = 2.0f * (q_x * q_z + q_w * q_y);
  const float R21 = 2.0f * (q_x * q_y + q_w * q_z);
  const float R22 = 1.0f - 2.0f * (q_x * q_x + q_z * q_z);
  const float R23 = 2.0f * (q_y * q_z - q_w * q_x);
  const float R31 = 2.0f * (q_x * q_z - q_w * q_y);
  const float R32 = 2.0f * (q_y * q_z + q_w * q_x);
  const float R33 = 1.0f - 2.0f * (q_x * q_x + q_y * q_y);
  const float vw_x = state->velocity.x;
  const float vw_y = state->velocity.y;
  const float vw_z = state->velocity.z;
  v_x = R11 * vw_x + R21 * vw_y + R31 * vw_z;
  v_y = R12 * vw_x + R22 * vw_y + R32 * vw_z;
  v_z = R13 * vw_x + R23 * vw_y + R33 * vw_z;
}

// Allocation with the yaw torque given up first. Roll/pitch torque and thrust
// fix a_i = sx A tau_x + sy A tau_y + B f_z; the yaw torque moves every motor
// by sz_i C tau_z. Keep tau_z as commanded if 0 <= a_i + sz_i C tau_z <= U_i
// for all motors, otherwise clip it to the feasible interval (or take the
// middle of the two binding limits if there is none). U_i is the largest
// command motor i can take before compensation divides it by eta_hat.
static float allocateYawLast(float tx, float ty, float tz, float fz, float m_f[4])
{
  static const float sx[4] = {-1.0f, -1.0f,  1.0f,  1.0f};
  static const float sy[4] = {-1.0f,  1.0f,  1.0f, -1.0f};
  static const float sz[4] = {-1.0f,  1.0f, -1.0f,  1.0f};
  float a[4];
  float lo = -1e9f;
  float hi = 1e9f;
  for (int i = 0; i < 4; i++) {
    a[i] = sx[i] * FDI_MIX_TAU_XY * tx + sy[i] * FDI_MIX_TAU_XY * ty + FDI_MIX_F_Z * fz;
    const float U = 65535.0f * motorFdiCompFactor(i);
    float l = -a[i] / (sz[i] * FDI_MIX_TAU_Z);
    float h = (U - a[i]) / (sz[i] * FDI_MIX_TAU_Z);
    if (l > h) {
      const float t = l;
      l = h;
      h = t;
    }
    lo = fmaxf(lo, l);
    hi = fminf(hi, h);
  }
  const float tz_used = (lo <= hi) ? constrain(tz, lo, hi) : 0.5f * (lo + hi);
  for (int i = 0; i < 4; i++) {
    m_f[i] = a[i] + sz[i] * FDI_MIX_TAU_Z * tz_used;
  }
  return tz_used;
}

void controllerQuatInit(void)
{
  resetObserver();
  e_x_w = 0.0f;
  e_y_w = 0.0f;
  e_z = 0.0f;
  d_hat_x = 0.0f;
  d_hat_y = 0.0f;
  tau_mod_x = 0.0f;
  tau_mod_y = 0.0f;
  motorFdiInit();
}

bool controllerQuatTest(void)
{
  return true;
}

void controllerQuat(control_t *control,
                    const setpoint_t *setpoint,
                    const sensorData_t *sensors,
                    const state_t *state,
                    const stabilizerStep_t stabilizerStep)
{
  // Make sure this function only runs at 500 Hz
  if (!RATE_DO_EXECUTE(ATTITUDE_RATE, stabilizerStep)) {
    return;
  }

  const bool gains_are_set = ae483GainsAreSet();

  // Desired position and yaw
  p_x_des = setpoint->position.x;
  p_y_des = setpoint->position.y;
  p_z_des = setpoint->position.z;
  psi_des = (setpoint->mode.yaw == modeAbs) ? radians(setpoint->attitude.yaw) : 0.0f;

  // Measurements
  w_x = radians(sensors->gyro.x);
  w_y = radians(sensors->gyro.y);
  w_z = radians(sensors->gyro.z);
  a_z = g * sensors->acc.z;
  ae483GetFlowAndRange(&n_x, &n_y, &r);

  // Torques by finite difference
  tau_x = J_x * (w_x - w_x_old) / dt;
  tau_y = J_y * (w_y - w_y_old) / dt;
  w_x_old = w_x;
  w_y_old = w_y;

  if (ae483ConsumeResetObserver()) {
    resetObserver();
  }

  // State estimates
  if (!gains_are_set) {
    // Do not update the state estimates until after gains are set
  } else if (ae483UseObserver() && ae483ObserverMocap()) {
    stateFromMocapObserver();
  } else if (ae483UseObserver()) {
    observerUpdate();
  } else {
    stateFromDefaultObserver(state);
  }

  // Yaw of the current attitude, for the heading frame
  psi = atan2f(2.0f * (q_w * q_z + q_x * q_y), 1.0f - 2.0f * (q_y * q_y + q_z * q_z));

  if (setpoint->mode.z == modeDisable) {
    m_1 = 0;
    m_2 = 0;
    m_3 = 0;
    m_4 = 0;
    e_x_w = 0.0f;
    e_y_w = 0.0f;
    e_z = 0.0f;
    d_hat_x = 0.0f;
    d_hat_y = 0.0f;
  } else {
    // Attitude error q_e = q_des^-1 (x) q with q_des = [cos(psi_des/2), 0, 0, sin(psi_des/2)].
    // With yaw_last, the tilt part is taken relative to the current heading
    // (q_des yawed to psi) and the yaw part from psi - psi_des, so that a yaw
    // error of any size leaves the roll/pitch feedback unrotated.
    const float psi_ref = yaw_last ? psi : psi_des;
    const float c = cosf(0.5f * psi_ref);
    const float s = sinf(0.5f * psi_ref);
    float qe_w = c * q_w + s * q_z;
    qe_x = c * q_x + s * q_y;
    qe_y = c * q_y - s * q_x;
    qe_z = c * q_z - s * q_w;
    if (qe_w < 0.0f) {
      // q and -q are the same attitude; this one is the shorter rotation
      qe_w = -qe_w;
      qe_x = -qe_x;
      qe_y = -qe_y;
      qe_z = -qe_z;
    }
    const float qe_z_max = sinf(0.5f * radians(yaw_err_max));
    if (yaw_last) {
      float e_psi = psi - psi_des;
      while (e_psi > M_PI_F) { e_psi -= 2.0f * M_PI_F; }
      while (e_psi < -M_PI_F) { e_psi += 2.0f * M_PI_F; }
      qe_z = sinf(0.5f * e_psi);
    }
    qe_z = constrain(qe_z, -qe_z_max, qe_z_max);

    // Position errors and integrated errors, in the heading frame
    const float cp = cosf(psi);
    const float sp = sinf(psi);
    const float d_x = p_x - p_x_des;
    const float d_y = p_y - p_y_des;
    ep_x = cp * d_x + sp * d_y;
    ep_y = -sp * d_x + cp * d_y;
    e_x = cp * e_x_w + sp * e_y_w;
    e_y = -sp * e_x_w + cp * e_y_w;

    // Controller (same structure as controller_ae483.c, quaternion states)
    tau_x_cmd = eq_tau_x_cmd - (k_tau_x_cmd_p_y * ep_y + k_tau_x_cmd_q_x * qe_x + k_tau_x_cmd_v_y * v_y + k_tau_x_cmd_w_x * w_x + k_tau_x_cmd_tau_x * tau_x + k_tau_x_cmd_e_y * e_y);
    tau_y_cmd = eq_tau_y_cmd - (k_tau_y_cmd_p_x * ep_x + k_tau_y_cmd_q_y * qe_y + k_tau_y_cmd_v_x * v_x + k_tau_y_cmd_w_y * w_y + k_tau_y_cmd_tau_y * tau_y + k_tau_y_cmd_e_x * e_x);
    tau_z = eq_tau_z - (k_tau_z_q_z * qe_z + k_tau_z_w_z * w_z);
    f_z = eq_f_z - (k_f_z_p_z * (p_z - p_z_des) + k_f_z_v_z * v_z + k_f_z_e_z * e_z);
    if (tilt_comp) {
      f_z /= fmaxf(1.0f - 2.0f * (q_x * q_x + q_y * q_y), 0.7f);
    }

    // Integrate position errors by forward Euler (world frame)
    e_x_w += dt * d_x;
    e_y_w += dt * d_y;
    e_z += dt * (p_z - p_z_des);

    // Disturbance observer: torque the last commands should have produced
    // (after the motor lag) minus the torque measured from the gyro
    float tx = tau_x_cmd;
    float ty = tau_y_cmd;
    if (dob) {
      const float tau_meas_x = tau_x + (J_z - J_y) * w_y * w_z;
      const float tau_meas_y = tau_y + (J_x - J_z) * w_z * w_x;
      const float a_d = dt / (tau_d + dt);
      d_hat_x += a_d * ((tau_mod_x - tau_meas_x) - d_hat_x);
      d_hat_y += a_d * ((tau_mod_y - tau_meas_y) - d_hat_y);
      tx += d_hat_x;
      ty += d_hat_y;
    }

    // Undo the rotation of the body during the motor lag
    if (lag_rot != 0.0f) {
      const float ang = -lag_rot * w_z * mot_lag;
      const float ca = cosf(ang);
      const float sa = sinf(ang);
      const float tx_r = ca * tx - sa * ty;
      ty = sa * tx + ca * ty;
      tx = tx_r;
    }

    // Power distribution, f = (B Lambda_hat)^-1 [F; tau] (as in controller_ae483.c)
    float m_f[4];
    if (yaw_last) {
      tau_z_alloc = allocateYawLast(tx, ty, tau_z, f_z, m_f);
    } else {
      tau_z_alloc = tau_z;
      m_f[0] = -FDI_MIX_TAU_XY * tx - FDI_MIX_TAU_XY * ty - FDI_MIX_TAU_Z * tau_z + FDI_MIX_F_Z * f_z;
      m_f[1] = -FDI_MIX_TAU_XY * tx + FDI_MIX_TAU_XY * ty + FDI_MIX_TAU_Z * tau_z + FDI_MIX_F_Z * f_z;
      m_f[2] =  FDI_MIX_TAU_XY * tx + FDI_MIX_TAU_XY * ty - FDI_MIX_TAU_Z * tau_z + FDI_MIX_F_Z * f_z;
      m_f[3] =  FDI_MIX_TAU_XY * tx - FDI_MIX_TAU_XY * ty + FDI_MIX_TAU_Z * tau_z + FDI_MIX_F_Z * f_z;
    }
    motorFdiCompensate(m_f);
    m_1 = limitUint16((int32_t) m_f[0]);
    m_2 = limitUint16((int32_t) m_f[1]);
    m_3 = limitUint16((int32_t) m_f[2]);
    m_4 = limitUint16((int32_t) m_f[3]);

    // Torque these (clipped) commands should produce, as the controller sees
    // it (compensation undone), through the motor lag
    const float c1 = (float) m_1 * motorFdiCompFactor(0);
    const float c2 = (float) m_2 * motorFdiCompFactor(1);
    const float c3 = (float) m_3 * motorFdiCompFactor(2);
    const float c4 = (float) m_4 * motorFdiCompFactor(3);
    const float tc_x = (-c1 - c2 + c3 + c4) / (4.0f * FDI_MIX_TAU_XY);
    const float tc_y = (-c1 + c2 + c3 - c4) / (4.0f * FDI_MIX_TAU_XY);
    const float a_m = dt / fmaxf(mot_lag, dt);
    tau_mod_x += a_m * (tc_x - tau_mod_x);
    tau_mod_y += a_m * (tc_y - tau_mod_y);
  }

  // Do not spin the motors unless the gains have been sent by flight.py
  if (!gains_are_set) {
    m_1 = 0;
    m_2 = 0;
    m_3 = 0;
    m_4 = 0;
  }

  // Residual-based motor fault detection (sees commands, not the simulated fault)
  uint16_t m_out[4] = {m_1, m_2, m_3, m_4};
  motorFdiUpdate(m_out, sensors, eq_f_z, p_z,
                 gains_are_set && (setpoint->mode.z != modeDisable), dt);

  // Simulated reduced power output in one motor (fdi.inj_motor, fdi.inj_eta)
  motorFdiInjectFault(m_out);

  control->m1 = m_out[0];
  control->m2 = m_out[1];
  control->m3 = m_out[2];
  control->m4 = m_out[3];
}

//              1234567890123456789012345 <-- max total length
//              group   .name
LOG_GROUP_START(ae483qlog)
LOG_ADD(LOG_FLOAT,       p_x,                    &p_x)
LOG_ADD(LOG_FLOAT,       p_y,                    &p_y)
LOG_ADD(LOG_FLOAT,       p_z,                    &p_z)
LOG_ADD(LOG_FLOAT,       q_w,                    &q_w)
LOG_ADD(LOG_FLOAT,       q_x,                    &q_x)
LOG_ADD(LOG_FLOAT,       q_y,                    &q_y)
LOG_ADD(LOG_FLOAT,       q_z,                    &q_z)
LOG_ADD(LOG_FLOAT,       psi,                    &psi)
LOG_ADD(LOG_FLOAT,       qe_x,                   &qe_x)
LOG_ADD(LOG_FLOAT,       qe_y,                   &qe_y)
LOG_ADD(LOG_FLOAT,       qe_z,                   &qe_z)
LOG_ADD(LOG_FLOAT,       v_x,                    &v_x)
LOG_ADD(LOG_FLOAT,       v_y,                    &v_y)
LOG_ADD(LOG_FLOAT,       v_z,                    &v_z)
LOG_ADD(LOG_FLOAT,       w_x,                    &w_x)
LOG_ADD(LOG_FLOAT,       w_y,                    &w_y)
LOG_ADD(LOG_FLOAT,       w_z,                    &w_z)
LOG_ADD(LOG_FLOAT,       p_x_des,                &p_x_des)
LOG_ADD(LOG_FLOAT,       p_y_des,                &p_y_des)
LOG_ADD(LOG_FLOAT,       p_z_des,                &p_z_des)
LOG_ADD(LOG_FLOAT,       tau_x_cmd,              &tau_x_cmd)
LOG_ADD(LOG_FLOAT,       tau_y_cmd,              &tau_y_cmd)
LOG_ADD(LOG_FLOAT,       tau_z,                  &tau_z)
LOG_ADD(LOG_FLOAT,       f_z,                    &f_z)
LOG_ADD(LOG_UINT16,      m_1,                    &m_1)
LOG_ADD(LOG_UINT16,      m_2,                    &m_2)
LOG_ADD(LOG_UINT16,      m_3,                    &m_3)
LOG_ADD(LOG_UINT16,      m_4,                    &m_4)
LOG_ADD(LOG_FLOAT,       e_x,                    &e_x)
LOG_ADD(LOG_FLOAT,       e_y,                    &e_y)
LOG_ADD(LOG_FLOAT,       e_z,                    &e_z)
LOG_ADD(LOG_FLOAT,       n_x,                    &n_x)
LOG_ADD(LOG_FLOAT,       n_y,                    &n_y)
LOG_ADD(LOG_FLOAT,       r,                      &r)
LOG_ADD(LOG_FLOAT,       a_z,                    &a_z)
LOG_ADD(LOG_FLOAT,       d_hat_x,                &d_hat_x)
LOG_ADD(LOG_FLOAT,       d_hat_y,                &d_hat_y)
LOG_ADD(LOG_FLOAT,       tau_z_alloc,            &tau_z_alloc)
LOG_GROUP_STOP(ae483qlog)

//                1234567890123456789012345 <-- max total length
//                group  .name
PARAM_GROUP_START(ae483qp)
PARAM_ADD(PARAM_FLOAT,     yaw_err_max,             &yaw_err_max)
PARAM_ADD(PARAM_UINT8,     tilt_comp,               &tilt_comp)
PARAM_ADD(PARAM_UINT8,     yaw_last,                &yaw_last)
PARAM_ADD(PARAM_UINT8,     dob,                     &dob)
PARAM_ADD(PARAM_FLOAT,     tau_d,                   &tau_d)
PARAM_ADD(PARAM_FLOAT,     mot_lag,                 &mot_lag)
PARAM_ADD(PARAM_FLOAT,     lag_rot,                 &lag_rot)
PARAM_GROUP_STOP(ae483qp)

//                1234567890123456789012345 <-- max total length
//                group .name
PARAM_GROUP_START(ae483q)
PARAM_ADD(PARAM_FLOAT,   eq_tau_x_cmd,            &eq_tau_x_cmd)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_p_y,         &k_tau_x_cmd_p_y)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_q_x,         &k_tau_x_cmd_q_x)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_v_y,         &k_tau_x_cmd_v_y)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_w_x,         &k_tau_x_cmd_w_x)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_tau_x,       &k_tau_x_cmd_tau_x)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_e_y,         &k_tau_x_cmd_e_y)
PARAM_ADD(PARAM_FLOAT,   eq_tau_y_cmd,            &eq_tau_y_cmd)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_p_x,         &k_tau_y_cmd_p_x)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_q_y,         &k_tau_y_cmd_q_y)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_v_x,         &k_tau_y_cmd_v_x)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_w_y,         &k_tau_y_cmd_w_y)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_tau_y,       &k_tau_y_cmd_tau_y)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_e_x,         &k_tau_y_cmd_e_x)
PARAM_ADD(PARAM_FLOAT,   eq_tau_z,                &eq_tau_z)
PARAM_ADD(PARAM_FLOAT,   k_tau_z_q_z,             &k_tau_z_q_z)
PARAM_ADD(PARAM_FLOAT,   k_tau_z_w_z,             &k_tau_z_w_z)
PARAM_ADD(PARAM_FLOAT,   eq_f_z,                  &eq_f_z)
PARAM_ADD(PARAM_FLOAT,   k_f_z_p_z,               &k_f_z_p_z)
PARAM_ADD(PARAM_FLOAT,   k_f_z_v_z,               &k_f_z_v_z)
PARAM_ADD(PARAM_FLOAT,   k_f_z_e_z,               &k_f_z_e_z)
PARAM_ADD(PARAM_FLOAT,   l_q_y_n_x,               &l_q_y_n_x)
PARAM_ADD(PARAM_FLOAT,   l_v_x_n_x,               &l_v_x_n_x)
PARAM_ADD(PARAM_FLOAT,   l_q_x_n_y,               &l_q_x_n_y)
PARAM_ADD(PARAM_FLOAT,   l_v_y_n_y,               &l_v_y_n_y)
PARAM_ADD(PARAM_FLOAT,   l_p_z_r,                 &l_p_z_r)
PARAM_ADD(PARAM_FLOAT,   l_v_z_r,                 &l_v_z_r)
PARAM_GROUP_STOP(ae483q)
