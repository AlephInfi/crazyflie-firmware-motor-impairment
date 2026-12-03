// Motion capture observer (Lab 9). The equations are those of the observer in
// crazyflie-firmware's controller_ae483.c (2026-12-02), with the gain matrix L
// (lab07/05-design.ipynb, Section 2.4.4) as parameters instead of numbers:
//
//   x += dt * (f(x, u) - L (C x - y))
//
// with y = (p_x, p_y, p_z, psi, theta, phi) from the pose and the model
//
//   p_dot = v (body velocity, small-angle), psi_dot = w_z,
//   theta_dot = w_y - b_y, phi_dot = w_x - b_x,
//   v_x_dot = g theta + d_x, v_y_dot = -g phi + d_y, v_z_dot = a_z - g,
//   b_dot = d_dot = 0.
//
// L couples (p_x_m, theta_m) to (p_x, theta, v_x, b_y, d_x), (p_y_m, phi_m) to
// (p_y, phi, v_y, b_x, d_y), p_z_m to (p_z, v_z) and psi_m to psi: 23 gains,
// named l_<state>_<output> as observer_mocap_tuning.ipynb exports them.

#include "observer_mocap.h"
#include "log.h"
#include "param.h"
#include "math3d.h"

static const float g = 9.81f;

static mocapObserverState_t x;

// Latest pose (yaw, pitch, roll from the quaternion)
static float p_x_mocap = 0.0f;
static float p_y_mocap = 0.0f;
static float p_z_mocap = 0.0f;
static float psi_mocap = 0.0f;
static float theta_mocap = 0.0f;
static float phi_mocap = 0.0f;

// Number of poses received (wraps at 65535). A pose only initializes the
// observer if it arrived after the last reset: the pose variables keep their
// values across connections.
static uint16_t mocap_count = 0;
static uint16_t mocap_count_at_reset = 0;
static bool initialized = false;

// C x - y
static float p_x_err, p_y_err, p_z_err, psi_err, theta_err, phi_err;

// Gains (set by flight.py from gains_mocap.json - do not edit the values here)
static float l_p_x_p_x_m = 0.0f;
static float l_p_x_theta_m = 0.0f;
static float l_theta_p_x_m = 0.0f;
static float l_theta_theta_m = 0.0f;
static float l_v_x_p_x_m = 0.0f;
static float l_v_x_theta_m = 0.0f;
static float l_b_y_p_x_m = 0.0f;
static float l_b_y_theta_m = 0.0f;
static float l_d_x_p_x_m = 0.0f;
static float l_d_x_theta_m = 0.0f;
static float l_p_y_p_y_m = 0.0f;
static float l_p_y_phi_m = 0.0f;
static float l_phi_p_y_m = 0.0f;
static float l_phi_phi_m = 0.0f;
static float l_v_y_p_y_m = 0.0f;
static float l_v_y_phi_m = 0.0f;
static float l_b_x_p_y_m = 0.0f;
static float l_b_x_phi_m = 0.0f;
static float l_d_y_p_y_m = 0.0f;
static float l_d_y_phi_m = 0.0f;
static float l_p_z_p_z_m = 0.0f;
static float l_v_z_p_z_m = 0.0f;
static float l_psi_psi_m = 0.0f;

void mocapObserverPose(const poseMeasurement_t *meas)
{
  p_x_mocap = meas->x;
  p_y_mocap = meas->y;
  p_z_mocap = meas->z;
  struct quat q_mocap = mkquat(meas->quat.x, meas->quat.y, meas->quat.z, meas->quat.w);
  struct vec rpy_mocap = quat2rpy(q_mocap);
  psi_mocap = rpy_mocap.z;
  theta_mocap = rpy_mocap.y;
  phi_mocap = rpy_mocap.x;
  mocap_count++;
}

void mocapObserverReset(void)
{
  x = (mocapObserverState_t){0};
  mocap_count_at_reset = mocap_count;
  initialized = false;
}

void mocapObserverUpdate(float w_x, float w_y, float w_z, float a_z, float dt)
{
  // Until the first pose after a reset, there is nothing to correct with, so
  // only predict. When it arrives, start position and orientation at the pose
  // (velocity, bias and disturbance stay at zero); a jump from zero to the
  // pose would drive the velocity and disturbance estimates off for ~5 s.
  if (!initialized) {
    if (mocap_count != mocap_count_at_reset) {
      x.p_x = p_x_mocap;
      x.p_y = p_y_mocap;
      x.p_z = p_z_mocap;
      x.psi = psi_mocap;
      x.theta = theta_mocap;
      x.phi = phi_mocap;
      initialized = true;
    } else {
      x.p_x += dt * x.v_x;
      x.p_y += dt * x.v_y;
      x.p_z += dt * x.v_z;
      x.psi += dt * w_z;
      x.theta += dt * (w_y - x.b_y);
      x.phi += dt * (w_x - x.b_x);
      x.v_x += dt * (g * x.theta + x.d_x);
      x.v_y += dt * (-g * x.phi + x.d_y);
      x.v_z += dt * (a_z - g);
      return;
    }
  }

  p_x_err = x.p_x - p_x_mocap;
  p_y_err = x.p_y - p_y_mocap;
  p_z_err = x.p_z - p_z_mocap;
  psi_err = atan2f(sinf(x.psi - psi_mocap), cosf(x.psi - psi_mocap));
  theta_err = x.theta - theta_mocap;
  phi_err = x.phi - phi_mocap;

  // Updated in place, in this order, exactly as flown in Lab 9 and as replayed
  // offline in observer_mocap_tuning.ipynb (v_x and v_y use the theta and phi
  // of this step)
  x.p_x += dt * (x.v_x - l_p_x_p_x_m * p_x_err - l_p_x_theta_m * theta_err);
  x.p_y += dt * (x.v_y - l_p_y_p_y_m * p_y_err - l_p_y_phi_m * phi_err);
  x.p_z += dt * (x.v_z - l_p_z_p_z_m * p_z_err);
  x.psi += dt * (w_z - l_psi_psi_m * psi_err);
  x.theta += dt * ((w_y - x.b_y) - l_theta_p_x_m * p_x_err - l_theta_theta_m * theta_err);
  x.phi += dt * ((w_x - x.b_x) - l_phi_p_y_m * p_y_err - l_phi_phi_m * phi_err);
  x.v_x += dt * ((g * x.theta + x.d_x) - l_v_x_p_x_m * p_x_err - l_v_x_theta_m * theta_err);
  x.v_y += dt * ((-g * x.phi + x.d_y) - l_v_y_p_y_m * p_y_err - l_v_y_phi_m * phi_err);
  x.v_z += dt * ((a_z - g) - l_v_z_p_z_m * p_z_err);
  x.b_x += dt * (-l_b_x_p_y_m * p_y_err - l_b_x_phi_m * phi_err);
  x.b_y += dt * (-l_b_y_p_x_m * p_x_err - l_b_y_theta_m * theta_err);
  x.d_x += dt * (-l_d_x_p_x_m * p_x_err - l_d_x_theta_m * theta_err);
  x.d_y += dt * (-l_d_y_p_y_m * p_y_err - l_d_y_phi_m * phi_err);
}

const mocapObserverState_t *mocapObserverState(void)
{
  return &x;
}

bool mocapObserverInitialized(void)
{
  return initialized;
}

//              1234567890123456789012345 <-- max total length
//              group   .name
LOG_GROUP_START(ae483mlog)
LOG_ADD(LOG_FLOAT,       p_x,                    &x.p_x)
LOG_ADD(LOG_FLOAT,       p_y,                    &x.p_y)
LOG_ADD(LOG_FLOAT,       p_z,                    &x.p_z)
LOG_ADD(LOG_FLOAT,       psi,                    &x.psi)
LOG_ADD(LOG_FLOAT,       theta,                  &x.theta)
LOG_ADD(LOG_FLOAT,       phi,                    &x.phi)
LOG_ADD(LOG_FLOAT,       v_x,                    &x.v_x)
LOG_ADD(LOG_FLOAT,       v_y,                    &x.v_y)
LOG_ADD(LOG_FLOAT,       v_z,                    &x.v_z)
LOG_ADD(LOG_FLOAT,       b_x,                    &x.b_x)
LOG_ADD(LOG_FLOAT,       b_y,                    &x.b_y)
LOG_ADD(LOG_FLOAT,       d_x,                    &x.d_x)
LOG_ADD(LOG_FLOAT,       d_y,                    &x.d_y)
LOG_ADD(LOG_FLOAT,       p_x_mocap,              &p_x_mocap)
LOG_ADD(LOG_FLOAT,       p_y_mocap,              &p_y_mocap)
LOG_ADD(LOG_FLOAT,       p_z_mocap,              &p_z_mocap)
LOG_ADD(LOG_FLOAT,       psi_mocap,              &psi_mocap)
LOG_ADD(LOG_FLOAT,       theta_mocap,            &theta_mocap)
LOG_ADD(LOG_FLOAT,       phi_mocap,              &phi_mocap)
LOG_ADD(LOG_UINT16,      num_mocap,              &mocap_count)
LOG_ADD(LOG_UINT8,       mocap_init,             &initialized)
LOG_GROUP_STOP(ae483mlog)

//                1234567890123456789012345 <-- max total length
//                group .name
PARAM_GROUP_START(ae483m)
PARAM_ADD(PARAM_FLOAT,   l_p_x_p_x_m,             &l_p_x_p_x_m)
PARAM_ADD(PARAM_FLOAT,   l_p_x_theta_m,           &l_p_x_theta_m)
PARAM_ADD(PARAM_FLOAT,   l_theta_p_x_m,           &l_theta_p_x_m)
PARAM_ADD(PARAM_FLOAT,   l_theta_theta_m,         &l_theta_theta_m)
PARAM_ADD(PARAM_FLOAT,   l_v_x_p_x_m,             &l_v_x_p_x_m)
PARAM_ADD(PARAM_FLOAT,   l_v_x_theta_m,           &l_v_x_theta_m)
PARAM_ADD(PARAM_FLOAT,   l_b_y_p_x_m,             &l_b_y_p_x_m)
PARAM_ADD(PARAM_FLOAT,   l_b_y_theta_m,           &l_b_y_theta_m)
PARAM_ADD(PARAM_FLOAT,   l_d_x_p_x_m,             &l_d_x_p_x_m)
PARAM_ADD(PARAM_FLOAT,   l_d_x_theta_m,           &l_d_x_theta_m)
PARAM_ADD(PARAM_FLOAT,   l_p_y_p_y_m,             &l_p_y_p_y_m)
PARAM_ADD(PARAM_FLOAT,   l_p_y_phi_m,             &l_p_y_phi_m)
PARAM_ADD(PARAM_FLOAT,   l_phi_p_y_m,             &l_phi_p_y_m)
PARAM_ADD(PARAM_FLOAT,   l_phi_phi_m,             &l_phi_phi_m)
PARAM_ADD(PARAM_FLOAT,   l_v_y_p_y_m,             &l_v_y_p_y_m)
PARAM_ADD(PARAM_FLOAT,   l_v_y_phi_m,             &l_v_y_phi_m)
PARAM_ADD(PARAM_FLOAT,   l_b_x_p_y_m,             &l_b_x_p_y_m)
PARAM_ADD(PARAM_FLOAT,   l_b_x_phi_m,             &l_b_x_phi_m)
PARAM_ADD(PARAM_FLOAT,   l_d_y_p_y_m,             &l_d_y_p_y_m)
PARAM_ADD(PARAM_FLOAT,   l_d_y_phi_m,             &l_d_y_phi_m)
PARAM_ADD(PARAM_FLOAT,   l_p_z_p_z_m,             &l_p_z_p_z_m)
PARAM_ADD(PARAM_FLOAT,   l_v_z_p_z_m,             &l_v_z_p_z_m)
PARAM_ADD(PARAM_FLOAT,   l_psi_psi_m,             &l_psi_psi_m)
PARAM_GROUP_STOP(ae483m)
