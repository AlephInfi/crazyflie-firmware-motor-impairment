#include "controller_ae483.h"
#include "stabilizer_types.h"
#include "power_distribution.h"
#include "log.h"
#include "param.h"
#include "num.h"
#include "math3d.h"
 
// Sensor measurements
// - tof (from the z ranger on the flow deck)
static uint16_t tof_count = 0;
static float tof_distance = 0.0f;
// - flow (from the optical flow sensor on the flow deck)
static uint16_t flow_count = 0;
static float flow_dpixelx = 0.0f;
static float flow_dpixely = 0.0f;
 
// Parameters
static bool use_observer = false;
static bool reset_observer = false;
static bool gains_are_set = false;
 
// State
static float p_x = 0.0f;
static float p_y = 0.0f;
static float p_z = 0.0f;
static float psi = 0.0f;
static float theta = 0.0f;
static float phi = 0.0f;
static float v_x = 0.0f;
static float v_y = 0.0f;
static float v_z = 0.0f;
static float w_x = 0.0f;
static float w_y = 0.0f;
static float w_z = 0.0f;
 
// Input
static float tau_x = 0.0f;
static float tau_y = 0.0f;
static float tau_z = 0.0f;
static float f_z = 0.0f;
 
// Desired position
static float p_x_des = 0.0f;
static float p_y_des = 0.0f;
static float p_z_des = 0.0f;
 
// Motor power command
static uint16_t m_1 = 0;
static uint16_t m_2 = 0;
static uint16_t m_3 = 0;
static uint16_t m_4 = 0;
 
// For time delay
static float tau_x_cmd = 0.0f;    // tau_x command
static float tau_y_cmd = 0.0f;    // tau_y command
static float w_x_old = 0.0f;      // value of w_x from previous time step
static float w_y_old = 0.0f;      // value of w_y from previous time step
static float J_x = 0.000282f;          // FIXME: principal moment of inertia about x_B axis
static float J_y = 0.000252f;          // FIXME: principal moment of inertia about y_B axis
static float J_z = 0.0f;          // FIXME: principal moment of inertia about z_B axis (find it the same way you found J_x, J_y)
static float dt = 0.002f;         // time step (corresponds to 500 Hz)
 
// ---------------- Quaternion model (Milestone 2, part 4) ----------------
// Measured attitude quaternion (body-to-world), from the onboard estimator
static float qw = 1.0f;
static float qx = 0.0f;
static float qy = 0.0f;
static float qz = 0.0f;
 
// One-step-ahead prediction from the model:
//   J * dw/dt = tau - w x (J w)        (rigid-body rotational dynamics)
//   dq/dt     = 0.5 * q (x) [0, w]     (quaternion kinematics)
// driven by the torques the PID commanded
static bool  pred_valid = false;
static float qw_pred = 1.0f;
static float qx_pred = 0.0f;
static float qy_pred = 0.0f;
static float qz_pred = 0.0f;
static float w_x_pred = 0.0f;
static float w_y_pred = 0.0f;
static float w_z_pred = 0.0f;
 
// Residuals (measured minus predicted). Near zero for healthy motors;
// a weak motor shows up as a residual that stays large or keeps growing.
static float r_att_x = 0.0f;      // attitude residual, rad (small-angle, body x)
static float r_att_y = 0.0f;      // attitude residual, rad (small-angle, body y)
static float r_att_z = 0.0f;      // attitude residual, rad (small-angle, body z)
static float r_w_x = 0.0f;        // angular velocity residual, rad/s
static float r_w_y = 0.0f;
static float r_w_z = 0.0f;
 
// For integral action
static float e_x = 0.0f;    // integrated error in p_x
static float e_y = 0.0f;    // integrated error in p_y
static float e_z = 0.0f;    // integrated error in p_z

// Measured attitude quaternion (body-to-world), from the onboard estimator
static float qw = 1.0f;
static float qx = 0.0f;
static float qy = 0.0f;
static float qz = 0.0f;

//   J * dw/dt = tau - w x (J w)        (rigid-body rotational dynamics)
//   dq/dt     = 0.5 * q (x) [0, w]     (quaternion kinematics)
// driven by the torques the PID commanded
static bool  pred_valid = false;
static float qw_pred = 1.0f;
static float qx_pred = 0.0f;
static float qy_pred = 0.0f;
static float qz_pred = 0.0f;
static float w_x_pred = 0.0f;
static float w_y_pred = 0.0f;
static float w_z_pred = 0.0f;

// Residuals near zero for healthy motors;
// a weak motor shows up as a residual that stays large or keeps growing.
static float r_att_x = 0.0f;      // attitude residual, rad (small-angle, body x)
static float r_att_y = 0.0f;      // attitude residual, rad (small-angle, body y)
static float r_att_z = 0.0f;      // attitude residual, rad (small-angle, body z)
static float r_w_x = 0.0f;        // angular velocity residual, rad/s
static float r_w_y = 0.0f;
static float r_w_z = 0.0f;

// Gains (these are set by flight.py - do not edit the values here)
static float eq_tau_x_cmd = 0.0f;
static float k_tau_x_cmd_p_y = 0.0f;
static float k_tau_x_cmd_phi = 0.0f;
static float k_tau_x_cmd_v_y = 0.0f;
static float k_tau_x_cmd_w_x = 0.0f;
static float k_tau_x_cmd_tau_x = 0.0f;
static float k_tau_x_cmd_e_y = 0.0f;
static float eq_tau_y_cmd = 0.0f;
static float k_tau_y_cmd_p_x = 0.0f;
static float k_tau_y_cmd_theta = 0.0f;
static float k_tau_y_cmd_v_x = 0.0f;
static float k_tau_y_cmd_w_y = 0.0f;
static float k_tau_y_cmd_tau_y = 0.0f;
static float k_tau_y_cmd_e_x = 0.0f;
static float eq_tau_z = 0.0f;
static float k_tau_z_psi = 0.0f;
static float k_tau_z_w_z = 0.0f;
static float eq_f_z = 0.0f;
static float k_f_z_p_z = 0.0f;
static float k_f_z_v_z = 0.0f;
static float k_f_z_e_z = 0.0f;
 
 
void ae483UpdateWithTOF(tofMeasurement_t *tof)
{
  tof_distance = tof->distance;
  tof_count++;
}
 
void ae483UpdateWithFlow(flowMeasurement_t *flow)
{
  flow_dpixelx = flow->dpixelx;
  flow_dpixely = flow->dpixely;
  flow_count++;
}
 
void ae483UpdateWithDistance(distanceMeasurement_t *meas)
{
  // If you have a loco positioning deck, this function will be called
  // each time a distance measurement is available. You will have to write
  // code to handle these measurements. These data are available:
  //
  //  meas->anchorId  uint8_t   id of anchor with respect to which distance was measured
  //  meas->x         float     x position of this anchor
  //  meas->y         float     y position of this anchor
  //  meas->z         float     z position of this anchor
  //  meas->distance  float     the measured distance
}
 
void ae483UpdateWithPosition(positionMeasurement_t *meas)
{
  // This function will be called each time you send an external position
  // measurement (x, y, z) from the client, e.g., from a motion capture system.
  // You will have to write code to handle these measurements. These data are
  // available:
  //
  //  meas->x         float     x component of external position measurement
  //  meas->y         float     y component of external position measurement
  //  meas->z         float     z component of external position measurement
}
 
void ae483UpdateWithPose(poseMeasurement_t *meas)
{
  // This function will be called each time you send an external "pose" measurement
  // (position as x, y, z and orientation as quaternion) from the client, e.g., from
  // a motion capture system. You will have to write code to handle these measurements.
  // These data are available:
  //
  //  meas->x         float     x component of external position measurement
  //  meas->y         float     y component of external position measurement
  //  meas->z         float     z component of external position measurement
  //  meas->quat.x    float     x component of quaternion from external orientation measurement
  //  meas->quat.y    float     y component of quaternion from external orientation measurement
  //  meas->quat.z    float     z component of quaternion from external orientation measurement
  //  meas->quat.w    float     w component of quaternion from external orientation measurement
}
 
void ae483UpdateWithData(const struct AE483Data* data)
{
  // This function will be called each time AE483-specific data are sent
  // from the client to the drone. You will have to write code to handle
  // these data. For the example AE483Data struct, these data are:
  //
  //  data->x         float
  //  data->y         float
  //  data->z         float
  //
  // Exactly what "x", "y", and "z" mean in this context is up to you.
}
 
 
void controllerAE483Init(void)
{
  // Do nothing
}
 
bool controllerAE483Test(void)
{
  // Do nothing (test is always passed)
  return true;
}
 
void controllerAE483(control_t *control,
                     const setpoint_t *setpoint,
                     const sensorData_t *sensors,
                     const state_t *state,
                     const stabilizerStep_t stabilizerStep)
{
  // Make sure this function only runs at 500 Hz
  if (!RATE_DO_EXECUTE(ATTITUDE_RATE, stabilizerStep)) {
    return;
  }
 
    // Get the state (making sure to convert linear velocity from the world frame to the body frame)
  p_x = state->position.x;
  p_y = state->position.y;
  p_z = state->position.z;
  psi = radians(state->attitude.yaw);
  theta = - radians(state->attitude.pitch);
  phi = radians(state->attitude.roll);
  v_x = state->velocity.x*cosf(psi)*cosf(theta) + state->velocity.y*sinf(psi)*cosf(theta) - state->velocity.z*sinf(theta);
  v_y = state->velocity.x*(sinf(phi)*sinf(theta)*cosf(psi) - sinf(psi)*cosf(phi)) + state->velocity.y*(sinf(phi)*sinf(psi)*sinf(theta) + cosf(phi)*cosf(psi)) + state->velocity.z*sinf(phi)*cosf(theta);
  v_z = state->velocity.x*(sinf(phi)*sinf(psi) + sinf(theta)*cosf(phi)*cosf(psi)) + state->velocity.y*(-sinf(phi)*cosf(psi) + sinf(psi)*sinf(theta)*cosf(phi)) + state->velocity.z*cosf(phi)*cosf(theta);
  w_x = radians(sensors->gyro.x);
  w_y = radians(sensors->gyro.y);
  w_z = radians(sensors->gyro.z);

    // Get the measured attitude quaternion (already provided by the estimator)
  qw = state->attitudeQuaternion.w;
  qx = state->attitudeQuaternion.x;
  qy = state->attitudeQuaternion.y;
  qz = state->attitudeQuaternion.z;

  // Compare against what the model predicted
  if (pred_valid) {
  // Error, q_err = conj(q_pred) (x) q_meas - (rotation from predicted to measured, body frame)
    float e_w  =  qw_pred*qw + qx_pred*qx + qy_pred*qy + qz_pred*qz;
    float e_vx =  qw_pred*qx - qw*qx_pred - (qy_pred*qz - qz_pred*qy);
    float e_vy =  qw_pred*qy - qw*qy_pred - (qz_pred*qx - qx_pred*qz);
    float e_vz =  qw_pred*qz - qw*qz_pred - (qx_pred*qy - qy_pred*qx);
    float s = (e_w < 0.0f) ? -2.0f : 2.0f;   // 2*vec ~ rotation angle
    r_att_x = s * e_vx;
    r_att_y = s * e_vy;
    r_att_z = s * e_vz;
    r_w_x = w_x - w_x_pred;
    r_w_y = w_y - w_y_pred;
    r_w_z = w_z - w_z_pred;
  }
    // Estimate tau_x and tau_y by finite difference
  tau_x = J_x * (w_x - w_x_old) / dt;
  tau_y = J_y * (w_y - w_y_old) / dt;
  w_x_old = w_x;
  w_y_old = w_y;  
 
  // Get the desired position
  p_x_des = setpoint->position.x;
  p_y_des = setpoint->position.y;
  p_z_des = setpoint->position.z;
 
  if (setpoint->mode.z == modeDisable) {
    // If there is no desired position, then all
    // motor power commands should be zero
 
    m_1 = 0;
    m_2 = 0;
    m_3 = 0;
    m_4 = 0;
    // Reset the integrated errors
    e_x = 0.0f;
    e_y = 0.0f;
    e_z = 0.0f;

    // Not flying: no model prediction, zero residuals
    pred_valid = false;
    r_att_x = 0.0f; r_att_y = 0.0f; r_att_z = 0.0f;
    r_w_x = 0.0f;   r_w_y = 0.0f;   r_w_z = 0.0f;

  } else {
    // Otherwise, motor power commands should be
    // chosen by the controller
 
    // FIXME (CONTROLLER GOES HERE)
    tau_x_cmd = eq_tau_x_cmd - (k_tau_x_cmd_p_y * (p_y - p_y_des) + k_tau_x_cmd_phi * phi + k_tau_x_cmd_v_y * v_y + k_tau_x_cmd_w_x * w_x + k_tau_x_cmd_tau_x * tau_x);
    tau_y_cmd = eq_tau_y_cmd - (k_tau_y_cmd_p_x * (p_x - p_x_des) + k_tau_y_cmd_theta * theta + k_tau_y_cmd_v_x * v_x + k_tau_y_cmd_w_y * w_y + k_tau_y_cmd_tau_y * tau_y);
    tau_z = eq_tau_z - (k_tau_z_psi * psi + k_tau_z_w_z * w_z);
    f_z = eq_f_z - (k_f_z_p_z * (p_z - p_z_des) + k_f_z_v_z * v_z);
    
    // Estimate e_x, e_y, e_z by Forward Euler
    e_x += dt * (p_x - p_x_des);
    e_y += dt * (p_y - p_y_des);
    e_z += dt * (p_z - p_z_des);

    // Use the torques from PID(what the motors should produce)
    if (J_z > 0.0f) {
      // Rotational dynamics (Euler's): J dw/dt = tau - w x (J w)
      float wdot_x = (tau_x_cmd - (J_z - J_y) * w_y * w_z) / J_x;
      float wdot_y = (tau_y_cmd - (J_x - J_z) * w_z * w_x) / J_y;
      float wdot_z = (tau_z     - (J_y - J_x) * w_x * w_y) / J_z;
      w_x_pred = w_x + dt * wdot_x;
      w_y_pred = w_y + dt * wdot_y;
      w_z_pred = w_z + dt * wdot_z;

      // Quaternion kinematics: dq/dt = 0.5 * q (x) [0, w]
      float qw_dot = 0.5f * (-qx * w_x - qy * w_y - qz * w_z);
      float qx_dot = 0.5f * ( qw * w_x + qy * w_z - qz * w_y);
      float qy_dot = 0.5f * ( qw * w_y - qx * w_z + qz * w_x);
      float qz_dot = 0.5f * ( qw * w_z + qx * w_y - qy * w_x);
      qw_pred = qw + dt * qw_dot;
      qx_pred = qx + dt * qx_dot;
      qy_pred = qy + dt * qy_dot;
      qz_pred = qz + dt * qz_dot;

      // Re-normalize
      float n = sqrtf(qw_pred*qw_pred + qx_pred*qx_pred + qy_pred*qy_pred + qz_pred*qz_pred);
      if (n > 1e-6f) {
        qw_pred /= n; qx_pred /= n; qy_pred /= n; qz_pred /= n;
      }
      pred_valid = true;
    }

    // FIXME (METHOD OF POWER DISTRIBUTION GOES HERE)
    m_1 = limitUint16( -5162622.6f * tau_x_cmd -5162622.6f * tau_y_cmd -50100200.4f * tau_z + 167785.2f * f_z );
    m_2 = limitUint16( -5162622.6f * tau_x_cmd + 5162622.6f * tau_y_cmd + 50100200.4f * tau_z + 167785.2f * f_z );
    m_3 = limitUint16( 5162622.6f * tau_x_cmd + 5162622.6f * tau_y_cmd -50100200.4f * tau_z + 167785.2f * f_z );
    m_4 = limitUint16( 5162622.6f * tau_x_cmd -5162622.6f * tau_y_cmd + 50100200.4f * tau_z + 167785.2f * f_z );
  }
  
  // Do not spin the motors unless the gains have been sent by flight.py.
  // Without this, a drone that never received its gains would try to fly
  // with all gains equal to zero, which would end badly.
  if (!gains_are_set) {
    m_1 = 0;
    m_2 = 0;
    m_3 = 0;
    m_4 = 0;
  }
 
  // Apply motor power commands
  control->m1 = m_1;
  control->m2 = m_2;
  control->m3 = m_3;
  control->m4 = m_4;
}
 
//              1234567890123456789012345 <-- max total length
//              group   .name
LOG_GROUP_START(ae483log)
LOG_ADD(LOG_UINT16,      num_tof,                &tof_count)
LOG_ADD(LOG_UINT16,      num_flow,               &flow_count)
 
// Add vars to log lab05
LOG_ADD(LOG_FLOAT,       p_x,                    &p_x)
LOG_ADD(LOG_FLOAT,       p_y,                    &p_y)
LOG_ADD(LOG_FLOAT,       p_z,                    &p_z)
LOG_ADD(LOG_FLOAT,       psi,                    &psi)
LOG_ADD(LOG_FLOAT,       theta,                  &theta)
LOG_ADD(LOG_FLOAT,       phi,                    &phi)
LOG_ADD(LOG_FLOAT,       v_x,                    &v_x)
LOG_ADD(LOG_FLOAT,       v_y,                    &v_y)
LOG_ADD(LOG_FLOAT,       v_z,                    &v_z)
LOG_ADD(LOG_FLOAT,       w_x,                    &w_x)
LOG_ADD(LOG_FLOAT,       w_y,                    &w_y)
LOG_ADD(LOG_FLOAT,       w_z,                    &w_z)
LOG_ADD(LOG_FLOAT,       p_x_des,                &p_x_des)
LOG_ADD(LOG_FLOAT,       p_y_des,                &p_y_des)
LOG_ADD(LOG_FLOAT,       p_z_des,                &p_z_des)
LOG_ADD(LOG_FLOAT,       tau_x,                  &tau_x)
LOG_ADD(LOG_FLOAT,       tau_y,                  &tau_y)
LOG_ADD(LOG_FLOAT,       tau_z,                  &tau_z)
LOG_ADD(LOG_FLOAT,       f_z,                    &f_z)
LOG_ADD(LOG_UINT16,      m_1,                    &m_1)
LOG_ADD(LOG_UINT16,      m_2,                    &m_2)
LOG_ADD(LOG_UINT16,      m_3,                    &m_3)
LOG_ADD(LOG_UINT16,      m_4,                    &m_4)
 
LOG_ADD(LOG_FLOAT,       tau_x_cmd,              &tau_x_cmd)
LOG_ADD(LOG_FLOAT,       tau_y_cmd,              &tau_y_cmd)
 
LOG_ADD(LOG_FLOAT,             e_x,                    &e_x)
LOG_ADD(LOG_FLOAT,             e_y,                    &e_y)
LOG_ADD(LOG_FLOAT,             e_z,                    &e_z)

// Quaternion model
LOG_ADD(LOG_FLOAT,       qw,                     &qw)
LOG_ADD(LOG_FLOAT,       qx,                     &qx)
LOG_ADD(LOG_FLOAT,       qy,                     &qy)
LOG_ADD(LOG_FLOAT,       qz,                     &qz)
LOG_ADD(LOG_FLOAT,       qw_pred,                &qw_pred)
LOG_ADD(LOG_FLOAT,       qx_pred,                &qx_pred)
LOG_ADD(LOG_FLOAT,       qy_pred,                &qy_pred)
LOG_ADD(LOG_FLOAT,       qz_pred,                &qz_pred)
LOG_ADD(LOG_FLOAT,       r_att_x,                &r_att_x)
LOG_ADD(LOG_FLOAT,       r_att_y,                &r_att_y)
LOG_ADD(LOG_FLOAT,       r_att_z,                &r_att_z)
LOG_ADD(LOG_FLOAT,       r_w_x,                  &r_w_x)
LOG_ADD(LOG_FLOAT,       r_w_y,                  &r_w_y)
LOG_ADD(LOG_FLOAT,       r_w_z,                  &r_w_z)

LOG_GROUP_STOP(ae483log)
 
//                1234567890123456789012345 <-- max total length
//                group   .name
PARAM_GROUP_START(ae483par)
PARAM_ADD(PARAM_UINT8,     use_observer,            &use_observer)
PARAM_ADD(PARAM_UINT8,     reset_observer,          &reset_observer)
PARAM_ADD(PARAM_UINT8,     gains_are_set,           &gains_are_set)
PARAM_GROUP_STOP(ae483par)
 
//                1234567890123456789012345 <-- max total length
//                group .name
PARAM_GROUP_START(ae483g)
PARAM_ADD(PARAM_FLOAT,   eq_tau_x_cmd,            &eq_tau_x_cmd)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_p_y,         &k_tau_x_cmd_p_y)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_phi,         &k_tau_x_cmd_phi)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_v_y,         &k_tau_x_cmd_v_y)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_w_x,         &k_tau_x_cmd_w_x)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_tau_x,       &k_tau_x_cmd_tau_x)
PARAM_ADD(PARAM_FLOAT,   k_tau_x_cmd_e_y,         &k_tau_x_cmd_e_y)
PARAM_ADD(PARAM_FLOAT,   eq_tau_y_cmd,            &eq_tau_y_cmd)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_p_x,         &k_tau_y_cmd_p_x)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_theta,       &k_tau_y_cmd_theta)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_v_x,         &k_tau_y_cmd_v_x)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_w_y,         &k_tau_y_cmd_w_y)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_tau_y,       &k_tau_y_cmd_tau_y)
PARAM_ADD(PARAM_FLOAT,   k_tau_y_cmd_e_x,         &k_tau_y_cmd_e_x)
PARAM_ADD(PARAM_FLOAT,   eq_tau_z,                &eq_tau_z)
PARAM_ADD(PARAM_FLOAT,   k_tau_z_psi,             &k_tau_z_psi)
PARAM_ADD(PARAM_FLOAT,   k_tau_z_w_z,             &k_tau_z_w_z)
PARAM_ADD(PARAM_FLOAT,   eq_f_z,                  &eq_f_z)
PARAM_ADD(PARAM_FLOAT,   k_f_z_p_z,               &k_f_z_p_z)
PARAM_ADD(PARAM_FLOAT,   k_f_z_v_z,               &k_f_z_v_z)
PARAM_ADD(PARAM_FLOAT,   k_f_z_e_z,               &k_f_z_e_z)
PARAM_GROUP_STOP(ae483g)
