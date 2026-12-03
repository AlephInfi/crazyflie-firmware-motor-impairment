#include "motor_fdi.h"
#include "log.h"
#include "param.h"
#include "num.h"
#include "math3d.h"

// Sign of each wrench component in each row of the mixer matrix M:
//   m_i = sx[i]*A*tau_x + sy[i]*A*tau_y + sz[i]*C*tau_z + B*f_z
// (must match the power distribution in controller_ae483.c / controller_quat.c)
static const float sx[FDI_NUM_MOTORS] = {-1.0f, -1.0f,  1.0f,  1.0f};
static const float sy[FDI_NUM_MOTORS] = {-1.0f,  1.0f,  1.0f, -1.0f};
static const float sz[FDI_NUM_MOTORS] = {-1.0f,  1.0f, -1.0f,  1.0f};

// Force per unit of motor command (N): f_i = m_i / (4 B)
#define FDI_K_F (1.0f / (4.0f * FDI_MIX_F_Z))

// Smallest filtered command used as a divisor (avoids blow-up near zero thrust)
#define FDI_M_MIN 1000.0f

// ---------------------------------------------------------------------------
// Parameters (group "fdi" - kept separate from "ae483g"/"ae483q", which
// set_gains() requires to contain exactly the controller and observer gains)

// Fault injection (simulated loss of effectiveness)
static uint8_t inj_motor = 0;       // 0 = none, 1..4 = motor to weaken
static float inj_eta = 1.0f;        // fraction of thrust that motor still produces

// Detector tuning (defaults chosen by replaying lab08 hover flights, see
// impairment/fdi_replay.ipynb in the client repository)
static float thres = 0.15f;         // loss (1 - eta) above the healthy motors that flags a motor
static float persist = 0.7f;        // s above thres (mode 0) / to flag a fault of size thres (mode 1)
static float tau_f = 0.5f;          // s, low-pass filter time constant (residual inputs)
static float tau_m = 0.036f;        // s, motor lag applied to the commands (0 = off)
static float settle = 1.0f;         // s after becoming active before calibration/detection run
static float z_min = 0.15f;         // m, below this ground contact corrupts acc.z
static uint8_t mode = 0;            // 0 = consecutive-sample persistence, 1 = CUSUM
static float yaw_res = 0.0f;        // weight of the measured yaw torque (1 = as originally)
static uint8_t iso = 1;             // 0 = healthy-average difference / fixed gain, 1 = least-squares fit
static float calib_t = 2.0f;        // s of healthy hover averaged by a calibration
static uint8_t calib = 0;           // set to 1 to (re)start a calibration (returns to 0)
static uint8_t need_cal = 1;        // 1 = flag nothing until a calibration has finished
static uint8_t use_comp = 0;        // 1 = scale impaired motor commands by 1/eta_hat
static uint8_t reset = 0;           // set to 1 to clear detections (returns to 0)

// Inertia used to reconstruct torque from the gyro (as identified for the
// controller design, see controller_tuning.ipynb)
static float J_x = 0.000282f;
static float J_y = 0.000252f;
static float J_z = 0.000366f;

// ---------------------------------------------------------------------------
// State

static bool was_active = false;
static bool lag_init = false;
static float active_time = 0.0f;
static float w_old[3] = {0.0f, 0.0f, 0.0f};

static float m_lag[FDI_NUM_MOTORS]; // motor commands through the motor lag
static float m_f[FDI_NUM_MOTORS];   // filtered (lagged) motor commands
static float wr_f[4];               // filtered measured wrench [tau_x, tau_y, tau_z, f_z]

// Calibration: e0_i is motor i's effectiveness while all motors are healthy
static float e0[FDI_NUM_MOTORS];
static float cal_sum[FDI_NUM_MOTORS];
static uint32_t cal_steps = 0;
static uint8_t cal_state = 0;       // 0 = not calibrated, 1 = collecting, 2 = done

// Outputs (logged)
static float tau_x_meas, tau_y_meas, tau_z_meas, f_z_meas;  // unfiltered, from IMU
static float r[FDI_NUM_MOTORS];        // residual per motor (N)
static float eta[FDI_NUM_MOTORS];      // effectiveness relative to the calibrated baseline
static float loss[FDI_NUM_MOTORS];     // 1 - eta
static float diff[FDI_NUM_MOTORS];     // loss_i - mean(loss of healthy others), unattenuated
static float eta_rel[FDI_NUM_MOTORS];  // 1 - diff_i: effectiveness relative to healthy motors
static float cusum[FDI_NUM_MOTORS];    // CUSUM statistic (mode 1)
static uint16_t count[FDI_NUM_MOTORS]; // consecutive steps with diff > thres (mode 0)
static bool impaired[FDI_NUM_MOTORS];
static uint8_t impaired_bits = 0;      // bit i-1 set if motor i is impaired
static uint8_t imp_motor = 0;          // most impaired flagged motor (0 = none)
static float eta_est = 100.0f;         // % of thrust remaining in imp_motor
static uint8_t fdi_active = 0;

static void clearDetections(void)
{
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    impaired[i] = false;
    count[i] = 0;
    cusum[i] = 0.0f;
    diff[i] = 0.0f;
    loss[i] = 0.0f;
    r[i] = 0.0f;
    eta[i] = 1.0f;
    eta_rel[i] = 1.0f;
  }
  impaired_bits = 0;
  imp_motor = 0;
  eta_est = 100.0f;
}

static void startCalibration(void)
{
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    e0[i] = 1.0f;
    cal_sum[i] = 0.0f;
  }
  cal_steps = 0;
  cal_state = 1;
  clearDetections();
}

void motorFdiInit(void)
{
  was_active = false;
  lag_init = false;
  active_time = 0.0f;
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    e0[i] = 1.0f;
  }
  cal_state = 0;
  clearDetections();
}

// Solve the n x n (n = 2 or 3) system A x = b by Cramer's rule. Returns false
// if A is singular.
static float det3(const float A[3][3])
{
  return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
       - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
       + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
}

static bool solveSmall(int n, const float A[3][3], const float b[3], float x[3])
{
  if (n == 2) {
    const float d = A[0][0] * A[1][1] - A[0][1] * A[1][0];
    if (fabsf(d) < 1e-12f) {
      return false;
    }
    x[0] = (b[0] * A[1][1] - A[0][1] * b[1]) / d;
    x[1] = (A[0][0] * b[1] - b[0] * A[1][0]) / d;
    return true;
  }
  const float d = det3(A);
  if (fabsf(d) < 1e-12f) {
    return false;
  }
  for (int k = 0; k < 3; k++) {
    float Ak[3][3];
    for (int r = 0; r < 3; r++) {
      for (int c = 0; c < 3; c++) {
        Ak[r][c] = (c == k) ? b[r] : A[r][c];
      }
    }
    x[k] = det3(Ak) / d;
  }
  return true;
}

// Least-squares isolation (iso = 1). For each motor i, fit the loss vector to
//   loss = c alpha + delta_i beta_i (+ delta_w beta_w, w = the flagged motor)
// with alpha_j = (P m)_j / m_j (common-mode loss), beta_i,j = m_i (P e_i)_j / m_j
// (a loss on motor i alone, after removing the yaw channel), and
// P = I - (1 - yaw_res) s s^T, s = sz / 2. diff_i = delta_i / (1 - c).
// With equal commands this is the healthy-average formula above; with unequal
// commands (a motor working harder, or yaw-last allocation while spinning) it
// removes the bias that formula's fixed gain leaves.
static void isolateLeastSquares(void)
{
  float m[FDI_NUM_MOTORS];
  float sm = 0.0f;
  for (int j = 0; j < FDI_NUM_MOTORS; j++) {
    m[j] = fmaxf(m_f[j], FDI_M_MIN);
    sm += 0.5f * sz[j] * m[j];
  }
  const float kp = 1.0f - yaw_res;
  float alpha[FDI_NUM_MOTORS];
  float beta[FDI_NUM_MOTORS][FDI_NUM_MOTORS];  // beta[i][j]
  for (int j = 0; j < FDI_NUM_MOTORS; j++) {
    alpha[j] = (m[j] - kp * 0.5f * sz[j] * sm) / m[j];
  }
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    for (int j = 0; j < FDI_NUM_MOTORS; j++) {
      const float P_ji = ((i == j) ? 1.0f : 0.0f) - kp * 0.25f * sz[j] * sz[i];
      beta[i][j] = m[i] * P_ji / m[j];
    }
  }
  const int w = (int) imp_motor - 1;
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    const float *regs[3];
    int n = 0;
    regs[n++] = alpha;
    if (w >= 0 && w != i) {
      regs[n++] = beta[w];
    }
    regs[n++] = beta[i];
    float A[3][3] = {{0}};
    float b[3] = {0};
    for (int r = 0; r < n; r++) {
      for (int c = 0; c < n; c++) {
        for (int j = 0; j < FDI_NUM_MOTORS; j++) {
          A[r][c] += regs[r][j] * regs[c][j];
        }
      }
      for (int j = 0; j < FDI_NUM_MOTORS; j++) {
        b[r] += regs[r][j] * loss[j];
      }
    }
    float x[3] = {0};
    if (!solveSmall(n, A, b, x)) {
      // Drop the flagged-motor regressor and try again with (alpha, beta_i)
      const float A2[3][3] = {{A[0][0], A[0][n - 1], 0}, {A[n - 1][0], A[n - 1][n - 1], 0}, {0, 0, 0}};
      const float b2[3] = {b[0], b[n - 1], 0};
      if (!solveSmall(2, A2, b2, x)) {
        diff[i] = 0.0f;
        continue;
      }
      n = 2;
    }
    diff[i] = x[n - 1] / fmaxf(1.0f - x[0], 0.5f);
  }
}

float motorFdiCompFactor(int i)
{
  if (use_comp && i >= 0 && i < FDI_NUM_MOTORS && impaired[i]) {
    return constrain(eta_rel[i], 0.3f, 1.0f);
  }
  return 1.0f;
}

void motorFdiUpdate(const uint16_t m_cmd[FDI_NUM_MOTORS],
                    const sensorData_t *sensors,
                    float f_hover,
                    float p_z,
                    bool active,
                    float dt)
{
  if (reset) {
    clearDetections();
    reset = 0;
  }
  if (calib) {
    startCalibration();
    calib = 0;
  }

  // Reconstruct the wrench from the IMU: J dw/dt + w x (J w) = tau, and the
  // specific force along z_B times mass (f_hover = m g, acc.z is in g).
  const float w_x = radians(sensors->gyro.x);
  const float w_y = radians(sensors->gyro.y);
  const float w_z = radians(sensors->gyro.z);
  tau_x_meas = J_x * (w_x - w_old[0]) / dt + (J_z - J_y) * w_y * w_z;
  tau_y_meas = J_y * (w_y - w_old[1]) / dt + (J_x - J_z) * w_z * w_x;
  tau_z_meas = J_z * (w_z - w_old[2]) / dt + (J_y - J_x) * w_x * w_y;
  f_z_meas = f_hover * sensors->acc.z;
  w_old[0] = w_x;
  w_old[1] = w_y;
  w_old[2] = w_z;

  // Motor lag: the wrench responds to a command only after the motor spins up,
  // so compare the IMU with the commands as the motors have followed them.
  if (!lag_init || tau_m <= 0.0f) {
    for (int i = 0; i < FDI_NUM_MOTORS; i++) {
      m_lag[i] = (float) m_cmd[i];
    }
    lag_init = true;
  } else {
    const float a_m = dt / (tau_m + dt);
    for (int i = 0; i < FDI_NUM_MOTORS; i++) {
      m_lag[i] += a_m * ((float) m_cmd[i] - m_lag[i]);
    }
  }

  // Only run while flying clear of the ground with all motors producing thrust
  bool run = active && (p_z > z_min);
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    if (m_cmd[i] < FDI_M_MIN) {
      run = false;
    }
  }
  fdi_active = run ? 1 : 0;

  if (!run) {
    // Freeze outputs and restart the filters next time we become active
    was_active = false;
    active_time = 0.0f;
    for (int i = 0; i < FDI_NUM_MOTORS; i++) {
      count[i] = 0;
      cusum[i] = 0.0f;
    }
    return;
  }

  const float wr[4] = {tau_x_meas, tau_y_meas, tau_z_meas, f_z_meas};
  if (!was_active) {
    for (int i = 0; i < FDI_NUM_MOTORS; i++) {
      m_f[i] = m_lag[i];
    }
    for (int k = 0; k < 4; k++) {
      wr_f[k] = wr[k];
    }
    was_active = true;
  } else {
    // Identical first-order low-pass on both sides of the residual
    const float alpha = dt / (tau_f + dt);
    for (int i = 0; i < FDI_NUM_MOTORS; i++) {
      m_f[i] += alpha * (m_lag[i] - m_f[i]);
    }
    for (int k = 0; k < 4; k++) {
      wr_f[k] += alpha * (wr[k] - wr_f[k]);
    }
  }
  active_time += dt;

  // Yaw torque: blend the measured one with the one the commands ask for
  // (sz . m = 4 C tau_z). yaw_res = 0 removes the yaw channel from the residual.
  float sz_dot_m = 0.0f;
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    sz_dot_m += sz[i] * m_f[i];
  }
  const float tau_z_cmd = sz_dot_m / (4.0f * FDI_MIX_TAU_Z);
  const float tau_z_used = yaw_res * wr_f[2] + (1.0f - yaw_res) * tau_z_cmd;

  // Residual in motor space: r = m - M w_measured  ~=  (1 - eta_i) m_i
  float e[FDI_NUM_MOTORS];
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    const float u = sx[i] * FDI_MIX_TAU_XY * wr_f[0]
                  + sy[i] * FDI_MIX_TAU_XY * wr_f[1]
                  + sz[i] * FDI_MIX_TAU_Z  * tau_z_used
                  + FDI_MIX_F_Z * wr_f[3];
    const float r_cmd = m_f[i] - u;
    r[i] = r_cmd * FDI_K_F;
    e[i] = 1.0f - r_cmd / fmaxf(m_f[i], FDI_M_MIN);
    eta[i] = e[i] / e0[i];
    loss[i] = 1.0f - eta[i];
  }

  if (iso == 0) {
    // Compare each motor with the average of the others still believed healthy.
    // Common-mode errors (mass, battery sag, thrust coefficient) cancel here.
    // Leaving out the yaw residual makes a loss show up as (1 - (1 - yaw_res)/3)
    // of its size; dividing by that gain undoes it (exact for equal commands).
    const float gain = 1.0f - (1.0f - yaw_res) / 3.0f;
    for (int i = 0; i < FDI_NUM_MOTORS; i++) {
      float loss_sum = 0.0f;
      int n = 0;
      for (int j = 0; j < FDI_NUM_MOTORS; j++) {
        if (j != i && !impaired[j]) {
          loss_sum += loss[j];
          n++;
        }
      }
      const float loss_avg = (n > 0) ? loss_sum / n : 0.0f;
      diff[i] = (loss[i] - loss_avg) / gain;
    }
  } else {
    isolateLeastSquares();
  }
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    eta_rel[i] = 1.0f - diff[i];
  }

  if (active_time < settle) {
    return;
  }

  // Calibration: average each motor's effectiveness over calib_t seconds of
  // healthy flight. Nothing is flagged while it runs.
  if (cal_state == 1) {
    cal_steps++;
    for (int i = 0; i < FDI_NUM_MOTORS; i++) {
      cal_sum[i] += e[i];
    }
    if (cal_steps >= (uint32_t) fmaxf(1.0f, roundf(calib_t / dt))) {
      for (int i = 0; i < FDI_NUM_MOTORS; i++) {
        e0[i] = constrain(cal_sum[i] / (float) cal_steps, 0.2f, 5.0f);
      }
      cal_state = 2;
    }
    return;
  }
  if (need_cal && cal_state != 2) {
    return;
  }

  if (mode == 0) {
    // Persistence check: a motor is flagged only if it stays above threshold
    // for "persist" seconds, so that transients (gusts, maneuvers) are ignored.
    const uint16_t steps_needed = (uint16_t) fmaxf(1.0f, roundf(persist / dt));
    for (int i = 0; i < FDI_NUM_MOTORS; i++) {
      if (impaired[i]) {
        continue;
      }
      if (diff[i] > thres) {
        if (count[i] < UINT16_MAX) {
          count[i]++;
        }
        if (count[i] >= steps_needed) {
          impaired[i] = true;
        }
      } else {
        count[i] = 0;
      }
    }
  } else {
    // CUSUM: integrate how far diff is above thres/2. A fault of exactly
    // thres is flagged after persist s, a fault of 2 thres after persist/3 s.
    const float k = 0.5f * thres;
    const float h = 0.5f * thres * persist;
    for (int i = 0; i < FDI_NUM_MOTORS; i++) {
      if (impaired[i]) {
        continue;
      }
      cusum[i] = fmaxf(0.0f, cusum[i] + (diff[i] - k) * dt);
      if (cusum[i] >= h) {
        impaired[i] = true;
      }
    }
  }

  // Report the most impaired flagged motor and its remaining thrust
  impaired_bits = 0;
  imp_motor = 0;
  float eta_min = 2.0f;
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    if (impaired[i]) {
      impaired_bits |= (uint8_t) (1 << i);
      if (eta_rel[i] < eta_min) {
        eta_min = eta_rel[i];
        imp_motor = (uint8_t) (i + 1);
      }
    }
  }
  eta_est = (imp_motor > 0) ? 100.0f * eta_min : 100.0f;
}

void motorFdiCompensate(float m[FDI_NUM_MOTORS])
{
  if (!use_comp) {
    return;
  }
  for (int i = 0; i < FDI_NUM_MOTORS; i++) {
    if (impaired[i]) {
      m[i] /= constrain(eta_rel[i], 0.3f, 1.0f);
    }
  }
}

void motorFdiInjectFault(uint16_t m[FDI_NUM_MOTORS])
{
  if (inj_motor >= 1 && inj_motor <= FDI_NUM_MOTORS) {
    const float k = constrain(inj_eta, 0.0f, 1.0f);
    m[inj_motor - 1] = (uint16_t) (k * (float) m[inj_motor - 1]);
  }
}

//              1234567890123456789012345 <-- max total length
//              group   .name
LOG_GROUP_START(fdi)
LOG_ADD(LOG_UINT8,       active,                 &fdi_active)
LOG_ADD(LOG_UINT8,       imp_motor,              &imp_motor)
LOG_ADD(LOG_UINT8,       imp_bits,               &impaired_bits)
LOG_ADD(LOG_UINT8,       cal,                    &cal_state)
LOG_ADD(LOG_FLOAT,       eta_est,                &eta_est)
LOG_ADD(LOG_FLOAT,       r_1,                    &r[0])
LOG_ADD(LOG_FLOAT,       r_2,                    &r[1])
LOG_ADD(LOG_FLOAT,       r_3,                    &r[2])
LOG_ADD(LOG_FLOAT,       r_4,                    &r[3])
LOG_ADD(LOG_FLOAT,       eta_1,                  &eta[0])
LOG_ADD(LOG_FLOAT,       eta_2,                  &eta[1])
LOG_ADD(LOG_FLOAT,       eta_3,                  &eta[2])
LOG_ADD(LOG_FLOAT,       eta_4,                  &eta[3])
LOG_ADD(LOG_FLOAT,       etar_1,                 &eta_rel[0])
LOG_ADD(LOG_FLOAT,       etar_2,                 &eta_rel[1])
LOG_ADD(LOG_FLOAT,       etar_3,                 &eta_rel[2])
LOG_ADD(LOG_FLOAT,       etar_4,                 &eta_rel[3])
LOG_ADD(LOG_FLOAT,       diff_1,                 &diff[0])
LOG_ADD(LOG_FLOAT,       diff_2,                 &diff[1])
LOG_ADD(LOG_FLOAT,       diff_3,                 &diff[2])
LOG_ADD(LOG_FLOAT,       diff_4,                 &diff[3])
LOG_ADD(LOG_FLOAT,       e0_1,                   &e0[0])
LOG_ADD(LOG_FLOAT,       e0_2,                   &e0[1])
LOG_ADD(LOG_FLOAT,       e0_3,                   &e0[2])
LOG_ADD(LOG_FLOAT,       e0_4,                   &e0[3])
LOG_ADD(LOG_FLOAT,       tau_x_meas,             &tau_x_meas)
LOG_ADD(LOG_FLOAT,       tau_y_meas,             &tau_y_meas)
LOG_ADD(LOG_FLOAT,       tau_z_meas,             &tau_z_meas)
LOG_ADD(LOG_FLOAT,       f_z_meas,               &f_z_meas)
LOG_GROUP_STOP(fdi)

//                1234567890123456789012345 <-- max total length
//                group .name
PARAM_GROUP_START(fdi)
PARAM_ADD(PARAM_UINT8,   inj_motor,               &inj_motor)
PARAM_ADD(PARAM_FLOAT,   inj_eta,                 &inj_eta)
PARAM_ADD(PARAM_FLOAT,   thres,                   &thres)
PARAM_ADD(PARAM_FLOAT,   persist,                 &persist)
PARAM_ADD(PARAM_FLOAT,   tau_f,                   &tau_f)
PARAM_ADD(PARAM_FLOAT,   tau_m,                   &tau_m)
PARAM_ADD(PARAM_FLOAT,   settle,                  &settle)
PARAM_ADD(PARAM_FLOAT,   z_min,                   &z_min)
PARAM_ADD(PARAM_UINT8,   mode,                    &mode)
PARAM_ADD(PARAM_UINT8,   iso,                     &iso)
PARAM_ADD(PARAM_FLOAT,   yaw_res,                 &yaw_res)
PARAM_ADD(PARAM_FLOAT,   calib_t,                 &calib_t)
PARAM_ADD(PARAM_UINT8,   calib,                   &calib)
PARAM_ADD(PARAM_UINT8,   need_cal,                &need_cal)
PARAM_ADD(PARAM_UINT8,   use_comp,                &use_comp)
PARAM_ADD(PARAM_UINT8,   reset,                   &reset)
PARAM_ADD(PARAM_FLOAT,   J_x,                     &J_x)
PARAM_ADD(PARAM_FLOAT,   J_y,                     &J_y)
PARAM_ADD(PARAM_FLOAT,   J_z,                     &J_z)
PARAM_GROUP_STOP(fdi)
