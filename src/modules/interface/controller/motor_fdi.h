#ifndef __MOTOR_FDI_H__
#define __MOTOR_FDI_H__

// Motor fault detection and isolation (FDI) by residual.
//
// Model: the wrench produced by the motors is
//
//     [tau_x, tau_y, tau_z, f_z] = W * Lambda * m,      Lambda = diag(eta_1..eta_4)
//
// where m are motor power commands and W is the inverse of the power
// distribution (mixer) matrix M used by controller_ae483.c and
// controller_quat.c. The wrench actually produced is reconstructed from the
// IMU (J * dw/dt + w x J w, and mass * acc.z). Mapping the difference back to
// motor space with M gives one residual per motor
//
//     r = M * (W m - w_measured) = m - M w_measured  ~=  (1 - eta_i) m_i
//
// Revisions (see impairment/README.md in the client repository for the data
// behind each one):
//  - each motor's effectiveness is divided by its own healthy baseline e0_i,
//    measured in flight (fdi.calib), so static asymmetries (CG offset, one
//    motor already working harder, thrust-coefficient error) do not look like
//    faults; detection waits for a calibration unless fdi.need_cal = 0
//  - the commands pass through a first-order motor lag (fdi.tau_m) before
//    they are compared with the IMU
//  - the yaw-torque residual, which is dominated by unmodeled rotor reaction
//    torque, is left out by default (fdi.yaw_res = 0); a single motor fault
//    can still be isolated from roll, pitch and thrust, and the known 2/3
//    attenuation this causes is divided out
//  - optional CUSUM decision (fdi.mode = 1) instead of the consecutive-sample
//    persistence check (fdi.mode = 0, the default)
//  - J_z is the value identified for the controller design (3.66e-4)
//  - least-squares isolation (fdi.iso = 1, default): diff_i is the fitted loss
//    of motor i alone, net of a common-mode loss, so eta_hat is unbiased when
//    the commands are unequal (yaw-last allocation of a spinning drone gave
//    eta_hat 0.25-0.4 for a true 0.6 with the old fixed gain, fdi.iso = 0)
//
// impairment/fdi_model.py in the client repository mirrors this file step for
// step, so the detector can be tuned on logged flights and in simulation.

#include <stdbool.h>
#include <stdint.h>
#include "stabilizer_types.h"

// Power distribution (mixer) coefficients: m_i = M * [tau_x, tau_y, tau_z, f_z]
// These are shared with the controllers so that the model used for fault
// detection always matches the one used for control.
#define FDI_MIX_TAU_XY  5162622.6f    // motor command per N.m of roll/pitch torque
#define FDI_MIX_TAU_Z   50100200.4f   // motor command per N.m of yaw torque
#define FDI_MIX_F_Z     167785.2f     // motor command per N of total thrust

#define FDI_NUM_MOTORS 4

void motorFdiInit(void);

// Run one step of the detector (call at 500 Hz, after the motor commands are
// final). m_cmd are the commands sent to the motors (after allocation
// compensation, before any simulated fault). f_hover is the nominal hover thrust
// m*g in N (eq_f_z). active is true when the drone is flying under the
// controller; p_z is altitude in m (used to ignore ground contact).
void motorFdiUpdate(const uint16_t m_cmd[FDI_NUM_MOTORS],
                    const sensorData_t *sensors,
                    float f_hover,
                    float p_z,
                    bool active,
                    float dt);

// Feedforward correction f = (B Lambda_hat)^-1 [F; tau]: divides the command to
// each motor marked impaired by its estimated effectiveness (if fdi.use_comp).
void motorFdiCompensate(float m[FDI_NUM_MOTORS]);

// The factor motorFdiCompensate divides motor i's command by (1 if that motor
// is not flagged or fdi.use_comp = 0). Lets an allocator know the largest
// pre-compensation command a motor can take: 65535 * factor.
float motorFdiCompFactor(int i);

// Simulate reduced power output in one motor (fdi.inj_motor, fdi.inj_eta),
// applied to the commands that leave the controller.
void motorFdiInjectFault(uint16_t m[FDI_NUM_MOTORS]);

#endif //__MOTOR_FDI_H__
