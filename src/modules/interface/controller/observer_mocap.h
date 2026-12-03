#ifndef __OBSERVER_MOCAP_H__
#define __OBSERVER_MOCAP_H__

// Observer that uses the motion capture pose in place of the flow deck (Lab 9,
// observer_mocap_tuning.ipynb in the client repository). It estimates the nine
// states of controller_ae483.c (position, yaw/pitch/roll, body velocity) plus
// gyro biases b_x, b_y and acceleration disturbances d_x, d_y, from the gyro,
// the z accelerometer and the pose. Its gains are the parameter group ae483m
// (gains_mocap.json). Both controller_ae483.c and controller_quat.c use it when
// ae483par.use_observer = 1 and ae483par.obs_mocap = 1.

#include <stdbool.h>
#include "stabilizer_types.h"

typedef struct {
  float p_x, p_y, p_z;      // m, in the frame of the poses
  float psi, theta, phi;    // rad, ZYX
  float v_x, v_y, v_z;      // m/s, body frame
  float b_x, b_y;           // rad/s, gyro bias
  float d_x, d_y;           // m/s^2, acceleration disturbance
} mocapObserverState_t;

// Store a pose (called from ae483UpdateWithPose)
void mocapObserverPose(const poseMeasurement_t *meas);

// Start over: estimates to zero, and wait for the next pose to initialize
void mocapObserverReset(void);

// One step (500 Hz): gyro (rad/s), z specific force (m/s^2)
void mocapObserverUpdate(float w_x, float w_y, float w_z, float a_z, float dt);

const mocapObserverState_t *mocapObserverState(void);

// True once a pose has arrived since the last reset
bool mocapObserverInitialized(void);

#endif //__OBSERVER_MOCAP_H__
