#ifndef __CONTROLLER_QUAT_H__
#define __CONTROLLER_QUAT_H__

#include "stabilizer_types.h"

// Quaternion version of the AE483 controller and observer (controller_ae483.c).
// Select it with stabilizer.controller = 7 (ControllerTypeQuat). Its gains are
// in the parameter group "ae483q" (written by quat_controller.ipynb and
// quat_observer.ipynb in the client repository); it shares measurements and
// the ae483par flags with controller_ae483.c, and the motor fault detector
// (motor_fdi.c) with it.
void controllerQuatInit(void);
bool controllerQuatTest(void);
void controllerQuat(control_t *control, const setpoint_t *setpoint,
                                        const sensorData_t *sensors,
                                        const state_t *state,
                                        const stabilizerStep_t stabilizerStep);

#endif //__CONTROLLER_QUAT_H__
