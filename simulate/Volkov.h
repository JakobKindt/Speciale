#pragma once
#ifndef CN1D_V3_VOLKOV_H
#define CN1D_V3_VOLKOV_H

#include"Fields.h"
#include"Types.h"

cdVec Volkov(double k, double x, Fields_RABBIT& E_field, double& dt, double& env_param1, double& env_param2, double& env_param3, double& env_param4, int N_after = 0);
dVec P_RABBIT(dVec& ks, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after = 0);
double P_RABBIT_Singular_Value(double kx, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after = 0);

#endif //CN1D_V3_VOLKOV_H