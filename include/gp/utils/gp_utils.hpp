#pragma once

#include <gtsam/linear/NoiseModel.h>
#include <gtsam/base/Vector.h>
#include <gtsam/base/Matrix.h>

#include <cmath>

namespace gp{

/// get Qc covariance matrix from noise model
static gtsam::Matrix getQc(const gtsam::SharedNoiseModel& Qc_model);


/// calculate Q
template <int Dim>
static  Eigen::Matrix<double, 2*Dim, 2*Dim> calcQ(const Eigen::Matrix<double, Dim, Dim>& Qc, double tau);

/// calculate Q_inv
template <int Dim>
static Eigen::Matrix<double, 2*Dim, 2*Dim> calcQ_inv(const Eigen::Matrix<double, Dim, Dim>& Qc, double tau);

/// calculate Phi
template <int Dim>
static Eigen::Matrix<double, 2*Dim, 2*Dim> calcPhi(double tau);

/// calculate Lambda
template <int Dim>
static Eigen::Matrix<double, 2*Dim, 2*Dim> calcLambda(const Eigen::Matrix<double, Dim, Dim>& Qc,
    double delta_t, const double tau);

/// calculate Psi
template <int Dim>
static Eigen::Matrix<double, 2*Dim, 2*Dim> calcPsi(const Eigen::Matrix<double, Dim, Dim>& Qc,
    double delta_t, double tau);

/// calculate Q for WNOJ, seems no need for template implement, Dim == 3?
/**
* @param Qc noise model of Qc
* @param tau the time of interval status, like tau = t -t1
**/
template <int Dim>
static  Eigen::Matrix<double, 3*Dim, 3*Dim> calcQ_WNOJ(const Eigen::Matrix<double, Dim, Dim>& Qc, double tau);

/// calculate Q_inv for WNOJ
template <int Dim>
static Eigen::Matrix<double, 3*Dim, 3*Dim> calcQ_WNOJ_inv(const Eigen::Matrix<double, Dim, Dim>& Qc, double tau);

/// calculate Phi for WNOJ
template <int Dim>
static Eigen::Matrix<double, 3*Dim, 3*Dim> calcPhi_WNOJ(double tau);

/// calculate Lambda for WNOJ
template <int Dim>
static Eigen::Matrix<double, 3*Dim, 3*Dim> calcLambda_WNOJ(const Eigen::Matrix<double, Dim, Dim>& Qc,
    double delta_t, const double tau);

/// calculate Psi for WNOJ
template <int Dim>
static Eigen::Matrix<double, 3*Dim, 3*Dim> calcPsi_WNOJ(const Eigen::Matrix<double, Dim, Dim>& Qc,
    double delta_t, double tau);

} // namespace gp


#include "gp_utils_impl.hpp"