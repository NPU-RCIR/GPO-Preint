#pragma once

namespace gp{

/// get Qc covariance matrix from noise model

gtsam::Matrix getQc(const gtsam::SharedNoiseModel& Qc_model) {
  gtsam::noiseModel::Gaussian *Gassian_model =
      dynamic_cast<gtsam::noiseModel::Gaussian*>(Qc_model.get());
  return (Gassian_model->R().transpose() * Gassian_model->R()).inverse();
}


/// calculate Q
template <int Dim>
Eigen::Matrix<double, 2*Dim, 2*Dim> calcQ(const Eigen::Matrix<double, Dim, Dim>& Qc, double tau) {
  Eigen::Matrix<double, 2*Dim, 2*Dim> Q = (Eigen::Matrix<double, 2*Dim, 2*Dim>() <<
      1.0 / 3 * pow(tau, 3.0) * Qc, 1.0 / 2 * pow(tau, 2.0) * Qc,
      1.0 / 2 * pow(tau, 2.0) * Qc, tau * Qc).finished();
  return Q;
}

/// calculate Q_inv
template <int Dim>
Eigen::Matrix<double, 2*Dim, 2*Dim> calcQ_inv(const Eigen::Matrix<double, Dim, Dim>& Qc, double tau) {
  Eigen::Matrix<double, Dim, Dim> Qc_inv = Qc.inverse();
  Eigen::Matrix<double, 2*Dim, 2*Dim> Q_inv =
      (Eigen::Matrix<double, 2*Dim, 2*Dim>() <<
          12.0 * pow(tau, -3.0) * Qc_inv, (-6.0) * pow(tau, -2.0) * Qc_inv,
          (-6.0) * pow(tau, -2.0) * Qc_inv, 4.0 * pow(tau, -1.0) * Qc_inv).finished();
  return Q_inv;
}

/// calculate Phi
template <int Dim>
Eigen::Matrix<double, 2*Dim, 2*Dim> calcPhi(double tau) {

  Eigen::Matrix<double, 2*Dim, 2*Dim> Phi = (Eigen::Matrix<double, 2*Dim, 2*Dim>() <<
      Eigen::Matrix<double, Dim, Dim>::Identity(), tau * Eigen::Matrix<double, Dim, Dim>::Identity(),
      Eigen::Matrix<double, Dim, Dim>::Zero(), Eigen::Matrix<double, Dim, Dim>::Identity()).finished();
  return Phi;
}

/// calculate Lambda
template <int Dim>
Eigen::Matrix<double, 2*Dim, 2*Dim> calcLambda(const Eigen::Matrix<double, Dim, Dim>& Qc,
    double delta_t, const double tau) {

  Eigen::Matrix<double, 2*Dim, 2*Dim> Lambda = calcPhi<Dim>(tau) - calcQ(Qc, tau) * (calcPhi<Dim>(delta_t - tau).transpose())
    * calcQ_inv(Qc, delta_t) * calcPhi<Dim>(delta_t);
  return Lambda;
}

/// calculate Psi
template <int Dim>
Eigen::Matrix<double, 2*Dim, 2*Dim> calcPsi(const Eigen::Matrix<double, Dim, Dim>& Qc,
    double delta_t, double tau) {

  Eigen::Matrix<double, 2*Dim, 2*Dim> Psi = calcQ(Qc, tau) * (calcPhi<Dim>(delta_t - tau).transpose())
    * calcQ_inv(Qc, delta_t);
  return Psi;
}

/// calculate Q for WNOJ, seems no need for template implement, Dim == 3?
/**
* @param Qc noise model of Qc
* @param tau the time of interval status, like tau = t -t1
**/
template <int Dim>
Eigen::Matrix<double, 3*Dim, 3*Dim> calcQ_WNOJ(const Eigen::Matrix<double, Dim, Dim>& Qc, double tau) {
  Eigen::Matrix<double, 3*Dim, 3*Dim> Q = (Eigen::Matrix<double, 3*Dim, 3*Dim>() <<
      1.0 / 20 * pow(tau, 5.0) * Qc, 1.0 / 8 * pow(tau, 4.0) * Qc, 1.0 / 6 * pow(tau, 3.0) * Qc,
      1.0 / 8 * pow(tau, 4.0) * Qc, 1.0 / 3 * pow(tau, 3.0) * Qc, 1.0 / 2 * pow(tau, 2.0) * Qc,
      1.0 / 6 * pow(tau, 3.0) * Qc, 1.0 / 2 * pow(tau, 2.0) * Qc, tau * Qc).finished();
  return Q;
}

/// calculate Q_inv for WNOJ
template <int Dim>
Eigen::Matrix<double, 3*Dim, 3*Dim> calcQ_WNOJ_inv(const Eigen::Matrix<double, Dim, Dim>& Qc, double tau) {
  Eigen::Matrix<double, Dim, Dim> Qc_inv = Qc.inverse();
  Eigen::Matrix<double, 3*Dim, 3*Dim> Q_inv =
      (Eigen::Matrix<double, 3*Dim, 3*Dim>() <<
          720.0 * pow(tau, -5.0) * Qc_inv, (-360.0) * pow(tau, -4.0) * Qc_inv, 60.0 * pow(tau, -3.0) * Qc_inv,
          (-360.0) * pow(tau, -4.0) * Qc_inv, 192.0 * pow(tau, -3.0) * Qc_inv, (-36.0) * pow(tau, -2.0) * Qc_inv,
          60 * pow(tau, -3.0) * Qc_inv, -36* pow(tau, -2.0) * Qc_inv, 9.0 * pow(tau, -1.0) * Qc_inv).finished();
  return Q_inv;
}

/// calculate Phi for WNOJ
template <int Dim>
Eigen::Matrix<double, 3*Dim, 3*Dim> calcPhi_WNOJ(double tau) {

  Eigen::Matrix<double, 3*Dim, 3*Dim> Phi = (Eigen::Matrix<double, 3*Dim, 3*Dim>() <<
      Eigen::Matrix<double, Dim, Dim>::Identity(), tau * Eigen::Matrix<double, Dim, Dim>::Identity(), 0.5*pow(tau, 2.0) * Eigen::Matrix<double, Dim, Dim>::Identity(),
      Eigen::Matrix<double, Dim, Dim>::Zero(), Eigen::Matrix<double, Dim, Dim>::Identity(), tau * Eigen::Matrix<double, Dim, Dim>::Identity(),
      Eigen::Matrix<double, Dim, Dim>::Zero(), Eigen::Matrix<double, Dim, Dim>::Zero(), Eigen::Matrix<double, Dim, Dim>::Identity()).finished();
  return Phi;
}

/// calculate Lambda for WNOJ
template <int Dim>
Eigen::Matrix<double, 3*Dim, 3*Dim> calcLambda_WNOJ(const Eigen::Matrix<double, Dim, Dim>& Qc,
    double delta_t, const double tau) {

  // Eigen::Matrix<double, 3*Dim, 3*Dim> Lambda = calcPhi_WNOJ<Dim>(tau) - calcQ_WNOJ(Qc, tau) * (calcPhi_WNOJ<Dim>(delta_t - tau).transpose())
  //   * calcQ_WNOJ_inv(Qc, delta_t) * calcPhi_WNOJ<Dim>(delta_t);
  const double alpha = tau / delta_t;
  Eigen::Matrix<double, 3*Dim, 3*Dim> Lambda = (Eigen::Matrix<double, 3*Dim, 3*Dim>() <<
  (1.0+3.0*alpha+6.0*pow(alpha,2.0))*pow(1.0-alpha,3.0) * Eigen::Matrix<double, Dim, Dim>::Identity(), (alpha+3.0*pow(alpha,2.0))*pow(1.0-alpha,3.0)*delta_t * Eigen::Matrix<double, Dim, Dim>::Identity(), pow(alpha,2.0)*pow(1.0-alpha,3.0)*pow(delta_t,2.0)/2.0 * Eigen::Matrix<double, Dim, Dim>::Identity(),
  (-30.0*pow(alpha,2.0))*pow(1.0-alpha,2.0)/delta_t * Eigen::Matrix<double, Dim, Dim>::Identity(), (1.0+2.0*alpha-15.0*pow(alpha,2.0))*pow(1.0-alpha,2.0) * Eigen::Matrix<double, Dim, Dim>::Identity(), (2.0*alpha-5.0*pow(alpha,2.0))*pow(1.0-alpha,2.0)*delta_t/2.0 * Eigen::Matrix<double, Dim, Dim>::Identity(),
  (-60.0*alpha*(1.0-2.0*alpha)*(1.0-alpha))/pow(delta_t,2.0) * Eigen::Matrix<double, Dim, Dim>::Identity(), (-12.0*alpha*(3.0-5.0*alpha)*(1.0-alpha))/delta_t * Eigen::Matrix<double, Dim, Dim>::Identity(), (1.0-8.0*alpha+10.0*pow(alpha,2.0))*(1.0-alpha) * Eigen::Matrix<double, Dim, Dim>::Identity()).finished();
  //Ref: Traj-LIO: A Resilient Multi-LiDAR Multi-IMU State Estimator Through Sparse Gaussian Process (eq. Table II)
  return Lambda;
}

/// calculate Psi for WNOJ
template <int Dim>
Eigen::Matrix<double, 3*Dim, 3*Dim> calcPsi_WNOJ(const Eigen::Matrix<double, Dim, Dim>& Qc,
    double delta_t, double tau) {

  // Eigen::Matrix<double, 3*Dim, 3*Dim> Psi = calcQ_WNOJ(Qc, tau) * (calcPhi_WNOJ<Dim>(delta_t - tau).transpose())
  //   * calcQ_WNOJ_inv(Qc, delta_t);
  const double alpha = tau / delta_t;
  Eigen::Matrix<double, 3*Dim, 3*Dim> Psi = (Eigen::Matrix<double, 3*Dim, 3*Dim>() <<
  (10.0-15.0*alpha+6.0*pow(alpha,2.0))*pow(alpha,3.0) * Eigen::Matrix<double, Dim, Dim>::Identity(), (-4.0+7.0*alpha-3.0*pow(alpha,2.0))*pow(alpha,3.0)*delta_t * Eigen::Matrix<double, Dim, Dim>::Identity(), pow(alpha,3.0)*pow(1.0-alpha,2.0)*pow(delta_t,2.0)/2.0 * Eigen::Matrix<double, Dim, Dim>::Identity(),
  (30.0*pow(alpha,2.0))*pow(1.0-alpha,2.0)/delta_t * Eigen::Matrix<double, Dim, Dim>::Identity(), (-12.0+28.0*alpha-15.0*pow(alpha,2.0))*pow(alpha,2.0) * Eigen::Matrix<double, Dim, Dim>::Identity(), (3.0-8.0*alpha+5.0*pow(alpha,2.0))*pow(alpha,2.0)*delta_t/2.0 * Eigen::Matrix<double, Dim, Dim>::Identity(),
  (60.0*alpha*(1.0-2.0*alpha)*(1.0-alpha))/pow(delta_t,2.0) * Eigen::Matrix<double, Dim, Dim>::Identity(), (-12.0*(2.0*alpha-7.0*pow(alpha,2.0)+5.0*pow(alpha,3.0)))/delta_t * Eigen::Matrix<double, Dim, Dim>::Identity(), (3.0-12.0*alpha+10.0*pow(alpha,2.0))*(alpha) * Eigen::Matrix<double, Dim, Dim>::Identity()).finished();
  return Psi;
}

} // namespace gp