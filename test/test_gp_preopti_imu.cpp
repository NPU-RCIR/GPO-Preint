/**
*  @file test_gp_preopti_imu.cpp
*  @author Zhixiang Wang
**/

#include <gtest/gtest.h>
#include <glog/logging.h>
#include <gflags/gflags.h>

#include <gtsam/base/numericalDerivative.h>
#include <gtsam/inference/Symbol.h>

#include <boost/bind/bind.hpp>

#include <gtsam_ext/combined_IMU_factor_n.hpp>
#include <preopti/imu_pseudo_meas.hpp>

#include <ugpm/simulation.hpp>
#include <ugpm/preintegrationparam.hpp>
#include <ugpm/imu_preint.hpp>
#include <ugpm/ugpm.hpp>
#include <ugpm/stop_watch.hpp>
#include <ugpm/ugpm_interpolator.hpp>

#include <io_utils/record_to_file.hpp>
// #include <io_utils/rpg_dataset.hpp>
// #include

// #include "imuFactorTesting.h"
using namespace gtsam;
using namespace std;
using namespace std::placeholders;
using namespace gp;
using namespace preopt;
using namespace backend;

using symbol_shorthand::R;
using symbol_shorthand::O;
using symbol_shorthand::P;
using symbol_shorthand::V;
using symbol_shorthand::A;

namespace testing {

static const gtsam::Vector3 kZero = Z_3x1;
typedef gtsam::imuBias::ConstantBias Bias;
static const Bias kZeroBiasHat, kZeroBias;

static const gtsam::Vector3 kZeroOmegaCoriolis(0, 0, 0);
static const gtsam::Vector3 kNonZeroOmegaCoriolis(0, 0.1, 0.1);

static const double kGravity = 9.8;
static const gtsam::Vector3 kGravityAlongNavZDown(0, 0, kGravity);

// Realistic MEMS white noise characteristics. Angular and velocity random walk
// expressed in degrees respectively m/s per sqrt(hr).
auto radians = [](double t) { return t * M_PI / 180; };
static const double kGyroSigma = radians(0.5) / 60;  // 0.5 degree ARW
static const double kAccelSigma = 0.1 / 60;          // 10 cm VRW

// Create default parameters with Z-down and above noise parameters
// static boost::shared_ptr<gtsam::PreintegrationParams> Params() {
//   auto p = gtsam::PreintegrationParams::MakeSharedD(kGravity);
//   p->gyroscopeCovariance = kGyroSigma * kGyroSigma * I_3x3;
//   p->accelerometerCovariance = kAccelSigma * kAccelSigma * I_3x3;
//   p->integrationCovariance = 0.0001 * I_3x3;
//   return p;
// }

struct ImuMeasurement {
  ImuMeasurement(const Vector3& acc, const Vector3& gyro, double dt)
      : acc(acc), gyro(gyro), dt(dt) {}
  const Vector3 acc, gyro;
  const double dt;
};

template <typename PIM>
void integrateMeasurements(const std::vector<ImuMeasurement>& measurements,
                           PIM* pim) {
  double cur_tsp = 0.0;
  for (const auto& m : measurements) {
    cur_tsp += m.dt;
    pim->integrateMeasurement(m.acc, m.gyro, m.dt);
    gtsam::Vector3 vel = pim->deltaVij();
    gtsam::Vector3 pos = pim->deltaPij();
    io_utils::Recorder::writeToFileVec6("/home/ubuntu/datasets/gp_pre_opti/nomal_preint.txt", cur_tsp, vel(0), vel(1), vel(2), pos(0), pos(1), pos(2));
  }
}

struct SomeMeasurements : std::vector<ImuMeasurement> {
  SomeMeasurements() {
    reserve(503);
    const double dt = 0.01, pi100 = M_PI / 100;
    emplace_back(Vector3(0.1, 0, 0), Vector3(pi100, 0, 0), dt);
    emplace_back(Vector3(0.1, 0, 0), Vector3(pi100, 0, 0), dt);
    for (int i = 1; i < 500; i++) {
      emplace_back(Vector3(0.05, 0.09, 0.01),
                   Vector3(pi100, pi100 * 3, 2 * pi100), dt);
    }

    emplace_back(Vector3(0.05, 0.09, 0.01),
                   Vector3(pi100, pi100 * 3, 2 * pi100), dt);
  }
};

// Create default parameters with Z-down and above noise parameters
static boost::shared_ptr<PreintegratedCombinedMeasurementsN::Params> Params() {
  auto p = PreintegratedCombinedMeasurementsN::Params::MakeSharedD(kGravity);
  p->gyroscopeCovariance = kGyroSigma * kGyroSigma * I_3x3;
  p->accelerometerCovariance = kAccelSigma * kAccelSigma * I_3x3;
  p->integrationCovariance = 0.0001 * I_3x3;
  p->biasAccCovariance = Z_3x3;
  p->biasOmegaCovariance = Z_3x3;
  p->biasAccOmegaInt = Z_6x6;
  return p;
}

void requireImuBatch(const double start_time, const double end_time, std::queue<ImuFormat::Ptr>& raw_imu_queue, std::vector<ImuFormat::Ptr>& choosed_imu_batch) {
    assert(start_time < end_time);
    choosed_imu_batch.clear();
    LOG(INFO) << "IMU measurements front t = " << std::fixed << std::setprecision(9) << start_time << " end time = "<< end_time;
    while(!raw_imu_queue.empty()) {
        auto top_ele = raw_imu_queue.front();
        if(top_ele->timestamp_ < start_time) {
            raw_imu_queue.pop();
            continue;
        } else if(top_ele->timestamp_ < end_time) {
            choosed_imu_batch.push_back(top_ele);
            raw_imu_queue.pop();
        } else if(top_ele->timestamp_ == end_time) {
            choosed_imu_batch.push_back(top_ele);
            break;
        } else {
            break;
        }
    }
    // LOG(INFO) << "Successfully got an IMU batch, the batch size is " << curr_combinedimu_batch_.size();
}



void evalVariousImuSchemes(std::string eval_type, int tail_idx, std::string motion_type, double acc_std, double gyr_std, double integration_duration, 
                              double ba_amp = 0.0, double bg_amp=0.0, double delta_ba=0.0, double delta_bg=0.0) {

  double overlap = 0.25;
  int koverlap = 8;
  ugpm::ImuSimulatorOption sim_opt;
  sim_opt.acc_std = acc_std;
  sim_opt.gyr_std = gyr_std;
  sim_opt.motion_type = motion_type;
  sim_opt.acc_bias = {ba_amp,ba_amp,ba_amp};
  sim_opt.gyr_bias = {bg_amp,bg_amp,bg_amp};
  ugpm::ImuSimulator imu_sim(sim_opt);

  // Create some fake data
  ugpm::RandomGenerator rand_gen;
  double start_t = rand_gen.randUniform(overlap, sim_opt.dataset_length - integration_duration - overlap);
  double end_t = start_t + integration_duration;
  ugpm::ImuData imu_data = imu_sim.get(start_t-overlap, end_t+overlap);

  /*-----------------------------------------GPP (UGPM) start-----------------------------------------------------*/
  // params for GPP
  auto ugpm_params = ugpm::UGPMParams::MakeSharedU();
  ugpm_params->acc_bias_std = 0.0002 ;
  ugpm_params->gyr_bias_std = 0.00007;
  ugpm_params->preint_opt.state_freq = 100;
  ugpm_params->preint_opt.min_freq = 1000;
  ugpm_params->preint_opt.type = ugpm::UGPM;
  ugpm_params->preint_opt.quantum = -1;

  gtsam::imuBias::ConstantBias  bias_prior(gtsam::Vector3(ba_amp,ba_amp,ba_amp), gtsam::Vector3(bg_amp,bg_amp,bg_amp));
  ugpm::UGPMeasurements pimActualUGPM(ugpm_params, bias_prior);

  // GPP integration
  ugpm::StopWatch stop_watch;
  stop_watch.start();
  pimActualUGPM.ugpm_preint_ptr_ = ugpm::ImuPreintegration::MakeShared(imu_data, start_t, end_t, pimActualUGPM.p().preint_opt, pimActualUGPM.p().preint_prior, false, koverlap);
  const double gpp_integration_time_cost = stop_watch.getLast();
  LOG(INFO) << "Time cost for gpp integration: " << gpp_integration_time_cost << " ms";

  // GPP integration error
  pimActualUGPM.updateValue();
  ugpm::PreintMeas gpp_preint = pimActualUGPM.ugpm_preint_ptr_->get(0,0);
  std::vector<double> gpp_integration_error = imu_sim.testPreint(start_t, end_t, gpp_preint);

  LOG(INFO) << "GPP Preintegration errors over window of " << gpp_preint.dt << " seconds:" << std::endl;
  LOG(INFO) << "  Rotation [deg] = " << gpp_integration_error[0]*180.0/M_PI << std::endl;
  LOG(INFO) << "  Velocity [m/s] = " << gpp_integration_error[1] << std::endl;
  LOG(INFO) << "  Position [m]   = " << gpp_integration_error[2] << std::endl;
  LOG(INFO) << std::endl;

  // GPP Interpolation
  stop_watch.start();
  double gpp_interp_tsp = start_t;
  const double gpp_interp_dt = (end_t - start_t) / 11.0;
  for(size_t i=0; i< 10; ++i) {
    gpp_interp_tsp += gpp_interp_dt;
    pimActualUGPM.ugpm_preint_ptr_->interpolate(gpp_interp_tsp);
  }
  const double gpp_interp_time_cost = stop_watch.getLast() / 10.0;
  LOG(INFO) << "Time cost for gpp interp: " << gpp_interp_time_cost << " ms";

  // GPP Interpolation error
  std::vector<double> gpp_interp_errors({0,0,0});
  gpp_interp_tsp = start_t;
  for(size_t i=0; i< 10; ++i) {
    gpp_interp_tsp += gpp_interp_dt;
    ugpm::PreintMeas gpp_preint_interped = pimActualUGPM.ugpm_preint_ptr_->interpolate(gpp_interp_tsp);
    std::vector<double> tmp_inerp_errors = imu_sim.testPreint(start_t, gpp_interp_tsp, gpp_preint_interped);
    gpp_interp_errors[0] += tmp_inerp_errors[0];
    gpp_interp_errors[1] += tmp_inerp_errors[1];
    gpp_interp_errors[2] += tmp_inerp_errors[2];
  }

  gpp_interp_errors[0] = gpp_interp_errors[0] / 10.0;
  gpp_interp_errors[1] = gpp_interp_errors[1] / 10.0;
  gpp_interp_errors[2] = gpp_interp_errors[2] / 10.0;

  // for(size_t i=0; i< 10; ++i) {
  //   LOG(INFO) << "GPP interp error (R) " << i << " = " << gpp_interp_errors[i][0];
  //   LOG(INFO) << "GPP interp error (V) " << i << " = " <<  gpp_interp_errors[i][1];
  //   LOG(INFO) << "GPP interp error (P) " << i << " = " << gpp_interp_errors[i][2];
  // }

  // TODO: log to file

  // eval bias jacobians
  const gtsam::Vector3 new_ba = gtsam::Vector3(ba_amp+delta_ba,ba_amp+delta_ba,ba_amp+delta_ba);
  const gtsam::Vector3 new_bg = gtsam::Vector3(bg_amp+delta_bg,bg_amp+delta_bg,bg_amp+delta_bg);

  const gtsam::Vector3 delta_ba_vec = gtsam::Vector3(delta_ba,delta_ba,delta_ba);
  const gtsam::Vector3 delta_bg_vec = gtsam::Vector3(delta_bg,delta_bg,delta_bg);

  gtsam::imuBias::ConstantBias  new_bias(new_ba, new_bg);
  ugpm::UGPMeasurements pimActualUGPM_reint(ugpm_params, new_bias);
  pimActualUGPM_reint.ugpm_preint_ptr_ = ugpm::ImuPreintegration::MakeShared(imu_data, start_t, end_t, pimActualUGPM_reint.p().preint_opt, pimActualUGPM_reint.p().preint_prior, false, koverlap);
  pimActualUGPM_reint.updateValue();

  std::vector<double> gpp_interp_bias_d_errors({0,0,0});
  gpp_interp_tsp = start_t;
  for(size_t i=0; i< 10; ++i) {
    gpp_interp_tsp += gpp_interp_dt;
    ugpm::PreintMeas gpp_preint_interped_reint = pimActualUGPM_reint.ugpm_preint_ptr_->interpolate(gpp_interp_tsp);

    gtsam::Vector3 gpp_log_delta_r = gpp_preint_interped_reint.d_delta_R_d_bw * (delta_bg_vec);
    gtsam::Rot3 gpp_corrected_Rij = gtsam::Rot3(gpp_preint_interped_reint.delta_R).expmap(gpp_log_delta_r);
    gtsam::Vector3 gpp_corrected_Pij = gpp_preint_interped_reint.delta_p + gpp_preint_interped_reint.d_delta_p_d_bw * delta_bg_vec
                                      + gpp_preint_interped_reint.d_delta_p_d_bf * delta_ba_vec;
    gtsam::Vector3 gpp_corrected_Vij = gpp_preint_interped_reint.delta_v + gpp_preint_interped_reint.d_delta_v_d_bw * delta_bg_vec
                                      + gpp_preint_interped_reint.d_delta_v_d_bf * delta_ba_vec;

    ugpm::PreintMeas gpp_ugpm_type_bias_cor_tmp(gpp_corrected_Rij.matrix(), gpp_corrected_Vij, gpp_corrected_Pij, 
                                    (gpp_interp_tsp-start_t), 0.5*std::pow((gpp_interp_tsp-start_t),2), gtsam::Matrix99::Zero());

    std::vector<double> gpp_tmp_inerp_bias_errors = imu_sim.testPreint(start_t, gpp_interp_tsp, gpp_ugpm_type_bias_cor_tmp);                                

    gpp_interp_bias_d_errors[0] += gpp_tmp_inerp_bias_errors[0];
    gpp_interp_bias_d_errors[1] += gpp_tmp_inerp_bias_errors[1];
    gpp_interp_bias_d_errors[2] += gpp_tmp_inerp_bias_errors[2];
  }

  gpp_interp_bias_d_errors[0] = gpp_interp_bias_d_errors[0] / 10.0;
  gpp_interp_bias_d_errors[1] = gpp_interp_bias_d_errors[1] / 10.0;
  gpp_interp_bias_d_errors[2] = gpp_interp_bias_d_errors[2] / 10.0;

  std::string gpp_log_file_name = "gpp_eval_results_" + motion_type + "_acc_std_" + std::to_string(acc_std) + "_gyr_std_" + std::to_string(gyr_std) + "_duration_" + std::to_string(integration_duration) + ".txt";
  std::string gpp_out_file_path = "/home/ubuntu/datasets/gp_pre_opti/" + eval_type + "/" + gpp_log_file_name;
  std::ofstream gpp_outFile;
  gpp_outFile.open(gpp_out_file_path, std::ios_base::app);
  if (!gpp_outFile.is_open()) {
      LOG(ERROR) << "Error opening file. " << gpp_out_file_path;
      return;
  }

  // tail idx,  integration time cost, integration errors (xyz), interp time cost, interp errors (qvp), bias Perturb errors (qvp)
  gpp_outFile << tail_idx << " " << gpp_integration_time_cost << " " << gpp_integration_error[0] << " " << gpp_integration_error[1] << " " << gpp_integration_error[2] << " " 
          << gpp_interp_time_cost << " " << gpp_interp_errors[0] << " " << gpp_interp_errors[1] << " " << gpp_interp_errors[2] << " " << gpp_interp_bias_d_errors[0] << " " 
          << gpp_interp_bias_d_errors[1] << " " << gpp_interp_bias_d_errors[2] << std::endl;
  
  gpp_outFile.close();

  LOG(INFO) << "------------------------------------------------------------------------------------------------" << std::endl;

  //
  /*-----------------------------------------GPP (UGPM) end-----------------------------------------------------*/

  /*-----------------------------------------GPP (LPM) start-----------------------------------------------------*/
  // params for LPM
  auto lpm_params = ugpm::UGPMParams::MakeSharedU();
  lpm_params->acc_bias_std = 0.0002 ;
  lpm_params->gyr_bias_std = 0.00007;
  lpm_params->preint_opt.state_freq = 100;
  lpm_params->preint_opt.min_freq = 1000;
  lpm_params->preint_opt.type = ugpm::LPM;
  lpm_params->preint_opt.quantum = -1;

  ugpm::UGPMeasurements pimActualLPM(lpm_params, bias_prior);

  // LPM integration
  stop_watch.start();
  pimActualLPM.ugpm_preint_ptr_ = ugpm::ImuPreintegration::MakeShared(imu_data, start_t, end_t, pimActualLPM.p().preint_opt, pimActualLPM.p().preint_prior, false, koverlap);
  const double lpm_integration_time_cost = stop_watch.getLast();
  LOG(INFO) << "Time cost for LPM integration: " << lpm_integration_time_cost << " ms";

  // LPM integration error
  pimActualLPM.updateValue();
  ugpm::PreintMeas lpm_preint = pimActualLPM.ugpm_preint_ptr_->get(0,0);
  std::vector<double> lpm_integration_error = imu_sim.testPreint(start_t, end_t, lpm_preint);

  LOG(INFO) << "LPM Preintegration errors over window of " << lpm_preint.dt << " seconds:" << std::endl;
  LOG(INFO) << "  Rotation [deg] = " << lpm_integration_error[0]*180.0/M_PI << std::endl;
  LOG(INFO) << "  Velocity [m/s] = " << lpm_integration_error[1] << std::endl;
  LOG(INFO) << "  Position [m]   = " << lpm_integration_error[2] << std::endl;
  LOG(INFO) << std::endl;

  // LPM Interpolation
  stop_watch.start();
  double lpm_interp_tsp = start_t;
  const double lpm_interp_dt = (end_t - start_t) / 11.0;
  std::vector<std::vector<double>> lpm_infer_tss(1,std::vector<double>());
  std::vector<double> lpm_infer_ts;
  for(size_t i=0; i< 10; ++i) {
    lpm_interp_tsp += lpm_interp_dt;
    lpm_infer_tss[0].push_back(lpm_interp_tsp);
    // pimActualLPM.ugpm_preint_ptr_->interpolate(lpm_interp_tsp);
  }
  ugpm::ImuPreintegration lpm_interpolator = ugpm::ImuPreintegration(imu_data, start_t, lpm_infer_tss, pimActualLPM.p().preint_opt, pimActualLPM.p().preint_prior, false, koverlap);
  const double lpm_interp_time_cost = stop_watch.getLast() / 10.0;
  LOG(INFO) << "Time cost for LPM interp: " << lpm_interp_time_cost << " ms";

  // LPM Interpolation error
  std::vector<double> lpm_interp_errors({0,0,0});
  lpm_interp_tsp = start_t;
  for(size_t i=0; i< 10; ++i) {
    lpm_interp_tsp += lpm_interp_dt;
    ugpm::PreintMeas lpm_preint_interped = lpm_interpolator.get(0,i,0.0002,0.00007);
    std::vector<double> lpm_interp_errors_tmp = imu_sim.testPreint(start_t, lpm_interp_tsp, lpm_preint_interped);
    lpm_interp_errors[0] += lpm_interp_errors_tmp[0];
    lpm_interp_errors[1] += lpm_interp_errors_tmp[1];
    lpm_interp_errors[2] += lpm_interp_errors_tmp[2];
  }

  lpm_interp_errors[0] = lpm_interp_errors[0] / 10.0;
  lpm_interp_errors[1] = lpm_interp_errors[1] / 10.0;
  lpm_interp_errors[2] = lpm_interp_errors[2] / 10.0;

  // for(size_t i=0; i< 10; ++i) {
  //   LOG(INFO) << "LPM interp error (R) " << i << " = " << lpm_interp_errors[i][0];
  //   LOG(INFO) << "LPM interp error (V) " << i << " = "<< lpm_interp_errors[i][1];
  //   LOG(INFO) << "LPM interp error (P) " << i << " = " << lpm_interp_errors[i][2];
  // }

  // // eval bias jacobians
  ugpm::UGPMeasurements pimActualLPM_reint(lpm_params, new_bias);
  ugpm::ImuPreintegration lpm_interpolator_reint = ugpm::ImuPreintegration(imu_data, start_t, lpm_infer_tss, pimActualLPM_reint.p().preint_opt, pimActualLPM_reint.p().preint_prior, false, koverlap);

  std::vector<double> lpm_interp_bias_d_errors({0,0,0});
  lpm_interp_tsp = start_t;
  for(size_t i=0; i< 10; ++i) {
    lpm_interp_tsp += lpm_interp_dt;
    ugpm::PreintMeas lpm_preint_interped_reint = lpm_interpolator_reint.get(0,i,0.0002,0.00007);
    // ugpm::PreintMeas lpm_preint_interped_no_bias = lpm_interpolator.get(0,i,0.0002,0.00007);

    gtsam::Vector3 lpm_log_delta_r = lpm_preint_interped_reint.d_delta_R_d_bw * (delta_bg_vec);
    gtsam::Rot3 lpm_corrected_Rij = gtsam::Rot3(lpm_preint_interped_reint.delta_R).expmap(lpm_log_delta_r);
    gtsam::Vector3 lpm_corrected_Pij = lpm_preint_interped_reint.delta_p + lpm_preint_interped_reint.d_delta_p_d_bw * delta_bg_vec
                                      + lpm_preint_interped_reint.d_delta_p_d_bf * delta_ba_vec;
    gtsam::Vector3 lpm_corrected_Vij = lpm_preint_interped_reint.delta_v + lpm_preint_interped_reint.d_delta_v_d_bw * delta_bg_vec
                                      + lpm_preint_interped_reint.d_delta_v_d_bf * delta_ba_vec;

    ugpm::PreintMeas lpm_ugpm_type_bias_cor_tmp(lpm_corrected_Rij.matrix(), lpm_corrected_Vij, lpm_corrected_Pij, 
                                    (lpm_interp_tsp-start_t), 0.5*std::pow((lpm_interp_tsp-start_t),2), gtsam::Matrix99::Zero());

    std::vector<double> lpm_tmp_inerp_bias_errors = imu_sim.testPreint(start_t, lpm_interp_tsp, lpm_ugpm_type_bias_cor_tmp);    

    lpm_interp_bias_d_errors[0] += lpm_tmp_inerp_bias_errors[0];
    lpm_interp_bias_d_errors[1] += lpm_tmp_inerp_bias_errors[1];
    lpm_interp_bias_d_errors[2] += lpm_tmp_inerp_bias_errors[2];
  }

  lpm_interp_bias_d_errors[0] = lpm_interp_bias_d_errors[0] / 10.0;
  lpm_interp_bias_d_errors[1] = lpm_interp_bias_d_errors[1] / 10.0;
  lpm_interp_bias_d_errors[2] = lpm_interp_bias_d_errors[2] / 10.0;

  // for(size_t i=0; i< 10; ++i) {
  //   LOG(INFO) << "LPM interp bias corrected error (R) " << i << " = " << lpm_interp_bias_d_errors[i][0];
  //   LOG(INFO) << "LPM interp bias corrected error (V) " << i << " = " << lpm_interp_bias_d_errors[i][1];
  //   LOG(INFO) << "LPM interp bias corrected error (P) " << i << " = " << lpm_interp_bias_d_errors[i][2];
  // }

  std::string lpm_log_file_name = "lpm_eval_results_" + motion_type + "_acc_std_" + std::to_string(acc_std) + "_gyr_std_" + std::to_string(gyr_std) + "_duration_" + std::to_string(integration_duration) + ".txt";
  std::string lpm_out_file_path = "/home/ubuntu/datasets/gp_pre_opti/"+ eval_type + "/" + lpm_log_file_name;
  std::ofstream lpm_outFile;
  lpm_outFile.open(lpm_out_file_path, std::ios_base::app);
  if (!lpm_outFile.is_open()) {
      LOG(ERROR) << "Error opening file. " << lpm_out_file_path;
      return;
  }

  // tail idx,  integration time cost, integration errors (xyz), interp time cost, interp errors (qvp), bias Perturb errors (qvp)
  lpm_outFile << tail_idx << " " << lpm_integration_time_cost << " " << lpm_integration_error[0] << " " << lpm_integration_error[1] << " " << lpm_integration_error[2] << " " 
          << lpm_interp_time_cost << " " << lpm_interp_errors[0] << " " << lpm_interp_errors[1] << " " << lpm_interp_errors[2] << " " << lpm_interp_bias_d_errors[0] << " " 
          << lpm_interp_bias_d_errors[1] << " " << lpm_interp_bias_d_errors[2] << std::endl;
  
  lpm_outFile.close();

  /*-----------------------------------------GPP (LPM) end-----------------------------------------------------*/

  /*-----------------------------------------GPO (Ours) start-----------------------------------------------------*/

  LOG(INFO) << "------------------------------------------------------------------------------------------------" << std::endl;
  // prepare imu data for gpo
  std::queue<ImuFormat::Ptr> raw_imu_queue;
  std::vector<ImuFormat::Ptr> selected_raw_imu_batch;
  for(size_t i=0; i<imu_data.acc.size(); ++i) {
    raw_imu_queue.push(ImuFormat::MakeShared(imu_data.acc[i].t, imu_data.acc[i].data[0], imu_data.acc[i].data[1], imu_data.acc[i].data[2], imu_data.gyr[i].data[0], imu_data.gyr[i].data[1], imu_data.gyr[i].data[2]));
  }
  testing::requireImuBatch(start_t, end_t, raw_imu_queue, selected_raw_imu_batch);

  // GPO init
  auto gpo_params = testing::Params();
  gtsam::noiseModel::Isotropic::shared_ptr  gpo_prior_noise_g = gtsam::noiseModel::Isotropic::Sigma(3, gyr_std * 1e6);
  gtsam::noiseModel::Isotropic::shared_ptr  gpo_meas_gyr_noise = gtsam::noiseModel::Isotropic::Sigma(3, gyr_std * 10);
  gtsam::noiseModel::Isotropic::shared_ptr  gpo_prior_noise_a = gtsam::noiseModel::Isotropic::Sigma(3, acc_std * 1e3);
  gtsam::noiseModel::Isotropic::shared_ptr  gpo_meas_acc_noise = gtsam::noiseModel::Isotropic::Sigma(3, acc_std * 10);
  
  ImuPseuMeas gpo_imu_pseu_meas(bias_prior, gpo_params, start_t, end_t);

  // add imu data to GPO and opimize 
  LOG(INFO) << "Imu Measurements Num for GPO    = " << selected_raw_imu_batch.size();
  stop_watch.start();
  gpo_imu_pseu_meas.appendImuBatch(selected_raw_imu_batch);
  const double gpo_time_cost_for_init = stop_watch.getLast();
  LOG(INFO) << "Time Cost for GPO init          = " << gpo_time_cost_for_init << " [ms]";
  stop_watch.start();
  gpo_imu_pseu_meas.preOpti(gpo_meas_acc_noise, gpo_meas_gyr_noise, gpo_prior_noise_a, gpo_prior_noise_g);
  const double gpo_time_cost_for_opt = stop_watch.getLast();
  LOG(INFO) << "Time Cost for GPO two-steps opt = " << gpo_time_cost_for_opt << " [ms]";

  // GPO integration error
  InterpPseuPreint gpo_imu_pseu_meas_one = gpo_imu_pseu_meas.interpPseuMeas(end_t);
  ugpm::PreintMeas gpp_ugpm_type_meas_one(gpo_imu_pseu_meas_one.pseuR().matrix(), gpo_imu_pseu_meas_one.pseuV(), gpo_imu_pseu_meas_one.pseuP(), 
                                    gpp_preint.dt, 0.5*std::pow(gpp_preint.dt,2), gtsam::Matrix99::Zero());

  std::vector<double> gpo_integration_error = imu_sim.testPreint(start_t, end_t, gpp_ugpm_type_meas_one);
  LOG(INFO) << "GPO errors over window of " << gpp_preint.dt << " seconds:" << std::endl;
  LOG(INFO) << "  Rotation [deg] = " << gpo_integration_error[0]*180.0/M_PI << std::endl;
  LOG(INFO) << "  Velocity [m/s] = " << gpo_integration_error[1] << std::endl;
  LOG(INFO) << "  Position [m]   = " << gpo_integration_error[2] << std::endl;
  LOG(INFO) << std::endl;

  // GPO Interpolation time cost
  stop_watch.start();
  double gpo_interp_tsp = start_t;
  const double gpo_interp_dt = (end_t - start_t) / 11.0;
  for(size_t i=0; i< 10; ++i) {
    gpo_interp_tsp += gpo_interp_dt;
    gpo_imu_pseu_meas.interpPseuMeas(gpo_interp_tsp);
  }
  const double gpo_interp_time_cost = stop_watch.getLast() / 10.0;
  LOG(INFO) << "Time cost for GPO Interp: " << gpo_interp_time_cost << " [ms]";

  // GPO Interpolation error
  std::vector<double> gpo_interp_errors({0,0,0});
  gpo_interp_tsp = start_t;
  for(size_t i=0; i< 10; ++i) {
    gpo_interp_tsp += gpo_interp_dt;
    InterpPseuPreint gpo_imu_pseu_meas_one_tmp = gpo_imu_pseu_meas.interpPseuMeas(gpo_interp_tsp);
    ugpm::PreintMeas gpp_ugpm_type_meas_one_tmp(gpo_imu_pseu_meas_one_tmp.pseuR().matrix(), gpo_imu_pseu_meas_one_tmp.pseuV(), gpo_imu_pseu_meas_one_tmp.pseuP(), 
                                    (gpo_interp_tsp-start_t), 0.5*std::pow((gpo_interp_tsp-start_t),2), gtsam::Matrix99::Zero());
    std::vector<double> gpo_interp_errors_tmp = imu_sim.testPreint(start_t, gpo_interp_tsp, gpp_ugpm_type_meas_one_tmp);
    gpo_interp_errors[0] += gpo_interp_errors_tmp[0];
    gpo_interp_errors[1] += gpo_interp_errors_tmp[1];
    gpo_interp_errors[2] += gpo_interp_errors_tmp[2];
  }

  gpo_interp_errors[0] = gpo_interp_errors[0] / 10.0;
  gpo_interp_errors[1] = gpo_interp_errors[1] / 10.0;
  gpo_interp_errors[2] = gpo_interp_errors[2] / 10.0;

  // for(size_t i=0; i< 10; ++i) {
  //   LOG(INFO) << "GPO interp error (R) " << i << " = " << gpo_interp_errors[i][0];
  //   LOG(INFO) << "GPO interp error (V) " << i << " = "<< gpo_interp_errors[i][1];
  //   LOG(INFO) << "GPO interp error (P) " << i << " = " << gpo_interp_errors[i][2];
  // }

  ImuPseuMeas gpo_imu_pseu_meas_reint(new_bias, gpo_params, start_t, end_t);
  gpo_imu_pseu_meas_reint.appendImuBatch(selected_raw_imu_batch);
  gpo_imu_pseu_meas_reint.preOpti(gpo_meas_acc_noise, gpo_meas_gyr_noise, gpo_prior_noise_a, gpo_prior_noise_g);


  std::vector<double> gpo_interp_bias_d_errors({0,0,0});
  gpo_interp_tsp = start_t;
  for(size_t i=0; i< 10; ++i) {
    gpo_interp_tsp += gpo_interp_dt;
    InterpPseuPreint gpo_preint_interped_reint = gpo_imu_pseu_meas_reint.interpPseuMeas(gpo_interp_tsp);

    gtsam::Vector3 gpo_log_delta_r = gpo_preint_interped_reint.difRbg() * (-delta_bg_vec);
    gtsam::Rot3 gpo_corrected_Rij = gpo_preint_interped_reint.pseuR().expmap(gpo_log_delta_r);
    
    gtsam::Vector3 gpo_corrected_Vij = gpo_preint_interped_reint.pseuV() - gpo_preint_interped_reint.difVbg() * delta_bg_vec 
                                    - gpo_preint_interped_reint.difVba() * delta_ba_vec;
    gtsam::Vector3 gpo_corrected_Pij = gpo_preint_interped_reint.pseuP() - gpo_preint_interped_reint.difPbg() * delta_bg_vec 
                                    - gpo_preint_interped_reint.difPba() * delta_ba_vec;

    ugpm::PreintMeas gpp_ugpm_type_cor_one_tmp(gpo_corrected_Rij.matrix(), gpo_corrected_Vij, gpo_corrected_Pij, 
                                    (gpo_interp_tsp-start_t), 0.5*std::pow((gpo_interp_tsp-start_t),2), gtsam::Matrix99::Zero());  

    std::vector<double> gpo_tmp_inerp_bias_errors = imu_sim.testPreint(start_t, gpo_interp_tsp, gpp_ugpm_type_cor_one_tmp);                                                                  

    gpo_interp_bias_d_errors[0] += gpo_tmp_inerp_bias_errors[0];
    gpo_interp_bias_d_errors[1] += gpo_tmp_inerp_bias_errors[1];
    gpo_interp_bias_d_errors[2] += gpo_tmp_inerp_bias_errors[2];
  }

  gpo_interp_bias_d_errors[0] = gpo_interp_bias_d_errors[0] / 10.0;
  gpo_interp_bias_d_errors[1] = gpo_interp_bias_d_errors[1] / 10.0;
  gpo_interp_bias_d_errors[2] = gpo_interp_bias_d_errors[2] / 10.0;

  // for(size_t i=0; i< 10; ++i) {
  //   LOG(INFO) << "GPO interp bias corrected error (R) " << i << " = " << gpo_interp_bias_d_errors[i][0];
  //   LOG(INFO) << "GPO interp bias corrected error (V) " << i << " = "<< gpo_interp_bias_d_errors[i][1];
  //   LOG(INFO) << "GPO interp bias corrected error (P) " << i << " = " << gpo_interp_bias_d_errors[i][2];
  // }

  std::string gpo_log_file_name = "gpo_eval_results_" + motion_type + "_acc_std_" + std::to_string(acc_std) + "_gyr_std_" + std::to_string(gyr_std) + "_duration_" + std::to_string(integration_duration) + ".txt";
  std::string gpo_out_file_path = "/home/ubuntu/datasets/gp_pre_opti/" + eval_type + "/" + gpo_log_file_name;
  std::ofstream gpo_outFile;
  gpo_outFile.open(gpo_out_file_path, std::ios_base::app);
  if (!gpo_outFile.is_open()) {
      LOG(ERROR) << "Error opening file. " << gpo_out_file_path;
      return;
  }

  // tail idx,  integration time cost, integration errors (xyz), interp time cost, interp errors (qvp), bias Perturb errors (qvp)
  gpo_outFile << tail_idx << " " << gpo_time_cost_for_opt << " " << gpo_integration_error[0] << " " << gpo_integration_error[1] << " " << gpo_integration_error[2] << " " 
          << gpo_interp_time_cost << " " << gpo_interp_errors[0] << " " << gpo_interp_errors[1] << " " << gpo_interp_errors[2] << " " << gpo_interp_bias_d_errors[0] << " " 
          << gpo_interp_bias_d_errors[1] << " " << gpo_interp_bias_d_errors[2] << std::endl;
  
  gpo_outFile.close();
}

void genImuGT(std::string motion_type, double acc_std, double gyr_std, double integration_duration, 
                              double ba_amp = 0.0, double bg_amp=0.0) {

  // Set up IMU simulator
  ugpm::ImuSimulatorOption sim_opt;
  sim_opt.imu_frequency = 1000.0;
  sim_opt.acc_std = acc_std;
  sim_opt.gyr_std = gyr_std;
  sim_opt.motion_type = motion_type;
  sim_opt.acc_bias = {ba_amp,ba_amp,ba_amp};
  sim_opt.gyr_bias = {bg_amp,bg_amp,bg_amp};
  ugpm::ImuSimulator imu_sim(sim_opt);

  // Generate IMU data for 30 seconds
  const double start_t = 0.0;
  const double end_t = start_t + integration_duration;
  ugpm::ImuData imu_data = imu_sim.get(start_t, end_t);

  // Save IMU measurements to file
  std::string imu_file_name = "imu_data_" + motion_type + ".txt";
  std::string imu_file_path = "/home/ubuntu/datasets/fpv_indoor/pure_inertial_comp6/" + imu_file_name;
  std::ofstream imu_outFile;
  imu_outFile.open(imu_file_path);
  if (!imu_outFile.is_open()) {
      LOG(ERROR) << "Error opening file: " << imu_file_path;
      return;
  }

    // Get ground truth trajectory
  std::string traj_file_name = "groundtruth_" + motion_type + ".txt";
  std::string traj_file_path = "/home/ubuntu/datasets/fpv_indoor/pure_inertial_comp6/" + traj_file_name;
  std::ofstream traj_outFile;
  traj_outFile.open(traj_file_path);
  if (!traj_outFile.is_open()) {
      LOG(ERROR) << "Error opening file: " << traj_file_path;
      return;
  }

  // Write IMU data: timestamp, acc_x, acc_y, acc_z, gyr_x, gyr_y, gyr_z
  for(size_t i = 0; i < imu_data.acc.size(); i++) {
    imu_outFile << std::fixed << std::setprecision(9) 
                << imu_data.acc[i].t << " "
                << imu_data.acc[i].data[0] << " " 
                << imu_data.acc[i].data[1] << " "
                << imu_data.acc[i].data[2] << " "
                << imu_data.gyr[i].data[0] << " "
                << imu_data.gyr[i].data[1] << " "
                << imu_data.gyr[i].data[2] << std::endl;

    if(i % 2 == 0) {
      gtsam::Vector3 gt_position = imu_sim.getGTPosition(imu_data.acc[i].t);
      gtsam::Matrix3 gt_rot = imu_sim.getGTRotMat(imu_data.acc[i].t);
      gtsam::Quaternion gt_quat = gtsam::Rot3(gt_rot).toQuaternion();
      traj_outFile << std::fixed << std::setprecision(9)
                  << imu_data.acc[i].t << " "
                  << gt_position.x() << " " << gt_position.y() << " " << gt_position.z() << " "
                  << gt_quat.x() << " " << gt_quat.y() << " " << gt_quat.z() << " " << gt_quat.w() << std::endl;
    }
    
  }
  imu_outFile.close();
  traj_outFile.close();

  LOG(INFO) << "Generated ground truth data for motion type: " << motion_type;
  LOG(INFO) << "IMU data saved to: " << imu_file_path;
  LOG(INFO) << "Trajectory data saved to: " << traj_file_path;
}

} // namespace testing

/* ************************************************************************* */
// TEST(GPPreOpt, Simulation) {

//     auto p = testing::Params();
//     testing::SomeMeasurements measurements;

//     gtsam::Vector3 ba(0.01,0.02,0.015);
//     gtsam::Vector3 bg(0.002, 0.003, 0.001);

//     // Actual pre-integrated values
//     gtsam::PreintegratedCombinedMeasurementsN pim(p, gtsam::imuBias::ConstantBias(ba, bg));
//     testing::integrateMeasurements(measurements, &pim);

//     ImuPseuMeas imu_pseu_meas(gtsam::imuBias::ConstantBias(ba, bg), p, 0.0, 5.02);

//     imu_pseu_meas.preAppendMeasurement(measurements[0].gyro, measurements[0].acc);

//     double cur_tsp = 0.0;
//     for(size_t i=1; i<502; ++i) {
//       cur_tsp += 0.01;
//       imu_pseu_meas.appendRawImuMeasurement(cur_tsp, measurements[i].gyro, measurements[i].acc);  
//     }
//     imu_pseu_meas.postAppendMeasurement(measurements[501].gyro,  measurements[501].acc);

//     // LOG(INFO) << "imu_meas.size()" << measurements.size();
//     // LOG(INFO) << "imu_pseu_meas.size()" << imu_pseu_meas.timestamps_.size();

//     // LOG(INFO) << "Normal preintegration R = " << pim.deltaRij();
//     // LOG(INFO) << "Normal preintegration P = " << pim.deltaPij();
//     // LOG(INFO) << "Normal preintegration V = " << pim.deltaVij();
//     // LOG(INFO) << "Normal preintegration R = " << imu_pseu_meas.pseu_R_.back();
//     // LOG(INFO) << "Normal preintegration P = " << imu_pseu_meas.pseu_P_.back();
//     // LOG(INFO) << "Normal preintegration V = " << imu_pseu_meas.pseu_V_.back();

//     gtsam::noiseModel::Isotropic::shared_ptr  gp_prior_noise = gtsam::noiseModel::Isotropic::Sigma(3, 1e-1);
//     gtsam::noiseModel::Isotropic::shared_ptr  meas_noise = gtsam::noiseModel::Isotropic::Sigma(3, 1e-2);
//     imu_pseu_meas.preOpti(meas_noise, gp_prior_noise);

//     // LOG(INFO) << "GP preOpt R = " << imu_pseu_meas.pseu_R_.back();
//     // LOG(INFO) << "GP preOpt P = " << imu_pseu_meas.pseu_P_.back();
//     // LOG(INFO) << "GP preOpt V = " << imu_pseu_meas.pseu_V_.back();

//     // LOG(INFO) << "rot diff = " << imu_pseu_meas.pseu_R_.back().inverse() * pim.deltaRij();

//     // InterpPseuPreint one_imu_pseu_meas = imu_pseu_meas.interpPseuMeas(5.003);

//     double test_tsp = 0.0;
//     for(size_t i=0; i<502; ++i) {
//       test_tsp += 0.01;
//       InterpPseuPreint one_imu_pseu_meas = imu_pseu_meas.interpPseuMeas(test_tsp);

//       gtsam::Vector3 vel = one_imu_pseu_meas.pseuV();
//       gtsam::Vector3 pos = one_imu_pseu_meas.pseuP();
//       io_utils::Recorder::writeToFileVec6("/home/ubuntu/datasets/gp_pre_opti/gp_pre_opt.txt", test_tsp, vel(0), vel(1), vel(2), pos(0), pos(1), pos(2));
//     }

//     // LOG(INFO) << "GP preOpt R = " << one_imu_pseu_meas.pseuR();
//     // LOG(INFO) << "GP preOpt P = " << one_imu_pseu_meas.pseuP();
//     // LOG(INFO) << "GP preOpt V = " << one_imu_pseu_meas.pseuV();
// }


// TEST(GPPreOpt, RealData) {

//     auto p = testing::Params();

//     gtsam::Vector3 ba(0.001,0.002,0.0015);
//     gtsam::Vector3 bg(0.0002, 0.0003, 0.0001);

//     std::string imu_file("/home/ubuntu/datasets/dynamic_6dof/imu.txt");
//     std::queue<ImuFormat::Ptr> imu_measurements;
//     if(!io_utils::RpgDataset::loadImuMeasurements(imu_file, imu_measurements)) {
//       LOG(ERROR) << "Can't load imu measurements!!";
//     }

//     double start_tsp = 45.0;
//     double end_tsp = 50.0;
//     std::vector<ImuFormat::Ptr> choosed_imu_batch;
//     testing::requireImuBatch(start_tsp, end_tsp, imu_measurements, choosed_imu_batch);

//     // Actual pre-integrated values
//     gtsam::PreintegratedCombinedMeasurementsN pim(p, gtsam::imuBias::ConstantBias(ba, bg));
//     double tmp_delta_t;
//     tmp_delta_t = choosed_imu_batch[0]->timestamp_ - start_tsp;
//     if(tmp_delta_t > 0.0) {
//       pim.integrateMeasurement(choosed_imu_batch[0]->acc_, choosed_imu_batch[0]->gyo_, tmp_delta_t);
//       gtsam::Vector3 vel = pim.deltaVij();
//       gtsam::Vector3 pos = pim.deltaPij();
//       io_utils::Recorder::writeToFileVec6("/home/ubuntu/datasets/gp_pre_opti/real_nomal_preint_45.txt", choosed_imu_batch[0]->timestamp_, vel(0), vel(1), vel(2), pos(0), pos(1), pos(2));
//     }

//     for(size_t i=0; i+1<choosed_imu_batch.size(); ++i) {
//       tmp_delta_t = choosed_imu_batch[i+1]->timestamp_ - choosed_imu_batch[i]->timestamp_;
//       pim.integrateMeasurement(choosed_imu_batch[i]->acc_, choosed_imu_batch[i]->gyo_, tmp_delta_t);
//       gtsam::Vector3 vel = pim.deltaVij();
//       gtsam::Vector3 pos = pim.deltaPij();
//       io_utils::Recorder::writeToFileVec6("/home/ubuntu/datasets/gp_pre_opti/real_nomal_preint_45.txt", choosed_imu_batch[i+1]->timestamp_, vel(0), vel(1), vel(2), pos(0), pos(1), pos(2));
//     }

//     tmp_delta_t = end_tsp - choosed_imu_batch.back()->timestamp_;
//     if(tmp_delta_t > 0.0) {
//       pim.integrateMeasurement(choosed_imu_batch.back()->acc_, choosed_imu_batch.back()->gyo_, tmp_delta_t);
//       gtsam::Vector3 vel = pim.deltaVij();
//       gtsam::Vector3 pos = pim.deltaPij();
//       io_utils::Recorder::writeToFileVec6("/home/ubuntu/datasets/gp_pre_opti/real_nomal_preint_45.txt", end_tsp, vel(0), vel(1), vel(2), pos(0), pos(1), pos(2));
//     }

//     ImuPseuMeas imu_pseu_meas(gtsam::imuBias::ConstantBias(ba, bg), p, start_tsp, end_tsp);

//     imu_pseu_meas.appendImuBatch(choosed_imu_batch);

//     // LOG(INFO) << "imu_meas.size()" << measurements.size();
//     // LOG(INFO) << "imu_pseu_meas.size()" << imu_pseu_meas.timestamps_.size();

//     // LOG(INFO) << "Normal preintegration R = " << pim.deltaRij();
//     // LOG(INFO) << "Normal preintegration P = " << pim.deltaPij();
//     // LOG(INFO) << "Normal preintegration V = " << pim.deltaVij();
//     // LOG(INFO) << "Normal preintegration R = " << imu_pseu_meas.pseu_R_.back();
//     // LOG(INFO) << "Normal preintegration P = " << imu_pseu_meas.pseu_P_.back();
//     // LOG(INFO) << "Normal preintegration V = " << imu_pseu_meas.pseu_V_.back();

//     gtsam::noiseModel::Isotropic::shared_ptr  gp_prior_noise = gtsam::noiseModel::Isotropic::Sigma(3, 1e-1);
//     gtsam::noiseModel::Isotropic::shared_ptr  meas_noise = gtsam::noiseModel::Isotropic::Sigma(3, 1e-2);
//     imu_pseu_meas.preOpti(meas_noise, gp_prior_noise);

//     // LOG(INFO) << "GP preOpt R = " << imu_pseu_meas.pseu_R_.back();
//     // LOG(INFO) << "GP preOpt P = " << imu_pseu_meas.pseu_P_.back();
//     // LOG(INFO) << "GP preOpt V = " << imu_pseu_meas.pseu_V_.back();

//     // LOG(INFO) << "rot diff = " << imu_pseu_meas.pseu_R_.back().inverse() * pim.deltaRij();

//     // InterpPseuPreint one_imu_pseu_meas = imu_pseu_meas.interpPseuMeas(5.003);

//     for(size_t i=1; i<imu_pseu_meas.timestamps_.size(); ++i) {
//       double test_tsp = imu_pseu_meas.timestamps_[i];
//       InterpPseuPreint one_imu_pseu_meas = imu_pseu_meas.interpPseuMeas(test_tsp);
//       gtsam::Vector3 vel = one_imu_pseu_meas.pseuV();
//       gtsam::Vector3 pos = one_imu_pseu_meas.pseuP();
//       io_utils::Recorder::writeToFileVec6("/home/ubuntu/datasets/gp_pre_opti/real_gp_pre_opt_45.txt", test_tsp, vel(0), vel(1), vel(2), pos(0), pos(1), pos(2));
//     }

//     gtsam::Vector3 ba_disturb(0.001,0.001,0.001);
//     gtsam::Vector3 bg_disturb(0.001,0.001,0.001);

//     ImuPseuMeas imu_pseu_meas_disturbed(gtsam::imuBias::ConstantBias(ba + ba_disturb, bg + bg_disturb), p, start_tsp, end_tsp);
//     imu_pseu_meas_disturbed.appendImuBatch(choosed_imu_batch);
//     imu_pseu_meas_disturbed.preOpti(meas_noise, gp_prior_noise);

//     InterpPseuPreint one_imu_pseu_meas_no_d = imu_pseu_meas.interpPseuMeas(47.0);
//     InterpPseuPreint one_imu_pseu_meas_disturbed = imu_pseu_meas_disturbed.interpPseuMeas(47.0);
//     gtsam::Rot3 pseu_Rij = one_imu_pseu_meas_no_d.pseuR();
//     gtsam::Vector3 pseu_Vij = one_imu_pseu_meas_no_d.pseuV();
//     gtsam::Vector3 pseu_Pij = one_imu_pseu_meas_no_d.pseuP();
//     gtsam::Matrix3 H_R_bg = one_imu_pseu_meas_no_d.difRbg();
//     gtsam::Matrix3 H_V_bg = one_imu_pseu_meas_no_d.difVbg();
//     gtsam::Matrix3 H_V_ba = one_imu_pseu_meas_no_d.difVba();
//     gtsam::Matrix3 H_P_bg = one_imu_pseu_meas_no_d.difPbg();
//     gtsam::Matrix3 H_P_ba = one_imu_pseu_meas_no_d.difPba();

//     gtsam::Rot3 corrected_Rij = pseu_Rij.expmap(H_R_bg * bg);
//     gtsam::Vector3 corrected_Vij = pseu_Vij + H_V_bg * bg + H_V_ba * ba;
//     gtsam::Vector3 corrected_Pij = pseu_Pij + H_P_bg * bg + H_P_ba * ba;

//     // LOG(INFO) << "GP preOpt R = " << one_imu_pseu_meas.pseuR();
//     // LOG(INFO) << "GP preOpt P = " << one_imu_pseu_meas.pseuP();
//     // LOG(INFO) << "GP preOpt V = " << one_imu_pseu_meas.pseuV();
// }


// TEST(GPPreOpt, bias_correct) {

//     auto p = testing::Params();

//     gtsam::Vector3 ba(0.001,0.002,0.0015);
//     gtsam::Vector3 bg(0.0002, 0.0003, 0.0001);

//     std::string imu_file("/home/ubuntu/datasets/dynamic_6dof/imu.txt");
//     std::queue<ImuFormat::Ptr> imu_measurements;
//     if(!io_utils::RpgDataset::loadImuMeasurements(imu_file, imu_measurements)) {
//       LOG(ERROR) << "Can't load imu measurements!!";
//     }

//     double start_tsp = 45.0;
//     double end_tsp = 50.0;
//     std::vector<ImuFormat::Ptr> choosed_imu_batch;
//     testing::requireImuBatch(start_tsp, end_tsp, imu_measurements, choosed_imu_batch);

//     // Actual pre-integrated values
//     gtsam::PreintegratedCombinedMeasurementsN pim(p, gtsam::imuBias::ConstantBias(ba, bg));
//     double tmp_delta_t;
//     tmp_delta_t = choosed_imu_batch[0]->timestamp_ - start_tsp;
//     if(tmp_delta_t > 0.0) {
//       pim.integrateMeasurement(choosed_imu_batch[0]->acc_, choosed_imu_batch[0]->gyo_, tmp_delta_t);
//     }

//     for(size_t i=0; i+1<choosed_imu_batch.size(); ++i) {
//       tmp_delta_t = choosed_imu_batch[i+1]->timestamp_ - choosed_imu_batch[i]->timestamp_;
//       pim.integrateMeasurement(choosed_imu_batch[i]->acc_, choosed_imu_batch[i]->gyo_, tmp_delta_t);
//     }

//     tmp_delta_t = end_tsp - choosed_imu_batch.back()->timestamp_;
//     if(tmp_delta_t > 0.0) {
//       pim.integrateMeasurement(choosed_imu_batch.back()->acc_, choosed_imu_batch.back()->gyo_, tmp_delta_t);
//     }

//     ImuPseuMeas imu_pseu_meas(gtsam::imuBias::ConstantBias(ba, bg), p, start_tsp, end_tsp);

//     imu_pseu_meas.appendImuBatch(choosed_imu_batch);

//     gtsam::noiseModel::Isotropic::shared_ptr  gp_prior_noise = gtsam::noiseModel::Isotropic::Sigma(3, 1e-1);
//     gtsam::noiseModel::Isotropic::shared_ptr  meas_noise = gtsam::noiseModel::Isotropic::Sigma(3, 1e-2);
//     imu_pseu_meas.preOpti(meas_noise, gp_prior_noise);

//     gtsam::Vector3 ba_disturb(0.001,0.001,0.001);
//     gtsam::Vector3 bg_disturb(0.001,0.001,0.001);

//     ImuPseuMeas imu_pseu_meas_disturbed(gtsam::imuBias::ConstantBias(ba + ba_disturb, bg + bg_disturb), p, start_tsp, end_tsp);
//     imu_pseu_meas_disturbed.appendImuBatch(choosed_imu_batch);
//     imu_pseu_meas_disturbed.preOpti(meas_noise, gp_prior_noise);

//     InterpPseuPreint one_imu_pseu_meas_no_d = imu_pseu_meas.interpPseuMeas(47.0);
//     InterpPseuPreint one_imu_pseu_meas_disturbed = imu_pseu_meas_disturbed.interpPseuMeas(47.0);
//     gtsam::Rot3 pseu_Rij = one_imu_pseu_meas_no_d.pseuR();
//     gtsam::Vector3 pseu_Vij = one_imu_pseu_meas_no_d.pseuV();
//     gtsam::Vector3 pseu_Pij = one_imu_pseu_meas_no_d.pseuP();
//     gtsam::Matrix3 H_R_bg = one_imu_pseu_meas_no_d.difRbg();
//     gtsam::Matrix3 H_V_bg = one_imu_pseu_meas_no_d.difVbg();
//     gtsam::Matrix3 H_V_ba = one_imu_pseu_meas_no_d.difVba();
//     gtsam::Matrix3 H_P_bg = one_imu_pseu_meas_no_d.difPbg();
//     gtsam::Matrix3 H_P_ba = one_imu_pseu_meas_no_d.difPba();

//     gtsam::Rot3 corrected_Rij = pseu_Rij.expmap(H_R_bg * bg_disturb);
//     gtsam::Vector3 corrected_Vij = pseu_Vij + H_V_bg * bg_disturb + H_V_ba * ba_disturb;
//     gtsam::Vector3 corrected_Pij = pseu_Pij + H_P_bg * bg_disturb + H_P_ba * ba_disturb;

//     LOG(INFO) << "------------------------------------------------------";
//     LOG(INFO) << "GP preOpt (no d) R = " << one_imu_pseu_meas_no_d.pseuR();
//     LOG(INFO) << "GP preOpt (no d) P = " << one_imu_pseu_meas_no_d.pseuP();
//     LOG(INFO) << "GP preOpt (no d) V = " << one_imu_pseu_meas_no_d.pseuV();
//     LOG(INFO) << "------------------------------------------------------";
//     LOG(INFO) << "GP disturbed preOpt R = " << one_imu_pseu_meas_disturbed.pseuR();
//     LOG(INFO) << "GP disturbed preOpt P = " << one_imu_pseu_meas_disturbed.pseuP();
//     LOG(INFO) << "GP disturbed preOpt V = " << one_imu_pseu_meas_disturbed.pseuV();
//     LOG(INFO) << "------------------------------------------------------";
//     LOG(INFO) << "bias corrected R = " << corrected_Rij;
//     LOG(INFO) << "bias corrected P = " << corrected_Pij;
//     LOG(INFO) << "bias corrected V = " << corrected_Vij;
//     LOG(INFO) << "------------------------------------------------------";
// }

// TEST(GPPreOpt, UGPMSimData) {
//     // params for simulator
//     std::string motion_type = "slow";
//     double integration_duration = 0.05;
//     double overlap = 0.25;
//     double acc_std =  0.02;
//     double gyr_std = 0.002;
//     // gtsam::Vector3 acc_bias(0.001, 0.002, 0.0015);
//     // gtsam::Vector3 gyr_bias(0.0001, 0.0002, 0.0001);
//     gtsam::Vector3 acc_bias(0.0, 0.0, 0.0);
//     gtsam::Vector3 gyr_bias(0.0, 0.0, 0.0);

//     // Create an IMU simulator
//     ugpm::ImuSimulatorOption sim_opt;
//     sim_opt.acc_std = acc_std;
//     sim_opt.gyr_std = gyr_std;
//     sim_opt.motion_type = motion_type;

//     sim_opt.acc_bias[0] = acc_bias(0);
//     sim_opt.acc_bias[1] = acc_bias(1);
//     sim_opt.acc_bias[2] = acc_bias(2);

//     sim_opt.gyr_bias[0] = gyr_bias(0);
//     sim_opt.gyr_bias[1] = gyr_bias(1);
//     sim_opt.gyr_bias[2] = gyr_bias(2);

//     ugpm::ImuSimulator imu_sim(sim_opt);

//     // Create some fake data
//     ugpm::RandomGenerator rand_gen;
//     // double start_t = rand_gen.randUniform(overlap, sim_opt.dataset_length - integration_duration - overlap);
//     double start_t = 46.235070734501214;
//     double end_t = start_t + integration_duration;
//     ugpm::ImuData imu_data = imu_sim.get(start_t-overlap, end_t+overlap);


//     // params for GPP
//     auto ugpm_params = ugpm::UGPMParams::MakeSharedU();
//     ugpm_params->acc_bias_std = 0.0002 ;
//     ugpm_params->gyr_bias_std = 0.00007;
//     ugpm_params->preint_opt.state_freq = 100;
//     ugpm_params->preint_opt.min_freq = 1000;
//     ugpm_params->preint_opt.type = ugpm::UGPM;
//     ugpm_params->preint_opt.quantum = -1;

//     gtsam::imuBias::ConstantBias  bias_prior(acc_bias, gyr_bias);
//     ugpm::UGPMeasurements pimActual(ugpm_params, bias_prior);

//     // int koverlap = overlap * ugpm_params->preint_opt.state_freq;
//     int koverlap = 8;
//     ugpm::StopWatch stop_watch;
//     stop_watch.start();
//     pimActual.ugpm_preint_ptr_ = ugpm::ImuPreintegration::MakeShared(imu_data, start_t, end_t, pimActual.p().preint_opt, pimActual.p().preint_prior, false, koverlap);
//     LOG(INFO) << "Time cost for gpp: " << stop_watch.getLast() << " ms";
//     // stop_watch.stop();
//     // stop_watch.print();
//     pimActual.updateValue();
//     ugpm::PreintMeas preint = pimActual.ugpm_preint_ptr_->get(0,0);
//     // preint.print();
//     std::vector<double> error = imu_sim.testPreint(start_t, end_t, preint);

//     LOG(INFO) << "Preintegration errors over window of " << preint.dt << " seconds:" << std::endl;
//     LOG(INFO) << "  Rotation [deg] = " << error[0]*180.0/M_PI << std::endl;
//     LOG(INFO) << "  Velocity [m/s] = " << error[1] << std::endl;
//     LOG(INFO) << "  Position [m]   = " << error[2] << std::endl;
//     LOG(INFO) << std::endl;

//     // parpare imu data
//     assert(imu_data.acc.size() == imu_data.gyr.size());
//     std::queue<ImuFormat::Ptr> raw_imu_queue;
//     std::vector<ImuFormat::Ptr> selected_raw_imu_batch;
//     for(size_t i=0; i<imu_data.acc.size(); ++i) {
//       raw_imu_queue.push(ImuFormat::MakeShared(imu_data.acc[i].t, imu_data.acc[i].data[0], imu_data.acc[i].data[1], imu_data.acc[i].data[2], imu_data.gyr[i].data[0], imu_data.gyr[i].data[1], imu_data.gyr[i].data[2]));
//     }
//     testing::requireImuBatch(start_t, end_t, raw_imu_queue, selected_raw_imu_batch);

//     auto p = testing::Params();
//     gtsam::noiseModel::Isotropic::shared_ptr  gp_prior_noise = gtsam::noiseModel::Isotropic::Sigma(3, 1.0);
//     gtsam::noiseModel::Isotropic::shared_ptr  meas_noise = gtsam::noiseModel::Isotropic::Sigma(3, 1e-2);
//     ImuPseuMeas imu_pseu_meas(bias_prior, p, start_t, end_t);

//     LOG(INFO) << "Imu Measurements num: " << selected_raw_imu_batch.size();

//     stop_watch.start();
//     imu_pseu_meas.appendImuBatch(selected_raw_imu_batch);
//     LOG(INFO) << "Time cost for gp preopt init: " << stop_watch.getLast() << " ms";
//     stop_watch.start();
//     imu_pseu_meas.preOpti(meas_noise, gp_prior_noise);
//     LOG(INFO) << "Time cost for gp preopt opti: " << stop_watch.getLast() << " ms";

//     InterpPseuPreint one_imu_pseu_meas_no_d = imu_pseu_meas.interpPseuMeas(end_t);
//     ugpm::PreintMeas pre_opt_preint(one_imu_pseu_meas_no_d.pseuR().matrix(), one_imu_pseu_meas_no_d.pseuV(), one_imu_pseu_meas_no_d.pseuP(), 
//                                     preint.dt, 0.5*std::pow(preint.dt,2), gtsam::Matrix99::Zero());

//     std::vector<double> error2 = imu_sim.testPreint(start_t, end_t, pre_opt_preint);

//     LOG(INFO) << "GP Pre Opti errors over window of " << preint.dt << " seconds:" << std::endl;
//     LOG(INFO) << "  Rotation [deg] = " << error2[0]*180.0/M_PI << std::endl;
//     LOG(INFO) << "  Velocity [m/s] = " << error2[1] << std::endl;
//     LOG(INFO) << "  Position [m]   = " << error2[2] << std::endl;
//     LOG(INFO) << std::endl;

//     stop_watch.start();
//     double interp_tsp = start_t + 0.1;
//     for(size_t i=0; i< 10; ++i) {
//       interp_tsp += 0.1;
//       pimActual.ugpm_preint_ptr_->interpolate(interp_tsp);
//     }

//     LOG(INFO) << "Time cost for gpp interp: " << stop_watch.getLast() << " ms";

//     stop_watch.start();
//     interp_tsp = start_t;
//     for(size_t i=0; i< 10; ++i) {
//       interp_tsp += 0.1;
//       imu_pseu_meas.interpPseuMeas(interp_tsp);
//     }
//     LOG(INFO) << "Time cost for gp opt interp: " << stop_watch.getLast() << " ms";

//     // stop_watch.print();
// //     imu_pseu_meas.appendImuBatch(choosed_imu_batch);
// }


TEST(GPPreOpt, UGPMSimData) {

  // std::string motion_type = "slow"; 
  // double acc_std=0.00001, gyr_std=0.00001, integration_duration=2.0, ba_amp=0.0, bg_amp=0.0, delta_ba=0.01, delta_bg=0.01;
  // std::vector<double> integration_durations({0.05, 0.1, 0.5, 1.0, 2.0});
  // for(auto &e: integration_durations) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("accurate_compare", i, motion_type, acc_std, gyr_std, e, ba_amp, bg_amp, delta_ba, delta_bg);
  //   }
  // }

  // motion_type = "fast"; 
  // // double acc_std=0.02, gyr_std=0.002, integration_duration=2.0, ba_amp=0.0, bg_amp=0.0, delta_ba=0.01, delta_bg=0.01;
  // // std::vector<double> integration_durations({0.05, 0.1, 0.5, 1.0, 2.0});
  // for(auto &e: integration_durations) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("accurate_compare", i, motion_type, acc_std, gyr_std, e, ba_amp, bg_amp, delta_ba, delta_bg);
  //   }
  // }

  // disburb ba
  // std::string motion_type = "slow"; 
  // double acc_std=0.02, gyr_std=0.002, integration_duration=1.0, ba_amp=0.0, bg_amp=0.0, delta_bg=0.0;
  // std::vector<double> bias_disturbs({0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1});
  // for(auto &bd: bias_disturbs) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("bias_jacobians_compare", i, motion_type, acc_std, gyr_std, integration_duration, ba_amp, bg_amp, bd, delta_bg);
  //   }
  // }

  // // disburb bg
  // std::string motion_type = "slow"; 
  // double acc_std=0.02, gyr_std=0.002, integration_duration=1.0, ba_amp=0.0, bg_amp=0.0, delta_ba=0.0;
  // std::vector<double> bias_disturbs({0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1});
  // for(auto &bd: bias_disturbs) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("bias_jacobians_compare", i, motion_type, acc_std, gyr_std, integration_duration, ba_amp, bg_amp, delta_ba, bd);
  //   }
  // }

  // disburb ba
  // std::string motion_type = "fast"; 
  // double acc_std=0.02, gyr_std=0.002, integration_duration=1.0, ba_amp=0.0, bg_amp=0.0, delta_bg=0.0;
  // std::vector<double> bias_disturbs({0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1});
  // for(auto &bd: bias_disturbs) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("bias_jacobians_compare", i, motion_type, acc_std, gyr_std, integration_duration, ba_amp, bg_amp, bd, delta_bg);
  //   }
  // }

  // disburb bg
  // std::string motion_type = "fast"; 
  // double acc_std=0.02, gyr_std=0.002, integration_duration=1.0, ba_amp=0.0, bg_amp=0.0, delta_ba=0.0;
  // std::vector<double> bias_disturbs({0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1});
  // for(auto &bd: bias_disturbs) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("bias_jacobians_compare", i, motion_type, acc_std, gyr_std, integration_duration, ba_amp, bg_amp, delta_ba, bd);
  //   }
  // }

  // // // noise compare -fast  acc noise
  // std::string  motion_type = "fast";
  // std::vector<double> acc_std_ns({0.0001, 0.001, 0.025, 0.05, 0.075, 0.1});
  // const double gyr_std=0.00001, integration_duration=0.5, ba_amp=0.0, bg_amp=0.0, delta_ba=0.0, delta_bg=0.0;
  // for(auto &an: acc_std_ns) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("just_test", i, motion_type, an, gyr_std, integration_duration, ba_amp, bg_amp, delta_ba, delta_bg);
  //   }
  // }

  // // noise compare -slow acc noise
  // motion_type = "slow";
  // for(auto &an: acc_std_ns) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("just_test", i, motion_type, an, gyr_std, integration_duration, ba_amp, bg_amp, delta_ba, delta_bg);
  //   }
  // }

  // noise compare -fast  gyr noise
  // std::string  motion_type = "fast";
  // std::vector<double> gyr_std_ns({0.00001, 0.0001, 0.001, 0.02, 0.04, 0.06});
  // const double acc_std=0.00001, integration_duration=0.5, ba_amp=0.0, bg_amp=0.0, delta_ba=0.0, delta_bg=0.0;
  // for(auto &gn: gyr_std_ns) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("noise_amp_compare", i, motion_type, acc_std, gn, integration_duration, ba_amp, bg_amp, delta_ba, delta_bg);
  //   }
  // }

  // // noise compare -slow acc noise
  // motion_type = "slow";
  // for(auto &gn: gyr_std_ns) {
  //   for(size_t i=0; i<100; ++i) {
  //     testing::evalVariousImuSchemes("noise_amp_compare", i, motion_type, acc_std, gn, integration_duration, ba_amp, bg_amp, delta_ba, delta_bg);
  //   }
  // }

  std::string motion_type = "medium";
  double acc_std = 1e-8;
  double gyr_std = 1e-8;
  double integration_duration = 10; 
  testing::genImuGT(motion_type, acc_std, gyr_std, integration_duration);

  // for(size_t i=0; i<9; ++i) {
  //   testing::genImuGT(motion_type, acc_std, gyr_std, integration_duration);
  //   acc_std *= 2;
  // }

  // acc_std = 0.0001;
  // gyr_std = 0.0002;
  // for (size_t i = 0; i < 8; ++i)
  // {
  //   testing::genImuGT(motion_type, acc_std, gyr_std, integration_duration);
  //   gyr_std *= 2;
  // }

  // std::string motion_type = "fast";
  // double acc_std = 0.0512;
  // double gyr_std = 0.0001;
  // double integration_duration = 30; 
  // testing::genImuGT(motion_type, acc_std, gyr_std, integration_duration);
}


/* ************************************************************************* */
int main(int argc, char **argv) {

    google::InitGoogleLogging("unit_test");
    FLAGS_alsologtostderr = true;
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
/* ************************************************************************* */
