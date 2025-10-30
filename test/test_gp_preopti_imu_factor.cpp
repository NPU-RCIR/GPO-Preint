/**
*  @file test_combined_IMU_factor_l.cpp
*  @author Zhixiang Wang
**/

#include <queue>
#include <gtest/gtest.h>
#include <glog/logging.h>
#include <gflags/gflags.h>

// #include <CppUnitLite/TestHarness.h>
// #include <gtsam/base/TestableAssertions.h>
#include <gtsam/base/numericalDerivative.h>
#include <gtsam/geometry/Pose3.h>
#include <gtsam/inference/Symbol.h>
#include <gtsam/navigation/CombinedImuFactor.h>
#include <gtsam/navigation/ImuBias.h>
#include <gtsam/nonlinear/Values.h>

#include <ugpm/simulation.hpp>
#include <gtsam_ext/combined_IMU_factor_n.hpp>
#include <preopti/imu_pseudo_meas.hpp>

#include <preopti/pre_opt_imu_factor.hpp>

#include <list>

#include <boost/bind/bind.hpp>
// #include

// #include "imuFactorTesting.h"
using namespace gtsam;
using namespace std;
using namespace std::placeholders;
using namespace gp;
using namespace preopt;
using namespace backend;

using symbol_shorthand::X;
using symbol_shorthand::V;
using symbol_shorthand::B;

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


void evalGPOImuFactor(std::string eval_type, int tail_idx, std::string motion_type, double acc_std, double gyr_std, 
                           double integration_duration, double ba_amp = 0.0, double bg_amp=0.0, double delta_ba=0.0, double delta_bg=0.0) {

  double overlap = 0.25;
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
  
  gtsam::imuBias::ConstantBias  bias_prior(gtsam::Vector3(ba_amp,ba_amp,ba_amp), gtsam::Vector3(bg_amp,bg_amp,bg_amp));
  ImuPseuMeas gpo_imu_pseu_meas(bias_prior, gpo_params, start_t, end_t);

  gpo_imu_pseu_meas.appendImuBatch(selected_raw_imu_batch);
  gpo_imu_pseu_meas.preOpti(gpo_meas_acc_noise, gpo_meas_gyr_noise, gpo_prior_noise_a, gpo_prior_noise_g);

  InterpPseuPreint gpo_imu_pseu_meas_one = gpo_imu_pseu_meas.interpPseuMeas(end_t);


//   gpo_imu_pseu_meas_one.biasCorrectedDelta(bias_prior);
//   Pose3 x1(Rot3::Expmap(Vector3(0, 0, M_PI / 4.0)), Point3(5.0, 1.0, -50.0));
//   Vector3 v1(0.5, 0.0, 0.0);
// //   Vector3 v2(0.5, 0.0, 0.0);
//   NavState state1(x1, v1);
//   NavState state2 = gpo_imu_pseu_meas_one.predict(state1, bias_prior, boost::none, boost::none);
//   Pose3 x2 = state2.pose();
//   Vector3 v2 = state2.velocity();

  gtsam::imuBias::ConstantBias bias(Vector3(0.2, 0, 0), Vector3(0, 0, 0.3)); // Biases (acc, rot)
  gtsam::imuBias::ConstantBias bias2(Vector3(0.2, 0.2, 0), Vector3(1, 0, 0.3)); // Biases (acc, rot)
//   gtsam::imuBias::ConstantBias bias_disturb(Vector3(0.2, 0, 0) + bias_prior.accelerometer(), Vector3(0, 0, 0.3) + bias_prior.gyroscope()); // Biases (acc, rot)
  Pose3 x1(Rot3::Expmap(Vector3(0, 0, M_PI / 4.0)), Point3(5.0, 1.0, -50.0));
  Vector3 v1(0.5, 0.0, 0.0);
  Pose3 x2(Rot3::Expmap(Vector3(0, 0, M_PI / 4.0 + M_PI / 10.0)),
      Point3(5.5, 1.0, -50.0));
  Vector3 v2(0.5, 0.0, 0.0);

  // GPO factor
  PreOptIMUFactor gpo_imu_factor(X(1), V(1), X(2), V(2), B(1), B(2), gpo_imu_pseu_meas_one);

  Matrix H1e, H2e, H3e, H4e, H5e, H6e;
  (void) gpo_imu_factor.evaluateError(x1, v1, x2, v2, bias, bias2, H1e, H2e, 
      H3e, H4e, H5e, H6e);
   
  // 验证数值雅可比和解析雅可比是否一致
  double tol = 1e-6;

  // 验证对x1的雅可比
  std::function<Vector15(const PreOptIMUFactor&, const Pose3&)> error_x1 = 
      std::bind(&PreOptIMUFactor::evaluateError, std::placeholders::_1,
              std::placeholders::_2, v1, x2, v2, bias, bias2,
              boost::none, boost::none, boost::none, boost::none, boost::none, boost::none);
  EXPECT_TRUE(assert_equal(numericalDerivative22(error_x1, gpo_imu_factor, x1), H1e, tol));

  // 验证对v1的雅可比
  std::function<Vector15(const PreOptIMUFactor&, const Vector3&)> error_v1 =
      std::bind(&PreOptIMUFactor::evaluateError, std::placeholders::_1,
              x1, std::placeholders::_2, x2, v2, bias, bias2,
              boost::none, boost::none, boost::none, boost::none, boost::none, boost::none);
  EXPECT_TRUE(assert_equal(numericalDerivative22(error_v1, gpo_imu_factor, v1), H2e, tol));

  // 验证对x2的雅可比
  std::function<Vector15(const PreOptIMUFactor&, const Pose3&)> error_x2 =
      std::bind(&PreOptIMUFactor::evaluateError, std::placeholders::_1,
              x1, v1, std::placeholders::_2, v2, bias, bias2,
              boost::none, boost::none, boost::none, boost::none, boost::none, boost::none);
  EXPECT_TRUE(assert_equal(numericalDerivative22(error_x2, gpo_imu_factor, x2), H3e, tol));

  // 验证对v2的雅可比
  std::function<Vector15(const PreOptIMUFactor&, const Vector3&)> error_v2 =
      std::bind(&PreOptIMUFactor::evaluateError, std::placeholders::_1,
              x1, v1, x2, std::placeholders::_2, bias, bias2,
              boost::none, boost::none, boost::none, boost::none, boost::none, boost::none);
  EXPECT_TRUE(assert_equal(numericalDerivative22(error_v2, gpo_imu_factor, v2), H4e, tol));

  // 验证对bias1的雅可比
  std::function<Vector15(const PreOptIMUFactor&, const Bias&)> error_bias1 =
      std::bind(&PreOptIMUFactor::evaluateError, std::placeholders::_1,
              x1, v1, x2, v2, std::placeholders::_2, bias2,
              boost::none, boost::none, boost::none, boost::none, boost::none, boost::none);
  EXPECT_TRUE(assert_equal(numericalDerivative22(error_bias1, gpo_imu_factor, bias), H5e, tol));

  // 验证对bias2的雅可比
  std::function<Vector15(const PreOptIMUFactor&, const Bias&)> error_bias2 =
      std::bind(&PreOptIMUFactor::evaluateError, std::placeholders::_1,
              x1, v1, x2, v2, bias, std::placeholders::_2,
              boost::none, boost::none, boost::none, boost::none, boost::none, boost::none);
  EXPECT_TRUE(assert_equal(numericalDerivative22(error_bias2, gpo_imu_factor, bias2), H6e, tol));

  LOG(INFO) << "H1e: " << H1e << "\nH2e: " << H2e << "\nH3e: " << H3e << "\nH4e: " << H4e << "\nH5e: " << H5e << "\nH6e: " << H6e;
}

// void evalGPOImuPrediction(std::string eval_type, int tail_idx, std::string motion_type, double acc_std, double gyr_std, 
//                          double integration_duration) {
//   double overlap = 0.25;
//   ugpm::ImuSimulatorOption sim_opt;
//   sim_opt.acc_std = acc_std;
//   sim_opt.gyr_std = gyr_std;
//   sim_opt.motion_type = motion_type;
//   ugpm::ImuSimulator imu_sim(sim_opt);

//   // Create some fake data
//   ugpm::RandomGenerator rand_gen;
//   double start_t = rand_gen.randUniform(overlap, sim_opt.dataset_length - integration_duration - overlap);
//   double end_t = start_t + integration_duration;
//   ugpm::ImuData imu_data = imu_sim.get(start_t-overlap, end_t+overlap);

//   // Prepare imu data for gpo
//   std::queue<ImuFormat::Ptr> raw_imu_queue;
//   std::vector<ImuFormat::Ptr> selected_raw_imu_batch;
//   for(size_t i=0; i<imu_data.acc.size(); ++i) {
//     raw_imu_queue.push(ImuFormat::MakeShared(imu_data.acc[i].t, imu_data.acc[i].data[0], imu_data.acc[i].data[1], 
//         imu_data.acc[i].data[2], imu_data.gyr[i].data[0], imu_data.gyr[i].data[1], imu_data.gyr[i].data[2]));
//   }
//   testing::requireImuBatch(start_t, end_t, raw_imu_queue, selected_raw_imu_batch);

//   // GPO init
//   auto gpo_params = testing::Params();
//   gtsam::noiseModel::Isotropic::shared_ptr gpo_prior_noise_g = gtsam::noiseModel::Isotropic::Sigma(3, gyr_std * 1e6);
//   gtsam::noiseModel::Isotropic::shared_ptr gpo_meas_gyr_noise = gtsam::noiseModel::Isotropic::Sigma(3, gyr_std * 10);
//   gtsam::noiseModel::Isotropic::shared_ptr gpo_prior_noise_a = gtsam::noiseModel::Isotropic::Sigma(3, acc_std * 1e3);
//   gtsam::noiseModel::Isotropic::shared_ptr gpo_meas_acc_noise = gtsam::noiseModel::Isotropic::Sigma(3, acc_std * 10);
  
//   gtsam::imuBias::ConstantBias  bias_prior(gtsam::Vector3(ba_amp,ba_amp,ba_amp), gtsam::Vector3(bg_amp,bg_amp,bg_amp));
//   ImuPseuMeas gpo_imu_pseu_meas(bias_prior, gpo_params, start_t, end_t);
//   gpo_imu_pseu_meas.appendImuBatch(selected_raw_imu_batch);
//   gpo_imu_pseu_meas.preOpti(gpo_meas_acc_noise, gpo_meas_gyr_noise, gpo_prior_noise_a, gpo_prior_noise_g);

//   InterpPseuPreint gpo_imu_pseu_meas_one = gpo_imu_pseu_meas.interpPseuMeas(end_t);

//   // Test state prediction
//   const NavState initial_state;  // Zero initial state
//   const NavState predicted_state = gpo_imu_pseu_meas_one.predict(initial_state, bias_prior);

//   // Test covariance prediction
//   Matrix H_x, H_bias;
//   NavState state2_pre = gpo_imu_pseu_meas_one.predict(initial_state, bias_prior, H_x, H_bias);

//   // Verify predict Jacobians using numerical derivatives
//   std::function<NavState(const InterpPseuPreint&, const NavState&, const Bias&)> predict_func =
//     std::bind(&InterpPseuPreint::predict, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3,
//             boost::none, boost::none);

//   EXPECT_TRUE(assert_equal(numericalDerivative32(predict_func, gpo_imu_pseu_meas_one, initial_state, bias_prior), H_x, 1e-6));
//   EXPECT_TRUE(assert_equal(numericalDerivative33(predict_func, gpo_imu_pseu_meas_one, initial_state, bias_prior), H_bias, 1e-6));

//   // Verify preintegrated measurement covariance
//   Matrix expected_cov = gpo_imu_pseu_meas_one.preintMeasCov();
//   Matrix actual_cov = estimateCovariance(gpo_imu_pseu_meas_one, initial_state, bias_prior, 100);
//   EXPECT_TRUE(assert_equal(expected_cov, actual_cov, 0.1));
// }

} // namespace testing


TEST(GPPreOpt, UGPMSimData) {
    testing::evalGPOImuFactor("accurate_compare", 0, "slow", 0.00001, 0.00001, 2.0, 0.0, 0.0, 0.01, 0.01);
    // testing::evalGPOImuPrediction("accurate_compare", 0, "slow", 0.00001, 0.00001, 2.0);
}

/* ************************************************************************* */
int main(int argc, char **argv) {

    google::InitGoogleLogging("unit_test");
    FLAGS_alsologtostderr = true;
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
/* ************************************************************************* */
