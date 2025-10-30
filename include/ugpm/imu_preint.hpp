#pragma once    

#include <mutex>
#include <thread>

#include <cmath>

#include <ceres/ceres.h>

#include <ugpm/cost_functions.hpp>
#include <ugpm/iter_integrator.hpp>
// #include "se3_integrator.hpp"

namespace ugpm {


enum QueryType { kVecVec, kVec, kSingle };

const int kOverlap = 8;

class Se3Integrator
{

public:
  using Ptr = std::shared_ptr<Se3Integrator>;
  Se3Integrator(
        const ImuData& imu_data,
        const double start_time,
        const PreintPrior bias_prior,
        const double window_duration,
        const double state_freq = 50.0,
        const int nb_overlap = kOverlap,
        const bool correlate = true);

  // Method for inference
  PreintMeas get(const double t);

  static Ptr MakeShared(
        const ImuData& imu_data,
        const double start_time,
        const PreintPrior bias_prior,
        const double window_duration,
        const double state_freq = 50.0,
        const int nb_overlap = kOverlap,
        const bool correlate = true);

private:

  bool correlate_;
  double state_freq_;
  int nb_overlap_;

  std::vector<GPSeHyper> hyper_;
  MatX state_d_r_;
  MatX state_acc_;

  std::vector<MatX> d_state_bw_;
  std::vector<VecX> d_d_r_dt_;
  MatX d_r_dt_local_;
  MatX d_r_dt_local_shift_;
  MatX delta_r_time_;
  MatX state_r_temp_;
  std::vector<MatX> delta_r_bw_;
  std::vector<MatX> d_r_bw_local_shift_;
  std::vector<MatX> d_acc_bf_;
  std::vector<MatX> d_acc_bw_;
  std::vector<VecX> d_acc_dt_;
  double start_t_;
  int nb_gyr_;
  int nb_acc_;
  int nb_state_;
  MatX gyr_data_;
  MatX acc_data_;
  VecX gyr_time_;
  VecX acc_time_;
  VecX state_time_;
  MatX state_cov_;
  MatX state_cor_;
  VecX state_var_;

  std::mutex state_cor_mutex_;
  std::shared_ptr<std::thread> state_cor_thread_;


  std::vector<VecX> alpha_;
  std::vector<MatX> KK_inv_;
  std::vector<MatX> K_inv_;
  std::vector<MatX> K_int_K_inv_;

  void initialiseStateWithLPM(ImuData& imu_data, std::vector<double>& t_vect, std::vector<double>& t_vect_dt, PreintPrior bias_prior = PreintPrior());
  void initialiseStateDiff(ImuData& imu_data, std::vector<double>& t_vect, std::vector<double>& t_vect_dt, PreintPrior bias_prior = PreintPrior());
  void initialiseHyperParam(ImuData& imu_data);

  void finishStateDiff();

  void computeStateCorr(const MatX& state_J, const VecX& state_std);
};

// Class to compute preintegrated measurements and potentially store the pre-computed meausrements
class ImuPreintegration
{


public:
        using Ptr = std::shared_ptr<ImuPreintegration>;
        // Constructor given IMU data and inference timestamps
        ImuPreintegration(const ImuData& imu_data,
                const double start_t,
                const std::vector<std::vector<double> >& infer_t,
                const PreintOption opt,
                const PreintPrior prior,
                const bool rot_only = false,
                const int overlap = kOverlap);

        // Constructor overloading given only a vector of timestamps
        ImuPreintegration(const ImuData& imu_data,
                const double start_t,
                const std::vector<double>& infer_t,
                const PreintOption opt,
                const PreintPrior prior,
                const bool rot_only = false,
                const int overlap = kOverlap);

        // Constructor overloading given only a one timestamp
        ImuPreintegration(const ImuData& imu_data,
                const double start_t,
                const double infer_t,
                const PreintOption opt,
                const PreintPrior prior,
                const bool rot_only = false,
                const int overlap = kOverlap);

        static Ptr MakeShared(
                const ImuData& imu_data,
                const double start_t,
                const double infer_t,
                const PreintOption opt,
                const PreintPrior prior,
                const bool rot_only = false,
                const int overlap = kOverlap);

        // Get the preintegrated measurement as per indexed in the given inference times of the constructor
        PreintMeas get(const int index_1, const int index_2, double acc_bias_std = 0.3, double gyr_bias_std = 0.03);

        // Overload of the get function when vector in the constructor
        PreintMeas get(const int index_1, double acc_bias_std = 0.3, double gyr_bias_std = 0.03);

        // Overload of the get function when single timestamp in the constructor
        PreintMeas get(double acc_bias_std = 0.3, double gyr_bias_std = 0.03);

        // Overload of the get function, give t to get the preint. TODO: consider LPM case
        PreintMeas interpolate(const double timestamp) const;

        // Accessor for prior
        PreintPrior getPrior() { return prior_;}

        void print();

private:
        // Store a copy of the imu_data used
        ImuData imu_data_;

        double start_t_;
        int start_index_;
        PreintOption opt_;
        PreintPrior prior_;
        double duration_;

        // Store the pre-computed preintegrated measurements if contructor with time-stamps
        std::vector<std::vector<PreintMeas> > preint_;

        // Store the type of query
        QueryType query_type_ = kVecVec;
        std::shared_ptr<Se3Integrator> Se3Inte_Ptr_;

};


}

// #include "imu_preint_impl.hpp"