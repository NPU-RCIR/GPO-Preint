#pragma once

#include <mutex>
#include <thread>

#include <cmath>

#include <ceres/ceres.h>

#include <ugpm/cost_functions.hpp>


namespace ugpm {

const int kOverlap;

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

} // namespace ugpm