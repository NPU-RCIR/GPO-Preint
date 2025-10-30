#pragma once

#include <ugpm/math_utils.hpp>

namespace ugpm {
// Iterative integrator of imu data (still need batch of data but the algorithm is mostly iterative)
class IterativeIntegrator{

public:
    IterativeIntegrator(
        const ImuData& imu_data,
        const double start_time,
        const PreintPrior bias_prior,
        const std::vector<std::vector<double> >& time,
        const double min_freq = 500,
        const bool bare = false,
        const bool rot_only = false);

    std::vector<PreintMeas> rotPreint(const SortIndexTracker2<double>& t,
                    const std::vector<bool>& interest_t);
    
    template<typename T>
    T minCovDiag(const T& cov, const double min_val=1e-6);

    void rotIterativeIntegration(const Eigen::MatrixXd& w, const Eigen::MatrixXd& var, const SortIndexTracker2<double>& t, std::vector<PreintMeas>& output);

    void rotIterativeIntegration(const Eigen::MatrixXd& w, const SortIndexTracker2<double>& t, std::vector<Eigen::Matrix3d, Eigen::aligned_allocator<Eigen::Matrix3d> >& output);

    // Compute the preintegration for the velocity and position part
    void velPosPreintLPM(
                std::vector<std::vector<double> >& t,
                const std::vector<MatX>& d_acc_d_bf,
                const std::vector<MatX>& d_acc_d_bw,
                const std::vector<VecX>& d_acc_d_dt,
                std::vector<std::vector<PreintMeas> >& preint);
    
    void velPosPreintLPMPartial(
            const SortIndexTracker2<double>& time,
            std::vector<std::vector<PreintMeas> >& preint);

    // Get the preintegrated measurement as per indexed in the given inference times of the constructor
    PreintMeas get(const int index_1, const int index_2)
    {
        return preint_[index_1][index_2];
    }

private:
    double start_t_;
    std::vector<std::vector<PreintMeas> > preint_;
    bool bare_;

    int start_index_;

    size_t nb_gyr_;
    size_t nb_acc_;
    double gyr_var_;
    double acc_var_;
    Eigen::MatrixXd gyr_data_;
    Eigen::MatrixXd acc_data_;
    Eigen::VectorXd gyr_time_;
    Eigen::VectorXd acc_time_;
 
};
}
// #include "iter_integrator_impl.hpp"