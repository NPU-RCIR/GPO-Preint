#pragma once

#include <unsupported/Eigen/SpecialFunctions>
#include <Eigen/Geometry>

#include <ugpm/ugpm_types.hpp>

namespace ugpm {

// class PreintMeas;

static const double kExpNormTolerance = 1e-14;
static const double kLogTraceTolerance = 3.0 - kExpNormTolerance;

static const double kNumDtJacobianDelta = 0.005;
static const double kNumAccBiasJacobianDelta = 0.0001;
static const double kNumGyrBiasJacobianDelta = 0.0001;

static const double kSqrt2 = std::sqrt(2.0);
static const double kSqrtPi = std::sqrt(M_PI);

static inline Mat3 eulToRotMat(double eul_z, double eul_y, double eul_x);
static inline Mat3 eulToRotMat(std::vector<double> eul);

// SO3 Log mapping
static inline Vec3 logMap(const Mat3& rot_mat); 

// SO3 Exp mapping
static inline Mat3 expMap(const Vec3& vec);

// Righthand Jacobian of SO3 Exp mapping
static inline Mat3 jacobianRighthandSO3( const Vec3& rot_vec);

// Inverse Righthand Jacobian of SO3 Exp mapping
static inline Mat3 inverseJacobianRighthandSO3( Vec3 rot_vec);
static inline MatX seKernel(const VecX& x1, const VecX& x2, const double l2, const double sf2);
static inline MatX seKernelIntegral(const double a, const VecX& b, const VecX& x2, const double l2, const double sf2);
static inline MatX seKernelIntegralDt(const double a, const VecX& b, const VecX& x2, const double l2, const double sf2);
static inline MatX seKernelIntegral2(const double a, const VecX& b, const VecX& x2, const double l2, const double sf2);
static inline MatX seKernelIntegral2Dt(const double a, const VecX& b, const VecX& x2, const double l2, const double sf2);
static inline Mat3 toSkewSymMat(const Vec3& rot_vec);
static inline Row9 mat3ToRow(Mat3 R);
static inline Vec9 jacobianExpMapZeroV(const Vec3& v);
static inline Mat9_3 jacobianExpMapZeroM(const Mat3& M);
static inline Mat3_9 jacobianLogMap(const Mat3& rot_mat);
static inline Mat3_9 jacobianXv(const Vec3& v);
static inline Mat9 jacobianTranspose();
static inline Mat9 jacobianYX(const Mat3& Y);
static inline Mat3_9 jacobianYXv(const Mat3& Y, const Vec3& v);
static inline Mat9 jacobianYXW(const Mat3& Y, const Mat3& W);
static inline double kssInt(const double a, const double b, const double l2, const double sf2);
static inline Vec3 addN2Pi(const Vec3& r, const int n);
static inline std::pair<Vec3, int> getClosest(const Vec3& t, const std::vector<Vec3> s);
static inline MatX reprojectAccData(
            const std::vector<PreintMeas>& preint,
            const MatX& acc );

static inline MatX reprojectAccData(
            const std::vector<PreintMeas>& preint,
            const MatX& acc,
            const Mat3& delta_R_dt_start,
            std::vector<MatX>& d_acc_d_bf,
            std::vector<MatX>& d_acc_d_bw,
            std::vector<VecX>& d_acc_d_dt
            );

static inline std::pair<VecX, VecX> linearInterpolation(const VecX& data, const VecX& time, const double var, const SortIndexTracker2<double>& infer_t);
static inline VecX linearInterpolation(const VecX& data, const VecX& time, const SortIndexTracker2<double>& infer_t);
static inline Vec9 perturbationPropagation(const Vec18& eps, const PreintMeas& prev, const PreintMeas& curr);

// Numerical propagation, not the most efficient/elegant, but works
static inline Mat9 propagatePreintCov(const PreintMeas& prev, const PreintMeas& curr);
static inline Mat3 propagateJacobianRp(const Mat3& R, const Mat3& d_r, const Vec3& p, const Mat3& d_p);
static inline Vec3 propagateJacobianRp(const Mat3& R, const Vec3& d_r, const Vec3& p, const Vec3& d_p);
static inline Mat3 propagateJacobianRR(const Mat3& R1, const Mat3& d_r1, const Mat3& R2, const Mat3& d_r2);
static inline Vec3 propagateJacobianRR(const Mat3& R1, const Vec3& d_r1, const Mat3& R2, const Vec3& d_r2);
static inline PreintMeas combinePreints(const PreintMeas& prev_preint, const PreintMeas& preint);

}

#include "math_utils_impl.hpp"

