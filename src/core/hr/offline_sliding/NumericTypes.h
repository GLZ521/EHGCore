#pragma once
#include <Eigen/Dense>

namespace OfflineSliding {

    #ifdef OFFLINE_SLIDING_USE_DOUBLE
    using Real = double;
    using Complex = std::complex<double>;
    #else
    using Real = float;
    using Complex = std::complex<float>;
    #endif
    
    using MatrixXr = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;
    using VectorXr = Eigen::Matrix<Real, Eigen::Dynamic, 1>;
    
    using MatrixXc = Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic>;
    using VectorXc = Eigen::Matrix<Complex, Eigen::Dynamic, 1>;
    
    } // namespace OfflineSliding