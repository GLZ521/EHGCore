//
// Created by lidon on 2023/12/25.
//

#ifndef ALGORITHM_STRUCTCELL_H
#define ALGORITHM_STRUCTCELL_H
#include "Eigen/Dense"
using namespace Eigen;
struct cell{
    MatrixXf data;
    int size{};
    MatrixXi index;
};

struct cellF{
    cell cel;
};
#endif //ALGORITHM_STRUCTCELL_H
