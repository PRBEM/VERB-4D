/*
 * SPDX-FileCopyrightText: 2025 Xin Tao
 * SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre Potsdam
 * 
 * SPDX-FileContributor: Bernhard Haas
 * SPDX-FileContributor: Peng Peng
 * SPDX-FileContributor: Xin Tao
 *
 * SPDX-License-Identifier: BSD-3
 * SPDX-License-Identifier: MIT
 * 
 * This code is adapted from the original version published at https://github.com/xtaohub/Sayram-2D/tree/v1.0.0.
 */

#ifndef COMMON_H_
#define COMMON_H_

#define EIGEN_NO_DEBUG

#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>
#include <cmath>
#include <limits>
#include <Eigen/Dense>
#include <Eigen/Sparse> 
#include <Eigen/Core>
#include <xtensor/xarray.hpp>
#include <xtensor/xtensor.hpp>


typedef Eigen::SparseMatrix<double> SpMat;
typedef Eigen::Triplet<double> T;
typedef Eigen::Vector2d Vector2;
typedef Eigen::Vector2d Point; 

typedef xt::xarray<double> Xarray1d;
typedef xt::xtensor<double, 2> Xtensor2d; 

struct Loc{
  int i0; 
  int j0; 
  double wi; 
  double wj; 
}; 

// constants
const double gEPS = std::numeric_limits<double>::epsilon();

// Picard iteration of the nonlinear coefficients within each time step (Solver::update)
const int gPICARD_MAX_ITER = 1;          // iterations per step (at most); Disabling picard iterations for now; most likely no real accuracy gain
const double gPICARD_RTOL = 1e-6;        // stop when max |f_new - f_old| / (|f_new| + floor) falls below
const double gPICARD_FLOOR_REL = 1e-12;  // floor of that measure, relative to max |f|
const double gPI = 3.141592653589793238462;
const double gD2R = gPI / 180.0; // convert degree to radian
const double gC = 1;
const double gE0 = 0.511875; // MeV
const double gME = gE0 / (gC * gC); 

using namespace std;  //bad practice, used here for convenience

#endif
