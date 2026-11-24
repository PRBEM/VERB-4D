/*
 * SPDX-FileCopyrightText: 2015 UCLA
 * SPDX-FileCopyrightText: 2025 GFZ Helmholtz Centre for Geosciences
 *
 * SPDX-License-Identifier: BSD-3-Clause
 */

/**
 * \file ReadInitialData.h
 * \brief Reads in all the data files created in Matlab in order to initialize the parameters
 *
 *  Created on: Oct 5, 2012
 *      Author: dimath
 */

#ifndef READINITIALDATA_H_
#define READINITIALDATA_H_

#include <iostream>
#include <iomanip>
#include <string>
#include <sstream>
#include <fstream>

#include <stdio.h>
#include <stdlib.h>

#include "Logger.h"

#include "UpdatableMatrix.h"
#include "Matrix.h"
#include "BoundaryConditionType.hpp"
#include "Parameters.h"

/**
 * @brief The time settings of parameters.ini, in whole seconds (read by readTimeParameters in ReadInitialData.cpp)
 *
 * time_first is an ISO 8601 time or a MATLAB datenum; each duration is given in seconds (time_step_seconds, ...)
 * or in days (time_step, ..., rounded to the nearest second).
 */
struct TimeParameters {
	/// Seconds since 1970-01-01T00:00:00Z of the initial state
	int64_t time_first = 0;
	/// Time step in seconds
	int64_t time_step = 3600;
	/// Sub time step of the local diffusion in seconds (default: time_step)
	int64_t diffusion_sub_time_step = 3600;
	/// Number of time steps to compute
	long total_steps = 96;
	/// Number of time steps between two outputs
	long output_steps = 1;
};




//bool ReadInitialData(std::string InputFolder,
//		int &P_size, int &R_size, int &I_size, int &K_size, int &L_size,
//		long int &it_total, double &dt, double &output_time, double &total_time, int &output_step);
bool ReadInitialData(bool &minimal_output, std::string &InputFolder, std::string &OutputFolder, int argc, char* argv[],
	TimeParameters &time_parameters, long int &it_first, int &max_threads,
	InversionMethod &inversion_method, IOMethod &io_method, IOMethod &PSD0_io_method, DensitySaturation &density_saturation,
	bool &include_boundary, bool &Vl_BC_from_convection, bool &Vu_BC_from_convection, bool &run_remapping,
	bool &run_convection, bool &run_radial_diffusion, bool &run_local_diffusion, bool &run_coulomb_collision, bool &positive_PSD, bool &PSD_time_to_lst,
	Matrix4D<double> &PSD,
	Matrix4D<double> &P, Matrix4D<double> &R, Matrix4D<double> &V, Matrix4D<double> &K, UpdatableMatrix < Matrix4D<double> > &L,
	int &P_size, int &R_size, int &V_size, int &K_size, int &L_size,
	Matrix3D<double> &PSD_l_P, Matrix3D<double> &PSD_u_P, 
	UpdatableMatrix<Matrix3D<double>> &PSD_l_R, UpdatableMatrix<Matrix3D<double>> &PSD_u_R, 
	UpdatableMatrix<Matrix3D<double>> &PSD_l_V, UpdatableMatrix<Matrix3D<double>> &PSD_u_V, 
	UpdatableMatrix<Matrix3D<double>> &PSD_l_K, UpdatableMatrix<Matrix3D<double>> &PSD_u_K, 
	UpdatableMatrix<Matrix3D<double>> &PSD_l_L, UpdatableMatrix<Matrix3D<double>> &PSD_u_L,
	BoundaryConditionType &Pl_BC_type, BoundaryConditionType &Pu_BC_type, 
	BoundaryConditionType &Rl_BC_type, BoundaryConditionType &Ru_BC_type, 
	BoundaryConditionType &Vl_BC_type, BoundaryConditionType &Vu_BC_type, 
	BoundaryConditionType &Kl_BC_type, BoundaryConditionType &Ku_BC_type, 
	BoundaryConditionType &Ll_BC_type, BoundaryConditionType &Lu_BC_type,
	UpdatableListMatrix<Matrix4D<double>> &DLL, UpdatableListMatrix<Matrix4D<double>> &DVV, 
	UpdatableListMatrix<Matrix4D<double>> &DKK, UpdatableListMatrix<Matrix4D<double>> &DVK,
	UpdatableMatrix<Matrix4D<double>> &VP, UpdatableMatrix<Matrix4D<double>> &VL, UpdatableMatrix<Matrix4D<double>> &VV,
	UpdatableMatrix<Matrix4D<double>> &G_local, UpdatableMatrix<Matrix4D<double>> &G_radial, UpdatableMatrix<Matrix4D<double>> &G_conv,
	UpdatableListMatrix<Matrix4D<double>> &Sources, UpdatableListMatrix<Matrix4D<double>> &Losses_local, 
	UpdatableListMatrix<Matrix4D<double>> &Losses_radial, UpdatableListMatrix<Matrix4D<double>> &Losses_conv,
	Matrix4D<double> &SaturationDensity, Matrix4D<double> &SaturationTimescale
);


// Implemented function but not ever used
/* void ReadBoundaryCondition(
		ifstream &input,
		Matrix3D<double> psd_slice,
		// UpdatableMatrix2D &BC,
		Matrix3D<double> &BC,
		std::string &BC_type,
		Matrix3D<double> Q_slice1, Matrix3D<double> Q_slice2, Matrix3D<double> Q_slice3)
*/

#endif /* READINITIALDATA_H_ */
