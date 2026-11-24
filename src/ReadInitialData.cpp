// SPDX-FileCopyrightText: 2015 UCLA
// SPDX-FileCopyrightText: 2025 GFZ Helmholtz Centre for Geosciences
//
// SPDX-License-Identifier: BSD-3-Clause

/**
 * \file ReadInitialData.cpp
 * \brief Reads in all the data files created in Matlab in order to initialize the parameters
 *
 *  Created on: Oct 5, 2012
 *      Author: dimath
 */

#include "ReadInitialData.h"
#include "BoundaryConditionType.hpp"
#include <cmath>
#include <filesystem>
#include <stdexcept>

#include "CustomDate.h"

#ifdef NETCDF_IO
#include "NetCDFFile.h"
#endif

using namespace std;

#if defined(_WIN32) || defined(_WIN64)
	#define strncasecmp _strnicmp
	#define strcasecmp _stricmp
#endif

/**
* Allocates the memory for all the matrices using Matrix4D::AllocateMemory() for everything except boundary conditions which use Matrix3D::AllocateMemory()
*
* \param P,R,V,K,L - matrices for Phi, Radial Distance, Energy, Pitch Angle, Distance due to magnetic field, respectively
* \param P,R,V,K,L _size - sizes for the corresponding matrices
* \param UBC/LBC - Boundary condition for each matrix P,R,V,K,L upper and lower
* \param DLL,DVV,DKK,DVK - diffusion matrices
* \param VP - Phi and Energy Matrix
* \param VL - Phi and distance due to magnetic field Matrix
* \param G_local, G_radial - Jacobians for normalizing data
* \param Sources, Losses - matrices for calculating Sources and Losses(loss cone)
*/
void AllocateMemory(Matrix4D<double> &PSD,
		Matrix4D<double> &P, Matrix4D<double> &R, Matrix4D<double> &V,  Matrix4D<double> &K, Matrix4D<double> &L,
		int &P_size, int &R_size, int &V_size, int &K_size,
		Matrix3D<double> &P_LBC, Matrix3D<double> &P_UBC, Matrix3D<double> &R_LBC, Matrix3D<double> &R_UBC, Matrix3D<double> &V_LBC, Matrix3D<double> &V_UBC, Matrix3D<double> &K_LBC, Matrix3D<double> &K_UBC, Matrix3D<double> &L_LBC, Matrix3D<double> &L_UBC,
		Matrix4D<double> &DLL, Matrix4D<double> &DVV, Matrix4D<double> &DVK, Matrix4D<double> &DKK,
		Matrix4D<double> &VP, Matrix4D<double> &VL,
		Matrix4D<double> &G_local, Matrix4D<double> &G_radial, Matrix4D<double> &G_conv, Matrix4D<double> &Sources, Matrix4D<double> &Losses, Matrix4D<double> &Losses_conv) {


	// Arrays initialization (memory)
	P.AllocateMemory(P_size, R_size, V_size, K_size);
	R.AllocateMemory(P_size, R_size, V_size, K_size);
	V.AllocateMemory(P_size, R_size, V_size, K_size);
	K.AllocateMemory(P_size, R_size, V_size, K_size);
	L.AllocateMemory(P_size, R_size, V_size, K_size);

	PSD.AllocateMemory(P_size, R_size, V_size, K_size);

	DLL.AllocateMemory(P_size, R_size, V_size, K_size);
	DVV.AllocateMemory(P_size, R_size, V_size, K_size);
	DKK.AllocateMemory(P_size, R_size, V_size, K_size);
	DVK.AllocateMemory(P_size, R_size, V_size, K_size);

	VL.AllocateMemory(P_size, R_size, V_size, K_size);
	VP.AllocateMemory(P_size, R_size, V_size, K_size);

	Sources.AllocateMemory(P_size, R_size, V_size, K_size);
	Losses.AllocateMemory(P_size, R_size, V_size, K_size);
    Losses_conv.AllocateMemory(P_size, R_size, V_size, K_size);


	//G_local.AllocateMemory(I_size, K_size); // I,K grid is always the same, so Jacobian is the same
	G_local.AllocateMemory(P_size, R_size, V_size, K_size);
	G_radial.AllocateMemory(P_size, R_size, V_size, K_size); // L-star is different for different P, I, K
	G_conv.AllocateMemory(P_size, R_size, V_size, K_size);

	P_LBC.AllocateMemory(R_size, V_size, K_size);
	P_UBC.AllocateMemory(R_size, V_size, K_size);
	R_LBC.AllocateMemory(P_size, V_size, K_size);
	R_UBC.AllocateMemory(P_size, V_size, K_size);
	V_LBC.AllocateMemory(P_size, R_size, K_size);
	V_UBC.AllocateMemory(P_size, R_size, K_size);
	K_LBC.AllocateMemory(P_size, R_size, V_size);
	K_UBC.AllocateMemory(P_size, R_size, V_size);
	L_LBC.AllocateMemory(P_size, V_size, K_size);
	L_UBC.AllocateMemory(P_size, V_size, K_size);

	// Matrix3D::AllocateMemory leaves the values uninitialized (outside DEBUG_MODE). A boundary whose .tab file is
	// empty is never read, so it must have a defined value: zero, what verb4dpy writes for these boundaries.
	for (Matrix3D<double>* BC : {&P_LBC, &P_UBC, &R_LBC, &R_UBC, &V_LBC, &V_UBC, &K_LBC, &K_UBC, &L_LBC, &L_UBC}) {
		*BC = 0.0;
	}

}

/// THIS FUNCTION IS NOT USED ANYWHERE
void ReadBoundaryCondition(
		ifstream &input,
		Matrix3D<double> psd_slice,
		// UpdatableMatrix2D &BC,
		Matrix3D<double> &BC,
		string &BC_type,
		Matrix3D<double> Q_slice1, Matrix3D<double> Q_slice2, Matrix3D<double> Q_slice3) {

	string BC_const;
	input >> BC_type >> BC_const;
	if (BC_type == "BCT_CONSTANT_PSD") {
		// (Matrix2D<double>) BC = psd_slice;
		// BC = psd_slice;
		BC = psd_slice;
		BC_type = "BCT_CONSTANT_VALUE";
	} else if (BC_type == "BCT_FILE") {
		BC.readFromFile(BC_const, Q_slice1, Q_slice2, Q_slice3);
	} else if (BC_type == "BCT_FILE_INI") {
		// XXX
		// BC.readFromIniFile(BC_const, Q_slice1, Q_slice2);
	} else {
		double BC_value;
		stringstream(BC_const) >> BC_value;
		BC = BC_value;
	}

}

bool does_file_exist(std::string file_name, IOMethod io_method) {
	
	std::string ext;

	if (io_method == IOMethod::ASCII){
        ext = ".plt";
    } else if (io_method == IOMethod::Binary){
        ext = ".pltb";
    } else if (io_method == IOMethod::Matlab){
        ext = ".mat";
    } else if (io_method == IOMethod::NetCDF){
        ext = ".nc";
    } else {
        printf("IO error: unknown io_method");
        exit(EXIT_FAILURE);
    }

	return std::filesystem::exists(file_name + ext);
}

namespace {

[[noreturn]] void exitWithParameterError(const string &message) {
	Logger::error << "parameters.ini: " << message << endl;
	exit(EXIT_FAILURE);
}

/// A duration of parameters.ini in whole seconds, and whether it was given with the key in seconds
struct Duration {
	int64_t seconds;
	bool in_seconds;
};

/**
 * Reads the duration `key`: either `key_seconds` in whole seconds or `key` in days (the old key, rounded to the
 * nearest second). Returns false if neither is given; exits if both are, or if the value is not valid.
 */
bool readDuration(Parameters &parameters, const string &key, Duration &duration) {
	const string seconds_key = key + "_seconds";
	string days_value, seconds_value;
	const bool days_given = parameters.getExactParameter(key, days_value);
	const bool seconds_given = parameters.getExactParameter(seconds_key, seconds_value);
	if (days_given && seconds_given) {
		exitWithParameterError("sets both " + key + " (days) and " + seconds_key + "; set only one of them");
	}
	if (seconds_given) {
		size_t parsed = 0;
		double seconds = 0;
		try {
			seconds = std::stod(seconds_value, &parsed);
		} catch (const std::exception &) {
			parsed = 0;
		}
		if (parsed == 0 || parsed != seconds_value.size() || !std::isfinite(seconds) || seconds != std::round(seconds) ||
		    std::fabs(seconds) > 9e15) {
			exitWithParameterError(seconds_key + " = " + seconds_value + " is not a whole number of seconds");
		}
		duration = {static_cast<int64_t>(seconds), true};
		return true;
	}
	if (days_given) {
		// as getParameter reads a number (trailing text is ignored, as before)
		double days = 0;
		std::stringstream stream(days_value);
		if (!(stream >> days) || !std::isfinite(days)) {
			exitWithParameterError(key + " = " + days_value + " is not a number of days");
		}
		duration = {std::llround(days * 86400.0), false};
		return true;
	}
	return false;
}

/// The number of time steps in `duration` (key `key`): exact for a duration in seconds, rounded for one in days
long stepsIn(const Duration &duration, const string &key, int64_t time_step) {
	if (duration.in_seconds) {
		if (duration.seconds % time_step != 0) {
			exitWithParameterError(key + "_seconds = " + std::to_string(duration.seconds) +
			                       " is not a multiple of the time step of " + std::to_string(time_step) + " s");
		}
		return static_cast<long>(duration.seconds / time_step);
	}
	return static_cast<long>(std::llround(static_cast<double>(duration.seconds) / static_cast<double>(time_step)));
}

}  // namespace

/**
 * Reads the time settings of parameters.ini (and of the command line):
 * - time_first: an ISO 8601 UTC time YYYY-MM-DDTHH:MM:SSZ or a MATLAB datenum (rounded to the nearest second)
 * - time_step, time_total, time_output, diffusion_sub_time_step: each either in days (the old keys, rounded to the
 *   nearest second) or in whole seconds (the same key with _seconds, e.g. time_step_seconds), not both.
 *   time_total_seconds and time_output_seconds must be multiples of the time step; with the old keys in days the
 *   number of steps is rounded.
 * The defaults are those of the solver before: time_first = 0 (datenum), time_step 1 hour, time_total 4 days,
 * an output at every step, diffusion_sub_time_step = time_step.
 */
static TimeParameters readTimeParameters(Parameters &parameters) {
	TimeParameters time_parameters;

	string time_first_value;
	try {
		time_parameters.time_first = parameters.getExactParameter("time_first", time_first_value)
		                                 ? CustomDate::from_time_field(time_first_value).unix_seconds()
		                                 : CustomDate(0.0).unix_seconds();
	} catch (const std::invalid_argument &e) {
		exitWithParameterError(string("time_first: ") + e.what());
	}

	Duration time_step{3600, false};
	readDuration(parameters, "time_step", time_step);
	if (time_step.seconds <= 0) {
		exitWithParameterError("the time step must be at least 1 s, not " + std::to_string(time_step.seconds) + " s");
	}
	time_parameters.time_step = time_step.seconds;

	Duration sub_time_step = time_step;
	readDuration(parameters, "diffusion_sub_time_step", sub_time_step);
	if (sub_time_step.seconds <= 0) {
		exitWithParameterError("the diffusion sub time step must be at least 1 s, not " + std::to_string(sub_time_step.seconds) + " s");
	}
	time_parameters.diffusion_sub_time_step = sub_time_step.seconds;

	Duration time_total{4 * 86400, false};
	readDuration(parameters, "time_total", time_total);
	time_parameters.total_steps = stepsIn(time_total, "time_total", time_step.seconds);

	Duration time_output{0, false};
	if (readDuration(parameters, "time_output", time_output)) {
		if (time_output.in_seconds && time_output.seconds <= 0) {
			exitWithParameterError("time_output_seconds must be positive, not " + std::to_string(time_output.seconds));
		}
		time_parameters.output_steps = stepsIn(time_output, "time_output", time_step.seconds);
	}
	// as before: an output at every step if time_output is missing or shorter than half a time step
	if (time_parameters.output_steps < 1) {
		time_parameters.output_steps = 1;
	}

	return time_parameters;
}

//bool ReadInitialData(string InputFolder,
//		int &P_size, int &R_size, int &I_size, int &K_size, int &L_size,
//		long int &it_total, double &dt, double &output_time, double &total_time, int &output_step) {




/** Reads in all the data created in Matlab in order to initialize the parameters
*
* Using Parameters::getParameter() for timesteps, number of threads, input and output folders, boundary condition types
*
* Using AllocateMemory() for all the matrices
*
* Using UpdatableMatrix<MatrixND>::update() for G_local and G_radial
*
* Using UpdatableMatrix<MatrixND>::readFromIniFile() for all boundary conditions and data tables/matrices
*
* \param InputFolder - Folder to get input from
* \param OutputFolder - Folder to write output to
* \param argc - number of arguments given
* \param argv - array of string arguments inputted
* \param time_parameters - time_first, the time steps, and the number of steps to compute and between outputs
* \param max_threads - number of threads that can be used
* \param inversion_method - tool for doing calculations, usually Lapack
* \param PSD - Phase Space Density Matrix
* \param P,R,V,K,L - matrices for Phi, Actual Distance, Energy, Pitch Angle, Distance due to magnetic field, respectively
* \param P,R,V,K,L _size - sizes for the corresponding matrices
* \param PSD_l_ P,R,V,K,L - lower boundaries for PSD with respect to P,R,V,K,L
* \param PSD_u_ P,R,V,K,L - upper boundaries for PSD with respect to P,R,V,K,L
* \param BC_type - Type of boundary condition for each matrix - either BCT_CONSTANT_VALUE or BCT_CONSTANT_DERIVATIVE
* \param DLL,DVV,DKK,DVK - diffusion matrices
* \param G_local, G_radial - Jacobians for normalizing data
* \param Sources, Losses - matrices for calculating Sources and Losses(loss cone)
*/
bool ReadInitialData(bool &minimal_output, string &InputFolder, string &OutputFolder, int argc, char* argv[],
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
) {
	Parameters parameters("parameters.ini", argc, argv);

	Logger::message << std::endl;
	Logger::writeSeparator();
	Logger::message << std::setw(59) << "General Parameters" << std::endl;
	Logger::writeSeparator();

	parameters.getParameter("minimal_output", minimal_output);
	time_parameters = readTimeParameters(parameters);
	parameters.getParameter("max_threads", max_threads);

	parameters.getParameter("it_first", it_first);

	parameters.getParameter("inversion_method", inversion_method);

	parameters.getParameter("include_boundary", include_boundary);
	parameters.getParameter("Vl_BC_from_convection", Vl_BC_from_convection);
	parameters.getParameter("Vu_BC_from_convection", Vu_BC_from_convection);

    parameters.getParameter("io_method", io_method);

	parameters.getParameter("input_folder", InputFolder);
	parameters.getParameter("output_folder", OutputFolder);

	parameters.getParameter("run_remapping", run_remapping);
	parameters.getParameter("run_convection", run_convection);
	parameters.getParameter("run_radial_diffusion", run_radial_diffusion);
	parameters.getParameter("run_local_diffusion", run_local_diffusion);
	parameters.getParameter("run_coulomb_collision", run_coulomb_collision);
    parameters.getParameter("positive_PSD", positive_PSD);

	const bool PSD0_io_method_given = parameters.getParameter("PSD0_io_method", PSD0_io_method);
	parameters.getParameter("PSD_time_to_lst", PSD_time_to_lst);

    parameters.getParameter("density_saturation", density_saturation);

    string initial_PSD = "PSD0";
    parameters.findParameter("initial_PSD", "PSD0") >> initial_PSD;

    // NOTE: this option is left only for backward compatibility of the code and is excessive
    bool use_matlab = false;
    parameters.getParameter("use_matlab", use_matlab);

    if (use_matlab){
        io_method = IOMethod::Matlab;
    }

    // The copy of the initial PSD in the output folder (PSD0.*) has the format of the other files,
    // unless PSD0_io_method is given
    if (!PSD0_io_method_given){
        PSD0_io_method = io_method;
    }

#if !(MATLAB_CAPABLE)
{
	if (io_method == IOMethod::Matlab){
        printf("Error! Trying to use matlab files but the executable was compiled without matlab capabilities.");
        exit(EXIT_FAILURE);
	}
}
#endif

#ifndef NETCDF_IO
	if (io_method == IOMethod::NetCDF || PSD0_io_method == IOMethod::NetCDF) {
		Logger::error << "io_method = netcdf, but this solver was built without NetCDF support. "
			<< "Rebuild it with the CMake option -DNETCDF_IO=ON (needs netcdf-c)." << endl;
		exit(EXIT_FAILURE);
	}
#endif

	// With io_method = netcdf, read the grid from grid.nc (the 1D axes P, R, V, K, docs/netcdf_format.md).
	// Otherwise, if a binary grid file grid.pltb has been provided in the input folder,
	// read the grid from this file, otherwise try to open the ascii file grid.plt
    // Binary grid files start with the 4 grid sizes as 32 bit integers in order P, R, V, K
	// followed by 4 * (P*R*V*K) doubles representing the P,R,V,K mesh grid
	std::ifstream input;
	if (io_method != IOMethod::NetCDF) {
		input.open(InputFolder + "grid.pltb", std::ios::binary);
	}
	if (io_method == IOMethod::NetCDF)
	{
#ifdef NETCDF_IO
		netcdf::GridAxes axes;
		try {
			axes = netcdf::readGrid(InputFolder + "grid.nc");
		} catch (const std::exception& e) {
			Logger::warning << "Cannot read the grid: " << e.what() << endl;
			return false;
		}
		P_size = static_cast<int>(axes.P.size());
		R_size = static_cast<int>(axes.R.size());
		V_size = static_cast<int>(axes.V.size());
		K_size = static_cast<int>(axes.K.size());
		L_size = R_size;

		AllocateMemory(
			PSD, P, R, V, K, L,
			P_size, R_size, V_size, K_size,
			PSD_l_P, PSD_u_P, PSD_l_R, PSD_u_R, PSD_l_V, PSD_u_V, PSD_l_K, PSD_u_K, PSD_l_L, PSD_u_L,
			DLL, DVV, DVK, DKK,	VP, VL,
			G_local, G_radial, G_conv, Sources, Losses_local, Losses_conv
		);
		Logger::message << "P_size = " << P_size << ", R_size = " << R_size << ", V_size = " << V_size << ", K_size = " << K_size << endl;

		// The 4D grid matrices, as np.meshgrid(P, R, V, K, indexing="ij") in verb4dpy
		for (int p = 0; p < P_size; p++)
			for (int r = 0; r < R_size; r++)
				for (int v = 0; v < V_size; v++)
					for (int k = 0; k < K_size; k++) {
						P[p][r][v][k] = axes.P[p];
						R[p][r][v][k] = axes.R[r];
						V[p][r][v][k] = axes.V[v];
						K[p][r][v][k] = axes.K[k];
					}
#endif
	}
	else if(input.is_open())
	{
		int32_t buffer_int32[4];
		if(!input.read((char*)buffer_int32, sizeof(int32_t) * 4))
		{
			Logger::warning << "Cannot read grid dimensions from binary grid file." << endl;
			return false;	
		}
		P_size = buffer_int32[0];
		R_size = buffer_int32[1];
		V_size = buffer_int32[2];
		K_size = buffer_int32[3];
		L_size = R_size;
		int32_t total_elements = P_size * R_size * V_size * K_size;

		AllocateMemory(
			PSD, P, R, V, K, L,
			P_size, R_size, V_size, K_size,
			PSD_l_P, PSD_u_P, PSD_l_R, PSD_u_R, PSD_l_V, PSD_u_V, PSD_l_K, PSD_u_K, PSD_l_L, PSD_u_L,
			DLL, DVV, DVK, DKK,	VP, VL,
			G_local, G_radial, G_conv, Sources, Losses_local, Losses_conv
		);
		Logger::message << "P_size = " << P_size << ", R_size = " << R_size << ", V_size = " << V_size << ", K_size = " << K_size << endl;
		double* grid_pointers[]{&P[0][0][0][0], &R[0][0][0][0], &V[0][0][0][0], &K[0][0][0][0]};
		char grid_vars[]{'P', 'R', 'V', 'K'};
		for(int j = 0; j < 4; j++)
		{
			if(!input.read((char*)grid_pointers[j], sizeof(double) * total_elements))
			{
				Logger::warning << "Cannot read grid data "<< grid_vars[j] << " from binary grid file." << endl;
				return false;	
			}
		}
		input.close();
	}
	else
	{
		// Opening up grid.plt in order to get P,R,V,K sizes which are stored in the header
		input.open((InputFolder + "grid.plt").c_str());
				//if (input == NULL) {
		// if the file is missing sends message to the logger
		if (!input.is_open()) {
			Logger::warning << "Grid file " << (InputFolder + "grid.plt") << " not found." << endl;
			return false;
		}

		// "I"=K_size, "J"=V_size, "K"=R_size, "L"=P_size from grid.plt from create_grid.m generated in matlab
		string inBuf;
		input >> inBuf;
		while (strcasecmp(inBuf.c_str(), "ZONE") != 0 && !input.eof() ) input >> inBuf;
		while(inBuf.substr(inBuf.size() - 1).compare("I") && !input.eof()) getline(input, inBuf, '=');
		input >> K_size;
		while(inBuf.substr(inBuf.size() - 1).compare("J") && !input.eof()) getline(input, inBuf, '=');
		input >> V_size;
		while(inBuf.substr(inBuf.size() - 1).compare("K") && !input.eof()) getline(input, inBuf, '=');
		input >> R_size;
		while(inBuf.substr(inBuf.size() - 1).compare("L") && !input.eof()) getline(input, inBuf, '=');
		input >> P_size;

		// If the file doesn't have data send error message
		if (input.eof()) {
			Logger::warning << "Grid file error." << endl;
			return false;
		}
		input.close();

		// sets the size of L and R to be the same - both measure distance
		L_size = R_size;
		// records the sizes of P,R,V,K to the logger
		Logger::message << "P_size = " << P_size << ", R_size = " << R_size << ", V_size = " << V_size << ", K_size = " << K_size << endl;


		///////
		// Allocate memory
		//////
		AllocateMemory(PSD,
				P, R, V, K, L,
				P_size, R_size, V_size, K_size,
				PSD_l_P, PSD_u_P, PSD_l_R, PSD_u_R, PSD_l_V, PSD_u_V, PSD_l_K, PSD_u_K, PSD_l_L, PSD_u_L,
				DLL, DVV, DVK, DKK,
				VP, VL,
				G_local, G_radial, G_conv, Sources, Losses_local, Losses_conv);

		// Read grid from .plt file only
		P.readFromFile(InputFolder + "grid.plt",  1);
		R.readFromFile(InputFolder + "grid.plt",  2);
		V.readFromFile(InputFolder + "grid.plt",  3);
		K.readFromFile(InputFolder + "grid.plt",  4);
	}

#ifdef NETCDF_IO
	// NetCDF input files are checked against the grid, whichever file the grid was read from
	{
		netcdf::GridAxes grid;
		for (int p = 0; p < P_size; p++) grid.P.push_back(P[p][0][0][0]);
		for (int r = 0; r < R_size; r++) grid.R.push_back(R[0][r][0][0]);
		for (int v = 0; v < V_size; v++) grid.V.push_back(V[0][0][v][0]);
		for (int k = 0; k < K_size; k++) grid.K.push_back(K[0][0][0][k]);
		netcdf::setReferenceGrid(grid);
	}
#endif

	Logger::message << std::endl;
	Logger::writeSeparator();
	Logger::message << std::setw(66) << "Lstar and diffusion coefficients" << std::endl;
	Logger::writeSeparator();

    // Read from Lstar file if Lstar.tab is not present
    if (!L.readFromIniFile(InputFolder + "Lstar.tab", P, R, V, K)){
        L.readFromAnyFile(InputFolder + "Lstar", io_method, P, R, V, K);
	}

	L.update(time_parameters.time_first, P, R, V, K); // Load L-star so it'll be available
	
	IOMethod psd0_format = IOMethod::ASCII;
    if(std::filesystem::exists(InputFolder + initial_PSD + ".pltb"))
	{
		psd0_format = IOMethod::Binary;
	}
	else if(std::filesystem::exists(InputFolder + initial_PSD + ".nc"))
	{
		psd0_format = IOMethod::NetCDF;
	}
    PSD.readFromAnyFile(InputFolder + initial_PSD, psd0_format);

	// For all of the following load the .tab file if it exists, if not load the corresponding data file

    if (!DLL.readFromIniFile(InputFolder + "DLL.tab", P, L, V, K)){
        DLL.readFromAnyFile(InputFolder + "DLL", io_method, P, L, V, K);
	}

    if (!DVV.readFromIniFile(InputFolder + "DVV.tab", P, R, V, K)){
		DVV.readFromAnyFile(InputFolder + "DVV", io_method, P, R, V, K);
	}

    if (!DKK.readFromIniFile(InputFolder + "DKK.tab", P, R, V, K)){
		DKK.readFromAnyFile(InputFolder + "DKK", io_method, P, R, V, K);
	}

    if (!DVK.readFromIniFile(InputFolder + "DVK.tab", P, R, V, K)){
		DVK.readFromAnyFile(InputFolder + "DVK", io_method, P, R, V, K);
	}

	Logger::message << std::endl;
	Logger::writeSeparator();
	Logger::message << std::setw(55) << "Velocities" << std::endl;
	Logger::writeSeparator();

    if (!VP.readFromIniFile(InputFolder + "VP.tab", P, R, V, K)){
		VP.readFromAnyFile(InputFolder + "VP", io_method, P, R, V, K);
	}

    if (!VL.readFromIniFile(InputFolder + "VR.tab", P, R, V, K)){
		VL.readFromAnyFile(InputFolder + "VR", io_method, P, R, V, K);
	}

    if (!VV.readFromIniFile(InputFolder + "VV.tab", P, R, V, K)){
		if(does_file_exist(InputFolder + "VV", io_method)){
			VV.readFromAnyFile(InputFolder + "VV", io_method, P, R, V, K);
		} else if (not run_coulomb_collision){
			Logger::message << "VV not used in this simulation." << std::endl;
			VV = 1;
		} else {
			printf("VV is not provided, but is required since run_coulomb_collision=true!");
        	exit(EXIT_FAILURE);
		}
	}

	Logger::message << std::endl;
	Logger::writeSeparator();
	Logger::message << std::setw(55) << "Jacobians" << std::endl;
	Logger::writeSeparator();

    if (!G_local.readFromIniFile(InputFolder + "G_local.tab", P, R, V, K)){
		if(does_file_exist(InputFolder + "G_local", io_method)){
			G_local.readFromAnyFile(InputFolder + "G_local", io_method, P, R, V, K);
		} else if (not run_local_diffusion){
			Logger::message << "G_local not used in this simulation." << std::endl;
			G_local = 1;
		} else {
			printf("G_local is not provided, but is required since run_local_diffusion=true!");
        	exit(EXIT_FAILURE);
		}
	}

    if (!G_radial.readFromIniFile(InputFolder + "G_radial.tab", P, R, V, K)){
		if(does_file_exist(InputFolder + "G_radial", io_method)){
			G_radial.readFromAnyFile(InputFolder + "G_radial", io_method, P, R, V, K);
		} else if (not run_radial_diffusion){
			Logger::message << "G_radial not used in this simulation." << std::endl;
			G_radial = 1;
		} else {
			printf("G_radial is not provided, but is required since run_radial_diffusion=true!");
        	exit(EXIT_FAILURE);
		}
	}

	// G_conv file is not required to keep backwards capabilities for 3D simulations without convection
    if (!G_conv.readFromIniFile(InputFolder + "G_conv.tab", P, R, V, K)){
		if(does_file_exist(InputFolder + "G_conv", io_method)){
			G_conv.readFromAnyFile(InputFolder + "G_conv", io_method, P, R, V, K);
		} else {
			G_conv = 1;
		}
	}

	G_local.update(time_parameters.time_first, P, R, V, K);
	G_radial.update(time_parameters.time_first, P, R, V, K);
	G_conv.update(time_parameters.time_first, P, R, V, K);

	Logger::message << std::endl;
	Logger::writeSeparator();
	Logger::message << std::setw(59) << "Sources and losses" << std::endl;
	Logger::writeSeparator();

    if (density_saturation == DensitySaturation::Off) {
        if (!Sources.readFromIniFile(InputFolder + "Sources.tab", P, R, V, K))
            Sources.readFromAnyFile(InputFolder + "Sources", io_method, P, R, V, K);
    } else if (density_saturation == DensitySaturation::WithTimescale) {
        Sources = 0.;

        SaturationDensity.AllocateMemory(P_size, R_size, V_size, K_size);
        SaturationTimescale.AllocateMemory(P_size, R_size, V_size, K_size);

        SaturationDensity.readFromAnyFile(InputFolder + "SaturationDensity", io_method, P, R, V, K);
        SaturationTimescale.readFromAnyFile(InputFolder + "SaturationTimescale", io_method, P, R, V, K);
    } else if (density_saturation == DensitySaturation::WithoutTimescale || density_saturation == DensitySaturation::LimitSource) {
        if (!Sources.readFromIniFile(InputFolder + "Sources.tab", P, R, V, K))
            Sources.readFromAnyFile(InputFolder + "Sources", io_method, P, R, V, K);

        SaturationDensity.AllocateMemory(P_size, R_size, V_size, K_size);
        SaturationDensity.readFromAnyFile(InputFolder + "SaturationDensity", io_method, P, R, V, K);
    }

	// We are searching for Losses.tab first to keep backwards capability
	// If it is not found we are searching next for Losses_local.tab and Losses_radialial.tab
    if (!Losses_local.readFromIniFile(InputFolder + "Losses.tab", P, R, V, K)){
		if (!Losses_local.readFromIniFile(InputFolder + "Losses_local.tab", P, R, V, K)) {
	        Losses_local.readFromAnyFile(InputFolder + "Losses_losscone", io_method, P, R, V, K);			
		}
		
		if (std::filesystem::exists(InputFolder + "Losses_radial.tab")) {
			Losses_radial.AllocateMemory(P_size, R_size, V_size, K_size);
			Losses_radial.readFromIniFile(InputFolder + "Losses_radial.tab", P, R, V, K);
		}
	}

    if (!Losses_conv.readFromIniFile(InputFolder + "Losses_conv.tab", P, R, V, K))
    {
        Logger::error << "Cannot read file " << InputFolder << "Losses_conv.tab" << endl;
        exit(EXIT_FAILURE);
    }

	// BC conditions
	// Always use periodic boundary for Phi
	Pl_BC_type = BoundaryConditionType::Periodic;
	Pu_BC_type = BoundaryConditionType::Periodic;

	// default values
	Rl_BC_type = BoundaryConditionType::ConstantValue;
	Ru_BC_type = BoundaryConditionType::ConstantValue;
	Ll_BC_type = Rl_BC_type;
	Lu_BC_type = Ru_BC_type;

	Vl_BC_type = BoundaryConditionType::ConstantValue;
	Vu_BC_type = BoundaryConditionType::ConstantValue;

	Kl_BC_type = BoundaryConditionType::ConstantValue;
	//K_LBC_type = "BCT_CONSTANT_DERIVATIVE"; // - Careful with this - derivative is df/dK|const(V), which at alpha=0 is not the same as const(energy)
	//K_UBC_type = "BCT_CONSTANT_VALUE";
	Ku_BC_type = BoundaryConditionType::ConstantValue;

	// store all of the boundary conditions parameters from BC.ini
	Parameters BC_parameters(InputFolder + "BC.ini", argc, argv);

	Logger::message << std::endl;
	Logger::writeSeparator();
	Logger::message << std::setw(60) << "Boundary conditions" << std::endl;
	Logger::writeSeparator();

	// Read BC type fro BC.ini file
	BC_parameters.getParameter("Rl_BC_type", Rl_BC_type);
	BC_parameters.getParameter("Ru_BC_type", Ru_BC_type);
	Ll_BC_type = Rl_BC_type;
	Lu_BC_type = Ru_BC_type;
	BC_parameters.getParameter("Ll_BC_type", Ll_BC_type);
	BC_parameters.getParameter("Lu_BC_type", Lu_BC_type);

	BC_parameters.getParameter("Vl_BC_type", Vl_BC_type);
	BC_parameters.getParameter("Vu_BC_type", Vu_BC_type);
	BC_parameters.getParameter("Kl_BC_type", Kl_BC_type);
	BC_parameters.getParameter("Ku_BC_type", Ku_BC_type);

	Logger::message << std::endl;

	// BC values
	PSD_l_P = -1e99; // Not in use, periodic boundary conditions
	PSD_u_P = -1e99; //

	// Read BC values from other files
	// For all of the following load the .tab file if it exists, if not load the corresponding data file to set the boundaries

    if (!PSD_l_R.readFromIniFile(InputFolder + "Rl_BC.tab",P.xSlice(0), V.xSlice(0), K.xSlice(0))) {
        PSD_l_R.readFromAnyFile(InputFolder + "Rl_BC", io_method, P.xSlice(0), V.xSlice(0), K.xSlice(0));
    }
    if (!PSD_u_R.readFromIniFile(InputFolder + "Ru_BC.tab", P.xSlice(P.size_x-1), V.xSlice(V.size_x-1), K.xSlice(K.size_x-1))) {
        PSD_u_R.readFromAnyFile(InputFolder + "Ru_BC", io_method, P.xSlice(P.size_x-1), V.xSlice(V.size_x-1), K.xSlice(K.size_x-1));
    }
    if (!PSD_l_L.readFromIniFile(InputFolder + "Ll_BC.tab", P.xSlice(0), V.xSlice(0), K.xSlice(0))) {
        PSD_l_L.readFromAnyFile(InputFolder + "Ll_BC", io_method, P.xSlice(0), V.xSlice(0), K.xSlice(0));
    }
    if (!PSD_u_L.readFromIniFile(InputFolder + "Lu_BC.tab", P.xSlice(P.size_x-1), V.xSlice(V.size_x-1), K.xSlice(K.size_x-1))) {
        PSD_u_L.readFromAnyFile(InputFolder + "Lu_BC", io_method, P.xSlice(P.size_x-1), V.xSlice(V.size_x-1), K.xSlice(K.size_x-1));
    }
    if (!PSD_l_V.readFromIniFile(InputFolder + "Vl_BC.tab", P.ySlice(0), R.ySlice(0), K.ySlice(0))) {
        PSD_l_V.readFromAnyFile(InputFolder + "Vl_BC", io_method, P.ySlice(0), R.ySlice(0), K.ySlice(0));
    }
    if (!PSD_u_V.readFromIniFile(InputFolder + "Vu_BC.tab", P.ySlice(P.size_y-1), R.ySlice(R.size_y-1), K.ySlice(K.size_y-1))) {
        PSD_u_V.readFromAnyFile(InputFolder + "Vu_BC", io_method, P.ySlice(P.size_y-1), R.ySlice(R.size_y-1), K.ySlice(K.size_y-1));
    }
    if (!PSD_l_K.readFromIniFile(InputFolder + "Kl_BC.tab", P.zSlice(0), R.zSlice(0), V.zSlice(0))) {
        PSD_l_K.readFromAnyFile(InputFolder + "Kl_BC", io_method, P.zSlice(0), R.zSlice(0), V.zSlice(0));
    }
    if (!PSD_u_K.readFromIniFile(InputFolder + "Ku_BC.tab", P.zSlice(P.size_z-1), R.zSlice(R.size_z-1), V.zSlice(V.size_z-1))) {
        PSD_u_K.readFromAnyFile(InputFolder + "Ku_BC", io_method, P.zSlice(P.size_z-1), R.zSlice(R.size_z-1), V.zSlice(V.size_z-1));
    }

	// Log the boundary types
	Logger::message << std::endl;
	Logger::message << "Ll_BC = " << Ll_BC_type << "; Lu_BC = " << Lu_BC_type << ";" << endl;
	Logger::message << "Vl_BC = " << Vl_BC_type << "; Vu_BC = " << Vu_BC_type << ";" << endl;
	Logger::message << "Kl_BC = " << Kl_BC_type << "; Ku_BC = " << Ku_BC_type << ";" << endl;

	// Create new PSD.lst file if PSD_time_to_lst == "true"; with io_method = netcdf the times are in PSD.nc
	// TODO: Add validation that the file was created
	if (PSD_time_to_lst && io_method != IOMethod::NetCDF)
	{
		Logger::message << "Creating new PSD.lst file" << endl;
		std::ofstream PSD_lst_file(OutputFolder + "PSD.lst");
		PSD_lst_file.close();
	}

	return true;
}
