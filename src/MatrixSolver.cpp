// SPDX-FileCopyrightText: 2015 UCLA
// SPDX-FileCopyrightText: 2025 GFZ Helmholtz Centre for Geosciences
//
// SPDX-License-Identifier: BSD-3-Clause

/**
 * \file MatrixSolver.cpp
 *
 * Making model matrixes, solving model matrixes.
 *
 * Matrix form of linear equations: A*X[t+1] = B*X[t],
 * where A - model matrix, B - RHS, X[t] - known values of function (PSD), X[t+1] - unknown values of function.
 *
 * In that file there are procedures for making model matrix for 1d-diffusion, 2d-diffusion, some  ideas of 3d-diffusion and mixed terms.
 * Solver for tridiagonal matrix, solver by gauss method and iteration method (upper relaxation).
 *
 * This file is under development, and has a lot of commented code, unfinished etc code.
 *
 * There is a checked version for 1d diffusion (or split method of 2d, 3d diffusions) - 1d_universal_solver.
 *
 * \brief Solves model matrices for diffusion calculations and has functionality for derivative approximations of matrices
 *
 * \author Developed under supervision of the PI Yuri Shprits
 */

//#define CPPL_DEBUG
//#define CPPL_VERBOSE

// Memory leaks
#if defined(_WIN32) || defined(_WIN64)
#define _CRTDBG_MAP_ALLOC
#include <crtdbg.h>
#endif

#include "MatrixSolver.h"
#include <cmath>
#include <stdlib.h>
#include <string>
#include <ctime>
#include <cmath>
#include <iostream>
#include <stdlib.h>

using namespace std;

void AddBoundary(DiagMatrix &matr_A, BoundaryConditionType type, int in, int id1, double dh) 
{
	int id0 = 0;
	if (type == BoundaryConditionType::ConstantValue) { // for condition on value
		matr_A[id0][in] = 1;
		matr_A[id1][in] = 0;
	} else if (type == BoundaryConditionType::ConstantDerivative) { // for condition on derivative
		// !!! Works incorrectly for a derivative != 0
		matr_A[id0][in] = 1 / dh;
		matr_A[id1][in] = -1 / dh;
	} else {
		Logger::error << "2D_DIFF_BOUNDARY: unknown boundary type: " << type << std::endl;
		exit(EXIT_FAILURE);
	}
}


bool AddBoundaries_1D(
	CalculationMatrix &matr_A, CalculationMatrix &matr_C,
	const Matrix1D<double> &x,
	int x_size,
	double x_LBC, double x_UBC,
	BoundaryConditionType x_LBC_type, BoundaryConditionType x_UBC_type,
	int ix) 
{
	int in, id1;
	double dh;

	in = ix;

	if (ix == 0 && x_size >= 3) {

		matr_C[0][in] = x_LBC;
		id1 = matr_A.index1d(ix + 1) - in;
		dh = x[ix + 1] - x[ix];
		//AddBoundary(matr_A, x_LBC_type, in, id, dh);
		int id0 = 0;
		if (x_LBC_type == BoundaryConditionType::ConstantValue) { // for condition on value
			matr_A[id0][in] = 1;
			matr_A[id1][in] = 0;
		} else if (x_LBC_type == BoundaryConditionType::ConstantDerivative) { // for condition on derivative
			// !!! Works incorrectly for a derivative != 0
			matr_A[id0][in] = 1 / dh;
			matr_A[id1][in] = -1 / dh;
		} else {
			Logger::error << "2D_DIFF_BOUNDARY: unknown boundary type: " << x_LBC_type << std::endl;
			exit(EXIT_FAILURE);
		}

	} else if (ix == x_size - 1 && x_size >= 3) {

		matr_C[0][in] = x_UBC;
		id1 = matr_A.index1d(ix - 1) - in;
		dh = x[ix] - x[ix - 1];
		//AddBoundary(matr_A, x_UBC_type, in, id, dh);
		int id0 = 0;
		if (x_UBC_type == BoundaryConditionType::ConstantValue) { // for condition on value
			matr_A[id0][in] = 1;
			matr_A[id1][in] = 0;
		} else if (x_UBC_type == BoundaryConditionType::ConstantDerivative) { // for condition on derivative
			// !!! Works incorrectly for a derivative != 0
			matr_A[id0][in] = 1 / dh;
			matr_A[id1][in] = -1 / dh;
		} else {
			Logger::error << "2D_DIFF_BOUNDARY: unknown boundary type: " << x_UBC_type << std::endl;
			exit(EXIT_FAILURE);
		}
	}
	return true;
}


bool AddBoundaries_2D(
		CalculationMatrix &matr_A, CalculationMatrix &matr_C,
		const Matrix2D<double> &x, const Matrix2D<double> &y,
		int x_size, int y_size,
		const Matrix1D<double>& x_LBC, const Matrix1D<double>& x_UBC,
		const Matrix1D<double>& y_LBC, const Matrix1D<double>& y_UBC,
		BoundaryConditionType x_LBC_type, BoundaryConditionType x_UBC_type,
		BoundaryConditionType y_LBC_type, BoundaryConditionType y_UBC_type,
		int ix, int iy, int in) 
{
	int id1;
	double dh;

	// Boundary conditions
	if (ix == 0 && x_size >= 3) {

		matr_C[0][in] = x_LBC[iy];
		id1 = matr_A.index1d(ix + 1, iy) - in;
		dh = x[ix + 1][iy] - x[ix][iy];
		//AddBoundary(matr_A, x_LBC_type, in, id, dh);
		int id0 = 0;
		if (x_LBC_type == BoundaryConditionType::ConstantValue) { // for condition on value
			matr_A[id0][in] = 1;
			matr_A[id1][in] = 0;
		} else if (x_LBC_type == BoundaryConditionType::ConstantDerivative) { // for condition on derivative
			// !!! Works incorrectly for a derivative != 0
			matr_A[id0][in] = 1 / dh;
			matr_A[id1][in] = -1 / dh;
		} else {
			Logger::error << "2D_DIFF_BOUNDARY: unknown boundary type: " << x_LBC_type << std::endl;
			exit(EXIT_FAILURE);
		}

	} else if (ix == x_size - 1 && x_size >= 3) {

		matr_C[0][in] = x_UBC[iy];
		id1 = matr_A.index1d(ix - 1, iy) - in;
		dh = x[ix][iy] - x[ix - 1][iy];
		//AddBoundary(matr_A, x_UBC_type, in, id, dh);
		int id0 = 0;
		if (x_UBC_type == BoundaryConditionType::ConstantValue) { // for condition on value
			matr_A[id0][in] = 1;
			matr_A[id1][in] = 0;
		} else if (x_UBC_type == BoundaryConditionType::ConstantDerivative) { // for condition on derivative
			// !!! Works incorrectly for a derivative != 0
			matr_A[id0][in] = 1 / dh;
			matr_A[id1][in] = -1 / dh;
		} else {
			Logger::error << "2D_DIFF_BOUNDARY: unknown boundary type: " << x_UBC_type << std::endl;
			exit(EXIT_FAILURE);
		}

	} else if (iy == 0 && y_size >= 3) {

		matr_C[0][in] = y_LBC[ix];
		id1 = matr_A.index1d(ix, iy + 1) - in;
		dh = y[ix][iy + 1] - y[ix][iy];
		//AddBoundary(matr_A, y_LBC_type, in, id, dh);
		int id0 = 0;
		if (y_LBC_type == BoundaryConditionType::ConstantValue) { // for condition on value
			matr_A[id0][in] = 1;
			matr_A[id1][in] = 0;
		} else if (y_LBC_type == BoundaryConditionType::ConstantDerivative) { // for condition on derivative
			// !!! Works incorrectly for a derivative != 0
			matr_A[id0][in] = 1 / dh;
			matr_A[id1][in] = -1 / dh;
		} else {
			Logger::error << "2D_DIFF_BOUNDARY: unknown boundary type: " << y_LBC_type << std::endl;
			exit(EXIT_FAILURE);
		}

	} else if (iy == y_size - 1 && y_size >= 3) {

		matr_C[0][in] = y_UBC[ix];
		id1 = matr_A.index1d(ix, iy - 1) - in;
		dh = y[ix][iy] - y[ix][iy - 1];
		//AddBoundary(matr_A, y_UBC_type, in, id, dh);
		int id0 = 0;
		if (y_UBC_type == BoundaryConditionType::ConstantValue) { // for condition on value
			matr_A[id0][in] = 1;
			matr_A[id1][in] = 0;
		} else if (y_UBC_type == BoundaryConditionType::ConstantDerivative) { // for condition on derivative
			// !!! Works incorrectly for a derivative != 0
			matr_A[id0][in] = 1 / dh;
			matr_A[id1][in] = -1 / dh;
		} else {
			Logger::error << "2D_DIFF_BOUNDARY: unknown boundary type: " << y_UBC_type << std::endl;;
			exit(EXIT_FAILURE);
		}

	} else {
		// error - not a boundary
	}

	return true;
}


/**
 * Lapack inversion.
 *
 * A * X = B - equation
 *
 * LAPACK - Linear Algebra PACKage. For linear algebra methods. Using the lapack library from http://www.netlib.org/lapack/
 */
#ifdef LU_CACHING
void Lapack(const CalculationMatrix& A, const CalculationMatrix& B,const CalculationMatrix& C, Matrix2D<double>& psd, int num_substeps,
		    double* lu_cache, long* index_cache, bool recompute_lu)
#else
void Lapack(const CalculationMatrix& A, const CalculationMatrix& B,const CalculationMatrix& C, Matrix2D<double>& psd, int num_substeps)
#endif
{
	// Save A and B to check the solution at the end
	// Matrix1D<double> B_res;
	// B_res = B;

	// iterator for diagonals of the diagonal matrix

	// make RHS = B*f + C
	long m_size = static_cast<long>(A.total_size);
	DiagMatrix::const_iterator it = A.cbegin();
	long kl = -it->first; // first diagonal
	it = A.cend();
	it--;
	long ku = it->first; // last diagonal
	long nrhs = 1;
	long ldab = 2 * kl + ku + 1;
	long ldb = m_size;
	long info = 1;
	const char transpose = 'N';

#ifdef LU_CACHING
	double* matrix_lu = lu_cache;
	long* ipiv = index_cache;

	if(recompute_lu){
		for (int i = 0; i < (kl+ku+kl+1)*m_size; i++) {
			matrix_lu[i] = 0;
		}

		int in, j;
		for (in = 0; in < m_size; in++) {
			for (it = A.begin(); it != A.end(); it++) {
				// Check if the element at line (in) and diagonal (it->first) is inside the matrix.
				j = in + it->first; // column number
				if (j >= 0 && j < m_size) {
					// converting matrix, stored as diagonals, into lapack matrix (also diagonal)
					// newmat[j][ku+kl-j+in] = it->second[in];
					matrix_lu[j*(kl+ku+kl+1) + ku+kl-j+in] = it->second[in];
				}
			}
		}

		// LU decomposition
		dgbtrf_(&m_size, &m_size, &kl, &ku, matrix_lu, &ldab, ipiv, &info );
		if (info != 0) {
			Logger::error << "Error computing LU decomposition\n";
			exit(EXIT_FAILURE);
		}
	}
#else
	double *matrix_lu = new double[(kl+ku+kl+1)*m_size];
	long* ipiv = new long[m_size];
	double **newmat = new double*[m_size];

	for(int i = 0; i < m_size; i++) {
		newmat[i] = &matrix_lu[i*(kl+ku+kl+1)];
	}
	for (int i = 0; i < (kl+ku+kl+1)*m_size; i++) {
		matrix_lu[i] = 0;
	}

	for (int in = 0; in < m_size; in++) {
		for (const auto& [idx, diagonal] : A) {
			// Check if the element at line (in) and diagonal is inside the matrix.
			int col = in + idx; // column number
			if (col >= 0 && col < m_size) {
				// converting matrix, stored as diagonals, into lapack matrix (also diagonal)
				newmat[col][ku+kl-idx] = diagonal[in];
			}
		}
	}
	
	// LU decomposition
	dgbtrf_(&m_size, &m_size, &kl, &ku, matrix_lu, &ldab, ipiv, &info);
	if (info != 0) {
		Logger::error << "Error computing LU decomposition\n";
		exit(EXIT_FAILURE);
	}
#endif

	Matrix1D<double> rhs(A.total_size);
	for (size_t ix = 0; ix < psd.size_q1; ix++) {
		for (size_t iy = 0; iy < psd.size_q2; iy++) {
			int in = B.index1d(ix, iy);
			rhs[in] = psd[ix][iy];
		}
	}
	// Solving the system
	for(int i = 0; i < num_substeps; i++) {
		rhs.times_equal(B.at(0));
		rhs += C.at(0);

		dgbtrs_(&transpose, &m_size, &kl, &ku, &nrhs, matrix_lu, &ldab, ipiv, &rhs[0], &ldb, &info);
		if (info != 0) {
			Logger::error << "Error solving 2d diffusion system\n";
			exit(EXIT_FAILURE);
		}
	}
	// copy back
	for (size_t ix = 0; ix < psd.size_q1; ix++) {
		for (size_t iy = 0; iy < psd.size_q2; iy++) {
			int in = B.index1d(ix, iy);
			psd[ix][iy] = rhs[in];
		}
	}

#ifndef LU_CACHING
	delete[] ipiv;
	delete[] matrix_lu;
	delete[] newmat;
#endif
}


namespace {
/**
 * Body of SecondDerivativeApproximation_1D(). entry(d) is the coefficient of the point ix + d in the matrix line
 * of ix, so the arithmetic (and the order of the additions) is the same for both ways to reach the diagonals.
 */
template <class Entry>
inline void SecondDerivativeApproximation_1D_impl(Entry entry, int ix,
		DerivativeDirection FirstDerivative, DerivativeDirection SecondDerivative,
		const Matrix1D<double> &x, const Matrix1D<double> &D, const Matrix1D<double> &G, double multiplicator) {

	int dx1 = 0, dx2 = 0;
	if (FirstDerivative == DerivativeDirection::x_left) dx1 = -1;
	else dx1 = +1;
	if (SecondDerivative == DerivativeDirection::x_left) dx2 = -1;
	else dx2 = +1;

	// Grid steps.
	const double dh1  = (x[ix])       - (x[ix + dx1]);
	const double dh21 = (x[ix])       - (x[ix + dx2]);
	const double dh22 = (x[ix + dx1]) - (x[ix + dx1 + dx2]);

	// The same for all four coefficients, what's stending befire derivatives pretty much
	const double common_part = multiplicator / G[ix] / dh1;

	// add corresponding coefficient for corresponding matrix cell
	entry(0)         += +common_part / dh21 * D[ix] * G[ix];
	entry(dx2)       += -common_part / dh21 * D[ix] * G[ix];
	entry(dx1)       += -common_part / dh22 * D[ix + dx1] * G[ix + dx1];
	entry(dx1 + dx2) += +common_part / dh22 * D[ix + dx1] * G[ix + dx1];
}
} // namespace

/**
* numerical derivative approximation of a matrix in 1D
*
*  \f$ Coef1 \frac{d}{dx} \f$
* which is approximatied using the method:
*
* \f$ \frac{m G(x) D(x)}{[f(x) - f'(x)]G(x)[(f(x) - f''(x))]} \f$
*
* Done for a couple locations near x[ix] each location has a slightly modified equation
*/
void SecondDerivativeApproximation_1D(CalculationMatrix &matr_A,
		int ix, ///< index for current location
		DerivativeDirection FirstDerivative, ///< determines whether first derivative approx. is with the point to the right or left of ix
		DerivativeDirection SecondDerivative, ///< determines whether second derivative approx. is with the point to the right or left of ix
		const Matrix1D<double> &x, ///< x matrix
		const Matrix1D<double> &D, ///< Diffusion coefficient
		const Matrix1D<double> &G, ///< Jacobian
		double multiplicator) ///< multiplier based on number of iterations done (m)
	{
	// matr_A line number
	const int in = matr_A.index1d(ix);
	SecondDerivativeApproximation_1D_impl(
		[&](int d) -> double& { return matr_A[matr_A.index1d(ix + d) - in][in]; },
		ix, FirstDerivative, SecondDerivative, x, D, G, multiplicator);
}

void SecondDerivativeApproximation_1D(const NeighbourDiagonals &diagonals, int ix, int in,
		DerivativeDirection FirstDerivative, DerivativeDirection SecondDerivative,
		const Matrix1D<double> &x, const Matrix1D<double> &D, const Matrix1D<double> &G, double multiplicator) {
	SecondDerivativeApproximation_1D_impl(
		[&](int d) -> double& { return diagonals.diag(d)[in]; },
		ix, FirstDerivative, SecondDerivative, x, D, G, multiplicator);
}


/**
 * Get change in indexes according to the derivatives direction.
 *
 * Used in approximation.
 * If it gets derivativeType == DT_ALPHA_left, for example, that means we have alpha-left-derivative, which is ( f(alpha) - f(alpha-1) ) / ( delta alpha ). So it returns dAlpha = -1, as a derivative direction vector.
 */
void GetDerivativeVector_2D(DerivativeDirection derivativeType, int &dx, int &dy) {
	switch (derivativeType) {
	case DerivativeDirection::x_left:  dx = -1; break;
	case DerivativeDirection::x_right: dx = 1;  break;
	case DerivativeDirection::y_left:  dy = -1; break;
	case DerivativeDirection::y_right: dy = 1;  break;
	}
}

namespace {
/**
 * Body of SecondDerivativeApproximation_2D(). entry(dx, dy) is the coefficient of the point (ix + dx, iy + dy) in the
 * matrix line of (ix, iy), so the arithmetic (and the order of the additions) is the same for both ways to reach the
 * diagonals.
 */
template <class Entry>
inline void SecondDerivativeApproximation_2D_impl(Entry entry, int ix, int iy,
		DerivativeDirection FirstDerivative, DerivativeDirection SecondDerivative,
		const Matrix2D<double> &x, const Matrix2D<double> &y, const Matrix2D<double> &D, const Matrix2D<double> &G,
		double multiplicator) {

	int dx1 = 0, dy1 = 0;
	int dx2 = 0, dy2 = 0;
	// calculating derivative directions according derivative types
	// each second derivative has two directions, like
	// (alpha, alpha) - is a second derivative in alpha direction
	// (pc, pc) - second in pc direction
	// (pc, alpha) - mixed term
	// here we are getting that directions for derivative
	GetDerivativeVector_2D(FirstDerivative, dx1, dy1);
	GetDerivativeVector_2D(SecondDerivative, dx2, dy2);

	// The following trick work only for orthogonal grid
	// first and second dh in derivatove calculation

	// Grid steps.
	const double dh1  = (x[ix][iy]             + y[ix][iy])             - (x[ix + dx1][iy + dy1]             + y[ix + dx1][iy + dy1]);
	const double dh21 = (x[ix][iy]             + y[ix][iy])             - (x[ix + dx2][iy + dy2]             + y[ix + dx2][iy + dy2]);
	const double dh22 = (x[ix + dx1][iy + dy1] + y[ix + dx1][iy + dy1]) - (x[ix + dx1 + dx2][iy + dy1 + dy2] + y[ix + dx1 + dx2][iy + dy1 + dy2]);

	// The same for all four coefficients, what's standing before derivatives pretty much
	const double common_part = multiplicator / G[ix][iy] / dh1;

	// add corresponding coefficient for corresponding matrix cell
	entry(0, 0)                 += +common_part / dh21 * D[ix][iy] * G[ix][iy];
	entry(dx2, dy2)             += -common_part / dh21 * D[ix][iy] * G[ix][iy];
	entry(dx1, dy1)             += -common_part / dh22 * D[ix + dx1][iy + dy1] * G[ix + dx1][iy + dy1];
	entry(dx1 + dx2, dy1 + dy2) += +common_part / dh22 * D[ix + dx1][iy + dy1] * G[ix + dx1][iy + dy1];
}
} // namespace

/**
 * Second derivative approximation, returns coefficients to be put into the model matrix.
 *
 *  \f$ Coef1 \frac{d}{dx} * Coef2 \frac{df}{dy}  \f$
 *
 * The approximation is done in a similar fashion to SecondDerivativeApproximation_1D
 *
 * \f$ \frac{m G(x,y) D(x,y)}{[f(x,y) - f'(x , y)]G(x,y)[(f(x,y) - f''(x , y)]} \f$
 *
 * Returns coefficients to be put into model matrix for an approximation of a second derivative.
 */
void SecondDerivativeApproximation_2D(CalculationMatrix &matr_A,
		int ix, int iy,
		DerivativeDirection FirstDerivative, DerivativeDirection SecondDerivative,
		const Matrix2D<double> &x, ///< Coordinate x
		const Matrix2D<double> &y, ///< Coordinate y
		const Matrix2D<double> &D, ///< Diffusion coefficient
		const Matrix2D<double> &G, ///< Jacobian
		double multiplicator) {
	// matr_A line number
	const int in = matr_A.index1d(ix, iy);
	SecondDerivativeApproximation_2D_impl(
		[&](int dx, int dy) -> double& { return matr_A[matr_A.index1d(ix + dx, iy + dy) - in][in]; },
		ix, iy, FirstDerivative, SecondDerivative, x, y, D, G, multiplicator);
}

void SecondDerivativeApproximation_2D(const NeighbourDiagonals &diagonals,
		int ix, int iy, int in,
		DerivativeDirection FirstDerivative, DerivativeDirection SecondDerivative,
		const Matrix2D<double> &x, const Matrix2D<double> &y, const Matrix2D<double> &D, const Matrix2D<double> &G,
		double multiplicator) {
	SecondDerivativeApproximation_2D_impl(
		[&](int dx, int dy) -> double& { return diagonals.diag(dx, dy)[in]; },
		ix, iy, FirstDerivative, SecondDerivative, x, y, D, G, multiplicator);
}

NeighbourDiagonals::NeighbourDiagonals(CalculationMatrix &matr) {
	for (int dx = -1; dx <= 1; dx++) {
		for (int dy = -1; dy <= 1; dy++) {
			const auto it = matr.find(matr.index1d(dx, dy));
			diagonals[dx + 1][dy + 1] = (it != matr.end() && it->second.initialized) ? &it->second[0] : nullptr;
		}
	}
}


/**
 * Second derivative approximation in the y direction first, returns coefficients to be put into the model matrix.
 *
*  \f$ Coef1 \frac{d}{dx} * Coef2 \frac{df}{dy}  \f$
 *
 * The approximation is done in a similar fashion to SecondDerivativeApproximation_1D
 *
 * \f$ \frac{m G(x,y) D(x,y)}{[f(x,y) - f'(x , y )]G(x,y)[(f(x,y) - f''(x , y)]} \f$
 *
 * Returns coefficients to be put into model matrix for an approximation of a second derivative.
 */
void SecondDerivativeApproximation_2D_y(CalculationMatrix &matr_A,
		int ix, int iy,
		DerivativeDirection FirstDerivative, DerivativeDirection SecondDerivative,
		Matrix2D<double> &x, ///< Coordinate x
		Matrix2D<double> &y, ///< Coordinate y
		Matrix2D<double> &D, ///< Diffusion coefficient
		Matrix2D<double> &G, ///< Jacobian
		double multiplicator) {

	int dx1 = 0, dy1 = 0;
	int dx2 = 0, dy2 = 0;
	// calculating derivative directions according derivative types
	// each second derivative has two directions, like
	// (alpha, alpha) - is a second derivative in alpha direction
	// (pc, pc) - second in pc direction
	// (pc, alpha) - mixed term
	// here we are getting that directions for derivative
	GetDerivativeVector_2D(FirstDerivative, dx1, dy1);
	GetDerivativeVector_2D(SecondDerivative, dx2, dy2);

	// matr_A line number
	int in = matr_A.index1d(iy, ix);

	double dh1, dh21, dh22;
	// The following trick work only for orthogonal grid
	// first and second dh in derivative calculation

	// Grid steps.
	dh1  = (x[ix][iy]             + y[ix][iy])             - (x[ix + dx1][iy + dy1]             + y[ix + dx1][iy + dy1]);
	dh21 = (x[ix][iy]             + y[ix][iy])             - (x[ix + dx2][iy + dy2]             + y[ix + dx2][iy + dy2]);
	dh22 = (x[ix + dx1][iy + dy1] + y[ix + dx1][iy + dy1]) - (x[ix + dx1 + dx2][iy + dy1 + dy2] + y[ix + dx1 + dx2][iy + dy1 + dy2]);

	int id;

	// The same for all four coefficients, what's standing before derivatives pretty much
	double common_part = multiplicator / G[ix][iy] / dh1;

	// getting model matrix diagonal number according to derivative
	id = matr_A.index1d(iy, ix) - in;
	// add corresponding coefficient for corresponding matrix cell
	matr_A[id][in] += +common_part / dh21 * D[ix][iy] * G[ix][iy];

	id = matr_A.index1d(iy + dy2, ix + dx2) - in;
	matr_A[id][in] += -common_part / dh21 * D[ix][iy] * G[ix][iy];

	id = matr_A.index1d(iy + dy1, ix + dx1) - in;
	matr_A[id][in] += -common_part / dh22 * D[ix + dx1][iy + dy1] * G[ix + dx1][iy + dy1];

	id = matr_A.index1d(iy + dy1 + dy2, ix + dx1 + dx2) - in;
	matr_A[id][in] += +common_part / dh22 * D[ix + dx1][iy + dy1] * G[ix + dx1][iy + dy1];

}


/**
 * Second derivative approximation, returns coefficients to be put into the model matrix.
 *  \f$ \frac {m Coef1 Coef2}{\frac{d}{dx} \frac{d}{dy}} \f$
 */
void AnySecondDerivativeApproximation_2D(CalculationMatrix &matr_A,
		int ix, int iy,
		DerivativeDirection FirstDerivative, DerivativeDirection SecondDerivative,
		Matrix2D<double> &x, ///< Coordinate x
		Matrix2D<double> &y, ///< Coordinate y
		Matrix2D<double> &Coef1, ///< Coefficient outside of the term
		Matrix2D<double> &Coef2, ///< Coefficient inside the first derivative
		double multiplicator) {

	int dx1 = 0, dy1 = 0;
	int dx2 = 0, dy2 = 0;
	// calculating derivative directions according derivative types
	// each second derivative has two directions, like
	// (alpha, alpha) - is a second derivative in alpha direction
	// (pc, pc) - second in pc direction
	// (pc, alpha) - mixed term
	// here we are getting that directions for derivative
	GetDerivativeVector_2D(FirstDerivative, dx1, dy1);
	GetDerivativeVector_2D(SecondDerivative, dx2, dy2);

	// matr_A line number
	int in = matr_A.index1d(ix, iy);

	double dh1, dh21, dh22;
	// The following trick work only for orthogonal grid
	// first and second dh in derivatove calculation

	// Grid steps.
	dh1  = (x[ix][iy]             + y[ix][iy])             - (x[ix + dx1][iy + dy1]             + y[ix + dx1][iy + dy1]);
	dh21 = (x[ix][iy]             + y[ix][iy])             - (x[ix + dx2][iy + dy2]             + y[ix + dx2][iy + dy2]);
	dh22 = (x[ix + dx1][iy + dy1] + y[ix + dx1][iy + dy1]) - (x[ix + dx1 + dx2][iy + dy1 + dy2] + y[ix + dx1 + dx2][iy + dy1 + dy2]);

	int id;

	// The same for all four coefficients, what's standing before derivatives pretty much
	double common_part = multiplicator * Coef1[ix][iy] / dh1;

	// getting model matrix diagonal number according to derivative
	id = matr_A.index1d(ix, iy) - in;
	// add corresponding coefficient for corresponding matrix cell
	matr_A[id][in] += +common_part / dh21 * Coef2[ix][iy];

	id = matr_A.index1d(ix + dx2, iy + dy2) - in;
	matr_A[id][in] += -common_part / dh21 * Coef2[ix][iy];

	id = matr_A.index1d(ix + dx1, iy + dy1) - in;
	matr_A[id][in] += -common_part / dh22 * Coef2[ix + dx1][iy + dy1];

	id = matr_A.index1d(ix + dx1 + dx2, iy + dy1 + dy2) - in;
	matr_A[id][in] += +common_part / dh22 * Coef2[ix + dx1][iy + dy1];

}

/**
 * Second derivative approximation in the y direction first, returns coefficients to be put into the model matrix.
 *  \f$ \frac {m Coef1 Coef2}{\frac{d}{dx} \frac{d}{dy}} \f$
 */
void AnySecondDerivativeApproximation_2D_y(CalculationMatrix &matr_A,
		int ix, int iy,
		DerivativeDirection FirstDerivative, DerivativeDirection SecondDerivative,
		Matrix2D<double> &x, ///< Coordinate x
		Matrix2D<double> &y, ///< Coordinate y
		Matrix2D<double> &Coef1, ///< Coefficient outside of the term
		Matrix2D<double> &Coef2, ///< Coefficient inside the first derivative
		double multiplicator
		) {

	int dx1 = 0, dy1 = 0;
	int dx2 = 0, dy2 = 0;
	// calculating derivative directions according derivative types
	// each second derivative has two directions, like
	// (alpha, alpha) - is a second derivative in alpha direction
	// (pc, pc) - second in pc direction
	// (pc, alpha) - mixed term
	// here we are getting that directions for derivative
	GetDerivativeVector_2D(FirstDerivative, dx1, dy1);
	GetDerivativeVector_2D(SecondDerivative, dx2, dy2);

	// matr_A line number
	int in = matr_A.index1d(iy, ix);

	double dh1, dh21, dh22;
	// The following trick work only for orthogonal grid
	// first and second dh in derivatove calculation

	// Grid steps.
	dh1  = (x[ix][iy]             + y[ix][iy])             - (x[ix + dx1][iy + dy1]             + y[ix + dx1][iy + dy1]);
	dh21 = (x[ix][iy]             + y[ix][iy])             - (x[ix + dx2][iy + dy2]             + y[ix + dx2][iy + dy2]);
	dh22 = (x[ix + dx1][iy + dy1] + y[ix + dx1][iy + dy1]) - (x[ix + dx1 + dx2][iy + dy1 + dy2] + y[ix + dx1 + dx2][iy + dy1 + dy2]);

	int id;

	// The same for all four coefficients, what's standing before derivatives pretty much
	double common_part = multiplicator * Coef1[ix][iy] / dh1;

	// getting model matrix diagonal number according to derivative
	id = matr_A.index1d(iy, ix) - in;
	// add corresponding coefficient for corresponding matrix cell
	matr_A[id][in] += +common_part / dh21 * Coef2[ix][iy];

	id = matr_A.index1d(iy + dy2, ix + dx2) - in;
	matr_A[id][in] += -common_part / dh21 * Coef2[ix][iy];

	id = matr_A.index1d(iy + dy1, ix + dx1) - in;
	matr_A[id][in] += -common_part / dh22 * Coef2[ix + dx1][iy + dy1];

	id = matr_A.index1d(iy + dy1 + dy2, ix + dx1 + dx2) - in;
	matr_A[id][in] += +common_part / dh22 * Coef2[ix + dx1][iy + dy1];
}


/**
* Solver for a system of equations with 3-diagonal matrix.
*
* Au = r Where A = diag(a, b, c),
*
* \param a[]	- array, diagonal '-1' of the matrix
* \param b[]	- array, diagonal '0' of the matrix
* \param c[]	- array, diagonal '+1' of the matrix
* \param r[]	- array, r-vector - the Right Hand Side (RHS)
* \param u[]	- array, result
* \param n	- size of the matrix
*/
bool tridag(double a[], double b[], double c[], double r[], double u[], size_t n) {
	double bet, *gam;
	gam = new double[n];

	if (b[0] == 0.0) {
		printf("TRIDAG_MATRIX_ERROR: tridag: error, b[0] = 0");
		//log1::fcout << "error 1 in tridag\n";
		//return -1;
	}

	u[0]=r[0]/(bet=b[0]);

	for (size_t j = 1; j <= n - 1; j++) {
		gam[j] = c[j - 1] / bet;
		bet = b[j] - a[j] * gam[j];

		if (bet == 0.0) {
			printf("TRIDAG_MATRIX_ERROR: tridag: error, bet = 0");
			//log1::fcout << "tridag(: Error 2 in tridag\n";
			//return -1;
		}

		u[j] = (r[j] - a[j] * u[j - 1]) / bet;
	}

	for (size_t j = (n - 1); j >= 1; j--) {
		u[j - 1] -= gam[j] * u[j];
	}
	delete[] gam;

	return true;
}
