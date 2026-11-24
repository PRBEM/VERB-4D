// SPDX-FileCopyrightText: 2025 GFZ Helmholtz Centre for Geosciences
//
// SPDX-License-Identifier: BSD-3-Clause

#include "BoundaryConditionType.hpp"
#include "Convection_2D.h"
#include "Diffusion_1D.h"
#include "Diffusion_2D.h"
#include "Matrix_conversion.h"
#include "const_reference_wrapper.h"

#ifdef USE_PPFV
    #include "Diffusion_2D_PPFV.h"
#endif

namespace py = pybind11;

#ifndef VERB4D_PYTHON_MODULE_NAME
    #define VERB4D_PYTHON_MODULE_NAME verb4d_solver
#endif

// verb4d_solver._core in the pip package, the top-level module verb4d_solver in a plain CMake build
PYBIND11_MODULE(VERB4D_PYTHON_MODULE_NAME, m) {
    py::enum_<BoundaryConditionType>(m, "BoundaryConditionType", py::arithmetic(), "Boundary condition type for diffusion and convection.")
        .value("Periodic", BoundaryConditionType::Periodic, "Periodic boundary condition")
        .value("ConstantValue", BoundaryConditionType::ConstantValue, "Constant value boundary condition")
        .value("ConstantDerivative", BoundaryConditionType::ConstantDerivative, "Constant derivative boundary condition")
        .export_values();

    m.doc() = "VERB4D Solver python bindings";

    m.def("Convection_1D", const_reference_wrapper(&Convection_1D_ULTIMATE_QUICKEST6));
    m.def("Convection_2D", const_reference_wrapper(&Convection_2D));
    m.def("Diffusion_1D", const_reference_wrapper(&Diffusion_1D));
    m.def("Diffusion_2D", const_reference_wrapper(&Diffusion_2D));

#ifdef USE_PPFV
    m.def("Diffusion_2D_PPFV", const_reference_wrapper(&Diffusion_2D_PPFV));
#endif
}