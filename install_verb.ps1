# SPDX-FileCopyrightText: 2025 GFZ Helmholtz Centre for Geosciences
#
# SPDX-License-Identifier: BSD-3-Clause

# create a build folder and compile the VERB-4D solver
# Extra arguments are passed on to cmake, e.g. .\install_verb.ps1 -DNETCDF_IO=ON
if (!(Test-Path build)) {
    New-Item build -ItemType Directory
}
Set-Location build
cmake .. -DBLAS_TYPE=OpenBLAS @args
cmake --build . --target VERB4D_Solver -j --config Release
Set-Location ..