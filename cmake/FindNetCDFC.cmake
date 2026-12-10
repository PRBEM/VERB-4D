# SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
#
# SPDX-License-Identifier: BSD-3-Clause

# Finds the netCDF C library (netcdf-c) and defines the target VERB4D::netcdf.
#
# Search order:
#   1. the CMake package config that netcdf-c installs (netCDFConfig.cmake,
#      target netCDF::netcdf): conda-forge, vcpkg, Homebrew, most distributions
#   2. pkg-config (netcdf.pc): cluster modules and distributions without the config
#
# A non-standard install location can be given with -DnetCDF_DIR=<dir containing
# netCDFConfig.cmake>, -DCMAKE_PREFIX_PATH=<prefix> or PKG_CONFIG_PATH.

if(TARGET VERB4D::netcdf)
    return()
endif()

find_package(netCDF CONFIG QUIET)

if(TARGET netCDF::netcdf)
    add_library(VERB4D::netcdf INTERFACE IMPORTED)
    target_link_libraries(VERB4D::netcdf INTERFACE netCDF::netcdf)
    set(NETCDFC_VERSION "${netCDF_VERSION}")
    set(NETCDFC_FOUND_BY "CMake config (${netCDF_DIR})")
else()
    find_package(PkgConfig QUIET)
    if(PKG_CONFIG_FOUND)
        pkg_check_modules(NETCDFC QUIET IMPORTED_TARGET netcdf)
    endif()
    if(NETCDFC_FOUND)
        add_library(VERB4D::netcdf INTERFACE IMPORTED)
        target_link_libraries(VERB4D::netcdf INTERFACE PkgConfig::NETCDFC)
        set(NETCDFC_FOUND_BY "pkg-config")
    endif()
endif()

if(NOT TARGET VERB4D::netcdf)
    message(FATAL_ERROR
        "NETCDF_IO is ON, but the netCDF C library (netcdf-c) was not found.\n"
        "Install it, e.g.\n"
        "  Debian/Ubuntu:  sudo apt install libnetcdf-dev\n"
        "  Fedora:         sudo dnf install netcdf-devel\n"
        "  macOS:          brew install netcdf\n"
        "  conda:          conda install -c conda-forge libnetcdf\n"
        "  Windows:        vcpkg install netcdf-c\n"
        "  clusters:       module load netcdf-c (or similar)\n"
        "If it is installed in a non-standard location, pass -DnetCDF_DIR=<dir with "
        "netCDFConfig.cmake> or -DCMAKE_PREFIX_PATH=<prefix>, or add its netcdf.pc to "
        "PKG_CONFIG_PATH.\n"
        "Or build without NetCDF IO: -DNETCDF_IO=OFF.")
endif()

# The data variables are rounded with nc_def_var_quantize (BitRound), which netcdf-c has since 4.9.0
if(NETCDFC_VERSION AND NETCDFC_VERSION VERSION_LESS 4.9.0)
    message(FATAL_ERROR
        "NETCDF_IO needs netcdf-c 4.9.0 or newer (for nc_def_var_quantize), found ${NETCDFC_VERSION} via "
        "${NETCDFC_FOUND_BY}. Install a newer netcdf-c (e.g. conda install -c conda-forge libnetcdf) or build "
        "without NetCDF IO: -DNETCDF_IO=OFF.")
endif()

message(STATUS "netCDF C library ${NETCDFC_VERSION} found via ${NETCDFC_FOUND_BY}")
