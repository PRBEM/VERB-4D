/*
 * SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
 *
 * SPDX-License-Identifier: BSD-3-Clause
 */

/**
 * \file NetCDFFile.h
 * \brief Thin RAII wrapper around the netCDF C library, and the readers and writers of docs/netcdf_format.md
 *
 * Compiled only with the CMake option NETCDF_IO. Every netcdf-c call is checked; a failing call
 * throws netcdf::Error with the file name, the variable or attribute name and the netcdf-c message.
 *
 * netcdf-c and HDF5 are usually built without thread safety. The readers, writeInput and PSDOutput below hold one
 * lock while they call netcdf-c, so they can be used from several threads (e.g. the output writer of
 * VERB4D_Solver.cpp while the main thread reads inputs). File itself takes no lock: use it inside them.
 */

#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace netcdf {

/// The format_version of docs/netcdf_format.md that this solver reads and writes.
constexpr int FORMAT_VERSION = 1;
/// Mantissa bits every data variable keeps (BitRound quantization, docs/netcdf_format.md): the precision of a
/// float32 in a double variable. verb4dpy keeps the same number (SIGNIFICANT_BITS in verb4dpy/io/netcdf.py).
constexpr int SIGNIFICANT_BITS = 23;

/// Relative tolerance for the coordinates of an input file compared with the grid.
constexpr double COORDINATE_RTOL = 1e-12;

/// A failed netcdf-c call, or a file that does not follow docs/netcdf_format.md.
class Error : public std::runtime_error {
public:
	using std::runtime_error::runtime_error;
};

/**
 * @brief An open netCDF file; closed when the object is destroyed.
 *
 * Move-only. Variables and attributes are addressed by name; the global attributes by
 * the functions without a variable name.
 */
class File {
public:
	/// Opens an existing file for reading.
	static File open(const std::string& path);
	/// Opens an existing file for reading and writing.
	static File openForWriting(const std::string& path);
	/// Creates a netCDF-4 file (NC_NETCDF4), overwriting an existing one. The file starts in define mode.
	static File create(const std::string& path);

	File(File&& other) noexcept;
	File& operator=(File&& other) noexcept;
	File(const File&) = delete;
	File& operator=(const File&) = delete;
	~File();

	/// Closes the file; further calls throw. Called by the destructor, which ignores errors.
	void close();

	const std::string& path() const { return path_; }

	// --- Reading ---

	bool hasGlobalAttribute(const std::string& name) const;
	/// A numeric global attribute with one value, converted to int.
	int globalIntAttribute(const std::string& name) const;
	/// A text global attribute (NC_CHAR or a single NC_STRING).
	std::string globalTextAttribute(const std::string& name) const;

	std::vector<std::string> variableNames() const;
	bool hasVariable(const std::string& name) const;
	bool hasDimension(const std::string& name) const;
	/// The length of a dimension; for the unlimited dimension, the number of records written.
	size_t dimensionLength(const std::string& name) const;
	std::vector<std::string> dimensionNames(const std::string& variable) const;
	std::vector<size_t> shape(const std::string& variable) const;
	/// Reads a whole variable, converted to double, into `data` (with room for all its values).
	void readDouble(const std::string& variable, double* data) const;
	std::vector<double> readDouble(const std::string& variable) const;
	/// Sets the HDF5 chunk cache of a variable (nc_set_var_chunk_cache); size 0 turns it off.
	void setChunkCache(const std::string& variable, size_t size, size_t elements, float preemption);
	/// Reads the hyperslab `start`/`count` of a variable (e.g. one record), converted to double, into `data`.
	void readDouble(const std::string& variable, const std::vector<size_t>& start,
		const std::vector<size_t>& count, double* data) const;

	// --- Writing (define mode, then data mode) ---

	/// Defines a dimension; `length` 0 makes it unlimited.
	void defineDimension(const std::string& name, size_t length);
	/// Defines a double variable without fill value. `chunks` empty: contiguous/default chunking.
	/// `deflate_level` 0: no compression; otherwise zlib at that level with the shuffle filter.
	/// `significant_bits` 0: values are stored exactly; otherwise BitRound keeps that many mantissa bits
	/// (for data variables, never for coordinates).
	void defineDouble(const std::string& name, const std::vector<std::string>& dimensions,
		const std::vector<size_t>& chunks = {}, int deflate_level = 0, int significant_bits = 0);
	void putGlobalAttribute(const std::string& name, int value);
	void putGlobalAttribute(const std::string& name, const std::string& value);
	void putAttribute(const std::string& variable, const std::string& name, const std::string& value);
	/// Leaves define mode.
	void endDefine();
	/// Writes a whole variable.
	void writeDouble(const std::string& variable, const double* data);
	/// Writes the hyperslab `start`/`count` of a variable (e.g. one record of an unlimited dimension).
	void writeDouble(const std::string& variable, const std::vector<size_t>& start,
		const std::vector<size_t>& count, const double* data);
	/// Flushes the file to disk (nc_sync).
	void sync();

private:
	File(int ncid, std::string path) : ncid_(ncid), path_(std::move(path)) {}
	int varid(const std::string& variable) const;
	int dimid(const std::string& dimension) const;
	void check(int status, const std::string& what) const;

	int ncid_ = -1;
	std::string path_;
};

/**
 * @brief Checks the global attributes format_version and layout (spec, "Reading", steps 1 to 3).
 *
 * @throws Error if format_version is missing or not FORMAT_VERSION, or the layout is not `layout`.
 */
void checkFormat(const File& file, const std::string& layout);

/// The 1D axes of the grid, in the order P, R, V, K.
struct GridAxes {
	std::vector<double> P, R, V, K;
	const std::vector<double>& axis(const std::string& name) const;
};

/// Reads grid.nc: the coordinate variables P, R, V and K.
GridAxes readGrid(const std::string& path);

/**
 * @brief Sets the grid that the coordinates of input files are checked against.
 *
 * Set by ReadInitialData once the grid is read, whatever its file format. Before it is set,
 * readInput checks only the dimension names and sizes.
 */
void setReferenceGrid(const GridAxes& grid);

/// The grid set by setReferenceGrid. @throws Error if it was not set yet.
const GridAxes& referenceGrid();

/**
 * @brief Reads the data variable of an input file in the layout `single`, or one record of a `series` file.
 *
 * Checks the format and layout (`single` without a record, `series` with one), that the file holds
 * exactly one data variable (`single`: the one variable that is not a coordinate variable; `series`:
 * the one with more than one dimension whose first dimension is `record`), that its dimensions (after
 * `record`) are an ordered subset of P, R, V, K with the sizes `shape`, and that their coordinates
 * equal the reference grid (COORDINATE_RTOL).
 *
 * A `series` file is checked and opened once and stays open until the program ends; every call
 * reads one record, so the memory use doesn't depend on the number of records.
 *
 * @param data room for the product of `shape` doubles, filled in (P, R, V, K) order, last index fastest
 * @param record the record of a `series` file (0-based, the third column of a .lst line); -1 for `single`
 * @throws Error naming the file if any check or netcdf-c call fails, or the record does not exist
 */
void readInput(const std::string& path, double* data, const std::vector<size_t>& shape, long record = -1);

/**
 * @brief Writes a file of the layout `single` with one data variable `variable(P, R, V, K)` on `grid`.
 *
 * It is a file readInput reads, e.g. the initial PSD the solver writes to its output folder (PSD0.nc):
 * the global attributes, the grid coordinates and the data variable (one chunk, zlib 1, shuffle).
 * An existing file is overwritten.
 *
 * @param data the product of the grid sizes doubles, in (P, R, V, K) order, last index fastest
 * @throws Error naming the file if a netcdf-c call fails
 */
void writeInput(const std::string& path, const std::string& variable, const double* data, const GridAxes& grid);

/**
 * @brief The output file PSD.nc (layout `output`): a record of time and PSD at every output step.
 *
 * verb4dpy creates the file without records before it starts the solver (open); it also holds what only
 * verb4dpy knows (energy, pitch angle, particle species, satellite data). Without it the solver creates a
 * file with the grid, time and PSD only (create). Every record is synced to disk once it is written.
 */
class PSDOutput {
public:
	/**
	 * @brief Opens an existing PSD.nc for appending records.
	 *
	 * @throws Error if it is not a file of the layout `output` with the variables time(time) and
	 *         PSD(time, P, R, V, K), or its coordinates differ from `grid`
	 */
	static PSDOutput open(const std::string& path, const GridAxes& grid);
	/// Creates a PSD.nc with the grid coordinates, time and PSD and no record, overwriting an existing file.
	static PSDOutput create(const std::string& path, const GridAxes& grid);

	PSDOutput(PSDOutput&&) = default;
	PSDOutput& operator=(PSDOutput&&) = delete;
	~PSDOutput();

	/// The number of records in the file.
	size_t records() const { return records_; }
	/// Appends a record: the time (seconds since 1970-01-01T00:00:00Z, written exactly) and the PSD, (P, R, V, K) order.
	void append(int64_t unix_seconds, const double* psd);

private:
	PSDOutput(File file, const GridAxes& grid, size_t records);

	File file_;
	std::vector<size_t> grid_shape_;
	size_t records_ = 0;
};

} // namespace netcdf
