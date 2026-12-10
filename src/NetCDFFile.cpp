/*
 * SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
 *
 * SPDX-License-Identifier: BSD-3-Clause
 */

/**
 * \file NetCDFFile.cpp
 * \brief Thin RAII wrapper around the netCDF C library, and the readers and writers of docs/netcdf_format.md
 */

#include "NetCDFFile.h"

#include <netcdf.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <map>
#include <mutex>
#include <sstream>

namespace netcdf {

namespace {

/// The grid dimensions in the order of the data (docs/netcdf_format.md, "Array order").
const std::array<std::string, 4> GRID_DIMS{"P", "R", "V", "K"};

/// The grid that ReadInitialData sets; input coordinates are checked against it.
std::optional<GridAxes> reference_grid;

/// Held while netcdf-c is called (readGrid, readInput, writeInput, PSDOutput): netcdf-c is not thread safe.
std::mutex io_mutex;

/// The attributes of the coordinate variables, as verb4dpy writes them (verb4dpy/io/netcdf.py).
const std::array<std::array<const char*, 2>, 4> GRID_LONG_NAMES_AND_UNITS{{
	{"magnetic local time angle", "rad"},
	{"radial distance", "R_E"},
	{"modified first adiabatic invariant, V = mu (K + K_shift)^2", ""},
	{"second adiabatic invariant", "G^0.5 R_E"},
}};

template <typename Container>
std::string join(const Container& values) {
	std::ostringstream out;
	out << "(";
	bool first = true;
	for (const auto& value : values) {
		if (!first) out << ", ";
		out << value;
		first = false;
	}
	out << ")";
	return out.str();
}

size_t product(const std::vector<size_t>& sizes) {
	size_t n = 1;
	for (size_t size : sizes) n *= size;
	return n;
}

bool isClose(double a, double b) {
	return std::fabs(a - b) <= COORDINATE_RTOL * std::max(std::fabs(a), std::fabs(b));
}

/// Raises unless `dimensions` is an ordered subset of P, R, V, K.
void checkGridDimensions(const File& file, const std::string& variable, const std::vector<std::string>& dimensions) {
	size_t next = 0;
	for (const std::string& dimension : dimensions) {
		auto it = std::find(GRID_DIMS.begin() + next, GRID_DIMS.end(), dimension);
		if (it == GRID_DIMS.end()) {
			throw Error(file.path() + ": the dimensions " + join(dimensions) + " of " + variable
				+ " are not an ordered subset of " + join(GRID_DIMS));
		}
		next = static_cast<size_t>(it - GRID_DIMS.begin()) + 1;
	}
}

/// Raises unless `dimension` has a coordinate variable dimension(dimension).
void checkCoordinateVariable(const File& file, const std::string& dimension) {
	if (!file.hasVariable(dimension) || file.dimensionNames(dimension) != std::vector<std::string>{dimension}) {
		throw Error(file.path() + " has no coordinate variable " + dimension + "(" + dimension + ")");
	}
}

/// Raises unless the coordinate variable `dimension` of the file equals `expected` (COORDINATE_RTOL).
void checkCoordinateValues(const File& file, const std::string& dimension, const std::vector<double>& expected) {
	std::vector<double> coordinate = file.readDouble(dimension);
	if (coordinate.size() != expected.size()) {
		throw Error(file.path() + ": the coordinate " + dimension + " has " + std::to_string(coordinate.size())
			+ " values, the grid has " + std::to_string(expected.size()));
	}
	for (size_t i = 0; i < coordinate.size(); i++) {
		if (!isClose(coordinate[i], expected[i])) {
			std::ostringstream message;
			message.precision(17);
			message << file.path() << ": the coordinate " << dimension << "[" << i << "] = " << coordinate[i]
				<< " differs from the grid (" << expected[i] << ")";
			throw Error(message.str());
		}
	}
}

std::string utcNow() {
	std::time_t now = std::time(nullptr);
	char text[32];
	std::strftime(text, sizeof(text), "%Y-%m-%dT%H:%M:%SZ", std::gmtime(&now));
	return text;
}

/// Creates a file of `layout` with the global attributes and the coordinate variables of `grid`, in define mode.
File createWithGrid(const std::string& path, const std::string& layout, const GridAxes& grid) {
	File file = File::create(path);
	file.putGlobalAttribute("format_version", FORMAT_VERSION);
	file.putGlobalAttribute("Conventions", std::string("CF-1.10"));
	file.putGlobalAttribute("producer", std::string("VERB-4D (compiled " __DATE__ ")"));
	file.putGlobalAttribute("creation_time", utcNow());
	file.putGlobalAttribute("layout", layout);
	for (size_t i = 0; i < GRID_DIMS.size(); i++) {
		const std::string& dimension = GRID_DIMS[i];
		file.defineDimension(dimension, grid.axis(dimension).size());
		file.defineDouble(dimension, {dimension});
		file.putAttribute(dimension, "long_name", GRID_LONG_NAMES_AND_UNITS[i][0]);
		if (*GRID_LONG_NAMES_AND_UNITS[i][1]) file.putAttribute(dimension, "units", GRID_LONG_NAMES_AND_UNITS[i][1]);
	}
	return file;
}

/// Writes the coordinate variables that createWithGrid defined (data mode).
void writeGridCoordinates(File& file, const GridAxes& grid) {
	for (const std::string& dimension : GRID_DIMS) {
		file.writeDouble(dimension, grid.axis(dimension).data());
	}
}

} // namespace

// ---------------------------------------------------------------------------------------------
// File
// ---------------------------------------------------------------------------------------------

File File::open(const std::string& path) {
	int ncid = -1;
	int status = nc_open(path.c_str(), NC_NOWRITE, &ncid);
	if (status != NC_NOERR) {
		throw Error(path + ": cannot open: " + nc_strerror(status));
	}
	return File(ncid, path);
}

File File::openForWriting(const std::string& path) {
	int ncid = -1;
	int status = nc_open(path.c_str(), NC_WRITE, &ncid);
	if (status != NC_NOERR) {
		throw Error(path + ": cannot open for writing: " + nc_strerror(status));
	}
	return File(ncid, path);
}

File File::create(const std::string& path) {
	int ncid = -1;
	int status = nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &ncid);
	if (status != NC_NOERR) {
		throw Error(path + ": cannot create: " + nc_strerror(status));
	}
	return File(ncid, path);
}

File::File(File&& other) noexcept : ncid_(other.ncid_), path_(std::move(other.path_)) {
	other.ncid_ = -1;
}

File& File::operator=(File&& other) noexcept {
	if (this != &other) {
		if (ncid_ >= 0) nc_close(ncid_);
		ncid_ = other.ncid_;
		path_ = std::move(other.path_);
		other.ncid_ = -1;
	}
	return *this;
}

File::~File() {
	if (ncid_ >= 0) nc_close(ncid_); // errors cannot be thrown from a destructor
}

void File::close() {
	if (ncid_ < 0) return;
	int status = nc_close(ncid_);
	ncid_ = -1;
	check(status, "cannot close");
}

void File::check(int status, const std::string& what) const {
	if (status != NC_NOERR) {
		throw Error(path_ + ": " + what + ": " + nc_strerror(status));
	}
}

int File::varid(const std::string& variable) const {
	int id = -1;
	check(nc_inq_varid(ncid_, variable.c_str(), &id), "no variable " + variable);
	return id;
}

int File::dimid(const std::string& dimension) const {
	int id = -1;
	check(nc_inq_dimid(ncid_, dimension.c_str(), &id), "no dimension " + dimension);
	return id;
}

// --- Reading ---

bool File::hasGlobalAttribute(const std::string& name) const {
	int id = -1;
	return nc_inq_attid(ncid_, NC_GLOBAL, name.c_str(), &id) == NC_NOERR;
}

int File::globalIntAttribute(const std::string& name) const {
	nc_type type = NC_NAT;
	size_t length = 0;
	check(nc_inq_att(ncid_, NC_GLOBAL, name.c_str(), &type, &length), "cannot read the global attribute " + name);
	if (type == NC_CHAR || type == NC_STRING || length != 1) {
		throw Error(path_ + ": the global attribute " + name + " is not a single number");
	}
	int value = 0;
	check(nc_get_att_int(ncid_, NC_GLOBAL, name.c_str(), &value), "cannot read the global attribute " + name);
	return value;
}

std::string File::globalTextAttribute(const std::string& name) const {
	nc_type type = NC_NAT;
	size_t length = 0;
	check(nc_inq_att(ncid_, NC_GLOBAL, name.c_str(), &type, &length), "cannot read the global attribute " + name);
	if (type == NC_CHAR) {
		std::string value(length, '\0');
		if (length > 0) {
			check(nc_get_att_text(ncid_, NC_GLOBAL, name.c_str(), &value[0]), "cannot read the global attribute " + name);
		}
		value.erase(std::find(value.begin(), value.end(), '\0'), value.end());
		return value;
	}
	if (type == NC_STRING && length == 1) {
		char* text = nullptr;
		check(nc_get_att_string(ncid_, NC_GLOBAL, name.c_str(), &text), "cannot read the global attribute " + name);
		std::string value = text ? text : "";
		nc_free_string(1, &text);
		return value;
	}
	throw Error(path_ + ": the global attribute " + name + " is not a text");
}

std::vector<std::string> File::variableNames() const {
	int count = 0;
	check(nc_inq_nvars(ncid_, &count), "cannot list the variables");
	std::vector<std::string> names;
	char name[NC_MAX_NAME + 1];
	for (int id = 0; id < count; id++) {
		check(nc_inq_varname(ncid_, id, name), "cannot read the name of variable " + std::to_string(id));
		names.emplace_back(name);
	}
	return names;
}

bool File::hasVariable(const std::string& name) const {
	int id = -1;
	return nc_inq_varid(ncid_, name.c_str(), &id) == NC_NOERR;
}

bool File::hasDimension(const std::string& name) const {
	int id = -1;
	return nc_inq_dimid(ncid_, name.c_str(), &id) == NC_NOERR;
}

size_t File::dimensionLength(const std::string& name) const {
	size_t length = 0;
	check(nc_inq_dimlen(ncid_, dimid(name), &length), "cannot read the length of dimension " + name);
	return length;
}

std::vector<std::string> File::dimensionNames(const std::string& variable) const {
	int id = varid(variable);
	int ndims = 0;
	check(nc_inq_varndims(ncid_, id, &ndims), "cannot read the dimensions of " + variable);
	std::vector<int> dimids(static_cast<size_t>(ndims));
	if (ndims > 0) {
		check(nc_inq_vardimid(ncid_, id, dimids.data()), "cannot read the dimensions of " + variable);
	}
	std::vector<std::string> names;
	char name[NC_MAX_NAME + 1];
	for (int dim : dimids) {
		check(nc_inq_dimname(ncid_, dim, name), "cannot read a dimension name of " + variable);
		names.emplace_back(name);
	}
	return names;
}

std::vector<size_t> File::shape(const std::string& variable) const {
	std::vector<size_t> sizes;
	for (const std::string& dimension : dimensionNames(variable)) {
		sizes.push_back(dimensionLength(dimension));
	}
	return sizes;
}

void File::readDouble(const std::string& variable, double* data) const {
	check(nc_get_var_double(ncid_, varid(variable), data), "cannot read " + variable);
}

std::vector<double> File::readDouble(const std::string& variable) const {
	std::vector<double> data(product(shape(variable)));
	readDouble(variable, data.data());
	return data;
}

void File::setChunkCache(const std::string& variable, size_t size, size_t elements, float preemption) {
	check(nc_set_var_chunk_cache(ncid_, varid(variable), size, elements, preemption),
		"cannot set the chunk cache of " + variable);
}

void File::readDouble(const std::string& variable, const std::vector<size_t>& start,
		const std::vector<size_t>& count, double* data) const {
	check(nc_get_vara_double(ncid_, varid(variable), start.data(), count.data(), data),
		"cannot read " + variable + " at " + join(start));
}

// --- Writing ---

void File::defineDimension(const std::string& name, size_t length) {
	int id = -1;
	check(nc_def_dim(ncid_, name.c_str(), length == 0 ? NC_UNLIMITED : length, &id), "cannot define dimension " + name);
}

void File::defineDouble(const std::string& name, const std::vector<std::string>& dimensions,
		const std::vector<size_t>& chunks, int deflate_level, int significant_bits) {
	std::vector<int> dimids;
	for (const std::string& dimension : dimensions) dimids.push_back(dimid(dimension));
	int id = -1;
	check(nc_def_var(ncid_, name.c_str(), NC_DOUBLE, static_cast<int>(dimids.size()), dimids.data(), &id),
		"cannot define variable " + name);
	check(nc_def_var_fill(ncid_, id, NC_NOFILL, nullptr), "cannot switch off the fill value of " + name);
	if (!chunks.empty()) {
		if (chunks.size() != dimensions.size()) {
			throw Error(path_ + ": " + name + " has " + std::to_string(dimensions.size()) + " dimensions but "
				+ std::to_string(chunks.size()) + " chunk sizes");
		}
		check(nc_def_var_chunking(ncid_, id, NC_CHUNKED, chunks.data()), "cannot set the chunks of " + name);
	}
	if (deflate_level > 0) {
		check(nc_def_var_deflate(ncid_, id, 1, 1, deflate_level), "cannot set the compression of " + name);
	}
	if (significant_bits > 0) {
		// the rounding is stored with the variable: netcdf-c also applies it to records written after a reopen
		check(nc_def_var_quantize(ncid_, id, NC_QUANTIZE_BITROUND, significant_bits),
			"cannot set the quantization of " + name);
	}
}

void File::putGlobalAttribute(const std::string& name, int value) {
	check(nc_put_att_int(ncid_, NC_GLOBAL, name.c_str(), NC_INT, 1, &value), "cannot write the global attribute " + name);
}

void File::putGlobalAttribute(const std::string& name, const std::string& value) {
	check(nc_put_att_text(ncid_, NC_GLOBAL, name.c_str(), value.size(), value.c_str()),
		"cannot write the global attribute " + name);
}

void File::putAttribute(const std::string& variable, const std::string& name, const std::string& value) {
	check(nc_put_att_text(ncid_, varid(variable), name.c_str(), value.size(), value.c_str()),
		"cannot write the attribute " + name + " of " + variable);
}

void File::endDefine() {
	check(nc_enddef(ncid_), "cannot leave define mode");
}

void File::writeDouble(const std::string& variable, const double* data) {
	check(nc_put_var_double(ncid_, varid(variable), data), "cannot write " + variable);
}

void File::writeDouble(const std::string& variable, const std::vector<size_t>& start,
		const std::vector<size_t>& count, const double* data) {
	check(nc_put_vara_double(ncid_, varid(variable), start.data(), count.data(), data),
		"cannot write " + variable + " at " + join(start));
}

void File::sync() {
	check(nc_sync(ncid_), "cannot sync");
}

// ---------------------------------------------------------------------------------------------
// The readers of docs/netcdf_format.md
// ---------------------------------------------------------------------------------------------

void checkFormat(const File& file, const std::string& layout) {
	if (!file.hasGlobalAttribute("format_version")) {
		throw Error(file.path() + " is not a VERB-4D NetCDF file: it has no format_version attribute");
	}
	int version = file.globalIntAttribute("format_version");
	if (version != FORMAT_VERSION) {
		throw Error(file.path() + " has format_version " + std::to_string(version) + ", this program supports "
			+ std::to_string(FORMAT_VERSION));
	}
	std::string file_layout = file.hasGlobalAttribute("layout") ? file.globalTextAttribute("layout") : "";
	if (file_layout != layout) {
		std::string message = file.path() + " has the layout '" + file_layout + "'; this solver reads only '" + layout + "' here";
		if (file_layout == "series") message += ": a series file is read one record at a time, list it in a .lst file with the record as third column";
		if (layout == "series" && file_layout == "single") message += ": a .lst line with a record (third column) must name a series file";
		throw Error(message);
	}
}

const std::vector<double>& GridAxes::axis(const std::string& name) const {
	if (name == "P") return P;
	if (name == "R") return R;
	if (name == "V") return V;
	if (name == "K") return K;
	throw Error("no grid axis " + name);
}

GridAxes readGrid(const std::string& path) {
	std::lock_guard<std::mutex> lock(io_mutex);
	File file = File::open(path);
	checkFormat(file, "single");
	GridAxes grid;
	for (const std::string& dimension : GRID_DIMS) {
		checkCoordinateVariable(file, dimension);
	}
	grid.P = file.readDouble("P");
	grid.R = file.readDouble("R");
	grid.V = file.readDouble("V");
	grid.K = file.readDouble("K");
	return grid;
}

void setReferenceGrid(const GridAxes& grid) {
	reference_grid = grid;
}

const GridAxes& referenceGrid() {
	if (!reference_grid) throw Error("the grid has not been read yet");
	return *reference_grid;
}

namespace {

/// A series file that has been checked and stays open (readInput with a record).
struct SeriesInput {
	File file;
	std::string variable;
	std::vector<std::string> dimensions; ///< the dimensions after `record`
	std::vector<size_t> shape;           ///< their sizes
	size_t records;
};

/// The open series files, by path. Never destroyed: the files are only read, and closing them from a
/// static destructor could run after HDF5 has shut down at exit. Used under io_mutex.
std::map<std::string, SeriesInput>& openSeriesInputs() {
	static auto* inputs = new std::map<std::string, SeriesInput>();
	return *inputs;
}

SeriesInput& openSeriesInput(const std::string& path) {
	auto& inputs = openSeriesInputs();
	auto found = inputs.find(path);
	if (found != inputs.end()) return found->second;

	File file = File::open(path);
	checkFormat(file, "series");
	std::vector<std::string> data_variables;
	for (const std::string& name : file.variableNames()) {
		std::vector<std::string> dimensions = file.dimensionNames(name);
		if (dimensions.size() > 1 && dimensions.front() == "record") data_variables.push_back(name);
	}
	if (data_variables.size() != 1) {
		throw Error(path + " must hold one data variable (record, ...), it holds "
			+ (data_variables.empty() ? std::string("none") : join(data_variables)));
	}
	const std::string variable = data_variables.front();
	std::vector<std::string> dimensions = file.dimensionNames(variable);
	dimensions.erase(dimensions.begin());
	checkGridDimensions(file, variable, dimensions);
	std::vector<size_t> sizes;
	for (const std::string& dimension : dimensions) {
		checkCoordinateVariable(file, dimension);
		if (reference_grid) checkCoordinateValues(file, dimension, reference_grid->axis(dimension));
		sizes.push_back(file.dimensionLength(dimension));
	}
	size_t records = file.dimensionLength("record");
	// Each record is one chunk and is read once per update: a chunk cache (netcdf-c keeps up to 16 MiB per
	// open variable by default) would only hold records that are not read again.
	file.setChunkCache(variable, 0, 0, 0.0f);
	auto inserted = inputs.emplace(path, SeriesInput{std::move(file), variable, dimensions, sizes, records});
	return inserted.first->second;
}

void readSeriesRecord(const std::string& path, double* data, const std::vector<size_t>& shape, long record) {
	SeriesInput& input = openSeriesInput(path);
	if (input.shape != shape) {
		throw Error(path + ": " + input.variable + " has the dimensions " + join(input.dimensions) + " with the shape "
			+ join(input.shape) + " (after record), the solver expects the shape " + join(shape));
	}
	if (static_cast<size_t>(record) >= input.records) {
		throw Error(path + " has " + std::to_string(input.records) + " records, record " + std::to_string(record)
			+ " does not exist");
	}
	std::vector<size_t> start(shape.size() + 1, 0);
	start[0] = static_cast<size_t>(record);
	std::vector<size_t> count{1};
	count.insert(count.end(), shape.begin(), shape.end());
	input.file.readDouble(input.variable, start, count, data);
}

} // namespace

void readInput(const std::string& path, double* data, const std::vector<size_t>& shape, long record) {
	std::lock_guard<std::mutex> lock(io_mutex);
	if (record >= 0) {
		readSeriesRecord(path, data, shape, record);
		return;
	}
	File file = File::open(path);
	checkFormat(file, "single");

	std::vector<std::string> data_variables;
	for (const std::string& name : file.variableNames()) {
		if (!file.hasDimension(name)) data_variables.push_back(name);
	}
	if (data_variables.size() != 1) {
		throw Error(path + " must hold one data variable, it holds "
			+ (data_variables.empty() ? std::string("none") : join(data_variables)));
	}
	const std::string& variable = data_variables.front();

	std::vector<std::string> dimensions = file.dimensionNames(variable);
	checkGridDimensions(file, variable, dimensions);
	std::vector<size_t> file_shape = file.shape(variable);
	if (file_shape != shape) {
		throw Error(path + ": " + variable + " has the dimensions " + join(dimensions) + " with the shape "
			+ join(file_shape) + ", the solver expects the shape " + join(shape));
	}

	for (const std::string& dimension : dimensions) {
		checkCoordinateVariable(file, dimension);
		if (reference_grid) checkCoordinateValues(file, dimension, reference_grid->axis(dimension));
	}

	file.readDouble(variable, data);
}

void writeInput(const std::string& path, const std::string& variable, const double* data, const GridAxes& grid) {
	std::lock_guard<std::mutex> lock(io_mutex);
	File file = createWithGrid(path, "single", grid);
	std::vector<size_t> chunks;
	for (const std::string& dimension : GRID_DIMS) {
		chunks.push_back(grid.axis(dimension).size());
	}
	// one chunk for the whole variable, compressed and rounded as verb4dpy writes its inputs (save_netcdf_input)
	file.defineDouble(variable, {"P", "R", "V", "K"}, chunks, 1, SIGNIFICANT_BITS);
	file.endDefine();
	writeGridCoordinates(file, grid);
	file.writeDouble(variable, data);
	file.close();
}

// ---------------------------------------------------------------------------------------------
// PSDOutput
// ---------------------------------------------------------------------------------------------

PSDOutput::PSDOutput(File file, const GridAxes& grid, size_t records)
	: file_(std::move(file)), grid_shape_{grid.P.size(), grid.R.size(), grid.V.size(), grid.K.size()}, records_(records) {}

PSDOutput PSDOutput::open(const std::string& path, const GridAxes& grid) {
	std::lock_guard<std::mutex> lock(io_mutex);
	File file = File::openForWriting(path);
	checkFormat(file, "output");
	for (const std::string& dimension : GRID_DIMS) {
		checkCoordinateVariable(file, dimension);
		checkCoordinateValues(file, dimension, grid.axis(dimension));
	}
	checkCoordinateVariable(file, "time");
	const std::vector<std::string> psd_dimensions{"time", "P", "R", "V", "K"};
	if (!file.hasVariable("PSD") || file.dimensionNames("PSD") != psd_dimensions) {
		throw Error(path + " has no variable PSD" + join(psd_dimensions));
	}
	size_t records = file.dimensionLength("time");
	return PSDOutput(std::move(file), grid, records);
}

PSDOutput PSDOutput::create(const std::string& path, const GridAxes& grid) {
	std::lock_guard<std::mutex> lock(io_mutex);
	File file = createWithGrid(path, "output", grid);
	std::vector<size_t> psd_chunks{1};
	for (const std::string& dimension : GRID_DIMS) {
		psd_chunks.push_back(grid.axis(dimension).size());
	}
	file.defineDimension("time", 0);
	file.defineDouble("time", {"time"});
	file.putAttribute("time", "standard_name", "time");
	file.putAttribute("time", "units", "seconds since 1970-01-01T00:00:00Z");
	file.putAttribute("time", "calendar", "standard");
	file.defineDouble("PSD", {"time", "P", "R", "V", "K"}, psd_chunks, 1, SIGNIFICANT_BITS);
	file.putAttribute("PSD", "long_name", "phase space density");
	file.endDefine();

	writeGridCoordinates(file, grid);
	file.sync();
	return PSDOutput(std::move(file), grid, 0);
}

PSDOutput::~PSDOutput() {
	std::lock_guard<std::mutex> lock(io_mutex);
	try {
		file_.close();
	} catch (const std::exception&) {
		// errors cannot be thrown from a destructor; every record was synced when it was written
	}
}

void PSDOutput::append(int64_t unix_seconds, const double* psd) {
	std::lock_guard<std::mutex> lock(io_mutex);
	const double seconds = static_cast<double>(unix_seconds);  // exact for |seconds| < 2^53
	file_.writeDouble("time", {records_}, {1}, &seconds);
	file_.writeDouble("PSD", {records_, 0, 0, 0, 0}, {1, grid_shape_[0], grid_shape_[1], grid_shape_[2], grid_shape_[3]}, psd);
	file_.sync();
	records_++;
}

} // namespace netcdf
