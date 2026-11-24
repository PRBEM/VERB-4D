// SPDX-FileCopyrightText: 2015 UCLA
// SPDX-FileCopyrightText: 2025 GFZ Helmholtz Centre for Geosciences
//
// SPDX-License-Identifier: BSD-3-Clause

#include "CustomDate.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

constexpr int64_t seconds_per_day = 86400;

// days_from_civil and civil_from_days: Howard Hinnant, "chrono-Compatible Low-Level Date Algorithms"
// (https://howardhinnant.github.io/date_algorithms.html), public domain. Proleptic Gregorian calendar; day 0 is
// 1970-01-01; valid for every int64_t year that doesn't overflow.

/** @brief Days since 1970-01-01 of year y, month m (1..12), day d (1..31) */
int64_t days_from_civil(int64_t y, int m, int d) {
    y -= m <= 2;
    const int64_t era = (y >= 0 ? y : y - 399) / 400;
    const int64_t yoe = y - era * 400;                                  // [0, 399]
    const int64_t doy = (153 * (m > 2 ? m - 3 : m + 9) + 2) / 5 + d - 1;  // [0, 365]
    const int64_t doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;          // [0, 146096]
    return era * 146097 + doe - 719468;
}

struct YearMonthDay {
    int64_t year;
    int month;
    int day;
};

/** @brief Year, month (1..12) and day (1..31) of the day z days after 1970-01-01 */
YearMonthDay civil_from_days(int64_t z) {
    z += 719468;
    const int64_t era = (z >= 0 ? z : z - 146096) / 146097;
    const int64_t doe = z - era * 146097;                                     // [0, 146096]
    const int64_t yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;  // [0, 399]
    const int64_t doy = doe - (365 * yoe + yoe / 4 - yoe / 100);              // [0, 365]
    const int64_t mp = (5 * doy + 2) / 153;                                   // [0, 11]
    const int d = static_cast<int>(doy - (153 * mp + 2) / 5 + 1);             // [1, 31]
    const int m = static_cast<int>(mp < 10 ? mp + 3 : mp - 9);                // [1, 12]
    return {yoe + era * 400 + (m <= 2), m, d};
}

bool is_leap_year(int64_t y) {
    return (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
}

/** @brief Number of days of month m (1..12) of year y */
int days_in_month(int64_t y, int m) {
    static const int days[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    return (m == 2 && is_leap_year(y)) ? 29 : days[m - 1];
}

/** @brief Floor division (rounds towards minus infinity, also for negative a) */
int64_t floor_div(int64_t a, int64_t b) {
    int64_t q = a / b;
    if ((a % b != 0) && ((a < 0) != (b < 0))) {
        --q;
    }
    return q;
}

[[noreturn]] void throw_invalid_iso(const std::string& s, const std::string& reason) {
    throw std::invalid_argument(
        "Invalid time '" + s + "': " + reason + " (expected an ISO 8601 UTC time YYYY-MM-DDTHH:MM:SSZ)");
}

/** @brief The number written by the digits s[pos .. pos + n), or -1 if one of them isn't a digit */
int parse_digits(const std::string& s, size_t pos, size_t n) {
    int value = 0;
    for (size_t i = pos; i < pos + n; ++i) {
        if (s[i] < '0' || s[i] > '9') {
            return -1;
        }
        value = value * 10 + (s[i] - '0');
    }
    return value;
}

}  // namespace

const double CustomDate::matlabd_epoch = 719529.0;

CustomDate::CustomDate(double matlabd) {
    if (!std::isfinite(matlabd)) {
        throw std::invalid_argument("Invalid MATLAB datenum: not a finite number");
    }
    seconds = std::llround((matlabd - matlabd_epoch) * static_cast<double>(seconds_per_day));
}

CustomDate::CustomDate(const std::string& iso_string) {
    const std::string& s = iso_string;
    //                          0123456789012345678
    // positions of the parts:  YYYY-MM-DDTHH:MM:SSZ
    if (s.size() != 20) {
        throw_invalid_iso(s, "wrong length");
    }
    if (s[4] != '-' || s[7] != '-' || s[10] != 'T' || s[13] != ':' || s[16] != ':' || s[19] != 'Z') {
        throw_invalid_iso(s, "wrong separators");
    }
    Civil c;
    const int year = parse_digits(s, 0, 4);
    c.month = parse_digits(s, 5, 2);
    c.day = parse_digits(s, 8, 2);
    c.hour = parse_digits(s, 11, 2);
    c.minute = parse_digits(s, 14, 2);
    c.second = parse_digits(s, 17, 2);
    if (year < 0 || c.month < 0 || c.day < 0 || c.hour < 0 || c.minute < 0 || c.second < 0) {
        throw_invalid_iso(s, "not a digit");
    }
    c.year = year;
    if (c.month < 1 || c.month > 12) {
        throw_invalid_iso(s, "month out of range");
    }
    if (c.day < 1 || c.day > days_in_month(c.year, c.month)) {
        throw_invalid_iso(s, "day out of range");
    }
    if (c.hour > 23 || c.minute > 59 || c.second > 59) {
        throw_invalid_iso(s, "time of day out of range");
    }
    seconds = from_civil(c).seconds;
}

CustomDate CustomDate::from_time_field(const std::string& field) {
    if (field.find_first_of("-T") != std::string::npos) {
        return CustomDate(field);
    }
    size_t parsed = 0;
    double datenum = 0;
    try {
        datenum = std::stod(field, &parsed);
    } catch (const std::exception&) {
        parsed = 0;
    }
    if (parsed == 0 || parsed != field.size() || !std::isfinite(datenum)) {
        throw std::invalid_argument("Invalid time '" + field +
                                    "' (expected an ISO 8601 UTC time YYYY-MM-DDTHH:MM:SSZ or a MATLAB datenum)");
    }
    return CustomDate(datenum);
}

CustomDate CustomDate::from_unix_seconds(int64_t unix_seconds) {
    CustomDate answer;
    answer.seconds = unix_seconds;
    return answer;
}

double CustomDate::to_datenum() const {
    return matlabd_epoch + static_cast<double>(seconds) / static_cast<double>(seconds_per_day);
}

CustomDate CustomDate::operator+(int64_t delta_seconds) const {
    return from_unix_seconds(seconds + delta_seconds);
}

CustomDate CustomDate::operator-(int64_t delta_seconds) const {
    return from_unix_seconds(seconds - delta_seconds);
}

CustomDate CustomDate::add_month() const {
    Civil c = civil();
    if (c.month == 12) {
        c.month = 1;
        ++c.year;
    } else {
        ++c.month;
    }
    c.day = std::min(c.day, days_in_month(c.year, c.month));
    return from_civil(c);
}

std::string CustomDate::to_date_string() const {
    const Civil c = civil();
    std::ostringstream out;
    out << std::setfill('0') << std::setw(4) << c.year << std::setw(2) << c.month << std::setw(2) << c.day;
    return out.str();
}

std::string CustomDate::to_string() const {
    const Civil c = civil();
    std::ostringstream out;
    out << std::setfill('0') << std::setw(4) << c.year << '-' << std::setw(2) << c.month << '-' << std::setw(2)
        << c.day << 'T' << std::setw(2) << c.hour << ':' << std::setw(2) << c.minute << ':' << std::setw(2)
        << c.second << 'Z';
    return out.str();
}

CustomDate CustomDate::to_bom() const {
    Civil c = civil();
    c.day = 1;
    c.hour = 0;
    c.minute = 0;
    c.second = 0;
    return from_civil(c);
}

CustomDate CustomDate::to_eom() const {
    Civil c = civil();
    c.day = days_in_month(c.year, c.month);
    c.hour = 23;
    c.minute = 59;
    c.second = 59;
    return from_civil(c);
}

CustomDate::Civil CustomDate::civil() const {
    const int64_t days = floor_div(seconds, seconds_per_day);
    const int64_t second_of_day = seconds - days * seconds_per_day;  // [0, 86399]
    const YearMonthDay ymd = civil_from_days(days);
    return {ymd.year,
            ymd.month,
            ymd.day,
            static_cast<int>(second_of_day / 3600),
            static_cast<int>(second_of_day % 3600 / 60),
            static_cast<int>(second_of_day % 60)};
}

CustomDate CustomDate::from_civil(const Civil& c) {
    return from_unix_seconds(days_from_civil(c.year, c.month, c.day) * seconds_per_day + c.hour * 3600 +
                             c.minute * 60 + c.second);
}
