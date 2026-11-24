/*
 * SPDX-FileCopyrightText: 2015 UCLA
 * SPDX-FileCopyrightText: 2025 GFZ Helmholtz Centre for Geosciences
 *
 * SPDX-License-Identifier: BSD-3-Clause
 */

/**
 * \file CustomDate.h
 * \brief A UTC time in whole seconds since 1970-01-01T00:00:00Z
 */

#pragma once
#include <cstdint>
#include <string>

/**
 * @brief A UTC time, stored as whole seconds since 1970-01-01T00:00:00Z (no leap seconds).
 *
 * Read from an ISO 8601 string in the strict form YYYY-MM-DDTHH:MM:SSZ or from a MATLAB datenum (rounded to the
 * nearest second). The calendar conversion is our own (proleptic Gregorian calendar), so it is the same on every
 * platform and thread-safe.
 */
class CustomDate {
   public:
    /** @brief MATLAB datenum of 1970-01-01T00:00:00Z */
    static const double matlabd_epoch;

    /** @brief 1970-01-01T00:00:00Z */
    CustomDate() = default;

    /** @brief From a MATLAB datenum, rounded to the nearest second; throws std::invalid_argument if not finite */
    CustomDate(double matlabd);

    /** @brief From an ISO 8601 string YYYY-MM-DDTHH:MM:SSZ; throws std::invalid_argument for any other string */
    explicit CustomDate(const std::string& iso_string);

    /**
     * @brief From a time field of an input file (parameters.ini, .lst files): an ISO 8601 string if it contains '-'
     * or 'T' (strict, as the string constructor), otherwise a MATLAB datenum (the whole field must be a number,
     * rounded to the nearest second); throws std::invalid_argument naming the value
     */
    static CustomDate from_time_field(const std::string& field);

    /** @brief From seconds since 1970-01-01T00:00:00Z */
    static CustomDate from_unix_seconds(int64_t unix_seconds);

    /** @brief Seconds since 1970-01-01T00:00:00Z */
    int64_t unix_seconds() const { return seconds; }

    /** @brief MATLAB datenum */
    double to_datenum() const;

    /** @brief Adds seconds to the date */
    CustomDate operator+(int64_t delta_seconds) const;

    /** @brief Subtracts seconds from the date */
    CustomDate operator-(int64_t delta_seconds) const;

    /** @brief The same day and time of the next month, or the last day of the next month if it has fewer days */
    CustomDate add_month() const;

    /** @brief Date as YYYYMMDD */
    std::string to_date_string() const;

    /** @brief Date and time as YYYY-MM-DDTHH:MM:SSZ */
    std::string to_string() const;

    /** @brief First day of the month, 00:00:00 */
    CustomDate to_bom() const;

    /** @brief Last day of the month, 23:59:59 */
    CustomDate to_eom() const;

    bool operator==(const CustomDate& rhs) const { return seconds == rhs.seconds; }
    bool operator!=(const CustomDate& rhs) const { return seconds != rhs.seconds; }
    bool operator<(const CustomDate& rhs) const { return seconds < rhs.seconds; }
    bool operator<=(const CustomDate& rhs) const { return seconds <= rhs.seconds; }
    bool operator>(const CustomDate& rhs) const { return seconds > rhs.seconds; }
    bool operator>=(const CustomDate& rhs) const { return seconds >= rhs.seconds; }

   private:
    /** @brief Date and time of day in the proleptic Gregorian calendar */
    struct Civil {
        int64_t year;
        int month;  // 1..12
        int day;    // 1..31
        int hour;
        int minute;
        int second;
    };

    /** @brief Seconds since 1970-01-01T00:00:00Z */
    int64_t seconds = 0;

    /** @brief The date and time of day of this time */
    Civil civil() const;

    /** @brief The time of a date and time of day */
    static CustomDate from_civil(const Civil& c);
};
