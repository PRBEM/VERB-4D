// SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
//
// SPDX-License-Identifier: BSD-3-Clause

// Unit tests of CustomDate. No framework: each failed check prints its line, and the program exits non-zero if
// any check failed. Build with -DBUILD_TESTING=ON, run with `ctest --test-dir build`.

#include <cstdint>
#include <cstdio>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "CustomDate.h"

namespace {

int failures = 0;

#define check(condition)                                                                      \
    do {                                                                                      \
        if (!(condition)) {                                                                   \
            ++failures;                                                                       \
            std::cerr << __FILE__ << ":" << __LINE__ << ": check failed: " #condition "\n"; \
        }                                                                                     \
    } while (0)

#define check_equal(actual, expected)                                                                  \
    do {                                                                                               \
        const auto actual_value = (actual);                                                            \
        const auto expected_value = (expected);                                                        \
        if (!(actual_value == expected_value)) {                                                       \
            ++failures;                                                                                \
            std::cerr << __FILE__ << ":" << __LINE__ << ": " #actual " is " << actual_value << ", expected " \
                      << expected_value << "\n";                                                       \
        }                                                                                              \
    } while (0)

CustomDate iso(const std::string& s) {
    return CustomDate(s);
}

/** @brief True if parsing s throws std::invalid_argument whose message contains s */
bool is_rejected(const std::string& s) {
    try {
        CustomDate date(s);
    } catch (const std::invalid_argument& e) {
        return std::string(e.what()).find("'" + s + "'") != std::string::npos;
    }
    return false;
}

void test_known_times() {
    // Seconds from Python's datetime.timestamp()
    check_equal(CustomDate().unix_seconds(), int64_t{0});
    check_equal(CustomDate().to_string(), std::string("1970-01-01T00:00:00Z"));
    check_equal(iso("1970-01-01T00:00:00Z").unix_seconds(), int64_t{0});
    check_equal(iso("2024-05-10T12:00:00Z").unix_seconds(), int64_t{1715342400});
    check_equal(iso("2000-02-29T00:00:00Z").unix_seconds(), int64_t{951782400});
    check_equal(iso("1969-12-31T23:59:59Z").unix_seconds(), int64_t{-1});
    check_equal(iso("1900-03-01T00:00:00Z").unix_seconds(), int64_t{-2203891200});
    check_equal(iso("1600-02-29T06:07:08Z").unix_seconds(), int64_t{-11670976372});
    check_equal(iso("0001-01-01T00:00:00Z").unix_seconds(), int64_t{-62135596800});
    check_equal(iso("9999-12-31T23:59:59Z").unix_seconds(), int64_t{253402300799});
    check_equal(CustomDate::from_unix_seconds(-1).to_string(), std::string("1969-12-31T23:59:59Z"));
    check_equal(CustomDate::from_unix_seconds(1715342400).to_string(), std::string("2024-05-10T12:00:00Z"));
}

void test_iso_round_trip() {
    for (const std::string s : {"0000-01-01T00:00:00Z", "0001-01-01T00:00:00Z", "1600-02-29T06:07:08Z",
                                "1899-12-31T23:59:59Z", "1900-02-28T12:00:00Z", "1969-12-31T23:59:59Z",
                                "1970-01-01T00:00:01Z", "1999-12-31T23:59:59Z", "2000-02-29T00:00:00Z",
                                "2024-02-29T23:59:59Z", "2024-05-10T12:00:00Z", "2100-02-28T00:00:00Z",
                                "9999-12-31T23:59:59Z"}) {
        check_equal(iso(s).to_string(), s);
    }
}

bool is_leap(int y) {
    return (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
}

/** @brief Every day from 1600 to 2400: the time one day later is the next calendar day, and ISO round-trips */
void test_consecutive_days() {
    const int days_in_month[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    CustomDate date = iso("1600-01-01T13:14:15Z");
    int failures_before = failures;
    for (int y = 1600; y <= 2400 && failures == failures_before; ++y) {
        for (int m = 1; m <= 12; ++m) {
            const int n = (m == 2 && is_leap(y)) ? 29 : days_in_month[m - 1];
            for (int d = 1; d <= n; ++d) {
                char expected[32];
                std::snprintf(expected, sizeof expected, "%04d-%02d-%02dT13:14:15Z", y, m, d);
                check_equal(date.to_string(), std::string(expected));
                check_equal(iso(expected).unix_seconds(), date.unix_seconds());
                date = date + 86400;
            }
        }
    }
}

void test_datenum() {
    check_equal(CustomDate::matlabd_epoch, 719529.0);
    check_equal(CustomDate(719529.0).unix_seconds(), int64_t{0});
    check_equal(CustomDate(739382.5).to_string(), std::string("2024-05-10T12:00:00Z"));
    check_equal(iso("2024-05-10T12:00:00Z").to_datenum(), 739382.5);
    // Rounded to the nearest second
    check_equal(CustomDate(739382.5 + 0.4 / 86400).to_string(), std::string("2024-05-10T12:00:00Z"));
    check_equal(CustomDate(739382.5 + 0.6 / 86400).to_string(), std::string("2024-05-10T12:00:01Z"));
    check_equal(CustomDate(739382.5 - 0.6 / 86400).to_string(), std::string("2024-05-10T11:59:59Z"));
    check_equal(CustomDate(719529.0 - 1.4 / 86400).unix_seconds(), int64_t{-1});
    check_equal(CustomDate(719529.0 - 1.6 / 86400).unix_seconds(), int64_t{-2});
    // A datenum with 4 decimals (as verb4dpy writes time_first today) is within 4.32 s
    check_equal(CustomDate(739382.5104).to_string(), std::string("2024-05-10T12:14:59Z"));
    // A datenum with 10 decimals gives the exact second
    check_equal(CustomDate(739382.5104166667).to_string(), std::string("2024-05-10T12:15:00Z"));
    // datenum -> seconds -> datenum -> seconds keeps the second, every 17 minutes for 3 years
    for (int64_t s = 1704067200; s < 1704067200 + 3 * 365 * 86400; s += 1021) {
        check_equal(CustomDate(CustomDate::from_unix_seconds(s).to_datenum()).unix_seconds(), s);
    }
    for (double bad : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
                       -std::numeric_limits<double>::infinity()}) {
        bool thrown = false;
        try {
            CustomDate date(bad);
        } catch (const std::invalid_argument&) {
            thrown = true;
        }
        check(thrown);
    }
}

void test_invalid_iso() {
    // The valid neighbours of the invalid strings below
    check(!is_rejected("2024-05-10T12:00:00Z"));
    check(!is_rejected("2024-02-29T00:00:00Z"));
    check(!is_rejected("2000-02-29T00:00:00Z"));
    for (const std::string s : {
             "",
             "2024-05-10",
             "2024-05-10T12:00:00",        // no Z
             "2024-05-10T12:00Z",          // no seconds
             "2024-05-10T12:00:00z",       // lower-case z
             "2024-05-10t12:00:00Z",       // lower-case t
             "2024-05-10 12:00:00Z",       // space instead of T
             "2024-05-10T12:00:00+00:00",  // offset
             "2024-05-10T12:00:00.0Z",     // fractional seconds
             "2024-05-10T12:00:00ZZ",
             " 2024-05-10T12:00:00Z",
             "2024-05-10T12:00:00Z ",
             "2024-5-10T12:00:00Z",
             "2024-05-1T12:00:00Z",
             "20240510T120000Z",
             "2024/05/10T12:00:00Z",
             "2024-05-10T12-00-00Z",
             "+024-05-10T12:00:00Z",
             "-024-05-10T12:00:00Z",
             "2024-0a-10T12:00:00Z",
             "2024-05-10T1 :00:00Z",
             "abcd-ef-ghTij:kl:mnZ",
             "2024-00-10T12:00:00Z",       // month 0
             "2024-13-10T12:00:00Z",       // month 13
             "2024-05-00T12:00:00Z",       // day 0
             "2024-05-32T12:00:00Z",
             "2024-04-31T12:00:00Z",
             "2023-02-29T12:00:00Z",       // not a leap year
             "1900-02-29T12:00:00Z",       // not a leap year
             "2024-02-30T12:00:00Z",
             "2024-05-10T24:00:00Z",
             "2024-05-10T12:60:00Z",
             "2024-05-10T12:00:60Z",       // no leap seconds
         }) {
        if (!is_rejected(s)) {
            ++failures;
            std::cerr << __FILE__ << ":" << __LINE__ << ": not rejected: '" << s << "'\n";
        }
    }
}

void test_arithmetic_and_comparison() {
    check_equal((iso("2024-12-31T23:59:59Z") + 1).to_string(), std::string("2025-01-01T00:00:00Z"));
    check_equal((iso("2025-01-01T00:00:00Z") - 1).to_string(), std::string("2024-12-31T23:59:59Z"));
    check_equal((iso("2024-02-28T12:00:00Z") + 86400).to_string(), std::string("2024-02-29T12:00:00Z"));
    check_equal((iso("2023-02-28T12:00:00Z") + 86400).to_string(), std::string("2023-03-01T12:00:00Z"));
    check_equal((iso("1970-01-01T00:00:00Z") - 86400).to_string(), std::string("1969-12-31T00:00:00Z"));
    // More than uint32_t seconds
    check_equal((iso("1900-01-01T00:00:00Z") + int64_t{200} * 365 * 86400).to_string(),
                std::string("2099-11-13T00:00:00Z"));
    check_equal((iso("2024-05-10T12:00:00Z") + (-900)).to_string(), std::string("2024-05-10T11:45:00Z"));

    const CustomDate a = iso("2024-05-10T12:00:00Z");
    const CustomDate b = iso("2024-05-10T12:00:01Z");
    check(a == iso("2024-05-10T12:00:00Z"));
    check(a != b);
    check(a < b);
    check(a <= b);
    check(a <= a);
    check(b > a);
    check(b >= a);
    check(b >= b);
    check(!(a > b));
    check(a == CustomDate(739382.5));
}

void test_month_functions() {
    // add_month: same day and time of the next month, or the last day of the next month
    const std::vector<std::pair<std::string, std::string>> add_month = {
        {"2024-01-31T10:20:30Z", "2024-02-29T10:20:30Z"},
        {"2023-01-31T10:20:30Z", "2023-02-28T10:20:30Z"},
        {"1900-01-29T00:00:00Z", "1900-02-28T00:00:00Z"},
        {"2000-01-30T00:00:00Z", "2000-02-29T00:00:00Z"},
        {"2024-02-29T00:00:00Z", "2024-03-29T00:00:00Z"},
        {"2024-03-31T23:59:59Z", "2024-04-30T23:59:59Z"},
        {"2024-05-10T12:00:00Z", "2024-06-10T12:00:00Z"},
        {"2024-12-15T06:00:00Z", "2025-01-15T06:00:00Z"},
        {"2024-12-31T06:00:00Z", "2025-01-31T06:00:00Z"},
        {"1969-12-31T23:59:59Z", "1970-01-31T23:59:59Z"},
    };
    for (const auto& [from, to] : add_month) {
        check_equal(iso(from).add_month().to_string(), to);
    }

    // to_bom, to_eom
    const std::vector<std::vector<std::string>> month = {
        // date, beginning of month, end of month
        {"2024-02-15T12:34:56Z", "2024-02-01T00:00:00Z", "2024-02-29T23:59:59Z"},
        {"2023-02-15T12:34:56Z", "2023-02-01T00:00:00Z", "2023-02-28T23:59:59Z"},
        {"1900-02-28T00:00:00Z", "1900-02-01T00:00:00Z", "1900-02-28T23:59:59Z"},
        {"2000-02-01T00:00:00Z", "2000-02-01T00:00:00Z", "2000-02-29T23:59:59Z"},
        {"2024-04-30T23:59:59Z", "2024-04-01T00:00:00Z", "2024-04-30T23:59:59Z"},
        {"2024-12-31T23:59:59Z", "2024-12-01T00:00:00Z", "2024-12-31T23:59:59Z"},
        {"1969-12-15T00:00:00Z", "1969-12-01T00:00:00Z", "1969-12-31T23:59:59Z"},
    };
    for (const auto& m : month) {
        check_equal(iso(m[0]).to_bom().to_string(), m[1]);
        check_equal(iso(m[0]).to_eom().to_string(), m[2]);
    }

    check_equal(iso("2024-05-10T12:00:00Z").to_date_string(), std::string("20240510"));
    check_equal(iso("0999-01-02T00:00:00Z").to_date_string(), std::string("09990102"));
}

}  // namespace

int main() {
    test_known_times();
    test_iso_round_trip();
    test_consecutive_days();
    test_datenum();
    test_invalid_iso();
    test_arithmetic_and_comparison();
    test_month_functions();

    if (failures != 0) {
        std::cerr << failures << " check(s) failed\n";
        return 1;
    }
    std::cout << "All CustomDate checks passed\n";
    return 0;
}
