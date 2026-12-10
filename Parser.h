#pragma once

#include <string>
#include <sstream>
#include <stdexcept>
#include <vector>

using std::string;
using std::vector;

/**
 * Split a compact many-body signature such as `pp,hh` into one-character
 * index labels.
 *
 * Characters left of the comma go to `bra_str` (outgoing lines) and those right
 * of it to `ket_str` (incoming lines); for a virtual (external) vertex the two
 * sides are swapped. Returns false, with both outputs cleared, if `mb_str` has
 * no comma. With `debug` set, the split is printed to stdout.
 */
bool ProcessMbString(const string& mb_str, vector<string> &bra_str, vector<string> &ket_str, bool isvirtual, bool debug=false);


/**
 * Read a `key = value` pair from an input string.
 *
 * The first occurrence of `key` anywhere in `input` is used, and the value is
 * the first whitespace-delimited token after the `=`, converted to `T`. A
 * missing key returns `T{}` when `isoptional` is set and throws
 * `std::runtime_error` otherwise.
 */
template <typename T>
T ReadKeyValue(const string &input, const string &key, bool isoptional=false) {
    // Locate the key in the input string
    size_t key_pos = input.find(key);
    if (key_pos == string::npos) {
        if (isoptional) {
            return T{};
        }
        throw std::runtime_error("Key not found in input string");
    }

    // Locate the '=' character after the key
    size_t equal_pos = input.find('=', key_pos);
    if (equal_pos == string::npos) {
        if (isoptional) {
            return T{};
        }
        throw std::runtime_error("No '=' found after key");
    }

    // Extract the substring containing the value
    size_t value_start = equal_pos + 1;
    size_t value_end = input.find_first_of("\n\r", value_start);
    string value_str = input.substr(value_start, value_end - value_start);

    // Trim whitespace from the value string
    size_t first = value_str.find_first_not_of(" \t");
    size_t last = value_str.find_last_not_of(" \t");
    value_str = value_str.substr(first, (last - first + 1));

    // Convert the value string to the desired type T
    std::istringstream iss(value_str);
    T value;
    iss >> value;
    if (iss.fail() && !isoptional) {
        throw std::runtime_error("Failed to convert value to desired type for key: " + key);
    }

    return value;
}
