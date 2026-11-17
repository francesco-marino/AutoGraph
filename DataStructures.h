#pragma once

#include <utility>
#include <vector>

using namespace std;

template <typename T>
vector<vector<T>> cartesian_product(const vector<vector<T>>& input);

/// Enumerate all non-negative integer sequences of the given length that sum to `sum`.
vector<vector<int>> generate_sequences(int length, int sum);
/// Keep the sequences whose entries at `contInd` equal the matching `contValue`.
vector<int> select_by_condition(const vector<vector<int>>& sequences, const vector<int> contInd, const vector<int> contValue);

/// Map a strictly-upper-triangular (r, c) position to its linear index in an N x N matrix.
int IndexUpperTriangular(int r, int c, int N) ;


/** Generate the Cartesian product of a vector of vectors. */
template <typename T>
vector<vector<T>> cartesian_product(const vector<vector<T>>& input) {
    vector<vector<T>> result;

    // Handle empty input case
    if (input.empty()) {
        return result;
    }

    // Start with one empty combination
    result.push_back({});

    for (const auto& pool : input) {
        std::vector<std::vector<T>> new_result;
        for (const auto& combination : result) {
            for (const auto& item : pool) {
                std::vector<T> new_combination = combination;
                new_combination.push_back(item);
                new_result.push_back(std::move(new_combination));
            }
        }
        result = std::move(new_result);
    }

    return result;
}


