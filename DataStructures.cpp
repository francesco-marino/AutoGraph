#include <algorithm>
#include <functional>
#include <iostream>
#include <queue>
#include <vector>

using std::vector;
using std::cout;
using std::endl;

#include "DataStructures.h"


/** Generate integer sequences of the specified length whose elements sum to `sum`. */
vector<vector<int>> generate_sequences(
    int length, 
    int sum
    ) {

    vector<vector<int>> sequences;

    if (length <= 0) return sequences;
    if (length == 1) {
        sequences.push_back({sum});
        return sequences;
    }

    // Define array of zeros
    vector<int> current(length, 0);

    std::function<void(int, int)> backtrack = [&](int pos, int remaining) {
        if (pos == length - 1) {
            current[pos] = remaining;
            sequences.push_back(current);
            return;
        }
        for (int i = 0; i <= remaining; ++i) {
            current[pos] = i;
            backtrack(pos + 1, remaining - i);
        }
    };

    backtrack(0, sum);
    return sequences;
}


/**
 * Return the indices of sequences satisfying
 * `seq[condInd[i]] == condValue[i]` for every `i`.
 */
vector<int> select_by_condition(
    const vector<vector<int>>& sequences, 
    const vector<int> condInd, 
    const vector<int> condValue
    ) {

    vector<int> indecesFiltered;

    for (int ind = 0; ind < static_cast<int>(sequences.size()); ++ind) {
        const auto& seq = sequences[ind];
        bool match = true;
        for (size_t i = 0; i < condInd.size(); ++i) {
            if (condInd[i] < 0 || condInd[i] >= static_cast<int>(seq.size()) || seq[condInd[i]] != condValue[i]) {
                match = false;
                break;
            }
        }
        if (match) {
            indecesFiltered.push_back(ind);
        }
    }

    return indecesFiltered;
}


/** Return the index of `(c,r)` in an upper triangular matrix with `c > r`. */
// Unused: not called anywhere in AutoGraph.
int IndexUpperTriangular(int r, int c, int N) {
	if (c<=r) return -1;		// 	c must be greater than r
	// See https://math.stackexchange.com/questions/646117/how-to-find-a-function-mapping-matrix-indices
	int R = (2*r*N - r*r + 2*c -3*r - 2) / 2 ;
	return R;
}
