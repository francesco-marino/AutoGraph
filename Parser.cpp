#include "Parser.h"

#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using std::string;
using std::vector;


namespace {

// Tokenize one side of the legacy compact many-body syntax.
vector<string> TokenizeCompactIndexString(const string& value) {
    vector<string> result;
    for (char character : value) {
        result.push_back(string(1, character));
    }
    return result;
}

}

bool ProcessMbString(
    const string& mb_str, 
    vector<string> &bra_str, 
    vector<string> &ket_str, 
    bool isvirtual,
    bool debug/*=false*/
    ) {
    // Takes a string as "pp,hh", "p,", or "a,a" as input and separate into bra and ket, which are processed
    // as vectors of characters. 
    // "isvirtual" denotes whether the string refers to external indices. In this case, it swaps left and right. 

    const size_t comma_pos = mb_str.find(',');
    if (comma_pos == string::npos) {
        bra_str.clear();
        ket_str.clear();
        return false;
    }

    // Split into left and right parts
    string left  = mb_str.substr(0, comma_pos);
    string right = mb_str.substr(comma_pos + 1);

    if (isvirtual) { 
        std::swap(left, right); 
    }

    vector<string> leftVec  = TokenizeCompactIndexString(left);
    vector<string> rightVec = TokenizeCompactIndexString(right);

    bra_str = leftVec;
    ket_str = rightVec;

    if (debug) {
        std::ostringstream tmp;
        for (const auto & cc : leftVec) tmp << cc;
        tmp << " -- ";
        for (const auto & cc : rightVec) tmp << cc;
        tmp << std::endl;
        std::cout << tmp.str() << std::endl;
    }

    return true;
}
