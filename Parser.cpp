#include "Parser.h"

#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using std::string;
using std::vector;


// Convert a vector into an array of characters
vector<string> toCharVector(const string& s) {
    vector<string> result;
    for (char c : s) {
        result.push_back(string(1, c)); // convert char to string
    }
    return result;
}

bool ProcessMbString(
    const string& mb_str, 
    vector<string> &bra_str, 
    vector<string> &ket_str, 
    bool isvirtual,
    bool debug/*=false*/
    ) {
    // Takes a string as "pp,hh", "p,", or "a,a" as input and seprate into bra and ket, which are processed
    // as vectors of characters. 
    // "isvirtual" denotes whether the string refers to external indices. In this case, it swaps left and right. 

    int commaPos = mb_str.find(",");
    if (commaPos<0) return false;

    // Split into left and right parts
    string left  = mb_str.substr(0, commaPos);
    string right = mb_str.substr(commaPos + 1);

    if (isvirtual) { 
        std::swap(left, right); 
    }

    // Convert to vectors and sort
    vector<string> leftVec  = toCharVector(left);
    vector<string> rightVec = toCharVector(right);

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