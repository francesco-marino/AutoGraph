#include "Parser.h"

#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using std::string;
using std::vector;


/** Whether a `//` comment precedes `token_pos` on the same line. */
bool IsCommentedOut(const string& content, size_t token_pos) {
    size_t line_start = content.rfind('\n', token_pos);
    line_start = (line_start == string::npos) ? 0 : line_start + 1;
    size_t comment = content.find("//", line_start);
    return comment != string::npos && comment <= token_pos;
}


namespace {

/** Tokenize one side of the legacy compact many-body syntax. */
vector<string> TokenizeCompactIndexString(const string& value) {
    vector<string> result;
    for (char character : value) {
        result.push_back(string(1, character));
    }
    return result;
}

}

/**
 * Separate inputs such as `pp,hh`, `p,`, or `a,a` into bra and ket indices.
 * Virtual indices swap the left and right sides.
 */
bool ProcessMbString(
    const string& mb_str, 
    vector<string> &bra_str, 
    vector<string> &ket_str, 
    bool isvirtual,
    bool debug/*=false*/
    ) {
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
