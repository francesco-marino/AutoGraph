#include "Config.h"
#include "Commutator.h"
#include "Parser.h"

#include <fstream>
#include <stdexcept>
#include <iostream>
#include <unordered_map>
#include <unordered_set>

using std::cout;
using std::endl;
using std::ifstream;
using std::string;

ProgramOptions ProgramOptions::Parse(int argc, char** argv) {
    ProgramOptions options;
    for (int index = 1; index < argc; ++index) {
        const string argument(argv[index]);
        if (argument == "--help" || argument == "-h") {
            options.show_help = true;
            continue;
        }

        const string format_prefix = "--format=";
        if (argument.rfind(format_prefix, 0) == 0) {
            options.format = argument.substr(format_prefix.size());
            continue;
        }

        if (!argument.empty() && argument.front() == '-') {
            options.error = "Unknown option: " + argument;
            return options;
        }
        if (!options.input_filename.empty()) {
            options.error = "Only one input file may be specified.";
            return options;
        }
        options.input_filename = argument;
    }

    if (options.show_help) return options;
    if (options.input_filename.empty()) {
        options.error = "Missing input file.";
    }
    else if (options.format != "latex" && options.format != "einsum" &&
             options.format != "amc") {
        options.error = "Unsupported format: " + options.format;
    }
    return options;
}

bool ProgramOptions::PrintHelp() const {
    if (!show_help) {
        return false;
    }

    cout << "Usage: ./Main.exe <input-file> [--format=latex|einsum|amc]\n"
         << "\n"
         << "Formats:\n"
         << "  latex   Symbolic LaTeX equations (default).\n"
         << "  einsum  opt_einsum-style Python contractions.\n"
         << "  amc     AMC tensor declarations and equations.\n";
    return true;
}

namespace {

string TrimCopy(const string& in) {
    size_t first = in.find_first_not_of(" \t");
    if (first == string::npos) {
        return "";
    }
    size_t last = in.find_last_not_of(" \t");
    return in.substr(first, last - first + 1);
}

vector<string> ParseVertexChoices(const string& raw_value) {
    string value = TrimCopy(raw_value);
    if (value.empty()) {
        return {};
    }

    if (value.front() != '[') {
        return {value};
    }

    if (value.back() != ']') {
        throw std::runtime_error("Malformed list value: missing closing ']'.");
    }

    string payload = TrimCopy(value.substr(1, value.size() - 2));
    if (payload.empty()) {
        throw std::runtime_error("Malformed list value: list cannot be empty.");
    }

    vector<string> choices;
    size_t start = 0;
    while (start < payload.size()) {
        size_t comma = payload.find(',', start);
        string token = (comma == string::npos)
            ? payload.substr(start)
            : payload.substr(start, comma - start);
        token = TrimCopy(token);
        if (token.empty()) {
            throw std::runtime_error("Malformed list value: empty list element.");
        }
        choices.push_back(token);
        if (comma == string::npos) {
            break;
        }
        start = comma + 1;
    }

    return choices;
}

void CartesianProductRecursive(
    const vector< vector<string> >& dimensions,
    size_t index,
    vector<string>& current,
    vector< vector<string> >& out
) {
    if (index == dimensions.size()) {
        out.push_back(current);
        return;
    }

    for (const auto& value : dimensions[index]) {
        current[index] = value;
        CartesianProductRecursive(dimensions, index + 1, current, out);
    }
}

vector< vector<string> > CartesianProduct(const vector< vector<string> >& dimensions) {
    vector< vector<string> > result;
    if (dimensions.empty()) {
        return result;
    }

    vector<string> current(dimensions.size());
    CartesianProductRecursive(dimensions, 0, current, result);
    return result;
}

size_t FindAssignment(const string& input, const string& key) {
    size_t line_start = 0;
    while (line_start < input.size()) {
        size_t line_end = input.find_first_of("\n\r", line_start);
        size_t key_start = input.find_first_not_of(" \t", line_start);
        if (key_start != string::npos && (line_end == string::npos || key_start < line_end)) {
            size_t equal_pos = input.find('=', key_start);
            if (equal_pos != string::npos && (line_end == string::npos || equal_pos < line_end) &&
                TrimCopy(input.substr(key_start, equal_pos - key_start)) == key) {
                return equal_pos;
            }
        }
        if (line_end == string::npos) break;
        line_start = line_end + 1;
    }
    return string::npos;
}

string ReadRawValue(const string& input, const string& key, bool isoptional=false) {
    size_t equal_pos = FindAssignment(input, key);
    if (equal_pos == string::npos) {
        if (isoptional) {
            return "";
        }
        throw std::runtime_error("Key not found in input string: " + key);
    }

    size_t value_start = equal_pos + 1;
    size_t value_end = input.find_first_of("\n\r", value_start);
    string value = input.substr(value_start, value_end - value_start);
    return TrimCopy(value);
}

bool ReadOptionalBool(const string& input, const string& key, bool default_value) {
    const string value = ReadRawValue(input, key, true);
    if (value.empty()) {
        if (input.find(key) != string::npos) {
            throw std::runtime_error("Malformed boolean value for '" + key + "'.");
        }
        return default_value;
    }
    if (value == "true") {
        return true;
    }
    if (value == "false") {
        return false;
    }
    throw std::runtime_error("Boolean value for '" + key + "' must be true or false.");
}

int ReadPositiveInt(const string& input, const string& key, int default_value) {
    string value = ReadRawValue(input, key, true);
    if (value.empty()) {
        return default_value;
    }
    try {
        return std::stoi(value);
    } catch (const std::exception&) {
        throw std::runtime_error("Malformed integer value for '" + key + "'.");
    }
}

void ResolveVertexChoiceRecursive(
    const string& choice,
    const std::unordered_map<string, vector<string>>& vertex_groups,
    std::unordered_set<string>& active_groups,
    vector<string>& expanded_choices
) {
    auto group_it = vertex_groups.find(choice);
    if (group_it == vertex_groups.end()) {
        expanded_choices.push_back(choice);
        return;
    }

    if (!active_groups.insert(choice).second) {
        throw std::runtime_error("Cyclic vertex-group definition detected for '" + choice + "'.");
    }

    for (const auto& nested_choice : group_it->second) {
        ResolveVertexChoiceRecursive(nested_choice, vertex_groups, active_groups, expanded_choices);
    }

    active_groups.erase(choice);
}

vector<string> SplitProductFactors(const string& token) {
    string value = TrimCopy(token);
    if (value.empty()) {
        return {};
    }

    vector<string> factors;
    size_t start = 0;
    while (start < value.size()) {
        size_t sep = value.find('*', start);
        string part = (sep == string::npos)
            ? value.substr(start)
            : value.substr(start, sep - start);
        part = TrimCopy(part);
        if (part.empty()) {
            throw std::runtime_error("Malformed product expression: empty factor in '" + value + "'.");
        }
        factors.push_back(part);
        if (sep == string::npos) {
            break;
        }
        start = sep + 1;
    }

    return factors;
}

} // namespace

string ConfigReader::ReadFullFile() const {

    ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open config file: " + filename);
    }
    string file_content( (std::istreambuf_iterator<char>(file) ),
                         (std::istreambuf_iterator<char>()    ) );
    file.close();
    return file_content;
}

vector<string> ConfigReader::ReadVertices() {

    // The file will be structured as:
    // Vertex [name] {
    // }
    // I want to subdivide this "Vertex" blocks that will
    // be then processed separately to create the Vertex objects.

    // Focus on content betweeb { and } that follow the "Vertex" keyword.


    string content = ReadFullFile();
    vector<string> vertex_blocks;
    size_t pos = 0;
    while (true) {
        string start_str = "Vertex {";
        size_t start_pos = content.find(start_str, pos);
        if (start_pos == string::npos) break;
        size_t end_pos = content.find("}", start_pos);
        if (end_pos == string::npos) {
            throw std::runtime_error("Malformed config file: missing closing '}' for Vertex block.");
        }


        string sub = content.substr(start_pos + start_str.length(), end_pos - start_pos - start_str.length());
        sub.erase(0, sub.find_first_not_of(" \t"));
        sub.erase(sub.find_last_not_of(" \t") + 1);

        vertex_blocks.push_back(sub);
        pos = end_pos + 1;
    }
    return vertex_blocks;

}


vector<string> ConfigReader::ReadDiagrams() {

    // FM: Define the possibility of passing alist of vertices.
    // Eg, as H vertex, I could pass both 1b and 2b,
    // and then code should do a sort of cartesian product of the vertices to generate all diagrams.

    string content = ReadFullFile();
    vector<string> diagram_blocks;
    size_t pos = 0;
    while (true) {
        string start_str = "Diagram {";
        size_t start_pos = content.find(start_str, pos);
        if (start_pos == string::npos) break;
        size_t end_pos = content.find("}", start_pos);
        if (end_pos == string::npos) {
            throw std::runtime_error("Malformed config file: missing closing '}' for Diagram block.");
        }
        if (IsCommentedOut(content, start_pos)) { pos = end_pos + 1; continue; }  // skip disabled block


        string sub = content.substr(start_pos + start_str.length(), end_pos - start_pos - start_str.length());
        sub.erase(0, sub.find_first_not_of(" \t"));
        sub.erase(sub.find_last_not_of(" \t") + 1);

        diagram_blocks.push_back(sub);
        pos = end_pos + 1;
    }
    return diagram_blocks;

}


vector<string> ConfigReader::ReadNamedBlocks(const string& start_str) const {
    string content = ReadFullFile();
    vector<string> blocks;
    size_t pos = 0;
    while (true) {
        size_t start_pos = content.find(start_str, pos);
        if (start_pos == string::npos) break;
        size_t end_pos = content.find("}", start_pos);
        if (end_pos == string::npos) {
            throw std::runtime_error("Malformed config file: missing closing '}' for a '" + start_str + "' block.");
        }
        if (IsCommentedOut(content, start_pos)) { pos = end_pos + 1; continue; }  // skip disabled block

        string sub = content.substr(start_pos + start_str.length(), end_pos - start_pos - start_str.length());
        sub.erase(0, sub.find_first_not_of(" \t"));
        sub.erase(sub.find_last_not_of(" \t") + 1);

        blocks.push_back(sub);
        pos = end_pos + 1;
    }
    return blocks;
}

vector<string> ConfigReader::ReadProducts() const {
    return ReadNamedBlocks("Product {");
}

vector<string> ConfigReader::ReadCommutators() const {
    return ReadNamedBlocks("Commutator {");
}

vector<DiagramSpecification> ConfigReader::ReadProductString(const string& product_string) const {
    const bool include_disconnected = ReadOptionalBool(product_string, "include_disconnected", false);
    const string a_name   = ReadRawValue(product_string, "A", false);
    const string b_name   = ReadRawValue(product_string, "B", false);
    const string out_name = ReadRawValue(product_string, "out", true);

    const auto FindVertex = [&](const string& name) -> const Vertex& {
        for (const auto& vertex : vertices) {
            if (vertex.GetName() == name) return vertex;
        }
        throw std::runtime_error("Unknown vertex in Product definition: '" + name + "'.");
    };

    OperatorProduct product(FindVertex(a_name), FindVertex(b_name), include_disconnected);
    if (!out_name.empty()) {
        product.SetOutput(FindVertex(out_name));
    }
    return product.GetDiagramSpecifications();
}

vector<DiagramSpecification> ConfigReader::ReadCommutatorString(const string& commutator_string) const {
    const string a_name   = ReadRawValue(commutator_string, "A", false);
    const string b_name   = ReadRawValue(commutator_string, "B", false);
    const string out_name = ReadRawValue(commutator_string, "out", true);

    const auto FindVertex = [&](const string& name) -> const Vertex& {
        for (const auto& vertex : vertices) {
            if (vertex.GetName() == name) return vertex;
        }
        throw std::runtime_error("Unknown vertex in Commutator definition: '" + name + "'.");
    };

    Commutator commutator(FindVertex(a_name), FindVertex(b_name));
    if (!out_name.empty()) {
        commutator.SetOutput(FindVertex(out_name));
    }
    return commutator.GetDiagramSpecifications();
}


void ConfigReader::ReadLegacyOptions() {
    // Legacy CC input compatibility: Options.include_3n is parsed but has no
    // effect. Hamiltonian membership now selects the product expansion limit.
    string content = ReadFullFile();
    size_t pos = 0;

    string start_str = "Options {";
    size_t start_pos = content.find(start_str, pos);
    if (start_pos == string::npos) return;
    size_t end_pos = content.find("}", start_pos);
    if (end_pos == string::npos) {
        throw std::runtime_error("Malformed config file: missing closing '}' for Options block.");
    }

    string sub = content.substr(start_pos + start_str.length(), end_pos - start_pos - start_str.length());
    sub.erase(0, sub.find_first_not_of(" \t"));
    sub.erase(sub.find_last_not_of(" \t") + 1);

    (void) ReadOptionalBool(sub, "include_3n", false);
}

void ConfigReader::Read() {

    diagram_structs.clear();
    vertices.clear();
    vertex_groups.clear();
    file_content = ReadFullFile();

    vector<string> vertex_blocks = ReadVertices();
    for (const auto& block : vertex_blocks) {
        if (block.find("vertices") != string::npos) {
            ReadVertexGroupString(block);
            continue;
        }

        Vertex vertex = ReadVertexString(block);
        vertices.push_back(vertex);
    }

    ReadLegacyOptions();
    ReadExponentialOperators();

    vector<string> diagram_blocks = ReadDiagrams();
    for (const auto& block : diagram_blocks) {
        vector<DiagramSpecification> expanded_diags = ReadDiagramString(block);
        diagram_structs.insert(diagram_structs.end(), expanded_diags.begin(), expanded_diags.end());
    }

    for (const auto& block : ReadProducts()) {
        vector<DiagramSpecification> expanded = ReadProductString(block);
        diagram_structs.insert(diagram_structs.end(), expanded.begin(), expanded.end());
    }

    for (const auto& block : ReadCommutators()) {
        vector<DiagramSpecification> expanded = ReadCommutatorString(block);
        diagram_structs.insert(diagram_structs.end(), expanded.begin(), expanded.end());
    }

    return;
}


void ConfigReader::ReadExponentialOperators() {
    exponential_operators.clear();

    string content = ReadFullFile();
    size_t pos = 0;
    const string start_str = "ExponentialOperator {";
    while (true) {
        size_t start_pos = content.find(start_str, pos);
        if (start_pos == string::npos) {
            break;
        }
        size_t end_pos = content.find("}", start_pos);
        if (end_pos == string::npos) {
            throw std::runtime_error("Malformed config file: missing closing '}' for ExponentialOperator block.");
        }

        string block = content.substr(start_pos + start_str.size(), end_pos - start_pos - start_str.size());
        string name = ReadRawValue(block, "name");
        vector<string> vertex_names = ResolveVertexChoices(
            ParseVertexChoices(ReadRawValue(block, "vertices"))
        );
        if (name.empty() || vertex_names.empty()) {
            throw std::runtime_error("ExponentialOperator requires non-empty 'name' and 'vertices' values.");
        }

        vector<Vertex> operator_vertices;
        for (const auto& vertex_name : vertex_names) {
            bool found = false;
            for (const auto& vertex : vertices) {
                if (vertex.GetName() == vertex_name) {
                    operator_vertices.push_back(vertex);
                    found = true;
                    break;
                }
            }
            if (!found) {
                throw std::runtime_error("Unknown ExponentialOperator vertex: '" + vertex_name + "'.");
            }
        }

        ExponentialOperator exponential(operator_vertices);
        exponential.SetMaxNumber(
            ReadPositiveInt(block, "max_number", exponential.GetMaxNumber())
        );

        exponential_operators[name] = exponential;
        pos = end_pos + 1;
    }
}

Vertex ConfigReader::ReadVertexString(const string& vertex_string) const {
    
    string name = "";
    string latex_symbol = "";
    string Hvertex_str  = "false";
    string external_str = "false";
    string must_be_connected_str = "true";
    string mb_string = "";

    bool Hvertex = false;
    bool is_virtual = false;
    bool scalar = true;
    bool must_be_connected = true;
    int nout, nin;
    bool init_by_mb_string = true;

    name = ReadKeyValue<string>(vertex_string, "name", true);
    latex_symbol = ReadKeyValue<string>(vertex_string, "symbol", true);
    
    Hvertex_str = ReadKeyValue<string>(vertex_string, "Hvertex", true);
    if (Hvertex_str == "true") Hvertex = true;

    external_str = ReadKeyValue<string>(vertex_string, "external", true);
    if (external_str == "true") is_virtual = true;

    scalar = ReadOptionalBool(vertex_string, "scalar", true);

    must_be_connected_str = ReadRawValue(vertex_string, "must_be_connected", true);
    if (must_be_connected_str == "false") must_be_connected = false;

    mb_string = ReadKeyValue<string>(vertex_string, "type", false);

    // type can be structures as (n,m) or "pp,h" etc
    if ( mb_string.find("(") != string::npos ) {
        // Split by ","
        size_t comma_pos = mb_string.find(",");
        if (comma_pos == string::npos) {
            throw std::runtime_error("Malformed vertex type string: expected format '(n,m)' or 'pp,h' etc.");
        }   
        string left  = mb_string.substr( mb_string.find("(")+1, comma_pos-1 );
        string right = mb_string.substr( comma_pos + 1 );
        right = right.substr(0, right.find(")"));

        // Parse n and m from left and right
        try {
            nout = std::stoi(left);
            nin  = std::stoi(right);
        } catch (const std::exception& e) {
            throw std::runtime_error("Malformed vertex type string: expected format '(n,m)' where n and m are integers.");
        }
        init_by_mb_string = false;
    }
    else {
        init_by_mb_string = true;
    }

    Vertex vertex;
    if (init_by_mb_string) {
        vertex = Vertex(mb_string, is_virtual, Hvertex, name, latex_symbol);
    }
    else {
        vertex = Vertex(nin, nout, is_virtual, name, Hvertex, latex_symbol);
    }
    vertex.SetScalar(scalar);
    //vertex.SetMustBeConnected(must_be_connected);

    return vertex;
}


void ConfigReader::ReadVertexGroupString(const string& vertex_string) {
    string name = ReadKeyValue<string>(vertex_string, "name", false);
    vector<string> grouped_vertices = ParseVertexChoices(ReadRawValue(vertex_string, "vertices", false));

    if (name.empty()) {
        throw std::runtime_error("Malformed vertex-group definition: missing name.");
    }
    if (grouped_vertices.empty()) {
        throw std::runtime_error("Malformed vertex-group definition for '" + name + "': empty vertices list.");
    }

    vertex_groups[name] = grouped_vertices;
}


vector<string> ConfigReader::ResolveVertexChoices(const vector<string>& raw_choices) const {
    vector<string> expanded_choices;
    std::unordered_set<string> active_groups;

    for (const auto& choice : raw_choices) {
        if (choice.empty() || choice == "0") {
            expanded_choices.push_back(choice);
            continue;
        }

        ResolveVertexChoiceRecursive(choice, vertex_groups, active_groups, expanded_choices);
    }

    return expanded_choices;
}


vector<DiagramSpecification> ConfigReader::ReadDiagramString(const string& diagram_string) const {
    const bool include_disconnected = ReadOptionalBool(
        diagram_string, "include_disconnected", false
    );
    const bool time_ordered = ReadOptionalBool(
        diagram_string, "time_ordered", false
    );
    if (time_ordered && FindAssignment(diagram_string, "H") != string::npos) {
        throw std::runtime_error(
            "Time-ordered diagrams must not specify a Hamiltonian vertex."
        );
    }
    const string H_raw = ReadRawValue(diagram_string, "H", time_ordered);
    vector<string> H_choices = ResolveVertexChoices(ParseVertexChoices(H_raw));
    if (time_ordered && H_choices.empty()) {
        H_choices.push_back("");
    }
    vector<string> out_choices = ResolveVertexChoices(ParseVertexChoices(ReadRawValue(diagram_string, "out", false)));
    string ampl_raw = ReadRawValue(diagram_string, "ampl", false);

    if (H_choices.empty() || out_choices.empty() || ampl_raw.empty()) {
        throw std::runtime_error("Malformed diagram string: missing required keys 'ampl', 'H', or 'out'.");
    }

    const auto FindVertex = [&](const string& name) -> const Vertex& {
        for (const auto& vertex : vertices) {
            if (vertex.GetName() == name) {
                return vertex;
            }
        }
        throw std::runtime_error("Unknown vertex in diagram definition: '" + name + "'.");
    };

    auto ParseAmplitudeAlternatives = [&](const string& raw_value, int max_product_order) {
        vector<string> raw_choices = ParseVertexChoices(raw_value);
        if (raw_choices.empty()) {
            return vector< vector<string> >{};
        }

        vector< vector<string> > alternatives;
        for (const auto& raw_choice : raw_choices) {
            // Resolve group aliases first. This allows definitions such as
            // vertices = [0, T2, T2*T2] and then ampl = Cluster.
            vector<string> resolved_choices = ResolveVertexChoices({raw_choice});

            for (const auto& resolved_choice : resolved_choices) {
                vector<string> product_factors = SplitProductFactors(resolved_choice);
                vector< vector<string> > expanded_products = { {} };
                for (const auto& factor : product_factors) {
                    vector< vector<string> > factor_options;
                    const auto exponential_it = exponential_operators.find(factor);
                    if (exponential_it != exponential_operators.end()) {
                        for (const auto& product : exponential_it->second.GetVertexProducts(max_product_order)) {
                            vector<string> product_names;
                            for (const auto& vertex : product) {
                                product_names.push_back(vertex.GetName());
                            }
                            factor_options.push_back(std::move(product_names));
                        }
                    }
                    else {
                        vector<string> resolved_factor = ResolveVertexChoices({factor});
                        if (resolved_factor.empty()) {
                            throw std::runtime_error("Malformed product expression: unresolved factor '" + factor + "'.");
                        }
                        for (const auto& name : resolved_factor) {
                            factor_options.push_back({name});
                        }
                    }

                    vector< vector<string> > updated_products;
                    for (const auto& product : expanded_products) {
                        for (const auto& factor_option : factor_options) {
                            vector<string> combined = product;
                            combined.insert(combined.end(), factor_option.begin(), factor_option.end());
                            updated_products.push_back(std::move(combined));
                        }
                    }
                    expanded_products = std::move(updated_products);
                }
                alternatives.insert(alternatives.end(), expanded_products.begin(), expanded_products.end());
            }
        }
        return alternatives;
    };

    vector<DiagramSpecification> expanded_diagrams;

    for (const auto& out_choice : out_choices) {
        for (const auto& H_choice : H_choices) {
            int max_product_order = 4;
            if (!H_choice.empty()) {
                const auto& hamiltonian = FindVertex(H_choice);
                max_product_order =
                    (hamiltonian.IsHVertex() && hamiltonian.GetNin() == 3 && hamiltonian.GetNout() == 3)
                    ? 6 : 4;
            }

            vector< vector< vector<string> > > amplitude_fields;
            vector< vector<string> > ampl_alternatives = ParseAmplitudeAlternatives(ampl_raw, max_product_order);
            if (ampl_alternatives.empty()) {
                throw std::runtime_error("Malformed diagram string: key 'ampl' is empty.");
            }
            amplitude_fields.push_back(ampl_alternatives);

            if (diagram_string.find("ampl_left") != string::npos) {
                vector< vector<string> > ampl_left_alternatives = ParseAmplitudeAlternatives(
                    ReadRawValue(diagram_string, "ampl_left", false), max_product_order
                );
                if (ampl_left_alternatives.empty()) {
                    throw std::runtime_error("Malformed diagram string: key 'ampl_left' is empty.");
                }
                amplitude_fields.push_back(ampl_left_alternatives);
            }

            vector< vector<string> > amplitude_sequences = { {} };
            for (const auto& field_alternatives : amplitude_fields) {
                vector< vector<string> > updated_sequences;
                for (const auto& base_seq : amplitude_sequences) {
                    for (const auto& alternative : field_alternatives) {
                        vector<string> combined = base_seq;
                        combined.insert(combined.end(), alternative.begin(), alternative.end());
                        updated_sequences.push_back(std::move(combined));
                    }
                }
                amplitude_sequences = std::move(updated_sequences);
            }

            for (const auto& amplitude_seq : amplitude_sequences) {
                vector<string> combination;
                combination.push_back(out_choice);
                combination.push_back(H_choice);
                combination.insert(combination.end(), amplitude_seq.begin(), amplitude_seq.end());

            std::unordered_map<string, int> requested_names;
            for (const auto& name : combination) {
                if (name.empty() || name == "0") {
                    continue;
                }
                requested_names[name] += 1;
            }

            vector<Vertex> diag_str;
            std::unordered_map<string, int> resolved_names;
            for (const auto& vtx : vertices) {
                auto it = requested_names.find(vtx.GetName());
                if (it == requested_names.end()) {
                    continue;
                }
                for (int k = 0; k < it->second; ++k) {
                    diag_str.push_back(vtx);
                }
                resolved_names[vtx.GetName()] = it->second;
            }

            for (const auto& requested : requested_names) {
                if (resolved_names.find(requested.first) == resolved_names.end()) {
                    throw std::runtime_error("Unknown vertex in diagram definition: '" + requested.first + "'.");
                }
            }

            expanded_diagrams.push_back({
                std::move(diag_str), include_disconnected, time_ordered
            });
            }
        }
    }

    return expanded_diagrams;

}
