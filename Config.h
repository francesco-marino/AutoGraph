#pragma once

#include <string>
#include <unordered_map>
#include <vector>

#include "CoupledClusterDiagram.h"
#include "Vertex.h"

using std::string;

// Command-line settings accepted by the AutoGraph executable.  Keeping this
// parser here makes Main.cpp responsible only for program orchestration.
struct ProgramOptions {
    string input_filename;
    string format = "latex";
    bool show_help = false;
    string error;
};

inline ProgramOptions ParseProgramOptions(int argc, char** argv) {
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

struct DiagramSpecification {
    vector<Vertex> vertices;
    bool include_disconnected = false;
};

class ConfigReader {

    public:
    
        ConfigReader() { SetFilename(); }
        ConfigReader(const string& filename_in) { SetFilename(filename_in); }
        ~ConfigReader() {} 

        void Read();
        vector<Vertex> GetVertices() const { return vertices; }
        vector<DiagramSpecification> GetDiagramStructs() const { return diagram_structs; }

    protected:
        string filename;
        string file_content;
        vector<Vertex> vertices;
        vector<DiagramSpecification> diagram_structs;
        std::unordered_map<string, vector<string>> vertex_groups;
        std::unordered_map<string, ExponentialOperator> exponential_operators;

        void SetFilename(const string& filename_in="Config.in") { filename = filename_in; }
    
    private:
        string ReadFullFile() const;
        vector<string> ReadVertices();
        Vertex ReadVertexString(const string& vertex_string) const;
        void ReadVertexGroupString(const string& vertex_string);
        void ReadExponentialOperators();
        
        vector<string> ReadDiagrams();
        vector<DiagramSpecification> ReadDiagramString(const string& diagram_string) const;
        vector<string> ResolveVertexChoices(const vector<string>& raw_choices) const;
        void ReadLegacyOptions();
};
