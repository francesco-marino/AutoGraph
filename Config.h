#pragma once

#include <string>
#include <unordered_map>
#include <vector>

#include "CoupledClusterDiagram.h"
#include "Vertex.h"

using std::string;

/// Command-line settings accepted by the AutoGraph executable.
struct ProgramOptions {
    /// Path of the input file (the single positional argument).
    string input_filename;
    /// Output format: `latex` (default), `einsum`, or `amc`.
    string format = "latex";
    /// Whether `--help` or `-h` was given.
    bool show_help = false;
    /// Description of the first command-line error; empty when parsing succeeded.
    string error;
    /// Parse command-line arguments into program options.
    static ProgramOptions Parse(int argc, char** argv);
    /// Print the usage summary and report whether help was requested.
    bool PrintHelp() const;
};

/**
 * Parsed vertices and options for one requested family of diagrams.
 *
 * A single `Diagram` input block expands into one specification per
 * combination of its `out`, `H`, and `ampl` alternatives.
 */
struct DiagramSpecification {
    /// Vertices of the family: external vertex, Hamiltonian, and amplitudes.
    vector<Vertex> vertices;
    /// Keep disconnected diagrams (`include_disconnected = true`).
    bool include_disconnected = false;
    /// Generate time-ordered instead of coupled-cluster diagrams.
    bool time_ordered = false;
};

/**
 * Read AutoGraph vertex and diagram specifications from an input file.
 *
 * The input syntax is described in the "Input files" page of the
 * documentation (docs/input.rst).
 */
class ConfigReader {

    public:

        /// Create a reader for the default file name `Config.in`.
        ConfigReader() { SetFilename(); }
        /// Create a reader for the given input file.
        ConfigReader(const string& filename_in) { SetFilename(filename_in); }
        ~ConfigReader() {}

        /**
         * Parse the input file: vertices and vertex groups, exponential
         * operators, and diagram blocks. Throws `std::runtime_error` on
         * malformed input.
         */
        void Read();
        /// Return the vertices parsed from the input file.
        vector<Vertex> GetVertices() const { return vertices; }
        /// Return the diagram specifications parsed from the input file.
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
