#pragma once

#include <string>
#include <unordered_map>
#include <vector>

#include "CoupledClusterDiagram.h"
#include "Vertex.h"

using std::string;

/// Command-line settings accepted by the AutoGraph executable.
struct ProgramOptions {
    string input_filename;
    string format = "latex";
    bool show_help = false;
    string error;
    static ProgramOptions Parse(int argc, char** argv);
    bool PrintHelp() const;
};

/// Parsed vertices and options for one requested family of diagrams.
struct DiagramSpecification {
    vector<Vertex> vertices;
    bool include_disconnected = false;
    bool time_ordered = false;
};

/** Read AutoGraph vertex and diagram specifications from an input file. */
class ConfigReader {

    public:
    
        ConfigReader() { SetFilename(); }
        ConfigReader(const string& filename_in) { SetFilename(filename_in); }
        ~ConfigReader() {} 

        /** Parse the configured input file. */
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

        vector<string> ReadNamedBlocks(const string& start_str) const;
        vector<string> ReadProducts() const;
        vector<string> ReadCommutators() const;
        vector<DiagramSpecification> ReadProductString(const string& product_string) const;
        vector<DiagramSpecification> ReadCommutatorString(const string& commutator_string) const;
        vector<string> ResolveVertexChoices(const vector<string>& raw_choices) const;
        void ReadLegacyOptions();
};
