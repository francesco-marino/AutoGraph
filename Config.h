#pragma once

#include <string>
#include <unordered_map>

#include "CoupledClusterDiagram.h"
#include "Vertex.h"

using std::string;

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

        void GetOptions(bool &include_3n) const {
            include_3n = this->include_3n;
        }

    protected:
        string filename;
        string file_content;
        vector<Vertex> vertices;
        vector<DiagramSpecification> diagram_structs;
        std::unordered_map<string, vector<string>> vertex_groups;
        std::unordered_map<string, ExponentialOperator> exponential_operators;

        bool include_3n = false;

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
        void ReadOptions();
};


bool Includes3BodyVertex(const vector<Vertex>& vertices);
