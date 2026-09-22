#pragma once

#include <string>
#include <unordered_map>

#include "CoupledClusterDiagram.h"
#include "Vertex.h"

using std::string;

class ConfigReader {

    public:
    
        ConfigReader() { SetFilename(); }
        ConfigReader(const string& filename_in) { SetFilename(filename_in); }
        ~ConfigReader() {} 

        void Read();
        vector<Vertex> GetVertices() const { return vertices; }
        vector< vector<Vertex> > GetDiagramStructs() const { return diagram_structs; }

        void GetOptions(bool &include_disconnected, bool &include_3n) const { 
            include_disconnected = this->include_disconnected; 
            include_3n = this->include_3n;
        }

    protected:
        string filename;
        string file_content;
        vector<Vertex> vertices;
        vector< vector<Vertex> > diagram_structs;
        std::unordered_map<string, vector<string>> vertex_groups;
        std::unordered_map<string, ExponentialOperator> exponential_operators;

        bool include_disconnected = false;
        bool include_3n = false;

        void SetFilename(const string& filename_in="Config.in") { filename = filename_in; }
    
    private:
        string ReadFullFile() const;
        vector<string> ReadVertices();
        Vertex ReadVertexString(const string& vertex_string) const;
        void ReadVertexGroupString(const string& vertex_string);
        void ReadExponentialOperators();
        
        vector<string> ReadDiagrams();
        vector< vector<Vertex> > ReadDiagramString(const string& diagram_string) const;
        vector<string> ResolveVertexChoices(const vector<string>& raw_choices) const;
        void ReadOptions();
};


bool Includes3BodyVertex(const vector<Vertex>& vertices);
