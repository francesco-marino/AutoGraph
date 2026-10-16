#pragma once

#include <armadillo>
#include <memory>
#include <vector>

#include "DataStructures.h"
#include "Diagram.h"
#include "Parallel.h"
#include "Vertex.h"

using std::make_shared;
using std::shared_ptr;
using std::string;
using std::vector; 


// Owns the candidate adjacency matrices and the valid Diagram instances for a
// particular diagram family.  Subclasses provide the family-specific factory
// and connection rules; callers use the formatters to obtain complete output.
class DiagramManager {

    public:

        DiagramManager();
        ~DiagramManager();

        // Build all valid diagrams for the supplied vertices.  Implement a new
        // family by overriding the protected factory and validation hooks.
        void Build(vector<Vertex> vertices_in, bool only_connected=true);
        virtual void Build(bool only_connected=true, bool allow_self_loop=false);


        void PrintAdjacencyMatrices() const;
        void PrintMatrices() const;
        void Print() const;
        void SummarizeDiagrams() const;
        // Aggregate every generated diagram in one output representation.
        virtual string GetLatexExpressions(bool show_ext=false) const;
        virtual string GetEinsumExpressions(const string& storage_convention="NuLattice") const;
        virtual string GetAmcExpressions() const;
        void CollectAmcTerms(vector<AmcTerm>& terms, vector<Vertex>& vertices) const;
        static string FormatAmcExpressions(
            const vector<AmcTerm>& terms, const vector<Vertex>& vertices
        );

        void Reset() { Cleanup(); }

        vector<IntMat> GetAdjacencyMatrices() const { return adjacency_matrices; }
        vector< shared_ptr<Vertex> >& GetVertices() { return vertices; }

        vector< shared_ptr<Diagram> >& GetDiagrams() { return diagrams; }
        shared_ptr<Diagram>& GetDiagram(int index) { return diagrams[index]; }
        int GetNumberOfDiagrams() const { return diagrams.size(); }
        double GetElapsedTime() const { return elapsed_time; }


    protected:

        int rank, ntasks;
        double elapsed_time;

        vector< shared_ptr<Vertex> > vertices;
        vector< shared_ptr<Diagram> > diagrams;
        vector<IntMat> adjacency_matrices;

        vector< vector<bool> > connection_allowed;

        void AssignVertices(const vector< shared_ptr<Vertex> >& vertices_in);
        void AssignVertices(const vector<Vertex>& vertices_in);

        vector<vector<int>> GeneratePossibleColumns(int col_num);
        void PushDiagram(const IntMat& mat, bool only_connected);

        // Factory method to create family-specific Diagram instances.
        virtual shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const = 0;

        void BuildAllowedConnections(bool allow_self_loop);
        virtual bool CanVerticesConnect(int i, int j) const = 0;
        virtual bool CheckVertices() const = 0;
        virtual void PostProcessDiagrams() = 0; // TODO HERE Change name

        virtual void Cleanup();
        void ResetVertices() { vertices.clear(); }
       
     private:

        void EnumerateDiagrams(
            bool only_connected=false, 
            bool allow_self_loop=false
            );

};
