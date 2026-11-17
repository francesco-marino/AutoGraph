#pragma once

#include <armadillo>
#include <memory>
#include <vector>

#include "DataStructures.h"
#include "Diagram.h"
#include "Vertex.h"

using std::make_shared;
using std::shared_ptr;
using std::string;
using std::vector; 


/**
 * Own candidate adjacency matrices and valid diagrams for one diagram family.
 *
 * Subclasses provide family-specific factories and connection rules; callers
 * use the formatters to obtain complete output.
 */
class DiagramManager {

    public:

        DiagramManager();
        ~DiagramManager();

        /** Build all valid diagrams for the supplied vertices. */
        void Build(vector<Vertex> vertices_in, bool only_connected=true);
        virtual void Build(bool only_connected=true, bool allow_self_loop=false);

        void PrintAdjacencyMatrices() const;
        void PrintMatrices() const;
        void Print() const;
        /// Print a count of the generated diagrams and timing to stdout.
        void SummarizeDiagrams() const;

        /// Format every diagram as a LaTeX expression.
        virtual string GetLatexExpressions(bool show_ext=false) const;
        /// Format every diagram as a Python `opt_einsum` contraction.
        virtual string GetEinsumExpressions(const string& storage_convention="NuLattice") const;
        /// Format every diagram as AMC angular-momentum-coupling input.
        virtual string GetAmcExpressions() const;
        /// Collect the AMC terms and their vertices for every diagram.
        void CollectAmcTerms(vector<AmcTerm>& terms, vector<Vertex>& vertices) const;
        static string FormatAmcExpressions(
            const vector<AmcTerm>& terms, const vector<Vertex>& vertices
        );

        void Reset() { Cleanup(); }

        vector< shared_ptr<Vertex> >& GetVertices() { return vertices; }

        vector< shared_ptr<Diagram> >& GetDiagrams() { return diagrams; }
        shared_ptr<Diagram>& GetDiagram(int index) { return diagrams[index]; }
        int GetNumberOfDiagrams() const { return diagrams.size(); }
        double GetElapsedTime() const { return elapsed_time; }


    protected:

        double elapsed_time;

        vector< shared_ptr<Vertex> > vertices;
        vector< shared_ptr<Diagram> > diagrams;

        vector< vector<bool> > connection_allowed;

        void AssignVertices(const vector< shared_ptr<Vertex> >& vertices_in);
        void AssignVertices(const vector<Vertex>& vertices_in);

        vector<vector<int>> GeneratePossibleColumns(int col_num);
        void PushDiagram(const IntMat& mat, bool only_connected);

        /** Create a family-specific diagram instance. */
        virtual shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const = 0;

        void BuildAllowedConnections(bool allow_self_loop);
        /** Check whether two vertices can connect to each other. */
        virtual bool CanVerticesConnect(int i, int j) const = 0;
        /** Check whether the vertex configuration may produce diagrams. */
        virtual bool CheckVertices() const = 0;
        virtual void SortDiagrams() {};

        bool HasExternalVertex() const;

        virtual void Cleanup();
        void ResetVertices() { vertices.clear(); }
       
     private:

        void EnumerateDiagrams(
            bool only_connected=false, 
            bool allow_self_loop=false
            );

};
