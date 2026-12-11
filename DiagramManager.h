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
        /**
         * Build all valid diagrams for the vertices already assigned: enumerate
         * every adjacency matrix allowed by the connection rules and keep the
         * valid diagrams. Records the elapsed time.
         */
        virtual void Build(bool only_connected=true, bool allow_self_loop=false);

        /// Print each diagram's adjacency matrix on one line.
        void PrintAdjacencyMatrices() const;
        /// Print each diagram's adjacency matrix as a numbered block.
        void PrintMatrices() const;
        /// Print a description of each diagram.
        void Print() const;
        /// Print the vertex list of each generated diagram to stdout.
        void SummarizeDiagrams() const;

        /// Format every diagram as a LaTeX expression.
        virtual string GetLatexExpressions(bool show_ext=false) const;
        /// Format every diagram as a Python `opt_einsum` contraction.
        virtual string GetEinsumExpressions(const string& storage_convention="NuLattice") const;
        /// Format every diagram as AMC angular-momentum-coupling input.
        virtual string GetAmcExpressions() const;
        /// Collect the AMC terms and their vertices for every diagram.
        void CollectAmcTerms(vector<AmcTerm>& terms, vector<Vertex>& vertices) const;
        /**
         * Format collected AMC terms as tensor declarations followed by one
         * equation per result tensor. Throws `std::invalid_argument` on
         * conflicting declarations or invalid identifiers.
         */
        static string FormatAmcExpressions(
            const vector<AmcTerm>& terms, const vector<Vertex>& vertices
        );

        /// Discard all vertices and diagrams so the manager can be reused.
        void Reset() { Cleanup(); }

        /// Return the vertices the diagrams are built from.
        vector< shared_ptr<Vertex> >& GetVertices() { return vertices; }

        /// Return the generated diagrams.
        vector< shared_ptr<Diagram> >& GetDiagrams() { return diagrams; }  // Unused: not called anywhere in AutoGraph.
        /// Return the diagram at `index`.
        shared_ptr<Diagram>& GetDiagram(int index) { return diagrams[index]; }
        /// Return the number of generated diagrams.
        int GetNumberOfDiagrams() const { return diagrams.size(); }
        /// Return the time spent in the last `Build`, in seconds.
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
