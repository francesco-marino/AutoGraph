#pragma once

#include <armadillo>
#include <memory>
#include <string>
#include <vector>

#include "Vertex.h"
#include "Wick.h"

using std::vector;
using std::string;
using std::shared_ptr;

typedef arma::Mat<int> IntMat;
typedef arma::Row<int> IntRow;

/// Factorials 0! to 10!, used for symmetry factors.
const vector<int> factorials = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800};

/**
 * Base representation of one directed contraction graph.
 *
 * Derived diagram types implement validity, connectivity, and rendering rules
 * while this class owns graph construction and common Wick-expression logic.
 */
class Diagram {

    public:

        /// Create an empty diagram.
        Diagram();
        /// Create a diagram from an adjacency matrix; vertices are set later.
        Diagram(const IntMat& mat);  // Unused: declared but not defined.
        /// Create a diagram from an adjacency matrix and copies of the vertices.
        Diagram(const IntMat& mat, const vector<Vertex>& vertices_in);  // Unused: declared but not defined.
        /// Create a diagram from an adjacency matrix and shared vertices.
        Diagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);

        ~Diagram() { Cleanup(); }

        /// Build the diagram from its stored adjacency matrix.
        virtual void Build() { this->Build(adjacency_matrix); }
        /**
         * Build the diagram from `mat`: check validity and connectivity, run the
         * Wick contraction, then let the derived type post-process it (for
         * example, compute the symmetry factor).
         */
        void Build(const IntMat& mat);

        /// Return whether this diagram type can render symbolic expressions.
        virtual bool CanGenerateLatexExpr() const { return false; }

        /** Render this diagram as a LaTeX expression; `show_ext` includes the external indices. */
        virtual string GetDiagramExpression(bool show_ext=false) const;
        /// Render this diagram as a Python `opt_einsum` contraction for the given tensor-storage convention.
        string GetEinsumExpression(const string& storage_convention="NuLattice") const;
        /// Fill `term` with this diagram's AMC equation term; returns false if there is none.
        bool GetAmcTerm(AmcTerm& term) const;

        /// Return the adjacency matrix: entry (i, j) counts the lines leaving vertex i (creation operators) and entering vertex j (annihilation operators).
        IntMat GetAdjacencyMatrix() const { return adjacency_matrix; }
        /// Return the adjacency matrix on one line, rows separated by semicolons.
        string GetAdjacencyMatrixString() const;

        /// Set the vertices from copies.
        void SetVertices(const vector<Vertex>& vertices_in);
        /// Set the vertices from shared pointers.
        void SetVertices(const vector< shared_ptr<Vertex> >& vertices_in);
        /// Replace vertex `i` with an independent copy of `new_vert`; rebuild afterwards.
        void ReplaceVertex(int i, shared_ptr<Vertex> new_vert);
        /// Return the vertices, in adjacency-matrix order.
        const vector< shared_ptr<Vertex> >& GetVertices() const { return vertices; }

        /// Return the number of vertices, including the external one.
        int GetNumberOfVertices() const { return vertices.size(); }
        /// Return the number of vertices other than the external one.
        int GetPerturbativeOrder() const;

        /// Return whether the diagram contains a Hamiltonian vertex.
        bool HasHVertex() const { return has_Hvertex; }
        /// Return whether the diagram contains a virtual (external) vertex.
        bool HasVirtualVertex() const { return has_virtual_vertex; }

        /// Return the index of the Hamiltonian vertex.
        int GetHVertexPosition() const { return pos_Hvertex; }
        /// Return the index of the virtual (external) vertex.
        int GetVirtualVertexPosition() const { return pos_virtual_vertex; }

        /// Request that only connected diagrams count as valid.
        void SetWantConnected(bool want) { this->want_connected = want; }
        /// Return whether only connected diagrams count as valid.
        bool GetWantConnected() const { return want_connected; }

        /// Return whether the diagram is connected.
        bool IsConnected() const { return is_connected; }
        /// Return whether `Build` has run.
        bool IsBuilt() const { return built; }
        /// Return whether the diagram passed all validity checks.
        bool IsValid() const { return is_valid; }
        /// Return the skeleton structure used to classify time-ordered diagrams.
        vector<int> GetSkeletonStructure() const { return skeleton_structure; }  // Unused: not called anywhere in AutoGraph.
        /// Return whether the diagram is invalid or renders to an empty expression.
        bool HasEmptyExpression() const;

        /// Set the diagram type label (e.g. `CC` or `TimeOrdered`) here and in the Wick engine.
        void SetDiagramType(const string& diag_type);
        /// Return the diagram type label.
        string GetDiagramType() const { return diag_type; }

        /// Set a numeric identifier.
        void SetIdentifier(int id) { this->identifier = id; }
        /// Return the numeric identifier.
        int GetIdentifier() const { return identifier; }

        /// Set the diagram name.
        void SetName(const string& name) { this->name = name; }
        /// Return the diagram name.
        string GetName() const { return name; }

        /// Return one `A -- n -- B` line per connected vertex pair.
        virtual string PrintStructure() const;
        /// Print a description of the diagram to stdout.
        virtual void Print() const;
        /// Print the adjacency matrix to stdout.
        void PrintMat() const { adjacency_matrix.print(); }  // Development: diagnostic helper, not called in the main workflow.

        /// Return the symmetry factor that divides the diagram's expression.
        int GetSymmetryFactor() const { return symmetry_factor; }

        /// Return the vertex names as `{A, B, ...}`.
        virtual string GetVertexString() const;
        /// Release the vertices, Wick engine, and adjacency matrix.
        virtual void Cleanup() ;

    protected:

        vector< shared_ptr<Vertex> > vertices;
        IntMat adjacency_matrix;
        vector<int> skeleton_structure;
        vector< vector<int> > equivalent_vertices;
        bool want_connected;
        string diagram_expression;
        shared_ptr<Wick> wick;
        vector<string> energy_denominators;
        
        string name;
        int identifier;
        bool is_connected;
        bool is_valid;

        bool has_virtual_vertex;
        bool has_Hvertex;
        int pos_Hvertex;
        int pos_virtual_vertex;

        int symmetry_factor;
        int eqv_indeces_factor;
        
        string diag_type;
        bool built;

        // Extension hooks for a new diagram family or output representation.
        virtual string FindDiagramLatexExpression(bool show_ext=false) const {return "";};
        virtual string FindOptEinsumExpression(const string& storage_convention) const {return "";};
        bool FindAmcTerm(AmcTerm& term) const;

        /** Build the Wick operator strings and contract them using the adjacency matrix. */
        bool ComputeWickContraction() const;
        string AssembleWickLatexExpression(bool show_external, int denominator_sign = 1) const;
        virtual vector<int> GetWickVertexOrder() const;

        // These two methods get overridden in derived classes.
        virtual bool CheckIsValidDiagram() { return true; } // Basic validity check
        virtual bool CheckIsConnected();
        virtual void PostProcess();

        virtual int FindInternalLinesFactor() const;
        int FindEquivalentAmplitudesFactor() const;
        string GetSymmetryFactorString() const;

        bool AreVerticesConnected(int i, int j) const;
        vector<int> GetExternalSignature() const;

        vector< vector<int> > FindEquivalentAmplitudes();
        virtual void InitNull();

        void InitDiagram(const IntMat& mat);
        void InitDiagram(const IntMat& mat, const vector<Vertex>& vertices_in);
        void InitDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);
        
    private:

        void BuildFromAdjacencyMatrix(const IntMat& mat);
        bool IsAdjacencyMatrixConnected(const IntMat &adj);
};
