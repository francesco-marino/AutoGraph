#pragma once

#include <armadillo>
#include <memory>
#include <string>
#include <vector>

#include "Wick.h"
#include "Vertex.h"

using std::vector;
using std::string;
using std::shared_ptr;

typedef arma::Mat<int> IntMat;
typedef arma::Row<int> IntRow;

const vector<int> factorials = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800}; // Precomputed factorials for symmetry factor calculation

// Base representation of one directed contraction graph.  Derived diagram
// types implement validity, connectivity, and rendering rules while this
// class owns graph construction and common Wick-expression plumbing.
class Diagram {

    public:

        Diagram();
        Diagram(const IntMat& mat);
        Diagram(const IntMat& mat, const vector<Vertex>& vertices_in);
        Diagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);

        ~Diagram() { Cleanup(); }

        virtual void Build() { this->Build(adjacency_matrix); }
        void Build(const IntMat& mat);


        // Recompute all derived graph and Wick state after vertices or the
        // adjacency matrix have been supplied.
        virtual void Process();
        virtual bool CanGenerateLatexExpr() const { return false; }
        
        // Render this diagram in the requested symbolic representation.
        string GetDiagramExpression(bool show_ext=false) const;
        string GetEinsumExpression(const string& storage_convention="NuLattice") const;
        bool GetAmcTerm(AmcTerm& term) const;
        
        IntMat GetAdjacencyMatrix() const { return adjacency_matrix; }
        string GetAdjacencyMatrixString() const;

        void SetVertices(const vector<Vertex>& vertices_in);
        void SetVertices(const vector< shared_ptr<Vertex> >& vertices_in);
        // Replace one vertex with an independent copy; call Build/Process to
        // refresh adjacency-dependent state after replacement.
        void ReplaceVertex(int i, shared_ptr<Vertex> new_vert);
        const vector< shared_ptr<Vertex> >& GetVertices() const { return vertices; }

        int GetNumberOfVertices() const { return vertices.size(); }
        int GetPerturbativeOrder() const; 

        bool HasHVertex() const { return has_Hvertex; }
        bool HasVirtualVertex() const { return has_virtual_vertex; }
        
        int GetHVertexPosition() const { return pos_Hvertex; }
        int GetVirtualVertexPosition() const { return pos_virtual_vertex; }

        void SetWantConnected(bool want) { this->want_connected = want; }
        bool GetWantConnected() const { return want_connected; }

        
        bool IsConnected() const { return is_connected; }
        bool IsBuilt() const { return built; }
        bool IsValid() const { return is_valid; }
        vector<int> GetSkeletonStructure() const { return skeleton_structure; }

        void SetType(const string& type) { this->type = type; }
        string GetType() const { return type; }

        void SetIdentifier(int id) { this->identifier = id; }
        int GetIdentifier() const { return identifier; }

        void SetName(const string& name) { this->name = name; }
        string GetName() const { return name; }

        virtual string PrintStructure() const;
        virtual void Print() const;
        void PrintMat() const { adjacency_matrix.print(); }

        int GetNumberOfLoops() const { return nloops; }
        int GetSymmetryFactor() const { return symmetry_factor; }

        virtual string GetVertexString() const;
        virtual int CountLoops() const { return 0; } // Placeholder for loop counting

        virtual void Cleanup() ;

    protected:

        vector< shared_ptr<Vertex> > vertices;
        IntMat adjacency_matrix;
        vector<int> skeleton_structure;
        vector< vector<int> > equivalent_vertices;
        bool want_connected;
        string diagram_expression;
        shared_ptr<Wick> wick;
        
        string name;
        int identifier;
        bool is_connected;
        bool is_valid;

        bool has_virtual_vertex;
        bool has_Hvertex;
        int pos_Hvertex;
        int pos_virtual_vertex;

        int nloops;
        int symmetry_factor;
        int eqv_indeces_factor;
        
        string type;
        bool built;

        int ntasks, rank;

        // Extension hooks for a new diagram family or output representation.
        virtual string FindDiagramLatexExpression(bool show_ext=false) const {return "";};
        virtual string FindOptEinsumExpression(const string& storage_convention) const {return "";};
        bool FindAmcTerm(AmcTerm& term) const;

        // Build the Wick operator strings from vertices and contract them
        // according to the adjacency matrix. Diagram families may customize
        // only the cluster order used for the contraction.
        bool ComputeWickContraction() const;
        virtual vector<int> GetWickVertexOrder() const;

        // These two methods get overridden in derived classes.
        virtual bool CheckIsValidDiagram() { return true; } // Basic validity check
        virtual bool CheckIsConnected();

        virtual int FindInternalLinesFactor() const;
        virtual int FindEquivalentAmplitudesFactor() const;
        string GetSymmetryFactorString() const;

        void FindSkeletonStructure() { skeleton_structure = FindSkeletonStructure(adjacency_matrix);  }
        virtual vector<int> FindSkeletonStructure(const IntMat& mat) const { return {13,12}; }; // Placeholder for skeleton structure extraction

        virtual vector< vector<int> > FindEquivalentAmplitudes();
        virtual void InitNull();

        void InitDiagram(const IntMat& mat);
        void InitDiagram(const IntMat& mat, const vector<Vertex>& vertices_in);
        void InitDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);
        
    private:

        void BuildFromAdjacencyMatrix(const IntMat& mat);
        bool IsAdjacencyMatrixConnected(const IntMat &adj);
};
