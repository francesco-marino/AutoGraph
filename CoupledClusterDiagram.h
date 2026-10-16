#pragma once

#include <memory>
#include <vector>

#include "DataStructures.h"
#include "Diagram.h"
#include "DiagramManager.h"

using std::shared_ptr;

// Supplies the vertex products that occur in a truncated exponential e^T.
// Vertices must be ordered by excitation level: T1, T2, ..., Tmax.
class ExponentialOperator {
    public:

        ExponentialOperator() = default;
        explicit ExponentialOperator(const vector<Vertex>& vertices);

        void SetVertices(const vector<Vertex>& vertices);
        void SetMaxNumber(int max_number);

        int GetMaxNumber() const { return max_number; }
        const vector<Vertex>& GetVertices() const { return vertices; }

        // Includes the empty product. max_number limits copies of the
        // highest-level supplied cluster vertex.
        // The default maximum product order is the two-body case.
        vector< vector<Vertex> > GetVertexProducts(int max_order=4) const;

    private:

        vector<Vertex> vertices;
        int max_level = 0;
        int max_number = 50;
};


// Coupled-cluster diagrams have the structure:
// <\Phi_I | (O e^{T})_C | \Phi_0 >
// or <\Phi_I | (H R)_C | \Phi_0 >
// where O is an operator (typically the Hamiltonian) and T is the cluster operator. 
// \Phi_I denotes the external state, which we parametrize with a virtual vertex. 
// The "C" subscript indicates that we only consider connected diagrams, namely,
// the amplitudes (T or R) must be connected to the Hamiltonian vertex. 
class CoupledClusterDiagram : public Diagram {
    // Represents a Coupled Cluster diagram with specific properties and methods

    public:

        CoupledClusterDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);

        string GetVertexString() const override;

        bool CanGenerateLatexExpr() const override { return true; }
        
    protected:

        bool CheckIsValidDiagram() override;
        bool CheckIsConnected() override ;
    
        int FindEquivalentAmplitudesFactor() const override;
        string GetExpressionFromWick() const;
        vector<int> GetWickVertexOrder() const override;
        string AssembleWickExpression() const;
        virtual string FindDiagramLatexExpression(bool show_ext=true) const override;
        string FindOptEinsumExpression(const string& storage_convention) const override;

        void InitNull() override;
        
};


class CoupledClusterDiagramManager : public DiagramManager {

    protected:

        shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const override;
        void PostProcessDiagrams() override {};

        bool CanVerticesConnect(int i, int j) const override;
        bool CheckVertices() const override;
};
