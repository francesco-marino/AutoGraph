#pragma once

#include <memory>
#include <vector>

#include "DataStructures.h"
#include "Diagram.h"
#include "DiagramManager.h"

using std::shared_ptr;

/**
 * Supply vertex products in a truncated exponential e^T.
 *
 * Vertices must be ordered by excitation level: T1, T2, ..., Tmax.
 */
class ExponentialOperator {
    public:

        ExponentialOperator() = default;
        explicit ExponentialOperator(const vector<Vertex>& vertices);

        /// Set the cluster vertices, ordered by increasing excitation level.
        void SetVertices(const vector<Vertex>& vertices);
        /// Cap the number of vertex products kept per expansion.
        void SetMaxNumber(int max_number);

        int GetMaxNumber() const { return max_number; }
        const vector<Vertex>& GetVertices() const { return vertices; }

        /** Return products through `max_order`, including the empty product. */
        vector< vector<Vertex> > GetVertexProducts(int max_order=4) const;

    private:

        vector<Vertex> vertices;
        int max_level = 0;
        int max_number = 50;
};


/**
 * Represent a connected coupled-cluster diagram.
 *
 * Supported forms include `<Phi_I | (O e^T)_C | Phi_0>` and
 * `<Phi_I | (H R)_C | Phi_0>`, with the external state represented by a
 * virtual vertex.
 */
class CoupledClusterDiagram : public Diagram {
    public:

        CoupledClusterDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);

        string GetVertexString() const override;

        bool CanGenerateLatexExpr() const override { return true; }
        
    protected:

        bool CheckIsValidDiagram() override;
        bool CheckIsConnected() override ;
        void PostProcess() override;
    
        vector<int> GetWickVertexOrder() const override;
        virtual string FindDiagramLatexExpression(bool show_ext=true) const override;
        string FindOptEinsumExpression(const string& storage_convention) const override;

        void InitNull() override;
        
};


/** Generate and format coupled-cluster diagrams. */
class CoupledClusterDiagramManager : public DiagramManager {

    protected:

        shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const override;

        bool CanVerticesConnect(int i, int j) const override;
        bool CheckVertices() const override;

    private:
        mutable vector<string> warned_hamiltonian_signatures;
};
