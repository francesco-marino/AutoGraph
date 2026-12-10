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

        /// Create an empty operator; it yields no products.
        ExponentialOperator() = default;
        /// Create an operator from cluster vertices ordered by increasing excitation level.
        explicit ExponentialOperator(const vector<Vertex>& vertices);

        /// Set the cluster vertices, ordered by increasing excitation level.
        void SetVertices(const vector<Vertex>& vertices);
        /**
         * Cap the number of copies of the last (highest-level) vertex in each
         * product. Throws `std::runtime_error` if negative. Default 50.
         */
        void SetMaxNumber(int max_number);

        /// Return the cap on copies of the last vertex per product.
        int GetMaxNumber() const { return max_number; }
        /// Return the cluster vertices.
        const vector<Vertex>& GetVertices() const { return vertices; }

        /**
         * Return every product of the cluster vertices with 0 to `max_order`
         * factors, including the empty product, in order of increasing length.
         */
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

        /// Create a diagram from an adjacency matrix and its vertices.
        CoupledClusterDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);

        /// Return the vertex names as `{H, T, ...} -> X`, where `X` is the external vertex or `0`.
        string GetVertexString() const override;

        /// Coupled-cluster diagrams always support LaTeX output.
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


/**
 * Generate and format coupled-cluster diagrams.
 *
 * Each vertex set needs exactly one Hamiltonian vertex and at most one
 * external vertex. Amplitudes may not connect directly to each other.
 */
class CoupledClusterDiagramManager : public DiagramManager {

    protected:

        shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const override;

        bool CanVerticesConnect(int i, int j) const override;
        bool CheckVertices() const override;

    private:
        mutable vector<string> warned_hamiltonian_signatures;
};
