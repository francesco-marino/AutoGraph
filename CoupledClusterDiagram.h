#pragma once

#include <memory>

#include "Diagram.h"
#include "DiagramManager.h"

using std::shared_ptr;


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
        
    protected:

        bool CheckIsValidDiagram() override;
        bool CheckIsConnected() override ;
    
        string GetExpressionFromWick() const;

        virtual string FindDiagramLatexExpression(bool show_ext=true) const override;

        void InitNull() override;
        
    };


class CoupledClusterDiagramManager : public DiagramManager {

    protected:

        shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const override;
        void PostProcessDiagrams() override {};
};
