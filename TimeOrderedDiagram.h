#pragma once

#include "Diagram.h"
#include "DiagramManager.h"

// This class subsumes the time-ordered ("vertical") topologies 
// relevant for both MBPT and self-energy diagrams.
// 
class TimeOrderedDiagram : public Diagram {

    public:

        TimeOrderedDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);

        // Return the inferred many-body string for vertex i.  Signature
        // inference from the time ordering is not implemented yet.
        string FindVertexSignature(int i) const;

        // Replace vertices for which FindVertexSignature supplies a
        // non-empty signature, preserving their non-signature metadata.
        void BuildSignedVertices();

        // Signatures depend on the candidate adjacency matrix, which is
        // already installed by the constructor before DiagramManager calls
        // this hook.
        void Build() override;

        // Uses Diagram's input-order Wick contraction. Time-ordering rules and
        // energy denominators will be added by a later expression stage.
        bool CanGenerateLatexExpr() const override { return true; }
        
    protected:

            
};


class TimeOrderedDiagramManager : public DiagramManager {

    protected:

        shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const override;
        void PostProcessDiagrams() override {};

        bool CanVerticesConnect(int i, int j) const override;
        bool CheckVertices() const override;
};
