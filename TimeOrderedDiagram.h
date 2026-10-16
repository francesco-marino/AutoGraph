#pragma once

#include "Diagram.h"
#include "DiagramManager.h"

// This class subsumes the time-ordered ("vertical") topologies 
// relevant for both MBPT and self-energy diagrams.
// 
class TimeOrderedDiagram : public Diagram {

    public:

        TimeOrderedDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);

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
