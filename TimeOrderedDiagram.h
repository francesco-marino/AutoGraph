#pragma once

#include "Diagram.h"
#include "DiagramManager.h"

// This class subsumes the time-ordered ("vertical") topologies 
// relevant for both MBPT and self-energy diagrams.
// 
class TimeOrderedDiagram : public Diagram {

    public:

        TimeOrderedDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);
        void Build() override;
        bool CanGenerateLatexExpr() const override { return true; }

        string GetDiagramExpression(bool show_ext=false) const override;
        
        bool IsConjugateToDiag(const TimeOrderedDiagram& other);
        bool FindIfSelfConjugate() const;

        void SetEquivClass(int cl) { equiv_class = cl; }
        int GetEquivClass() const { return equiv_class; }
        void SetFeynmanClass(int cl) { feynman_class = cl; }
        int GetFeynmanClass() const { return feynman_class; }

    protected:

        bool is_dynamical;
        int equiv_class;
        int feynman_class;

        bool CheckIsValidDiagram() override;
        string FindDiagramLatexExpression(bool show_ext=true) const override;
        void PostProcess() override;

        void FindDenominators();
        bool IsLineVirtual(int line_num, const vector<Line> &lines) const;
        bool IsDynamical() const;
        bool IsFeynmanType() const;

        void FindSkeletonStructure();
        vector<int> FindSkeletonStructure(const IntMat& mat, bool upward_only=false) const;

        void InitNull() override;

    private:
        string FindVertexSignature(int i) const;
        void BuildSignedVertices();
        bool FindIfSelfConjugate(const IntMat& mat) const;
};


class TimeOrderedDiagramManager : public DiagramManager {

    public:
        void Build(bool only_connected=true, bool allow_self_loop=false) override;

        int GetNumberOfEquivClasses() const { return n_eqv_classes; }
        int GetNumberOfFeynmanClasses() const { return n_feynman_classes; }

    protected:

        int n_eqv_classes = 0;
        int n_feynman_classes = 0;

        shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const override; 
        bool CanVerticesConnect(int i, int j) const override;
        bool CheckVertices() const override;

        int FindEquivalentTimeOrderedDiagrams();
        int FindSpanningFeynmanDiagrams();

        void SortDiagrams() override;

};
