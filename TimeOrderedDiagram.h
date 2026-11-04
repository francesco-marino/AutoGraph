#pragma once

#include <map>

#include "Diagram.h"
#include "DiagramManager.h"

/** Represent a time-ordered topology used by MBPT and self-energy diagrams. */
class TimeOrderedDiagram : public Diagram {

    public:

        TimeOrderedDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);
        void Build() override;
        bool CanGenerateLatexExpr() const override { return true; }

        bool IsConjugateToDiag(const TimeOrderedDiagram& other);
        bool FindIfSelfConjugate() const;
        IntMat FindSpanningFeynmanDiagram(const vector<vector<int>>& orders = {}) const;

        void SetEquivClass(int cl) { equiv_class = cl; }
        int GetEquivClass() const { return equiv_class; }

        void SetFeynmanClass(int cl) { feynman_class = cl; }
        int GetFeynmanClass() const { return feynman_class; }

        void SetSelfConjugate(bool val) { self_conjugate = val; }
        bool GetSelfConjugate() const { return self_conjugate; }

        const DiagStats& GetDiagStats() const { return wick->GetDiagStats(); }

    protected:

        int equiv_class;
        int feynman_class;
        bool self_conjugate;

        bool CheckIsValidDiagram() override;
        string FindDiagramLatexExpression(bool show_ext=true) const override;
        void PostProcess() override;

        const vector<int>& GetDenominatorDirections() const {
            return wick->GetDenominatorDirections();
        }

        void FindSkeletonStructure();
        vector<int> FindSkeletonStructure(const IntMat& mat, bool upward_only=false) const;
        vector<vector<int>> GenerateFeynmanOrders() const;

        void InitNull() override;

    private:
        string FindVertexSignature(int i) const;
        void BuildSignedVertices();
        bool FindIfSelfConjugate(const IntMat& mat) const;

        friend class TimeOrderedDiagramManager;
};


/** Generate, classify, and format time-ordered diagrams. */
class TimeOrderedDiagramManager : public DiagramManager {

    public:
        void Build(bool only_connected=true, bool allow_self_loop=false) override;

        int GetNumberOfEquivClasses() const { return n_eqv_classes; }
        int GetNumberOfFeynmanClasses() const { return n_feynman_classes; }
        const std::map<int, IntMat>& GetFeynmanTopologies() const { return feynman_topologies; }

        string GetLatexExpressions(bool show_ext=false) const override;

    protected:

        int n_eqv_classes = 0;
        int n_feynman_classes = 0;
        std::map<int, IntMat> feynman_topologies;

        static shared_ptr<TimeOrderedDiagram> CastToTImeOrdered(const shared_ptr<Diagram>& diagram) {
            return std::static_pointer_cast<TimeOrderedDiagram>(diagram);
        }

        shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const override; 
        bool CanVerticesConnect(int i, int j) const override;
        bool CheckVertices() const override;
        string FormatDiagramStatistics(
            const vector<shared_ptr<TimeOrderedDiagram>>& emitted) const;

        int FindEquivalentTimeOrderedDiagrams();
        int FindSpanningFeynmanDiagrams();

        void SortDiagrams() override;
        void Cleanup() override;

};
