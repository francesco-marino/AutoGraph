#pragma once

#include <map>

#include "Diagram.h"
#include "DiagramManager.h"

/** Represent a time-ordered topology used by MBPT and self-energy diagrams. */
class TimeOrderedDiagram : public Diagram {

    public:

        /// Create a diagram from an adjacency matrix and its vertices, listed in time order.
        TimeOrderedDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in);
        /**
         * Label each line from the time order of its ends (a particle when it
         * runs to a later vertex, a hole when it runs to an earlier one, generic
         * at the external vertex), then build the diagram.
         */
        void Build() override;
        /// Time-ordered diagrams always support LaTeX output.
        bool CanGenerateLatexExpr() const override { return true; }

        /**
         * Return the Feynman (time-unordered) topology of this diagram: the
         * smallest adjacency matrix, compared entry by entry, over the vertex
         * orderings in `orders` (generated when empty). Diagrams that differ
         * only in time ordering share this topology.
         */
        IntMat FindSpanningFeynmanDiagram(const vector<vector<int>>& orders = {}) const;

        /// Set the index of the Feynman topology this diagram belongs to.
        void SetFeynmanClass(int cl) { feynman_class = cl; }
        /// Return the index of the Feynman topology this diagram belongs to.
        int GetFeynmanClass() const { return feynman_class; }

        /// Return the energy-denominator and time-ordering statistics.
        const DiagStats& GetDiagStats() const { return wick->GetDiagStats(); }

    protected:

        int feynman_class;

        bool CheckIsValidDiagram() override;
        string FindDiagramLatexExpression(bool show_ext=true) const override;
        void PostProcess() override;

        void FindSkeletonStructure();
        vector<int> FindSkeletonStructure(const IntMat& mat, bool upward_only=false) const;
        vector<vector<int>> GenerateFeynmanOrders() const;

        void InitNull() override;

    private:
        string FindVertexSignature(int i) const;
        void BuildSignedVertices();

        friend class TimeOrderedDiagramManager;
};


/**
 * Generate, classify, and format time-ordered diagrams.
 *
 * With an external vertex (e.g. a self-energy), diagrams are grouped by the
 * Feynman topology they belong to and sorted by that class.
 */
class TimeOrderedDiagramManager : public DiagramManager {

    public:
        /// Generate the diagrams and, if there is an external vertex, group them by Feynman topology.
        void Build(bool only_connected=true, bool allow_self_loop=false) override;

        /// Return the number of distinct Feynman topologies found.
        int GetNumberOfFeynmanClasses() const { return n_feynman_classes; }  // Unused: not called anywhere in AutoGraph.
        /// Return the Feynman topologies keyed by their class index.
        const std::map<int, IntMat>& GetFeynmanTopologies() const { return feynman_topologies; }  // Unused: not called anywhere in AutoGraph.

        /// Format every diagram as LaTeX, grouped by Feynman topology when topologies were found.
        string GetLatexExpressions(bool show_ext=false) const override;

    protected:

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

        int FindSpanningFeynmanDiagrams();

        void SortDiagrams() override;
        void Cleanup() override;

};
