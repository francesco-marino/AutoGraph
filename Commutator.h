#pragma once

#include <vector>

#include "Config.h"
#include "Vertex.h"

using std::vector;


/**
 * Product A*B of two normal-ordered operators.
 *
 * Holds the two operators and an optional output projection. Wiring:
 * Product/Commutator {} -> ConfigReader::ReadProductString/ReadCommutatorString ->
 * GetDiagramSpecifications() emits {out, A, B} specs (time_ordered=false) into
 * diagram_structs -> Main.cpp loop runs them on CoupledClusterDiagramManager
 * (include_disconnected sets the only_connected Build argument). The contraction
 * work is delegated to those classes, not reimplemented here.
 */
class OperatorProduct {

    public:

        OperatorProduct(const Vertex& A, const Vertex& B, bool include_disconnected = false);

        void SetOutput(const Vertex& output);
        bool HasOutput() const { return has_output; }

        /** Diagram specifications for A*B (one per output rank, or per explicit output). */
        vector<DiagramSpecification> GetDiagramSpecifications() const;

    protected:

        Vertex vertex_a, vertex_b;
        bool include_disconnected;
        bool has_output = false;
        Vertex output_vertex;
};


/** Commutator [A,B]: the operator product A*B restricted to its connected terms. */
class Commutator : public OperatorProduct {

    public:

        Commutator(const Vertex& A, const Vertex& B);
};
