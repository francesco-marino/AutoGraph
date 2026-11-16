#include <utility>

#include "Commutator.h"
#include "Diagram.h"


OperatorProduct::OperatorProduct(const Vertex& A, const Vertex& B, bool include_disconnected)
    : vertex_a(A), vertex_b(B), include_disconnected(include_disconnected) {}

/** Fix the output projection explicitly, disabling automatic rank enumeration. */
void OperatorProduct::SetOutput(const Vertex& output) {
    output_vertex = output;
    has_output = true;
}

/** Assemble {output, A, B} specifications, delegating output enumeration to Diagram. */
vector<DiagramSpecification> OperatorProduct::GetDiagramSpecifications() const {
    vector<Vertex> outputs;
    if (has_output) {
        outputs.push_back(output_vertex);
    }
    else {
        Diagram diagram;
        diagram.SetVertices(vector<Vertex>{vertex_a, vertex_b});
        outputs = diagram.EnumerateOutputVertices(vertex_a, vertex_b);
    }

    vector<DiagramSpecification> specs;
    for (const auto& output : outputs) {
        DiagramSpecification spec;
        spec.vertices = {output, vertex_a, vertex_b};
        spec.include_disconnected = include_disconnected;
        spec.time_ordered = false;
        specs.push_back(std::move(spec));
    }
    return specs;
}

Commutator::Commutator(const Vertex& A, const Vertex& B)
    : OperatorProduct(A, B, false) {}
