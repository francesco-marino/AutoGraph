#include "TimeOrderedDiagram.h"

#include <memory>
#include <stdexcept>

TimeOrderedDiagram::TimeOrderedDiagram(
    const IntMat& mat,
    const vector< shared_ptr<Vertex> >& vertices_in
) {
    Diagram::InitDiagram(mat, vertices_in);
    SetType("TimeOrdered");
}

string TimeOrderedDiagram::FindVertexSignature(int i) const {
    if (i < 0 || i >= GetNumberOfVertices()) {
        throw std::out_of_range("Vertex signature index is out of range.");
    }

    int nvertices = GetNumberOfVertices();

    // Rule: if i connects to j, and j>i, then it is a particle line.
    // If j<i, it is a hole line.
    // If a line connects to the virtual vertex, if present, it is "a" type.

    string bra_str = "";
    string ket_str = "";

    for (int j=0; j<nvertices; ++j) {

        bool is_a_type = false;
        if (HasVirtualVertex() && vertices[j]->IsVirtual() ) is_a_type = true;

        int i_to_j = this->adjacency_matrix.at(i, j);
        int j_to_i = this->adjacency_matrix.at(j, i);

        // Outgoing: bra
        if (i_to_j>0) {
            string ch;
            if (is_a_type) ch = "a";
            else if (j>i)  ch = "p";
            else if (j<i)  ch = "h";
            for (int ii=0; ii<i_to_j; ++ii) bra_str+=ch;
        }
        // Incoming: ket
        if (j_to_i>0) {
            string ch;
            if (is_a_type) ch = "a";
            else if (j>i)  ch = "p";
            else if (j<i)  ch = "h";
            for (int ii=0; ii<j_to_i; ++ii) ket_str+=ch;
        }

    }

    string mb_string = bra_str + "," + ket_str;
    return mb_string;
}

void TimeOrderedDiagram::BuildSignedVertices() {
    // Each enumerated candidate owns its adjacency matrix before Build() is
    // called. Replace vertices in that matrix order, so future signature
    // inference can use the corresponding row and column without changing
    // the topology or vertex ordering.
    for (int i = 0; i < GetNumberOfVertices(); ++i) {
        const string signature = FindVertexSignature(i);
        if (signature.empty()) {
            continue;
        }

        const shared_ptr<Vertex>& old_vertex = vertices[i];
        ReplaceVertex(i, old_vertex->SetMbSignature(signature));
    }
}

void TimeOrderedDiagram::Build() {
    BuildSignedVertices();
    Diagram::Build();
}

shared_ptr<Diagram> TimeOrderedDiagramManager::CreateDiagram(
    const IntMat& mat,
    const vector< shared_ptr<Vertex> >& vertices_in
) const {
    return std::make_shared<TimeOrderedDiagram>(mat, vertices_in);
}

bool TimeOrderedDiagramManager::CanVerticesConnect(int i, int j) const {
    return i != j;
}

bool TimeOrderedDiagramManager::CheckVertices() const {
    return !vertices.empty();
}
