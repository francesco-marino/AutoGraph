#include "TimeOrderedDiagram.h"

#include <algorithm>
#include <memory>
#include <stdexcept>

using std::sort;

TimeOrderedDiagram::TimeOrderedDiagram(
    const IntMat& mat,
    const vector< shared_ptr<Vertex> >& vertices_in
) {
    Diagram::InitDiagram(mat, vertices_in);
    SetDiagramType("TimeOrdered");
}


// Find many-body signature of a vertex within the time-ordered diagram. 
string TimeOrderedDiagram::FindVertexSignature(int i) const {
    
    int nvertices = GetNumberOfVertices();
    if (i<0 || i >=nvertices) {
        throw std::out_of_range("Vertex signature index is out of range.");
    }

    // Rule: if i connects to j, and j>i, then it is a particle line.
    // If j<i, it is a hole line.
    // If a line connects to the virtual vertex, if present, it is "a" type.

    string bra_str = "";
    string ket_str = "";

    for (int j=0; j<nvertices; ++j) {

        const bool is_a_type = vertices[i]->IsVirtual() || vertices[j]->IsVirtual();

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
            else if (j>i)  ch = "h";
            else if (j<i)  ch = "p";
            for (int ii=0; ii<j_to_i; ++ii) ket_str+=ch;
        }

    }

    string mb_string = bra_str + "," + ket_str;
    return mb_string;
}


void TimeOrderedDiagram::PostProcess() {
    Diagram::PostProcess();
    FindSkeletonStructure();
    this->symmetry_factor  = this->FindInternalLinesFactor();
    this->FindDenominators();
}


// Determine energy denominators
void TimeOrderedDiagram::FindDenominators() {

    energy_denominators.clear();
    vector<int> internal_vertices;

    for (int i = 0; i < GetNumberOfVertices(); ++i) {   // Prepare internal vertices
        if (!vertices[i]->IsVirtual()) internal_vertices.push_back(i);
    }
    if (internal_vertices.size() < 2) return;

    const vector<Line> lines = wick->GetLines();
    // The algorithm works as follows. We draw imaginary horizontal lines
    // between pairs of consecutive vertices and search for lines that go through the horizontal cuts.
    // Ordinary cuts use reciprocal epsilon; virtual-line cuts use energy Delta.
    for (int cut = 0; cut + 1 < internal_vertices.size(); ++cut) {

        // Each cut follows an internal vertex; cut indices exclude virtual vertices.
        const int cut_position = internal_vertices[cut];
        string denom_up, denom_down;
        int omega_count = 0;
        int virtual_crossings = 0;

        // Iterate over all lines.
        for (int il = 0; il < lines.size(); ++il) {
            const Line& line = lines[il];
            const int initial = line.GetInitialVertex();
            const int final   = line.GetFinalVertex();

            // Example: particle line with initial=1, final=4. Then the line will contribute to
            // denoms 1, 2 and 3.
            if (std::min(initial, final) > cut_position ||
                std::max(initial, final) <= cut_position) continue;

            const bool upward = (final > initial);
            if (IsLineVirtual(il, lines)) {     // Treat external lines separately
                ++virtual_crossings;
                omega_count += upward ? 1 : -1;
            }
            else if (upward) {
                denom_up += line.GetName();
            }
            else {
                denom_down += line.GetName();
            }
        }

        sort(denom_down.begin(), denom_down.end());
        sort(denom_up.begin(), denom_up.end());

        if (virtual_crossings > 1) {
            throw std::runtime_error(
                "Energy cuts crossed by multiple virtual lines are unsupported."
            );
        }
        if (virtual_crossings == 1) {
            // Delta is an energy difference; indexed epsilon below is its reciprocal.
            string denominator = (omega_count > 0) ? "\\omega" : "-\\omega";
            if (!denom_down.empty() || !denom_up.empty()) {
                denominator += " - \\Delta";
                if (!denom_down.empty()) denominator += "^{" + denom_down + "}";
                if (!denom_up.empty())   denominator += "_{" + denom_up   + "}";
            }
            energy_denominators.push_back("(" + denominator + " - i\\eta)^{-1}");
            continue;
        }

        string denominator;
        if (!denom_down.empty() || !denom_up.empty()) {
            denominator += "\\epsilon";
            if (!denom_down.empty()) denominator += "^{" + denom_down + "}";
            if (!denom_up.empty())   denominator += "_{" + denom_up   + "}";
        }
        if (!denominator.empty()) energy_denominators.push_back(denominator);
    }

}


// Enforce many-body signatures to all vertices.
void TimeOrderedDiagram::BuildSignedVertices() {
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
    for (const auto& vertex : vertices) { vertex->SetHVertex(false); }
    BuildSignedVertices();
    Diagram::Build();
}

bool TimeOrderedDiagram::CheckIsValidDiagram() {
    int n_virtual = 0;
    int n_hamiltonian = 0;
    pos_virtual_vertex = -1;
    pos_Hvertex = -1;

    for (int i = 0; i < GetNumberOfVertices(); ++i) {
        if (vertices[i]->IsVirtual()) {
            ++n_virtual;
            pos_virtual_vertex = i;
        }
        if (vertices[i]->IsHVertex()) {
            ++n_hamiltonian;
            pos_Hvertex = i;
        }
    }

    // By convention, time-ordered diagrams must have no vertex defined as 'Hamiltonian'.
    has_virtual_vertex = (n_virtual == 1);
    has_Hvertex = false;
    is_valid = (n_virtual <= 1) && (n_hamiltonian == 0);
    return is_valid;
}

string TimeOrderedDiagram::FindDiagramLatexExpression(bool show_ext) const {
    if (!is_valid) { return "";}
    return AssembleWickLatexExpression(show_ext);
}

bool TimeOrderedDiagram::IsLineVirtual(int line_num, const vector<Line> &lines) const {
    if (!HasVirtualVertex()) return false;
    Line line = lines[line_num];
    int ni = line.GetInitialVertex();
    int nf = line.GetFinalVertex();
    return ( vertices[ni]->IsVirtual() || vertices[nf]->IsVirtual() );
}


shared_ptr<Diagram> TimeOrderedDiagramManager::CreateDiagram(
    const IntMat& mat,
    const vector< shared_ptr<Vertex> >& vertices_in
) const {
    return std::make_shared<TimeOrderedDiagram>(mat, vertices_in);
}

bool TimeOrderedDiagramManager::CanVerticesConnect(int i, int j) const {
    return (i != j);
}

bool TimeOrderedDiagramManager::CheckVertices() const {
    return !vertices.empty();
}
