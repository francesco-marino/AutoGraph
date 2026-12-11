#include "TimeOrderedDiagram.h"

#include <algorithm>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>

using std::sort;

TimeOrderedDiagram::TimeOrderedDiagram(
    const IntMat& mat,
    const vector< shared_ptr<Vertex> >& vertices_in
) {
    Diagram::InitDiagram(mat, vertices_in);
    SetDiagramType("TimeOrdered");
}


/** Find the many-body signature of a vertex in the time-ordered diagram. */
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
    this->symmetry_factor = this->FindInternalLinesFactor();
}


/** Enforce many-body signatures for all vertices in particle/hole diagrams. */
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
    // The external (1,1) insertion contributes one self-energy phase.
    const int self_energy_phase =
        GetExternalSignature() == vector<int>({1, 1}) ? -1 : 1;
    return AssembleWickLatexExpression(
        show_ext, self_energy_phase * wick->GetDenominatorSign());
}

/**
 * Return the number of lines between the first vertex and each other vertex
 * (only lines leaving the first vertex with `upward_only`).
 */
vector<int> TimeOrderedDiagram::FindSkeletonStructure(
    const IntMat& mat,
    bool upward_only/*=false*/
    ) const {
    // Follow Shavitt&Bartlett, Sec. 5.7.2
    int row = 0;
    int n = mat.n_rows;
    vector<int> skeleton;

    for (int col=0; col<n; ++col) {
        if (col == row) continue;
        int conn = mat(row, col) + mat(col, row);
        if (upward_only) conn = mat(row,col);
        skeleton.push_back(conn);
    }

    return skeleton;
}

void TimeOrderedDiagram::FindSkeletonStructure() {
    skeleton_structure = FindSkeletonStructure(adjacency_matrix, true);
}


void TimeOrderedDiagram::InitNull() {
    Diagram::InitNull();
    feynman_class = -1;
}

/**
 * List the vertex orderings that leave a Feynman topology unchanged: every
 * permutation among vertices with the same name, with the external vertex last.
 */
vector<vector<int>> TimeOrderedDiagram::GenerateFeynmanOrders() const {
    std::map<string, vector<int>> vertex_groups;
    const int external = GetVirtualVertexPosition();
    const int nvertices = GetNumberOfVertices();

    // Only vertices from the same group may exchange places.
    for (int i=0; i<nvertices; ++i) {
        if (i == external) continue;
        vertex_groups[vertices[i]->GetName()].push_back(i);
    }

    vector<vector<int>> orders(1);
    for (const auto& group : vertex_groups) {
        const auto& indices = group.second;
        vector<vector<int>> extended;
        vector<int> permutation = indices;
        do {
            for (const auto& order : orders) {
                vector<int> next = order;
                next.insert(next.end(), permutation.begin(), permutation.end());
                extended.push_back(next);
            }
        } while (std::next_permutation(permutation.begin(), permutation.end()));
        orders = std::move(extended);
    }
    if (HasVirtualVertex()) {
        for (auto& order : orders) order.push_back(external);
    }
    return orders;
}

IntMat TimeOrderedDiagram::FindSpanningFeynmanDiagram(
    const vector<vector<int>>& orders/*={}*/
) const {
    vector<vector<int>> generated_orders;
    const vector<vector<int>>* effective_orders = &orders;
    if (orders.empty()) {
        generated_orders = GenerateFeynmanOrders();
        effective_orders = &generated_orders;
    }

    vector<int> best;
    for (const auto& order : *effective_orders) {
        vector<int> key;
        key.reserve(order.size() * order.size());
        for (int row : order) {
            for (int column : order) {
                key.push_back(adjacency_matrix(row, column));
            }
        }
        if (best.empty() || key < best) best = std::move(key);
    }

    const int nvertices = GetNumberOfVertices();
    IntMat topology(nvertices, nvertices);
    for (int row = 0; row < nvertices; ++row) {
        for (int column = 0; column < nvertices; ++column) {
            topology(row, column) = best[row * nvertices + column];
        }
    }
    return topology;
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

void TimeOrderedDiagramManager::SortDiagrams() {
    sort(diagrams.begin(), diagrams.end(), 
        [](const auto& left, const auto& right) {

        const auto left_ordered = CastToTImeOrdered(left);
        const auto right_ordered = CastToTImeOrdered(right);
        if (left_ordered->GetFeynmanClass() != right_ordered->GetFeynmanClass()) {
            return left_ordered->GetFeynmanClass() < right_ordered->GetFeynmanClass();
        }
        return left->GetIdentifier() < right->GetIdentifier();
    });
}

void TimeOrderedDiagramManager::Build(
    bool only_connected/*=true*/,
    bool allow_self_loop/*=false*/
    ) {
    
    DiagramManager::Build(only_connected, allow_self_loop);

    if (this->HasExternalVertex()) {
        if (!diagrams.empty()) n_feynman_classes = FindSpanningFeynmanDiagrams();
        this->SortDiagrams();
        // cout << "Feynman classes " << n_feynman_classes << endl;
    }
}

/** Group the diagrams by Feynman topology, number the classes, and return their count. */
int TimeOrderedDiagramManager::FindSpanningFeynmanDiagrams() {

    const int nvertices= vertices.size();
    const auto orders = CastToTImeOrdered(diagrams.front())->GenerateFeynmanOrders();

    // A Feynman topology forgets time. Thus, we iterate over diagrams and
    // for each diagram identify a key by properly flattening the adjacency matrix.
    std::map< vector<int>, vector<shared_ptr<TimeOrderedDiagram>> > classes;
    for (const auto& diagram : diagrams) {
        auto ordered = CastToTImeOrdered(diagram);
        const IntMat topology = ordered->FindSpanningFeynmanDiagram(orders);
        vector<int> key;
        key.reserve(nvertices * nvertices);
        for (int row = 0; row < nvertices; ++row) {
            for (int column = 0; column < nvertices; ++column) {
                key.push_back(topology(row, column));
            }
        }
        classes[key].push_back(ordered);
    }

    int class_id = 0;
    for (const auto& group : classes) {
        IntMat topology(nvertices, nvertices);
        for (int row = 0; row < nvertices; ++row) {
            for (int column = 0; column < nvertices; ++column) {
                topology(row, column) = group.first[row * nvertices + column];
            }
        }
        feynman_topologies.emplace(class_id, std::move(topology));
        for (const auto& diagram : group.second) {
            diagram->SetFeynmanClass(class_id);
        }
        ++class_id;
    }
    return class_id;
}


// Development: only reached when debug is set in GetLatexExpressions.
string TimeOrderedDiagramManager::FormatDiagramStatistics(

    const vector<shared_ptr<TimeOrderedDiagram>>& emitted) const {
    int static_count = 0;
    int forward_count = 0;
    int backward_count = 0;
    int mixed_count = 0;
    for (const auto& diagram : emitted) {
        const auto& directions = diagram->GetDiagStats().GetTimeOrdering();
        const bool forward = std::any_of(
            directions.begin(), directions.end(), [](int direction) { return direction > 0; });
        const bool backward = std::any_of(
            directions.begin(), directions.end(), [](int direction) { return direction < 0; });
        if (forward && backward) ++mixed_count;
        else if (forward) ++forward_count;
        else if (backward) ++backward_count;
        else ++static_count;
    }

    ostringstream output;
    output << "Feynman topologies: " << feynman_topologies.size() << '\n';
    output << "Static diagrams: " << static_count << '\n';
    output << "Dynamic diagrams: " << emitted.size() - static_count << '\n';
    output << "Forward diagrams: " << forward_count << '\n';
    output << "Backward diagrams: " << backward_count << '\n';
    output << "Mixed-flow diagrams: " << mixed_count << '\n';
    return output.str();
}

string TimeOrderedDiagramManager::GetLatexExpressions(bool show_ext) const {
    if (feynman_topologies.empty()) {
        return DiagramManager::GetLatexExpressions(show_ext);
    }
    ostringstream tmp;
    vector<shared_ptr<TimeOrderedDiagram>> emitted;
    bool debug = false;  // Development: set to true for diagnostic output.

    for (const auto& [class_id, topology] : feynman_topologies) {
        vector<string> expressions;
        for (const auto& dd: diagrams) {
            const auto &diag = this->CastToTImeOrdered(dd);
            if (!diag->CanGenerateLatexExpr()) continue;
            if (diag->GetFeynmanClass()!=class_id) continue;
            string tmp_expr = diag->GetDiagramExpression(show_ext);
            if (tmp_expr.empty()) continue;
            if (debug) tmp_expr = diag->GetDiagStats().Print() + "\n" + tmp_expr;
            expressions.push_back(std::move(tmp_expr));
            emitted.push_back(diag);
        }
        tmp << "Feynman class " << class_id << '\n';
        tmp << "Number of diagrams: " << expressions.size() << '\n';
        for (const auto& expression : expressions) tmp << expression << "  \\\\ \n";
    }
    if (debug) {
        return FormatDiagramStatistics(emitted) + tmp.str();
    }
    else {
        return tmp.str();
    }

}

void TimeOrderedDiagramManager::Cleanup() {
    DiagramManager::Cleanup();
    feynman_topologies.clear();
    n_feynman_classes = 0;
}
