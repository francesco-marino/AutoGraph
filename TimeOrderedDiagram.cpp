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
    this->symmetry_factor = this->FindInternalLinesFactor();
}


// Enforce many-body signatures to all vertices.
// This is required for standard particle/hole diagrams.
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


bool TimeOrderedDiagram::FindIfSelfConjugate() const {
    return FindIfSelfConjugate(this->adjacency_matrix);
}


bool TimeOrderedDiagram::FindIfSelfConjugate(const IntMat& mat) const {
    // A MBPT diagram is either self-conjugate or has a conjugate diagram.
    // The conjugation operation consists (Bartlett&Shavitt) in:
    // 1. time-reversal : permute the vertices upside down; followed by
    // 2. particle-hole inversion : invert lines direction.
    // (1) corresponds to the vertex transformation  i' = n - i + 1   (if i starts from 1).
    // E.g. if n=2: 1'=2, 2'=1. If n=3:   1'=3, 2'=2, 3'=1. 
    // (2) is simply a transposition.
    // Compare a_{j'i'} directly with A.

    bool tmp = true;
    int n = mat.n_cols;

    for (int i=0; i<n; ++i) {
        if (!tmp) break;
        int ip = n - i - 1;
        for (int j=0; j<n; ++j) {
            int jp = n - j - 1;
            if (mat(jp,ip)!=mat(i,j)) {
                tmp = false;
                break;
            }
        }
    }
    return tmp;
}


bool TimeOrderedDiagram::IsConjugateToDiag(const TimeOrderedDiagram& other) {
    
    auto other_mat = other.GetAdjacencyMatrix();
    int n = other_mat.n_cols;
    if (adjacency_matrix.n_cols!=n) return false;
    if (this->GetSelfConjugate() || other.GetSelfConjugate() ) return false;    // The two diagrams must not be self-conjugate

    for (int i=0; i<n; ++i) {
        int ip = n - i - 1;
        for (int j=0; j<n; ++j) {
            int jp = n - j - 1;
            if ( adjacency_matrix(i,j)!=other_mat(jp,ip) ) {
                return false;
            }
        }
    }    
    return true;
}


void TimeOrderedDiagram::InitNull() {
    Diagram::InitNull();
    equiv_class = -1;
    feynman_class = -1;
    self_conjugate = false;
}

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
    else {
        // n_eqv_classes = FindEquivalentTimeOrderedDiagrams();
    }
}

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


// Find equivalent diagrams connected by a time-reversal operation.
// TODO HERE Presently, VERY slow!
int TimeOrderedDiagramManager::FindEquivalentTimeOrderedDiagrams() {

    const int ndiags = diagrams.size();
    vector<int> non_self_con;
    
    for (int i=0; i<ndiags; ++i) {  // Precompute which diagrams are self-conjugate.
        shared_ptr<TimeOrderedDiagram> diag_i = CastToTImeOrdered(diagrams[i]);
        diag_i->SetSelfConjugate( diag_i->FindIfSelfConjugate() );
    }

    int nclass = 0;
    for (int i=0; i<ndiags; ++i) {

        shared_ptr<TimeOrderedDiagram> diag_i = CastToTImeOrdered(diagrams[i]);
        if (-1!=diag_i->GetEquivClass())  continue;
        if (diag_i->HasEmptyExpression()) continue;

        //cout << "Diag " << i << endl;
        diag_i->SetEquivClass(nclass);
        if (diag_i->GetSelfConjugate()) continue;

        for (int j=i+1; j<ndiags; ++j) {
            shared_ptr<TimeOrderedDiagram> diag_j = CastToTImeOrdered(diagrams[j]);
            if (-1!=diag_j->GetEquivClass())   continue;
            if (diag_j->HasEmptyExpression())  continue;
            if (diag_j->GetSelfConjugate()) continue;

            if (diag_i->IsConjugateToDiag(*diag_j)) {
                diag_j->SetEquivClass(nclass);
                break;
            }
        }
        ++nclass;
    }

    return nclass;

}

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
    bool debug = false;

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
    n_eqv_classes = 0;
    n_feynman_classes = 0;
}
