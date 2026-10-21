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
    const int output_type = (!HasVirtualVertex()) ? 0 : GetExternalSignature()[0];
    int tot_virt_crossing = 0;

    // The algorithm works as follows. We draw imaginary horizontal lines
    // between pairs of consecutive vertices and search for lines that go through the horizontal cuts.
    // Ordinary cuts use reciprocal epsilon; virtual-line cuts use energy Delta.
    for (int cut = 0; cut + 1 < internal_vertices.size(); ++cut) {

        // Each cut follows an internal vertex; cut indices exclude virtual vertices.
        const int cut_position = internal_vertices[cut];
        string denom_up, denom_down;
        string virtual_up, virtual_down;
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
                if (upward) virtual_up += line.GetName();
                else        virtual_down += line.GetName();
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

        string denominator;
        if (!virtual_up.empty() || !virtual_down.empty()) {
            // Delta is an energy difference; indexed epsilon below is its reciprocal.
            denominator = (!virtual_up.empty() && virtual_down.empty())
                ? "\\omega" : "-\\omega";
            if (!denom_down.empty() || !denom_up.empty()) {
                denominator += " - \\Delta";
                if (!denom_down.empty()) denominator += "^{" + denom_down + "}";
                if (!denom_up.empty())   denominator += "_{" + denom_up   + "}";
            }
            denominator = "(" + denominator + " - i\\eta)^{-1}";
        }
        else if (!denom_down.empty() || !denom_up.empty()) {
            denominator += "\\epsilon";
            if (!denom_down.empty()) denominator += "^{" + denom_down + "}";
            if (!denom_up.empty())   denominator += "_{" + denom_up   + "}";
        }
        if (!denominator.empty()) energy_denominators.push_back(denominator);
        tot_virt_crossing += virtual_crossings;
    }

    is_dynamical = (tot_virt_crossing>0);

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


bool TimeOrderedDiagram::IsDynamical() const {
    return is_dynamical;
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


string TimeOrderedDiagram::GetDiagramExpression(bool show_ext) const {
    string expr = Diagram::GetDiagramExpression(show_ext);
    return expr;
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
    // Then, we create a new matrix C such that c_{ij} = a_{j'i'} and check whether C=A.

    bool tmp = true;
    int n = mat.n_cols;
    IntMat C(n,n);

    for (int i=0; i<n; ++i) {
        if (!tmp) break;
        int ip = n - i - 1;
        for (int j=0; j<n; ++j) {
            int jp = n - j - 1;
            C(i,j) = mat(jp,ip);
            if ( C(i,j)!=mat(i,j) ) {
                tmp = false;
                break;
            }
        }
    }
    return tmp;
}


// TODO HERE Still to implement
bool TimeOrderedDiagram::IsFeynmanType() const {
    int sk_num = this->skeleton_structure.size();
    for (int i=1; i<sk_num; ++i) {
        if (skeleton_structure[i]<skeleton_structure[0]) return false;
    }
    return true;
}

bool TimeOrderedDiagram::IsConjugateToDiag(const TimeOrderedDiagram& other) {
    
    auto other_mat = other.GetAdjacencyMatrix();
    int n = other_mat.n_cols;
    if (adjacency_matrix.n_cols!=n) return false;
    if (this->FindIfSelfConjugate() || other.FindIfSelfConjugate() ) return false;    // The two diagrams must not be self-conjugate

    bool tmp = true;
    for (int i=0; i<n; ++i) {
        if (!tmp) break;
        int ip = n - i - 1;
        for (int j=0; j<n; ++j) {
            int jp = n - j - 1;
            if ( adjacency_matrix(i,j)!=other_mat(jp,ip) ) {
                tmp = false;
                break;
            }
        }
    }    
    return tmp;
}


void TimeOrderedDiagram::InitNull() {
    Diagram::InitNull();
    is_dynamical = false;
    equiv_class = -1;
    feynman_class = -1;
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

        const auto left_ordered = std::static_pointer_cast<TimeOrderedDiagram>(left);
        const auto right_ordered = std::static_pointer_cast<TimeOrderedDiagram>(right);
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
    n_eqv_classes = 0;
    n_feynman_classes = 0;
    DiagramManager::Build(only_connected, allow_self_loop);
    if (this->HasExternalVertex()) {
        if (!diagrams.empty()) n_feynman_classes = FindSpanningFeynmanDiagrams();
        this->SortDiagrams();
        cout << "Feynman classes " << n_feynman_classes << endl;
    }
    else {
        n_eqv_classes = FindEquivalentTimeOrderedDiagrams();
    }
}

int TimeOrderedDiagramManager::FindSpanningFeynmanDiagrams() {

    std::map<string, vector<int>> vertex_groups;
    const int external = diagrams.front()->GetVirtualVertexPosition();
    const int nvertices= vertices.size();
    
    // Form goups of equivalent internal vertices (eg, all 2-body interactions go together).
    for (int i=0; i<nvertices; ++i) {
        if (i == external) continue;
        vertex_groups[vertices[i]->GetName()].push_back(i);
    }

    // Combine all permutations within each group; the external vertex
    // stays fixed at the end of every order.
    // For example, for a third-order diagram, "orders" will contain the 6
    // permutations of the three equivalent vertices.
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
        } while (
            std::next_permutation(permutation.begin(), permutation.end())
        );
        orders = std::move(extended);
    }
    for (auto& order : orders) order.push_back(external);

    // A Feynman topology forgets time. Thus, we iterate over diagrams and
    // for each diagram identify a key by properly flattening the adjacency matrix.
    std::map< vector<int>, vector<shared_ptr<TimeOrderedDiagram>> > classes;
    for (const auto& diagram : diagrams) {
        auto ordered = std::static_pointer_cast<TimeOrderedDiagram>(diagram);
        const IntMat matrix = ordered->GetAdjacencyMatrix();
        vector<int> best;
        
        // Iterating over all permutations, we 'unpack' the Feynman 
        // topology from the time ordering of the diagram.
        for (const auto& order : orders) {
            vector<int> key;
            key.reserve(order.size() * order.size());
            for (int row : order) {
                for (int column : order) {
                    key.push_back(matrix(row, column));
                }
            }
            if (best.empty() || key < best) best = std::move(key);
        }
        classes[best].push_back(ordered);
    }

    int class_id = 0;
    for (const auto& group : classes) {
        for (const auto& diagram : group.second) {
            diagram->SetFeynmanClass(class_id);
        }
        ++class_id;
    }
    return class_id;
}

int TimeOrderedDiagramManager::FindEquivalentTimeOrderedDiagrams() {

    const int ndiags = diagrams.size();
    int nclass = 0;

    for (int i=0; i<ndiags; ++i) {
        shared_ptr<TimeOrderedDiagram> diag_i = std::static_pointer_cast<TimeOrderedDiagram>(diagrams[i]);
        if (-1!=diag_i->GetEquivClass()) continue;
        if (diag_i->HasEmptyExpression()) continue;

        diag_i->SetEquivClass(nclass);

        for (int j=i+1; j<ndiags; ++j) {
            shared_ptr<TimeOrderedDiagram> diag_j = std::static_pointer_cast<TimeOrderedDiagram>(diagrams[j]);
            if (-1!=diag_j->GetEquivClass()) continue;
            if (diag_j->HasEmptyExpression()) continue;

            if (diag_i->IsConjugateToDiag(*diag_j)) diag_j->SetEquivClass(nclass);
        }
        ++nclass;
    }

    return nclass;

}
