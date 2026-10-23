#include "Diagram.h"
#include "Parallel.h"

#include <armadillo>
#include <iostream>
#include <queue>
#include <stdexcept>

using std::cout;
using std::endl;
using std::make_shared;


Diagram::Diagram() { 
    InitNull(); 
}

Diagram::Diagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) { 
    InitDiagram(mat, vertices_in);
}

void Diagram::InitNull() {
    Cleanup();
    wick = make_shared<Wick>();
    GetMpiRank(ntasks, rank);
    SetDiagramType("Generic");
}

void Diagram::InitDiagram(const IntMat& mat) {
    InitNull();
    adjacency_matrix = mat; 
}

void Diagram::InitDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) {
    InitDiagram(mat);
    SetVertices(vertices_in); 
}

void Diagram::InitDiagram(const IntMat& mat, const vector<Vertex>& vertices_in) {
    InitDiagram(mat);
    SetVertices(vertices_in); 
}

void Diagram::SetVertices(const vector< shared_ptr<Vertex> >& vertices_in) {
    vertices.clear();
    for (const auto& v : vertices_in) {
        vertices.push_back(std::make_shared<Vertex>(*v));
    }
}

void Diagram::SetVertices(const vector<Vertex>& vertices_in) {
    vertices.clear();
    for (const auto& v : vertices_in) {
        vertices.push_back(std::make_shared<Vertex>(v));
    }
}

void Diagram::SetDiagramType(const string& diag_type) {
    this->diag_type = diag_type;
    this->wick->SetDiagramType(diag_type);
}

// Replace one vertex with an independent copy; call Build/PostProcess to
// refresh adjacency-dependent state after replacement.
void Diagram::ReplaceVertex(int i, shared_ptr<Vertex> new_vert) {
    if (!new_vert) {
        throw std::invalid_argument("Replacement vertex cannot be null.");
    }
    if (i < 0 || i >= static_cast<int>(vertices.size())) {
        throw std::out_of_range("Vertex replacement index is out of range.");
    }
    vertices[i] = std::make_shared<Vertex>(*new_vert);
}


void Diagram::Build(const IntMat& mat) { 
    
    BuildFromAdjacencyMatrix(mat); 
    built = true;

    is_valid = is_valid && this->ComputeWickContraction();

    if (is_valid) {
        this->PostProcess();
    }
}


//
// Build and check if it is connected (+ other optional checks)
//
void Diagram::BuildFromAdjacencyMatrix(const IntMat& mat) {
    adjacency_matrix = mat;
    CheckIsValidDiagram();     // Check vertices satisfy requirements
    CheckIsConnected();  
} 

void Diagram::PostProcess() {
    if (!built) return;
}

vector<int> Diagram::GetWickVertexOrder() const {
    vector<int> indices;
    indices.reserve(vertices.size());
    for (int index = 0; index < static_cast<int>(vertices.size()); ++index) {
        indices.push_back(index);
    }
    return indices;
}

bool Diagram::ComputeWickContraction() const {
    if (!wick) {
        return false;
    }

    const vector<int> vertex_order = GetWickVertexOrder();
    if (vertex_order.size() != vertices.size()) {
        return false;
    }

    std::queue<string> particle_names;
    std::queue<string> hole_names;
    std::queue<string> generic_names;

    for (const string& name : Particle_inds) particle_names.push(name);
    for (const string& name : Hole_inds)     hole_names.push(name);
    for (const string& name : Generic_inds)  generic_names.push(name);
    for (const string& name : Particle_inds) generic_names.push(name);

    wick->Reset();

    IntMat permuted_adjacency(
        adjacency_matrix.n_rows, adjacency_matrix.n_cols, arma::fill::zeros
    );
    for (int row = 0; row < static_cast<int>(vertex_order.size()); ++row) {
        for (int column = 0; column < static_cast<int>(vertex_order.size()); ++column) {
            permuted_adjacency(row, column) =
                adjacency_matrix(vertex_order[row], vertex_order[column]);
        }
    }

    for (const int index : vertex_order) {
        const auto& vertex = vertices[index];
        string vertex_string;
        vector<string> out_type, in_type;

        const int nout = vertex->GetNout();
        const int nin = vertex->GetNin();
        for (int counter = 0; counter < nout + nin; ++counter) {
            string type;
            if (!vertex->HasMbSignature()) {
                if (generic_names.empty()) {
                    cout << "Error: ran out of generic names." << endl;
                    return false;
                }
                vertex_string += generic_names.front();
                generic_names.pop();
            }
            else {
                vertex->GetSignature(in_type, out_type);
                if (!vertex->IsVirtual()) {
                    type = (counter < nout) ? out_type[counter] : in_type[counter - nout];
                }
                else {
                    // Flip in/out for external vertices.
                    type = (counter < nin) ? in_type[counter] : out_type[counter - nin];
                }

                if (type == "p") {
                    if (particle_names.empty()) {
                        cout << "Error: ran out of particle names." << endl;
                        return false;
                    }
                    vertex_string += particle_names.front();
                    particle_names.pop();
                }
                else if (type == "h") {
                    if (hole_names.empty()) {
                        cout << "Error: ran out of hole names." << endl;
                        return false;
                    }
                    vertex_string += hole_names.front();
                    hole_names.pop();
                }
                else if (type == "a") {
                    if (generic_names.empty()) {
                        cout << "Error: ran out of generic names." << endl;
                        return false;
                    }
                    vertex_string += generic_names.front();
                    generic_names.pop();
                }
            }

            if (counter == nout - 1 && !vertex->IsVirtual()) vertex_string += ",";
            if (counter == nin - 1 && vertex->IsVirtual()) vertex_string += ",";
        }

        if (!vertex->IsVirtual() && nout == 0) vertex_string = "," + vertex_string;
        if ( vertex->IsVirtual() && nin == 0)  vertex_string = "," + vertex_string;

        shared_ptr<MbOperator> mb_op = make_shared<MbOperator>(vertex_string, vertex);
        wick->AddOperatorString(mb_op);
    }

    return wick->Contract(permuted_adjacency) && wick->HasMatchingSignature();
}



string Diagram::AssembleWickLatexExpression(bool show_external, int denominator_sign) const {
    if (!wick || !wick->Ready()) {
        return "";
    }

    string sign_expr, diag_expr, perm_str, unused_external, sum_indices_str;
    wick->GetDiagramStrings(
        diag_expr, perm_str, sign_expr, unused_external, sum_indices_str,
        show_external
    );
    if (denominator_sign < 0) {
        sign_expr = sign_expr.empty() ? "-" : "";
    }

    const string symm_str = GetSymmetryFactorString();
    const size_t eq_pos = diag_expr.find('=');
    const size_t insertion_pos =
        (eq_pos == string::npos) ? 0 : eq_pos + 1;

    if (!sum_indices_str.empty()) {
        diag_expr.insert(insertion_pos, "\\sum_{" + sum_indices_str + "} ");
    }
    diag_expr.insert(insertion_pos, perm_str);
    diag_expr.insert(insertion_pos, symm_str);
    diag_expr.insert(insertion_pos, sign_expr + " ");
    diag_expr.insert(insertion_pos, " ");

    const vector<string>& denominators =
        GetDiagramType() == "TimeOrdered" && !HasVirtualVertex()
            ? wick->GetEnergyDenominators() : energy_denominators;
    if (!denominators.empty()) {
        string denoms_str = "";
        for (const auto& dd: denominators) denoms_str += dd + " ";
        diag_expr += denoms_str;
    }

    if (show_external && !HasVirtualVertex()) {
        diag_expr.insert(0, "E =");
    }
    return diag_expr;
}

// FM: One can cancel some equivalent amplitudes in the symmetry factor by removing permutation opetaors
// See Bartlett, 10.2, Fig. 10.1, Rule 10.
int Diagram::FindEquivalentAmplitudesFactor() const {
    int factor = 1;
    for (const auto& group : equivalent_vertices) {
        int group_size = group.size();
        if (group_size > 1) {
            factor *= factorials[group_size]; // Factorial of the group size
        }
    }
    return factor;
}


string Diagram::GetDiagramExpression(bool show_ext) const { 
    return this->FindDiagramLatexExpression(show_ext);
}

string Diagram::GetEinsumExpression(const string& storage_convention) const {
    return this->FindOptEinsumExpression(storage_convention);
}

bool Diagram::GetAmcTerm(AmcTerm& term) const {
    return this->FindAmcTerm(term);
}

bool Diagram::FindAmcTerm(AmcTerm& term) const {
    if (!wick || !wick->Ready()) return false;

    vector<string> tensors;
    vector<string> permutations;
    string output_indices, sign, sum_indices;
    wick->GetAmcString(
        tensors, output_indices, permutations, sign, sum_indices
    );
    if (tensors.empty()) return false;

    if (HasVirtualVertex()) {
        const auto& output_vertex = vertices.at(GetVirtualVertexPosition());
        term.result = output_vertex->GetName();
        term.indices = output_indices;
    }
    else {
        term.result = "DE";
        term.indices.clear();
    }

    string product;
    for (size_t i = 0; i < tensors.size(); ++i) {
        if (i != 0) product += " * ";
        product += tensors[i];
    }
    if (!sum_indices.empty()) {
        product = "sum_" + sum_indices + "(" + product + ")";
    }

    vector<string> factors;
    if (GetSymmetryFactor() > 1) {
        factors.push_back("1/" + std::to_string(GetSymmetryFactor()));
    }
    for (const auto& permutation : permutations) {
        if (!permutation.empty()) factors.push_back(permutation);
    }
    factors.push_back(product);

    term.rhs = sign;
    for (const auto& factor : factors) {
        if (!term.rhs.empty() && term.rhs != "-") term.rhs += " * ";
        term.rhs += factor;
    }
    return true;
}


string Diagram::GetSymmetryFactorString() const { 
    return (symmetry_factor>1) ? "\\frac{1}{" + std::to_string(symmetry_factor) + "} " : ""; 
}

// Check if there exists a connection between two vertices.
bool Diagram::AreVerticesConnected(int i, int j) const {
    return adjacency_matrix(i,j) + adjacency_matrix(j,i) > 0;
}

// Returns (out,in) of the external vertex.
vector<int> Diagram::GetExternalSignature() const {
    if (!HasVirtualVertex()) return {};
    const auto& ExtVert = vertices[pos_virtual_vertex];
    return { ExtVert->GetNout(), ExtVert->GetNin() };
}

bool Diagram::HasEmptyExpression() const {
    if (!IsValid()) return true;
    if (!CanGenerateLatexExpr()) return true;
    string tmp = this->GetDiagramExpression();
    if (0==tmp.size()) return true;
    return false;
}


void Diagram::Cleanup() {
    vertices.clear();
    wick.reset();
    adjacency_matrix.clear();
    is_connected = false;
    is_valid = true;
    identifier = -1;
    has_virtual_vertex = false;
    has_Hvertex = false;
    pos_Hvertex = -1;
    pos_virtual_vertex = -1;
    symmetry_factor = 1;
    built = false;
    skeleton_structure.clear();
    diag_type = "Generic";
    return;
}


// Determines if a diagram is connected, i.e
// it is possible to reach any vertex from any other vertex by traversing the edges of the diagram.
// https://networkx.org/documentation/stable/_modules/networkx/algorithms/components/weakly_connected.html#is_weakly_connected
bool Diagram::IsAdjacencyMatrixConnected(const IntMat &adj)  {
    
    int n = adj.n_rows;
    if (n == 0) return true; // empty graph = trivially connected

    std::vector<bool> visited(n, false);
    std::queue<int> q;

    visited[0] = true;
    q.push(0);

    while (!q.empty()) {
        int v = q.front();
        q.pop();

        for (int u = 0; u < n; ++u) {
            if ( (adj(v, u)>0 || adj(u, v)>0) && !visited[u]) {
                visited[u] = true;
                q.push(u);
            }
        }
    }

    // Check if all vertices were visited
    for (bool v : visited) {
        if (!v) return false;
    }

    return true;
}


bool Diagram::CheckIsConnected() { 
    is_connected = IsAdjacencyMatrixConnected(adjacency_matrix);
    return is_connected;
}


int Diagram::FindInternalLinesFactor() const {
    int sym_factor = 1;
    int n = adjacency_matrix.n_cols;

    // Count equivalent internal lines
    for (int i=0; i<n; ++i) {
        for (int j=0; j<n; ++j) {
            if ( vertices[i]->IsVirtual() || vertices[j]->IsVirtual() ) continue;
            int ad = adjacency_matrix.at(i,j);
            if (ad>=2) {
                sym_factor *= factorials[ad];
            }
        } 
    }
    return sym_factor;
}


int Diagram::GetPerturbativeOrder() const { 
    int n = this->vertices.size();
    if (has_virtual_vertex) n -= 1;
    return n;
}

std::string Diagram::GetVertexString() const {
    std::string vstr = "{";
    for (const auto& v : vertices) {
        vstr += v->GetName() + ", ";
    }
    vstr += "}";
    return vstr;
}

void Diagram::Print() const {
    
    cout << "Diagram Type: " << GetDiagramType() << "\n";
    cout << "Order : " << GetPerturbativeOrder() << "\n";
    cout << "List of Vertices: " << GetVertexString() << "\n";
    cout << "Is Connected: " << (is_connected ? "Yes" : "No") << "\n";
    cout << "Adjacency Matrix:\n";
    adjacency_matrix.print();

    if (skeleton_structure.size()>0) {
        cout << "Skeleton Structure: ";
        for (auto val : skeleton_structure) { cout << val << " "; }
    }
    cout << "\n";
    return;
}


// Print the structure of the diagram in terms of vertices and the number of connections between them.
string Diagram::PrintStructure() const{
    string structure = "";
    for (int i=0; i<vertices.size(); ++i) {
        for (int j=0; j<vertices.size(); ++j) {
            if (adjacency_matrix(i,j) > 0) {
                structure +=
                    vertices[i]->GetName() + " -- " + 
                    std::to_string(adjacency_matrix(i,j)) + " -- " +
                    vertices[j]->GetName() + "\n";
            }
        }
    }

    return structure;
}


string Diagram::GetAdjacencyMatrixString() const {
    // Write the adjacency matrix as a string in a readable format.
    // Start and end with {,}.
    // Write line by line, and rows with semicolons.
    string mat_str = "{";
    for (int i=0; i<adjacency_matrix.n_rows; ++i) {
        for (int j=0; j<adjacency_matrix.n_cols; ++j) {
            mat_str += std::to_string(adjacency_matrix(i,j)) + " ";
            if (j==adjacency_matrix.n_cols-1) mat_str += ";";
        }
    }
    mat_str += "}  ";
    return mat_str;
}


// Detect equivalent amplitudes in a coupled-cluster diagram
vector< vector<int> > Diagram::FindEquivalentAmplitudes() {
    
    vector< vector<int> > groups_eqv;
    int group_counter = 0;
    bool debug = false;

    if (!this->HasHVertex()) return groups_eqv;  // If there is no Hamiltonian vertex, there are no equivalent amplitudes.
    
    // Two amplitudes are equivalent if they have the same number of lines
    // and the same contraction pattern with the Hamiltonian vertex. 
    for (int i=0; i<vertices.size(); ++i) {

        auto &vert = vertices[i];
        if ( !vert->IsAmplitude() ) continue;
    
        int c_i_H = adjacency_matrix(i, pos_Hvertex);
        int c_H_i = adjacency_matrix(pos_Hvertex, i);

        for (int j=i+1; j<vertices.size(); ++j) {
            
            auto &vert_j = vertices[j];
            if ( !vert_j->IsAmplitude() ) continue;
            if (vert->GetNin() != vert_j->GetNin() || vert->GetNout() != vert_j->GetNout()) continue;
        
            int c_j_H = adjacency_matrix(j, pos_Hvertex);
            int c_H_j = adjacency_matrix(pos_Hvertex, j);

            if ( c_i_H==c_j_H && c_H_i==c_H_j ) {
                if ( vert->GetGroupNumber() < 0 ) {
                    // Create a new group.
                    vert->SetGroupNumber(group_counter);
                    vert_j->SetGroupNumber(group_counter);
                    group_counter++;
                }
                else {
                    // Add to existing group.
                    vert_j->SetGroupNumber( vert->GetGroupNumber() );
                }
            }

        }
    }

    if (debug) {
        for (int i=0; i<vertices.size(); ++i) {
            auto &vert = vertices[i];
            cout << i << " : " << vert->GetName() << "  Group: " << vert->GetGroupNumber() << endl;

        }
    }

    groups_eqv = vector< vector<int> >(group_counter, vector<int>());
    for (int i=0; i<vertices.size(); ++i) {
        auto &vert = vertices[i];
        int group_num = vert->GetGroupNumber();
        if (vert->IsAmplitude() && group_num>=0 && group_num<group_counter) {
            groups_eqv[group_num].push_back(i);
        }
    }

    if (debug) {
        cout << "Equivalent amplitude groups: " << endl;
        for (int i=0; i<groups_eqv.size(); ++i) {
            cout << "Group " << i << ": ";
            for (int j : groups_eqv[i]) {
                cout << vertices[j]->GetName() << "  ";
            }
            cout << endl;
        }
    }
    
    return groups_eqv;
}
