#include <algorithm>
#include <iostream>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "CoupledClusterDiagram.h"
#include "Diagram.h"
#include "Wick.h"

using std::cout;
using std::endl;
using std::make_shared;
using std::queue;
using std::string;


ExponentialOperator::ExponentialOperator(const vector<Vertex>& vertices_in) {
    SetVertices(vertices_in);
}

void ExponentialOperator::SetVertices(const vector<Vertex>& vertices_in) {
    vertices = vertices_in;
    max_level = static_cast<int>(vertices.size());
}

void ExponentialOperator::SetMaxNumber(int max_number_in) {
    if (max_number_in < 0) {
        throw std::runtime_error("ExponentialOperator max_number must be non-negative.");
    }
    max_number = max_number_in;
}

vector< vector<Vertex> > ExponentialOperator::GetVertexProducts(int max_order) const {
    if (max_level == 0) {
        return {};
    }

    if (max_order < 0) {
        throw std::runtime_error("ExponentialOperator maximum product order must be non-negative.");
    }

    // The maximum product order is determined by the Hamiltonian truncation.
    vector< vector<Vertex> > products;

    for (int order = 0; order <= max_order; ++order) {
        vector< vector<int> > sequences = generate_sequences(max_level, order);
        for (const auto& sequence : sequences) {
            if (sequence[max_level - 1] > max_number) {
                continue;
            }

            vector<Vertex> product;
            for (int level = 0; level < max_level; ++level) {
                for (int count = 0; count < sequence[level]; ++count) {
                    product.push_back(vertices[level]);
                }
            }
            products.push_back(product);
        }
    }

    return products;
}


CoupledClusterDiagram::CoupledClusterDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) {
    Diagram::InitDiagram(mat, vertices_in);
    this->type = "CC";
}


void CoupledClusterDiagram::InitNull() {
    Diagram::InitNull();
    this->type = "CC";
}

bool CoupledClusterDiagram::CheckIsValidDiagram() {    

    // A valid Coupled Cluster diagram can have at most one virtual vertex
    // and at most one Hamiltonian vertex. 
    is_valid = true;

    int n_virtual = 0;
    int n_Hvertex = 0;

    for (int i=0; i<vertices.size(); ++i) {

        if (vertices[i]->IsVirtual()) {
            n_virtual++;
            pos_virtual_vertex = i;
        }
        if (vertices[i]->IsHVertex()) {
            n_Hvertex++;
            pos_Hvertex = i;
        }
    }

    has_virtual_vertex = (n_virtual > 0);
    has_Hvertex = (n_Hvertex==1);

    is_valid = (n_Hvertex<=1) && (n_virtual<=1);
    if (!is_valid) return false;


    // Check if the diagram is connected. If not, and we want connected diagrams, mark it as invalid.
    this->CheckIsConnected();
    if (!is_connected && want_connected) {
        is_valid = false;
        return false;
    }

    // Check the signture of external vertex and amplitudes
    // Amplitudes must have p's on one side and h's on the other.
    for (int i=0; i<vertices.size(); ++i) { 
        if (vertices[i]->IsAmplitude() && vertices[i]->HasMbSignature() && !vertices[i]->IsStandardAmplitude()) {
            is_valid = false; 
            return false;
        }
    }
  
    // We look for equivalent vertices. We check the connectivity to the H vertex 
    // and impose an ordering to avoid redundant diagrams.
    if (has_Hvertex) {
        for (int i=0; i<vertices.size(); ++i) {
            
            if ( !vertices[i]->IsAmplitude() ) continue;
            int conn_i_H = adjacency_matrix(i, pos_Hvertex) + adjacency_matrix(pos_Hvertex, i);
            if (conn_i_H == 0 && want_connected) { 
                is_valid = false; 
                return false; 
            }

            for (int j=i+1; j<vertices.size(); ++j) {
                if ( !vertices[j]->IsAmplitude() ) continue;
                if ( !vertices[i]->IsEquivalentTo(vertices[j]) ) continue; 
                
                int conn_j_H = adjacency_matrix(j, pos_Hvertex) + adjacency_matrix(pos_Hvertex, j);
                // First count the n. of connections with the H vertex. If equal, count n. of lines directed towards H.
                if ( conn_i_H < conn_j_H ) { is_valid = false; }
                else if ( conn_i_H == conn_j_H && adjacency_matrix(i, pos_Hvertex)<adjacency_matrix(j, pos_Hvertex) ) { is_valid = false; }
                
                if (!is_valid) return false;
            }
        }
    }
    
    return is_valid;
}



bool CoupledClusterDiagram::CheckIsConnected() {
    
    bool connected = Diagram::CheckIsConnected();
    if (!connected && want_connected) {
        is_connected = false;
        return false;
    }
    
    // Here we check that amplitudes are connected to the H vertex if it is present. 
    if (!has_Hvertex) return true;      // If no H vertex, we consider the diagram connected.

    for (int i=0; i<vertices.size(); ++i) {
        auto &vert = vertices[i];
        // We can ask each vertex if it must be connected to the H vertex. If not, we skip it.
        if (vert->IsHVertex()) continue;
        if (vert->IsVirtual()) continue;

        int conn_i_H = adjacency_matrix(i, pos_Hvertex) + adjacency_matrix(pos_Hvertex, i);
        if (conn_i_H == 0) {
            connected = false;
            break;
        }
    }

    is_connected = connected;
    return connected;
}


std::string CoupledClusterDiagram::GetVertexString() const {
    
    std::string vstr = "{";
    std::string virt = "0";
    for (const auto& v : vertices) {
        if (v->IsVirtual()) { virt = v->GetName(); continue; }
        vstr += v->GetName() + ", ";
    }
    vstr += "} -> " + virt;
    return vstr;
}



// Determine the expression of the diagram using Wick's theorem.
// The contraction pattern is determined by the adjacency matrix.
string CoupledClusterDiagram::GetExpressionFromWick() const {
    if (!ComputeWickContraction()) { return "";}
    return AssembleWickExpression();
}

bool CoupledClusterDiagram::ComputeWickContraction() const {
    
    if (!wick) {
        return false;
    }

    IntMat adj_matrix = this->GetAdjacencyMatrix();
    vector< shared_ptr<Vertex> > vertices = this->GetVertices();

    queue<string> p_names, h_names, g_names;
    for (string pp : Particle_inds) p_names.push(pp);
    for (string hh : Hole_inds)     h_names.push(hh);

    for (string gg : Generic_inds)  g_names.push(gg);
    for (string pp : Particle_inds) g_names.push(pp);

    wick->Reset();

    // cout << "Diagram : " << this->GetIdentifier() << "\n";

    // For naming purposes, we first consider the external vertex (if present), then the H vertex (if present), and finally the amplitudes.
    vector<int> vert_indices;
    if (this->HasVirtualVertex()) vert_indices.push_back( this->GetVirtualVertexPosition() );
    if (this->HasHVertex()) vert_indices.push_back( this->GetHVertexPosition() );

    for (int i=0; i<vertices.size(); ++i) { 
        if (vertices[i]->IsVirtual() || vertices[i]->IsHVertex()) continue;
        vert_indices.push_back(i); 
    }

    // Permute the columns of the adjacency matrix to match the order of vertices in vert_indices
    IntMat permuted_adj_matrix = IntMat(adj_matrix.n_rows, adj_matrix.n_cols, arma::fill::zeros);
    for (int i=0; i<vert_indices.size(); ++i) {
        for (int j=0; j<vert_indices.size(); ++j) {
            permuted_adj_matrix(i,j) = adj_matrix(vert_indices[i], vert_indices[j]);
        }
    }
  
    // Add operator strings to Wick
    for (const auto ii : vert_indices) {
            
        auto &vertex = vertices[ii];
        string vertex_string;
        shared_ptr<MbOperator> MbOp;

        string bra_str, ket_str, mb_string;
        vector<string> out_type, in_type;

        int Nout = vertex->GetNout();
        int Nin  = vertex->GetNin();

        // cout << "Vertex : " << vertex->GetName() << ", Nout = " << Nout << ", Nin = " << Nin << endl;
       
        for (int counter=0; counter<Nout+Nin; ++counter) {
                
            string type;

            if ( vertex->IsHVertex()  ) {
                vertex_string += g_names.front();
                g_names.pop();
            }
            else if (!vertex->HasMbSignature()) {
                if (g_names.empty()) { cout << "Error: ran out of generic names." << endl; return false; }
                vertex_string += g_names.front();
                g_names.pop();
            }
            else {

                vertex->GetSignature(in_type, out_type);
                
                if (!vertex->IsVirtual() ) {
                    type = (counter<Nout) ? out_type[counter] : in_type[counter-Nout];
                }
                else {
                    type = (counter<Nin)  ? in_type[counter] : out_type[counter-Nin];
                }

                if (type == "p") {
                    if (p_names.empty()) { cout << "Error: ran out of particle names." << endl; return false; }
                    vertex_string += p_names.front();
                    p_names.pop();
                }
                else if (type == "h") {
                    if (h_names.empty()) { cout << "Error: ran out of hole names." << endl; return false; }
                    vertex_string += h_names.front();
                    h_names.pop();
                }    
                else if (type == "a") {
                    if (g_names.empty()) { cout << "Error: ran out of generic names." << endl; return false; }
                    vertex_string += g_names.front();
                    g_names.pop();
                } 
                
            }

            if (counter==Nout-1 &&!vertex->IsVirtual() ) vertex_string += ",";
            if (counter==Nin-1  && vertex->IsVirtual() ) vertex_string += ",";
        }

        // Ad hoc for particle-removed.
        if (!vertex->IsVirtual() && 0==Nout )  vertex_string = "," + vertex_string;
        if ( vertex->IsVirtual() && 0==Nin  )  vertex_string = "," + vertex_string;


        // cout << "Vertex : " << vertex->GetName() << ", vertex_string = " << vertex_string << endl;

        MbOp = make_shared<MbOperator>(vertex_string, vertex);
        wick->AddOperatorString(MbOp);
            
    }

    // Perform contraction based on adjacency matrix
    if (!wick->Contract(permuted_adj_matrix)) {
        return false;
    }

    // An ex-post check on the diagram signature. If it does not match, we return an empty string and print a warning.
    if (!wick->HasMatchingSignature()) {
        //cout << "Warning: Diagram " << this->GetIdentifier() << " has no matching signature" << endl;
        return false;
    }

    return true;
}


string CoupledClusterDiagram::AssembleWickExpression() const {

    if (!wick->Ready()) {
        return "";
    }

    bool show_external = true;
    string sign_expr, diag_expr, perm_str, symm_str, sum_indices_str;

    wick->GetDiagramStrings(diag_expr, perm_str, sign_expr, symm_str, sum_indices_str, show_external);
    symm_str  = this->GetSymmetryFactorString();
    
    size_t eq_pos = diag_expr.find('=');
    if (eq_pos == string::npos) eq_pos == 0;
    
    
    if (sum_indices_str.size()>0) diag_expr.insert(eq_pos + 1, "\\sum_{" + sum_indices_str + "} "); 
    diag_expr.insert(eq_pos + 1, perm_str);
    diag_expr.insert(eq_pos + 1, symm_str);
    diag_expr.insert(eq_pos + 1, sign_expr + " ");
    diag_expr.insert(eq_pos + 1, " ");

    if (show_external && !this->HasVirtualVertex()) {
        diag_expr.insert(0, "E =");
    }

    return diag_expr;

}


string CoupledClusterDiagram::FindDiagramLatexExpression(
    bool show_ext/*=true*/
    ) const 
    {
    
    return this->GetExpressionFromWick();
}



string CoupledClusterDiagram::FindOptEinsumExpression(
    const string& storage_convention
    ) const {

    if (!wick->Ready()) {
        return "";
    }

    bool show_external = true;
    string sign_expr, contraction_string, tensor_arguments;
    string output_name, perm_str, sum_indices_str;

    wick->GetEinsumString(
        contraction_string, tensor_arguments, output_name, perm_str,
        sign_expr, sum_indices_str, show_external, storage_convention
    );
    if (output_name.empty() || contraction_string.empty()) {
        return "";
    }

    string rhs = sign_expr;
    if (symmetry_factor > 1) {
        std::ostringstream coefficient;
        coefficient << 1.0 / static_cast<double>(symmetry_factor);
        rhs += coefficient.str() + " * ";
    }
    rhs += "contract('" + contraction_string + "'";
    if (!tensor_arguments.empty()) {
        rhs += ", " + tensor_arguments;
    }
    rhs += ")";

    vector<string> helpers;
    string permutation;
    std::istringstream permutation_stream(perm_str);
    while (permutation_stream >> permutation) {
        if (
            permutation.size() != 5 || permutation[0] != 'P' ||
            permutation[1] != '(' || permutation[4] != ')'
        ) continue;

        const string first_index(1, permutation[2]);
        const string second_index(1, permutation[3]);
        const bool particles =
            std::find(Particle_inds.begin(), Particle_inds.end(), first_index) != Particle_inds.end() &&
            std::find(Particle_inds.begin(), Particle_inds.end(), second_index) != Particle_inds.end();
        const bool holes =
            std::find(Hole_inds.begin(), Hole_inds.end(), first_index) != Hole_inds.end() &&
            std::find(Hole_inds.begin(), Hole_inds.end(), second_index) != Hole_inds.end();
        if (particles) helpers.push_back("pAB");
        else if (holes) helpers.push_back("pIJ");
    }
    for (auto helper = helpers.rbegin(); helper != helpers.rend(); ++helper) {
        rhs = *helper + "(" + rhs + ")";
    }

    return output_name + " += " + rhs;
}



// FM: One can cancel some equivalent amplitudes in the symmetry factor by removing permutation opetaors
// See Bartlett, 10.2, Fig. 10.1, Rule 10.
int CoupledClusterDiagram::FindEquivalentAmplitudesFactor() const {

    int factor = 1;
    for (const auto& group : equivalent_vertices) {
        int group_size = group.size();
        if (group_size > 1) {
            factor *= factorials[group_size]; // Factorial of the group size
        }
    }
    return factor;
}


shared_ptr<Diagram> CoupledClusterDiagramManager::CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const { 
    return make_shared<CoupledClusterDiagram>(mat, vertices_in); 
}
 
// TODO HERE To implement
bool CoupledClusterDiagramManager::CanVerticesConnect(int i, int j) const {
    return true;
}

// Check whether the present configuration of vertices is admissible
// and may produce a non-zero number of diagrams.
bool CoupledClusterDiagramManager::CheckVertices() const {
    
    const Vertex* hamiltonian = nullptr;
    const Vertex* external = nullptr;

    int n_hamiltonian = 0;
    int n_external = 0;
    int amplitude_excitation = 0;

    for (const auto& vertex : vertices) {
        if (vertex->IsHVertex()) {
            hamiltonian = vertex.get();
            ++n_hamiltonian;
        }
        else if (vertex->IsVirtual()) {
            external = vertex.get();
            ++n_external;
        }
        else if (vertex->IsAmplitude()) {
            amplitude_excitation += vertex->GetExcitationLevel();
        }
    }

    if (n_hamiltonian!=1 || n_external>1) return false;

    // The max. excitation level of the Hamiltonian is given by the number of legs divided by 2
    const int hamiltonian_excitation = (hamiltonian->GetNin() + hamiltonian->GetNout()) / 2;
    const int external_excitation = (1==n_external) ? std::abs(external->GetExcitationLevel()) : 0;


    // Example: T2^2 does not contribute to the energy as e(T2)=4, |max e(v)|=-2, and e(ext)=0. So, 4-2>0, and we skip this configuration. 
    bool cond = amplitude_excitation - hamiltonian_excitation <= external_excitation;

    return cond;
}
