#include <algorithm>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "CoupledClusterDiagram.h"
#include "Diagram.h"
using std::make_shared;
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

/**
 * Each product is a multiset of cluster vertices, built from the integer
 * sequences giving how many copies of each level enter.
 */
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
    this->SetDiagramType("CC");
}


void CoupledClusterDiagram::InitNull() {
    Diagram::InitNull();
    this->SetDiagramType("CC");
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
  
    if (has_Hvertex) {

        // Impose a canonical order on equivalent amplitudes and reject
        // redundant diagrams.
        for (int i=0; i<vertices.size(); ++i) {
            
            if ( !vertices[i]->IsAmplitude() ) continue;
            int conn_i_H = adjacency_matrix(i, pos_Hvertex) + adjacency_matrix(pos_Hvertex, i);
    
            for (int j=i+1; j<vertices.size(); ++j) {
                if ( !vertices[j]->IsAmplitude() ) continue;
                if ( !vertices[i]->IsEquivalentTo(vertices[j]) ) continue; 
                
                // First count the n. of connections with the H vertex. 
                // If equal, count n. of lines directed towards H.
                int conn_j_H = adjacency_matrix(j, pos_Hvertex) + adjacency_matrix(pos_Hvertex, j);
                if ( conn_i_H < conn_j_H ) { is_valid = false; }
                else if ( conn_i_H == conn_j_H && 
                    adjacency_matrix(i, pos_Hvertex)<adjacency_matrix(j, pos_Hvertex) 
                ) { 
                    is_valid = false; 
                }
                
                if (!is_valid) return false;
            }
        }

    }
    
    return is_valid;
}



/**
 * Connected in the coupled-cluster sense: besides graph connectivity, every
 * amplitude must share at least one line with the Hamiltonian, as in
 * `(H e^T)_C`.
 */
bool CoupledClusterDiagram::CheckIsConnected() {
    
    bool connected = Diagram::CheckIsConnected();
    if (!connected && want_connected) {
        is_connected = false;
        return false;
    }
    
    if (!has_Hvertex) return true;      // If no H vertex, we consider the diagram connected.

    // Check that amplitudes are connected to the Hamiltonian (if the H vertex is present),
    // as in (H e^{T})_C or (\bar{H} R)_C
    for (int i=0; i<vertices.size(); ++i) {

        auto &vert = vertices[i];
        if ( !vert->IsAmplitude() ) continue;

        int conn_i_H = adjacency_matrix(i, pos_Hvertex) + adjacency_matrix(pos_Hvertex, i);
        if (conn_i_H == 0) {
            connected = false;
            break;
        }
    }

    is_connected = connected;
    return connected;
}

/** Find equivalent amplitudes and set the symmetry factor from them and the internal lines. */
void CoupledClusterDiagram::PostProcess() {
    Diagram::PostProcess();
    this->equivalent_vertices = FindEquivalentAmplitudes();
    this->symmetry_factor  = this->FindInternalLinesFactor() * this->FindEquivalentAmplitudesFactor();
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


/** Order the operator strings for Wick's theorem: external vertex, Hamiltonian, then amplitudes. */
vector<int> CoupledClusterDiagram::GetWickVertexOrder() const {
    vector<int> indices;
    if (HasVirtualVertex()) indices.push_back(GetVirtualVertexPosition());
    if (HasHVertex()) indices.push_back(GetHVertexPosition());

    for (int index = 0; index < static_cast<int>(vertices.size()); ++index) {
        if (vertices[index]->IsVirtual() || vertices[index]->IsHVertex()) {
            continue;
        }
        indices.push_back(index);
    }
    return indices;
}


/**
 * Determine the diagram expression using Wick's theorem, with the contraction
 * pattern specified by the adjacency matrix.
 */
string CoupledClusterDiagram::FindDiagramLatexExpression(
    bool show_ext/*=true*/
    ) const 
    {
    
    if (!is_valid) { return "";}
    return AssembleWickLatexExpression(true);
}



string CoupledClusterDiagram::FindOptEinsumExpression(
    const string& storage_convention
    ) const {

    if (!wick->Ready()) {
        return "";
    }

    bool show_external = true;
    string sign_expr, contraction_string, tensor_arguments;
    string output_name, sum_indices_str;
    vector<string> bra_ket_perm;

    wick->GetEinsumString(
        contraction_string, tensor_arguments, output_name,
        bra_ket_perm,
        sign_expr, sum_indices_str, show_external, storage_convention
    );
    if (output_name.empty() || contraction_string.empty()) {
        return "";
    }

    // Build the contraction and wrap only it in the permutation operators, so
    // the sign and numerical factor stay exposed in front:
    //   O += <sign><factor> * pAB(pIJ(contract(...))).
    string contraction = "contract('" + contraction_string + "'";
    if (!tensor_arguments.empty()) {
        contraction += ", " + tensor_arguments;
    }
    contraction += ")";
    contraction = wick->WrapEinsumPermutationOperators(contraction, bra_ket_perm);

    string prefactor = sign_expr;
    if (symmetry_factor > 1) {
        std::ostringstream coefficient;
        coefficient << 1.0 / static_cast<double>(symmetry_factor);
        prefactor += coefficient.str() + " * ";
    }

    return output_name + " += " + prefactor + contraction;
}


shared_ptr<Diagram> CoupledClusterDiagramManager::CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const { 
    return make_shared<CoupledClusterDiagram>(mat, vertices_in); 
}
 
bool CoupledClusterDiagramManager::CanVerticesConnect(int i, int j) const {
    if ( vertices[i]->IsAmplitude() && vertices[j]->IsAmplitude() ) return false;
    return true;
}

/**
 * Accept a vertex set with exactly one Hamiltonian and at most one external
 * vertex, skipping sets whose amplitudes excite more than the Hamiltonian can
 * de-excite down to the external excitation level.
 */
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

    const string hamiltonian_signature =
        hamiltonian->GetName() + ":" + hamiltonian->GetOrigMbString();
    if (
        hamiltonian->HasMbSignature() &&
        std::find(
            warned_hamiltonian_signatures.begin(),
            warned_hamiltonian_signatures.end(),
            hamiltonian_signature
        ) == warned_hamiltonian_signatures.end()
    ) {
        std::cout << "Warning! Safer to declare Hamiltonian vertex with (Nout,Nin) signature."
                  << std::endl;
        warned_hamiltonian_signatures.push_back(hamiltonian_signature);
    }

    // The max. excitation level of the Hamiltonian is given by the number of legs divided by 2
    const int hamiltonian_excitation = (hamiltonian->GetNin() + hamiltonian->GetNout()) / 2;
    const int external_excitation = (1==n_external) ? std::abs(external->GetExcitationLevel()) : 0;


    // Example: T2^2 does not contribute to the energy as e(T2)=4, |max e(v)|=-2, and e(ext)=0. So, 4-2>0, and we skip this configuration. 
    bool cond = amplitude_excitation - hamiltonian_excitation <= external_excitation;

    return cond;
}
