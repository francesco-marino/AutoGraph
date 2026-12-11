#include <algorithm>
#include <cctype>
#include <memory>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

using std::cout;
using std::endl;
using std::make_shared;
using std::sort, std::find;
using std::vector;

#include "Parser.h"
#include "Vertex.h"
#include "Wick.h"

void DiagStats::Reset() {
    directions.clear();
    omega_denominators = 0;
}

void DiagStats::AddDenominator(int direction) {
    directions.push_back(direction);
    if (direction != 0) ++omega_denominators;
}

// Development: diagnostic helper, not called in the main workflow.
string DiagStats::Print() const {
    std::ostringstream output;
    output << "DiagStats: " << (IsDynamic() ? "dynamic" : "static")
           << "; omega denominators: " << omega_denominators
           << "; time ordering: ";
    if (directions.empty()) output << "none";
    for (size_t i = 0; i < directions.size(); ++i) {
        if (i > 0) output << " -> ";
        output << (directions[i] > 0 ? "forward" :
                   directions[i] < 0 ? "backward" : "static");
    }
    return output.str();
}


string FieldOp::GetString() const {
    
    std::ostringstream oss;
    oss << this->name;
    if (is_creation) oss << "^{\\dagger}";
    oss << " ";
    return oss.str();
}

/** Return `p`, `h`, or `g` according to the operator index name. */
string FieldOp::GetIndexType() const {
    if ( Particle_inds.end() != find(Particle_inds.begin(), Particle_inds.end(), name) ) return "p";
    if ( Hole_inds.end() != find(Hole_inds.begin(), Hole_inds.end(), name) ) return "h";
    if ( Generic_inds.end() != find(Generic_inds.begin(), Generic_inds.end(), name) ) return "g";
    if (name.rfind("@p", 0) == 0) return "p";
    if (name.rfind("@h", 0) == 0) return "h";
    if (name.rfind("@g", 0) == 0) return "g";
    return "x"; // Unknown type
}


string MbOperator::GetString() const {
    std::ostringstream oss;
    oss << "{ ";
    for (const auto& op : ops) {
        oss << op->GetString();
    }
    oss << "}";
    return oss.str();
}

// Development: used only by ExampleWick.
MbOperator::MbOperator(
    string mb_string, 
    string name/*=""*/, 
    bool external/*=false*/
    ) : 
        name(name), is_external(external), has_fixed_signature(false)
{
    vector<string> bra_indices, ket_indices;
    if (!ProcessMbString(mb_string, bra_indices, ket_indices, false)) {
        throw std::invalid_argument(
            "Invalid many-body operator (expected bra,ket): " + mb_string
        );
    }
    BuildFromMbString(bra_indices, ket_indices, external);
    GetCreationAndAnnihilationOperators();
}


// Unused: not called anywhere in AutoGraph.
MbOperator::MbOperator(string mb_string, shared_ptr<Vertex> vertex) :
    vertex(vertex),
    name(vertex->GetLatexSymbol()),
    is_external(vertex->IsVirtual()),
    has_fixed_signature(vertex->HasMbSignature() && !vertex->IsHVertex()) {
    vector<string> bra_indices, ket_indices;
    if (!ProcessMbString(mb_string, bra_indices, ket_indices, false)) {
        throw std::invalid_argument(
            "Invalid many-body operator (expected bra,ket): " + mb_string
        );
    }
    BuildFromMbString(bra_indices, ket_indices, is_external);
    GetCreationAndAnnihilationOperators();
}


// Unused: not called anywhere in AutoGraph.
MbOperator::MbOperator(
    const vector<string>& bra_indices,
    const vector<string>& ket_indices,
    string name,
    bool external
) : name(name), is_external(external), has_fixed_signature(false) {
    BuildFromMbString(bra_indices, ket_indices, external);
    GetCreationAndAnnihilationOperators();
}


MbOperator::MbOperator(
    const vector<string>& bra_indices,
    const vector<string>& ket_indices,
    shared_ptr<Vertex> vertex
) :
    vertex(vertex),
    name(vertex->GetLatexSymbol()),
    is_external(vertex->IsVirtual()),
    has_fixed_signature(vertex->HasMbSignature() && !vertex->IsHVertex()) {
    BuildFromMbString(bra_indices, ket_indices, is_external);
    GetCreationAndAnnihilationOperators();
}


/** Check that operator indices have the correct signature after contraction. */
bool MbOperator::HasMatchingSignature() const {
    
    bool match = true;
    if (!HasFixedMbSignature()) return true;

    // Find the signature of the underlying vertex
    int np_out, nh_out, np_in, nh_in, na_out, na_in;
    vertex->GetSignature(np_out, nh_out, na_out, np_in, nh_in, na_in);

    // Count the actual number of creation and annihilation operators in this MbOperator
    int np_out_actual = 0, nh_out_actual = 0;
    int np_in_actual = 0, nh_in_actual = 0;
    int na_out_actual = 0, na_in_actual = 0;

    for (const auto& op : ops) {
        string index_type = op->GetIndexType();
        if (op->IsCreation() ) {
            if (index_type == "p") np_out_actual++;
            else if (index_type == "h") nh_out_actual++;
            else if (index_type == "g") na_out_actual++;
        } else if (!op->IsCreation() ) {
            if (index_type == "p") np_in_actual++;
            else if (index_type == "h") nh_in_actual++;
            else if (index_type == "g") na_in_actual++;
        }
    }

    if (np_out != np_out_actual || np_in != np_in_actual ||
        nh_out != nh_out_actual || nh_in != nh_in_actual ||
        na_out != na_out_actual || na_in != na_in_actual
    ) {
        match = false;
    }

    // cout << "MbOperator: " << name << " has matching signature? " << (match ? "Yes" : "No") << endl;

    return match;
}
/** Add complete index tokens, reversing the annihilation side as required. */
void MbOperator::BuildFromMbString(
    const vector<string>& bra_indices,
    const vector<string>& ket_indices,
    bool external
    ) {
    if ( !external) {
        // Add bra operators (creation operators)
        for (const string& index : bra_indices) {
            AddOperator(index, true, true);  // Assuming creation and fermionic
        }
        // Add ket operators (annihilation operators) in reverse order
        for (auto it = ket_indices.rbegin(); it != ket_indices.rend(); ++it) {
            AddOperator(*it, false, true);  // Assuming annihilation and fermionic
        }
    }
    else {
        // External clusters are e.g. <\Phi^{ab}_{ij}, which means
        // {i^\dagger j^\dagger ba } 
        // Here, the ket part is already sorted in the correct order but is interpreted as creation operators.
        // The bra part is added in reverse order to the list and as annihilation operators.
        for (const string& index : ket_indices) {
            AddOperator(index, true, true);  // Assuming creation and fermionic
        }
        for (auto it = bra_indices.rbegin(); it != bra_indices.rend(); ++it) {
            AddOperator(*it, false, true);  // Assuming annihilation and fermionic
        }
    }

    // Mark the operators as external if the external flag is set
    for (auto& op : ops) {
        op->SetExternal(external);
    }

    return;
}

void MbOperator::CountOperatorTypes(
    int &creation_count, 
    int &annihilation_count) const {

    creation_count = 0;
    annihilation_count = 0;

    for (const auto& op : ops) {
        if (op->IsCreation()) {
            ++creation_count;
        } else {
            ++annihilation_count;
        }
    }
    return;
}


// Unused: not called anywhere in AutoGraph.
void MbOperator::AddOperator(FieldOp& op) { 
    op.SetPosInCluster(ops.size());  // Set the position of the operator within the cluster
    ops.push_back( make_shared<FieldOp>(op) ); 
}

void MbOperator::AddOperator(
    const string& name, 
    bool is_creation, 
    bool is_fermionic 
) {    
    FieldOp op(name, is_creation, is_fermionic);
    op.SetPosInCluster(ops.size());  
    ops.push_back(make_shared<FieldOp>(op));
}

/** List the operator indices. */
string MbOperator::GetIndicesString() const {

    string tmp;
    string cre, ann;

    for (const auto& op : ops) {
        if (op->IsCreation()) {
            cre += op->GetName();
        }
    }
    for (const auto& op : ops) {
        if (!op->IsCreation()) {
            ann += op->GetName();
        }
    }

    reverse(ann.begin(), ann.end());
    if (IsExternal()) {
        swap(cre, ann);  // For external clusters, swap the order of creation and annihilation strings
    }
    tmp = cre + ann;

    return tmp;
}

string MbOperator::GetEinsumIndicesString(const string& storage_convention) const {

    (void)storage_convention;

    string cre, ann;
    for (const auto& op : ops) {
        if (op->IsCreation()) {
            cre += op->GetName();
        }
        else {
            ann += op->GetName();
        }
    }

    reverse(ann.begin(), ann.end());
    if (IsExternal()) {
        swap(cre, ann);
    }

    const string signature = cre + ann;
    if (!vertex || !vertex->IsHVertex()) {
        return signature;
    }

    const string conjugate_signature = ann + cre;
    string signature_types;
    string conjugate_types;
    for (const auto& op : ops) {
        if (op->IsCreation()) {
            signature_types += op->GetIndexType();
        }
    }
    for (auto it = ops.rbegin(); it != ops.rend(); ++it) {
        if (!(*it)->IsCreation()) {
            signature_types += (*it)->GetIndexType();
        }
    }
    const size_t creation_size = cre.size();
    conjugate_types = signature_types.substr(creation_size) +
        signature_types.substr(0, creation_size);

    const bool has_particle_hole_signature =
        signature_types.find_first_not_of("ph") == string::npos;
    return has_particle_hole_signature && signature_types < conjugate_types
        ? conjugate_signature : signature;
}

string MbOperator::GetAmcIndicesString() const {
    return GetIndicesString();
}

string MbOperator::GetAmcTensorString() const {
    return vertex ? vertex->GetName() : name;
}

/** Return the Python tensor operand in the selected storage convention. */
string MbOperator::GetEinsumTensorString(const string& storage_convention) const {

    (void)storage_convention;

    string signature;
    string cre, ann;
    for (const auto& op : ops) {
        if (op->IsCreation()) {
            cre += op->GetIndexType();
        }
        else {
            ann += op->GetIndexType();
        }
    }

    reverse(ann.begin(), ann.end());
    if (IsExternal()) {
        swap(cre, ann);
    }
    signature = cre + ann;

    if (IsExternal()) {
        return "O_" + signature;
    }

    if (!vertex) {
        return name + "_" + signature;
    }

    if (vertex->IsAmplitude()) {
        const string mb_string = vertex->GetMbString();
        if (mb_string == "p,h") return "t1";
        if (mb_string == "pp,hh") return "t2";
        if (mb_string == "ppp,hhh") return "t3";
        return vertex->GetLatexSymbol() + "_" + signature;
    }

    if (!vertex->IsHVertex()) {
        return vertex->GetLatexSymbol() + "_" + signature;
    }

    const bool has_particle_hole_signature =
        signature.find_first_not_of("ph") == string::npos;
    string canonical_signature = signature;
    const string conjugate_types = ann + cre;
    // NuLattice stores the particle-leading orientation.  Conjugate when the
    // creation/annihilation-group-swapped p/h signature is canonical instead.
    const bool conjugate = has_particle_hole_signature &&
        signature < conjugate_types;
    if (conjugate) {
        canonical_signature = conjugate_types;
    }

    string hamiltonian_name;
    if (vertex->GetNout() == 1) hamiltonian_name = "f";
    else if (vertex->GetNout() == 2) hamiltonian_name = "v";
    else if (vertex->GetNout() == 3) hamiltonian_name = "w";
    else hamiltonian_name = vertex->GetLatexSymbol();

    hamiltonian_name += "_" + canonical_signature;
    return conjugate ? "np.conj(" + hamiltonian_name + ")" : hamiltonian_name;
}



// Unused: not called anywhere in AutoGraph.
void MbOperator::GetCreationAndAnnihilationStrings(
    string &cre_str, 
    string &ann_str
) {

    int creation_count = 0, annihilation_count = 0;
    CountOperatorTypes(creation_count, annihilation_count);

    cre_str.clear();
    ann_str.clear();

    if (creation_count>0) {
        for (const auto& op : ops) {
            if (op->IsCreation()) {
                cre_str += op->GetName();
            }
        }
    }
    if (annihilation_count>0) {
        for (const auto& op : ops) {
            if (!op->IsCreation()) {
                ann_str += op->GetName();
            }
        }
        std::reverse(ann_str.begin(), ann_str.end());
    }

    return;
}


string MbOperator::GetTensorString(
    bool include_field_ops/*=false*/
    ) const {

    int creation_count = 0, annihilation_count = 0;
    CountOperatorTypes(creation_count, annihilation_count);
    
    std::ostringstream oss;
    string ann_str;
    string cre_str;

    oss << name;

    if (creation_count>0) {
        for (const auto& op : ops) {
            if (op->IsCreation()) {
                cre_str += op->GetName();
            }
        }
        cre_str = "{" + cre_str + "}";
    }

    if (annihilation_count>0) {
        for (const auto& op : ops) {
            if (!op->IsCreation()) {
                ann_str += op->GetName();
            }
        }
        std::reverse(ann_str.begin(), ann_str.end());
        ann_str = "{" + ann_str + "}";
    }

    if (IsExternal()) {
        std::swap(cre_str, ann_str);  // For external clusters, swap the order of creation and annihilation strings
    }

    if ( !cre_str.empty() ) oss << "^" << cre_str;
    if ( !ann_str.empty() ) oss << "_" << ann_str;

    if ( cre_str.empty() && ann_str.empty() ) {
        oss << this->GetString();
    }

    if (include_field_ops) {
        oss << this->GetString();
    }

    return oss.str();
}


void MbOperator::GetCreationAndAnnihilationOperators() {
    
    creation_ops.clear();
    creation_indices.clear();
    for (auto& op : ops) {
        if (op->IsCreation()) {
            creation_ops.push_back(op);
            creation_indices.push_back(op->GetPosInCluster());
        }
    }

    annihilation_ops.clear();
    annihilation_indices.clear();
    for (auto& op : ops) {
        if (!op->IsCreation()) {
            annihilation_ops.push_back(op);
            annihilation_indices.push_back(op->GetPosInCluster());
        }
    }
    
    return;
}


/** Find the permutation sign for up to four indices numbered from zero. */
int MbOperator::FindPermutationSign(const vector<int>& indices) const {
    
    int n = indices.size();
    if (1==n) return 1;  // A single element has a permutation sign of 1

    if (2==n) {
        if ( indices==vector<int>{0,1} ) return 1;
        if ( indices==vector<int>{1,0} ) return -1;
    }
    else if (3==n) {
        if ( indices==vector<int>{0,1,2} ) return 1;
        if ( indices==vector<int>{0,2,1} ) return -1;
        if ( indices==vector<int>{1,0,2} ) return -1;
        if ( indices==vector<int>{1,2,0} ) return 1;
        if ( indices==vector<int>{2,0,1} ) return 1;
        if ( indices==vector<int>{2,1,0} ) return -1;
    }
    else if (4==n) {
        if ( indices==vector<int>{0,1,2,3} ) return 1;
        if ( indices==vector<int>{0,1,3,2} ) return -1;
        if ( indices==vector<int>{0,2,1,3} ) return -1;
        if ( indices==vector<int>{0,2,3,1} ) return 1;
        if ( indices==vector<int>{0,3,1,2} ) return 1;
        if ( indices==vector<int>{0,3,2,1} ) return -1;
        if ( indices==vector<int>{1,0,2,3} ) return -1;
        if ( indices==vector<int>{1,0,3,2} ) return 1;
        if ( indices==vector<int>{1,2,0,3} ) return 1;
        if ( indices==vector<int>{1,2,3,0} ) return -1;
        if ( indices==vector<int>{1,3,0,2} ) return -1;
        if ( indices==vector<int>{1,3,2,0} ) return 1;
        if ( indices==vector<int>{2,0,1,3} ) return 1;
        if ( indices==vector<int>{2,0,3,1} ) return -1;
        if ( indices==vector<int>{2,1,0,3} ) return -1;
        if ( indices==vector<int>{2,1,3,0} ) return 1;
        if ( indices==vector<int>{2,3,0,1} ) return 1;
        if ( indices==vector<int>{2,3,1,0} ) return -1;
        if ( indices==vector<int>{3,0,1,2} ) return -1;
        if ( indices==vector<int>{3,0,2,1} ) return 1;
        if ( indices==vector<int>{3,1,0,2} ) return 1;
        if ( indices==vector<int>{3,1,2,0} ) return -1;
        if ( indices==vector<int>{3,2,0,1} ) return -1;
        if ( indices==vector<int>{3,2,1,0} ) return 1;
    }

    return 0;
}



void MbOperator::SortOperatorsByName(
    bool are_creation,
    int &sign)
{

    vector<shared_ptr<FieldOp>>& operators =
        (are_creation) ? creation_ops : annihilation_ops;

    if (operators.size() <= 1) {
        sign = 1;
        return;
    }

    // Assume that the operators are all creation or all annihilation operators. 
    // Sort them by name and compute the sign of the permutation.

    vector<int> indices(operators.size());
    for (int i=0; i<operators.size(); ++i) { indices[i] = i; }

    sort(indices.begin(), indices.end(), [&](int i, int j) {
        if (are_creation) {
            return operators[i]->GetName() < operators[j]->GetName();
        } else {    // Annihilation operators are sorted in reverse order
            return operators[i]->GetName() > operators[j]->GetName();
        }
    });

    // Compute the sign of the permutation
    sign = FindPermutationSign(indices);

    vector<shared_ptr<FieldOp>> sorted = ops;  // Copy the original operators

    for (int i=0; i<indices.size(); ++i) {
        // Map from the indices in bra/ket to the original positions in the ops vector
        int ind_orig = operators[ i ]->GetPosInCluster();
        int ind_new  = operators[ indices[i] ]->GetPosInCluster();
        sorted[ind_orig] = ops[ ind_new ];  
    }
    ops = sorted;  // Update the original ops vector with the sorted operators

    return;
}


string Wick::GetString() const {
    std::ostringstream oss;
    for (const auto& cluster : clusters) {
        oss << cluster->GetString() << " ";
    }
    oss << endl;
    return oss.str();
}


bool Wick::IsTimeOrdered() const {
    return ("TimeOrdered"==diag_type);
}

void Wick::PrepareForContraction() {

    int op_num = 0;
    flattened_ops.clear();

    // Coupled-cluster contractions place the external cluster before the
    // Hamiltonian. 
    if (HasHamiltonianCluster()) {
        for (int ic=0; ic<clusters.size(); ++ic) {
            if (clusters[ic]->IsExternal()) {
                std::swap(clusters[0], clusters[ic]);
                break;
            }
        }
    }

    for (int ic=0; ic<clusters.size(); ++ic) {
        auto &ops = clusters[ic]->GetOperators();
        for (auto& op : ops) {
            // Cluster numbers index both the insertion order and adjacency matrix.
            op->SetClusterNum(ic);
            op->SetContracted(false);    // Reset contracted status
            op->SetOpNum(op_num++);      // Assign operator number for debugging
            flattened_ops.push_back(op);
        }
    }

    return;
}

bool Wick::HasHamiltonianCluster() const {
    for (const auto& cluster : clusters) {
        if (cluster->vertex && cluster->vertex->IsHVertex()) {
            return true;
        }
    }
    return false;
}


bool Wick::HasExternalCluster() const {
    for (const auto& cluster : clusters) {
        if (cluster->IsExternal() ) {
            return true;
        }
    }
    return false;
}

void Wick::Init() {
    sign = 1;
    clusters.clear();
    flattened_ops.clear();
    external_cluster.reset();
    contracted = false;
    denominator_cuts.clear();
    energy_denominators.clear();
    diag_stats.Reset();
    denominator_sign = 1;
}


bool Wick::Contract(const IntMat& adj_matrix) {

    int sign = 1;  // Initialize the sign of the contraction
    bool debug = false;  // Development: set to true for diagnostic output.

    if ( adj_matrix.n_cols!=clusters.size()) return false;
    if ( !this->CheckAdjacencyMatrix(adj_matrix) ) return false;

    this->PrepareForContraction();  

    // Development: the counts are only printed when debug is set in CountVertices.
    CountVertices();  // Count the number of vertices in each cluster for debugging

    // Print cluster names
    if (debug) {
        for (int ic=0; ic<clusters.size(); ++ic) {
            cout << "Cluster " << ic << ": " << clusters[ic]->GetString() << endl;
        }
    }

    for (int ic1=0; ic1<clusters.size(); ++ic1) {
        for (int ic2=0; ic2<clusters.size(); ++ic2) {
            
            if (ic1==ic2) continue;  // Skip self-contraction
            if (adj_matrix(ic1, ic2) == 0) continue;  // No contraction between these clusters

            auto& ops1 = clusters[ic1]->GetOperators();
            auto& ops2 = clusters[ic2]->GetOperators();

            int conns = adj_matrix(ic1, ic2);

            if (debug) { cout << "Contracting clusters " << ic1 << " and " << ic2 << " with adjacency matrix value: " << adj_matrix(ic1, ic2) << endl; }
            
            // We look pairs of operators going from the first cluster to the second cluster. 
            // The first operator must be a creation operator and the second an annihilation operator.
            while (conns > 0) {
                bool made_progress = false;

                for (auto& op1 : ops1) {
                    if ( op1->IsContracted() ) continue;  
                    if ( !op1->IsCreation()) continue;  // Only consider creation operators from cluster 1

                    // cout << "1: " << op1->GetString() << " (cluster " << ic1 << ")" << endl;
                    
                    int flip_sign = 1;
                    bool can_match = false;

                    for (auto& op2 : ops2) {
                        if ( op2->IsContracted() ) continue; 
                        if ( op2->IsCreation()) continue; 
                        if (0==conns) break;  // If no more connections are needed, break 

                        // cout << "2: " << op2->GetString() << " (cluster " << ic2 << ")" << endl;

                        can_match = this->CanMatch(*op1, *op2);
                        if (!can_match) continue;  // If they cannot match, continue to the next operator in ops2
                        
                        if (can_match & debug) {
                            cout <<  "Contract: " << op1->GetString() << " and " << op2->GetString() << endl;
                        }

                        //cout << "Contracted pair: " << op1->GetString() << " and " << op2->GetString() ;
                        ContractPair(*op1, *op2, flip_sign, can_match);
                        sign *= flip_sign;
                        --conns;
                        made_progress = true;
                        //cout << GetString() << endl;
                        if (can_match) break;  // Move to the next operator in ops1 after a successful match

                    }
                }

                if (!made_progress) return false;
            }

        }
    }

    if (!this->CanonicalizeIndices()) return false;

    this->sign = sign;  // Store the final sign of the contraction
    this->SortIndices();  // Sort the operators within each cluster after contraction
    if (IsTimeOrdered() && !this->FindDenominators()) return false;
    this->contracted = true;

    if (debug) {
        cout << "Fully contracted? : " << (IsFullyContracted() ? "Yes" : "No") << endl;
        cout << "Final sign of the contraction: " << sign << endl;
        cout << "String representation: " << GetString() << endl;

        for (auto &mbop: clusters) {
            cout << "Tensor string: " << mbop->GetTensorString(true) << endl;
        }
        cout << GetString() << endl;
    }

    return true;
}


/** Rename complete contraction lines before character-based output processing. */
bool Wick::CanonicalizeIndices() {
    vector<string> line_names(flattened_ops.size());
    size_t particle_count = 0;
    size_t hole_count = 0;
    size_t generic_count = 0;

    auto line_key = [](const shared_ptr<FieldOp>& op) {
        if (!op->IsContracted()) return op->GetOpNum();
        return std::min(op->GetOpNum(), op->GetContractionPartner());
    };

    auto assign_line = [&](const shared_ptr<FieldOp>& op) {
        const int key = line_key(op);
        if (key < 0 || key >= static_cast<int>(line_names.size())) return false;
        if (!line_names[key].empty()) return true;

        const vector<string>* names = nullptr;
        size_t* count = nullptr;
        const string type = op->GetIndexType();
        if (type == "p") {
            names = &Particle_inds;
            count = &particle_count;
        }
        else if (type == "h") {
            names = &Hole_inds;
            count = &hole_count;
        }
        else if (type == "g") {
            names = &Generic_inds;
            count = &generic_count;
        }
        else {
            cout << "Error: cannot canonicalize unknown index type." << endl;
            return false;
        }

        if (*count >= names->size()) {
            cout << "Error: ran out of canonical "
                 << (type == "p" ? "particle" : type == "h" ? "hole" : "generic")
                 << " indices." << endl;
            return false;
        }
        line_names[key] = (*names)[(*count)++];
        return true;
    };

    // External indices are named in the same bra/ket order used for output.
    for (const auto& cluster : clusters) {
        if (!cluster->IsExternal()) continue;
        const auto& ops = cluster->GetOperators();
        for (auto it = ops.rbegin(); it != ops.rend(); ++it) {
            if (!(*it)->IsCreation() && !assign_line(*it)) return false;
        }
        for (const auto& op : ops) {
            if (op->IsCreation() && !assign_line(op)) return false;
        }
    }

    for (const auto& op : flattened_ops) {
        if (!assign_line(op)) return false;
    }

    // Assignment is delayed until every line has a canonical name.
    for (const auto& op : flattened_ops) {
        const int key = line_key(op);
        op->SetName(line_names[key]);
    }
    return true;
}


/** Find energy denominators in a time-ordered diagram. */
bool Wick::FindDenominators() {

    denominator_cuts.clear();
    energy_denominators.clear();
    diag_stats.Reset();
    denominator_sign = 1;

    vector<int> internal_vertices;
    for (int ic = 0; ic < static_cast<int>(clusters.size()); ++ic) {
        if (!clusters[ic]->IsExternal()) internal_vertices.push_back(ic);
    }
    if (internal_vertices.size() < 2) return true;
    denominator_cuts.resize(internal_vertices.size() - 1);

    bool external_one_body = false;
    for (const auto& cluster : clusters) {
        if (!cluster->IsExternal()) continue;
        external_one_body =
            cluster->GetCreationOperators().size() == 1 &&
            cluster->GetAnnihilationOperators().size() == 1;
    }

    // Each contracted pair has one creation operator. Its cluster is the
    // initial endpoint of the directed line.
    for (const auto& creation : flattened_ops) {
        
        if (!creation->IsCreation() || !creation->IsContracted()) continue;
        const int partner_index = creation->GetContractionPartner();
        const auto& annihilation = flattened_ops[partner_index];

        const int initial = creation->GetClusterNum();
        const int final = annihilation->GetClusterNum();
        const int flow = (final > initial) ? 1 : -1;
        const bool external = creation->IsExternal() || annihilation->IsExternal();

        for (int cut = 0; cut < static_cast<int>(denominator_cuts.size()); ++cut) {
            // The cut must fall between the start and end of the line going from c^\dag to c.
            const int position = internal_vertices[cut];
            if (std::min(initial, final) > position ||
                std::max(initial, final) <= position) continue;

            WickCut& record = denominator_cuts[cut];
            if (external) {
                ++record.external_crossings;
                record.external_flow += flow;
            }
            else if (flow > 0) record.particles += creation->GetName();
            else record.holes += creation->GetName();
        }
    }

    for (auto& record : denominator_cuts) {
        sort(record.holes.begin(), record.holes.end());
        sort(record.particles.begin(), record.particles.end());
        const bool balanced_external_pair =
            record.external_crossings == 2 && record.external_flow == 0 &&
            external_one_body;
        if (record.external_crossings > 1 && !balanced_external_pair) {
            denominator_cuts.clear();
            energy_denominators.clear();
            diag_stats.Reset();
            denominator_sign = 1;
            return false;
        }
        if (record.holes.empty() && record.particles.empty()) continue;

        string denominator;
        if (record.external_flow != 0) {
            // sigma / (omega + sigma*Delta + i*sigma*eta), with Delta = holes - particles.
            const int sigma = -record.external_flow;
            const string sigma_char = sigma > 0 ? "+" : "-";
            denominator_sign *= sigma;
            diag_stats.AddDenominator(sigma);
            denominator = "\\Delta";
            if (!record.holes.empty()) denominator += "^{" + record.holes + "}";
            if (!record.particles.empty()) denominator += "_{" + record.particles + "}";
            denominator = "(\\omega " + sigma_char + " " + denominator +
                " " + sigma_char + " i\\eta)^{-1}";
        } else {
            diag_stats.AddDenominator(0);
            denominator = "\\epsilon";
            if (!record.holes.empty()) denominator += "^{" + record.holes + "}";
            if (!record.particles.empty()) denominator += "_{" + record.particles + "}";
        }
        energy_denominators.push_back(denominator);
        //cout << denominator << endl; // Keep the cut diagnostic output.
    }
    return true;
}


/** Check whether any row or column of the adjacency matrix sums to zero. */
bool Wick::CheckAdjacencyMatrix(const IntMat& adj_matrix) const {
    for (int i=0; i<adj_matrix.n_rows; ++i) {
        int row_sum = arma::sum(adj_matrix.row(i));
        int col_sum = arma::sum(adj_matrix.col(i));
        if (row_sum == 0 && col_sum == 0) {
            return false;  // Row i has no connections
        }
    }
    return true;
}


bool Wick::CanMatch(const FieldOp& op1, const FieldOp& op2) const {

    if (op1.GetClusterNum() == op2.GetClusterNum()) return false;  // Skip if they belong to the same cluster
    if (op1.IsContracted() || op2.IsContracted())   return false;
    if (op1.IsCreation() == op2.IsCreation()) return false;  // Both are creation or both are annihilation

    string type1 = op1.GetIndexType();
    string type2 = op2.GetIndexType();

    if ( type1=="p" && type2=="h" ) return false;  
    if ( type1=="h" && type2=="p" ) return false;

    return true;
}


void Wick::SortIndices() {

    // int swaps = 0;
    int sign  = 1;
    int sign_cre=1, sign_ann=1;

    for (auto &cluster : clusters) {
        cluster->SortOperatorsByName(true, sign_cre);        
        cluster->SortOperatorsByName(false, sign_ann);

        sign *= sign_cre * sign_ann;
    }

    this->sign *= sign;  // Update the overall sign of the Wick contraction

    return;
}


void Wick::ContractPair(
    FieldOp& op1, 
    FieldOp& op2,
    int &sign,
    bool &can_match
    ) {

    string name1 = op1.GetName();
    string name2 = op2.GetName();
    string name_first = (name1 < name2) ? name1 : name2;

    string type1 = op1.GetIndexType();
    string type2 = op2.GetIndexType();

    int p1 = op1.GetOpNum();
    int p2 = op2.GetOpNum();

    bool fixed_ext_signature = this->HasExternalFixedSignature();

    can_match = this->CanMatch(op1, op2);
    if (!can_match) return;

    // If one of the two operators is external and has a well-defined signature, force the other one to get its signature.
    if (op1.IsExternal() && fixed_ext_signature) {
        op2.SetName(name1);
    }
    else if (op2.IsExternal() && fixed_ext_signature) {
        op1.SetName(name2);
    }
    // Both p or h.
    else if ("g"!=type1 && "g"!=type2 && type1==type2 ) {
        op1.SetName(name_first);
        op2.SetName(name_first);
    }
    // One is generic and one is not. Prioritize p/h over the generic one.
    else if ("g"==type1 && "g"!=type2) {
        op1.SetName(name2);
    }
    else if ("g"!=type1 && "g"==type2) {
        op2.SetName(name1);
    }
    // Both are generic. No preference among the two.
    else if ("g"==type1 && "g"==type2) {
        op1.SetName(name_first);
        op2.SetName(name_first);
    }

    op1.SetContracted(true);
    op2.SetContracted(true);

    op1.SetContractionPartner(p2);
    op2.SetContractionPartner(p1);

    int distance = 0;
    if (p1 > p2) std::swap(p1, p2);  // Ensure p1 < p2 for distance calculation
    for (int i = p1 + 1; i < p2; ++i) {
        if (!flattened_ops[i]->IsContracted()) {
            ++distance;
        }
    }
    // cout << "Distance between operators: " << distance << endl;
    sign = (distance % 2 == 0) ? 1 : -1;  // No operator between them: no flip, 1 operator between them: 1 flip, etc.

}


bool Wick::IsFullyContracted() const {
    for (const auto& op : flattened_ops) {
        if (!op->IsContracted()) {
            cout << "Operator not contracted: " << op->GetString() << endl;
            return false;  // Found an operator that is not contracted
        }
    }
    return true;  // All operators are contracted
}
    

bool Wick::HasMatchingSignature() const {
    for (const auto& cluster : clusters) {
        if (!cluster->HasMatchingSignature()) {
            return false;
        }
    }
    return true;
}


string Wick::GetContractionString(
    bool show_external/*=false*/
    ) const {

    std::ostringstream oss;

    if (clusters.empty()) return "";  // No clusters, return empty string
    
    if (show_external) {
        for (const auto& cluster : clusters) {
            if (!cluster->IsExternal()) continue;
            oss << cluster->GetTensorString(false) << " = ";
        }
    }

    for (const auto& cluster : clusters) {
        if (cluster->IsExternal()) continue;
        oss << cluster->GetTensorString(false) << " ";
    }

    return oss.str();
}


string Wick::GetSumIndicesString() const {
    vector<string> vec;
    std::ostringstream oss;
    for (const auto& op : flattened_ops) {
        if (!op->IsContracted()) continue;
        if (op->IsExternal()) continue;  // Skip external operators
        if (flattened_ops[op->GetContractionPartner()]->IsExternal()) continue;
        if (op->GetContractionPartner() < op->GetOpNum()) continue;  // Only include one of the pair
        vec.push_back(op->GetName());
    }
    sort(vec.begin(), vec.end());
    for (string st: vec) oss << st;
    return oss.str();
}


vector<string> Wick::FindPermutationClasses(PermutationFormat format) {

    bool debug = false;  // Development: set to true for diagnostic output.
    vector<string> perm_strings_(2);

    auto &external_cluster = clusters[0];
    if (!external_cluster->IsExternal()) return perm_strings_;  // No external cluster, no permutation

    // We iterate over external indices i1, i2 and detect their contraction partners.
    auto &external_ops = external_cluster->GetOperators();
    int nbra = external_cluster->GetCreationOperators().size();
    int nket = external_cluster->GetAnnihilationOperators().size();

    if (nket<=1 && nbra<=1) return perm_strings_;

    // Strategy: look at the bra and ket of the external vertex (if present).
    // For each index within bra/ket, detect the corresponding contracted indices.
    // If the contracted operators are equivalent between each other (ie, they belong to the same cluster), continue.
    // Otherwise, need to include a permutation operator to swap the indices to the correct order.

    // Example: D^{ab}_{ij} = v^{ab}_{cd} t^{cd}_{ij}
    // The indices (ab) are in the same cluster (v). Same for (ij) in t. Thus no permutation operator is required.

    int eq_count = -1;

    for (const bool is_bra : {true, false} ) {

        eq_count += 1;  // Update count when passing from ket to bra
        for (int i1=0; i1<external_ops.size(); ++i1) {
        
            auto &op1 = external_ops[i1];
            if (op1->IsCreation()!=is_bra) continue;
            if (!op1->IsContracted()) continue;  // Skip if not contracted
            
            int p1 = op1->GetContractionPartner();
            auto &partner1 = flattened_ops[p1];

            int class_1 = op1->GetEquivNum();
            if ( -1==class_1 ) {
                op1->SetEquivNum(eq_count);
                class_1 = eq_count;
            }

            for (int i2=i1+1; i2<external_ops.size(); ++i2) {
                
                auto &op2 = external_ops[i2];
                if (op1->IsCreation() != op2->IsCreation()) continue;  // Only consider pairs of the same type
                if (!op2->IsContracted()) continue;

                int p2 = op2->GetContractionPartner();
                auto &partner2 = flattened_ops[p2];

                // The contracted partners are in the same cluster, so they are equivalent and do not require a permutation operator.
                if (partner1->GetClusterNum() == partner2->GetClusterNum()) {
                    op2->SetEquivNum(class_1);
                }
                else {
                    ++eq_count;
                    op2->SetEquivNum(eq_count);
                }
            }
        }

    }

    if (debug) {
        for (int i1=0; i1<external_ops.size(); ++i1) {
            auto &op1 = external_ops[i1];
            cout << "Name " << op1->GetName() << " " << op1->GetEquivNum() << endl;
        }
    }


    vector<string> bra_classes;
    vector<string> ket_classes;
    int count_bra=0, count_ket=0;

    for (int ic=0; ic<=eq_count; ++ic) {
        string tmp = "";
        bool is_bra;
        for (int i1=0; i1<external_ops.size(); ++i1) {
            const auto &op1 = external_ops[i1];
            if (op1->GetEquivNum()!=ic) continue;
            tmp += op1->GetName();
            is_bra = op1->IsCreation();
        }
        if (0==tmp.size()) continue;
        (is_bra) ? bra_classes.push_back(tmp) : ket_classes.push_back(tmp);
    }
    
    for (int ic=0; ic<bra_classes.size(); ++ic) {
        count_bra += bra_classes[ic].size();
    }
    for (int ic=0; ic<ket_classes.size(); ++ic) {
        count_ket += ket_classes[ic].size();
    }
    
    if (count_bra!=nbra || count_ket!=nket) {
        if (debug) {
            cout << "Bra: " << count_bra << " (expected " << nbra << ")" << endl;
            cout << "Ket: " << count_ket << " (expected " << nket << ")" << endl;
        }
        throw std::invalid_argument("Wrong number of bra/ket in FindPermutationClasses");
    }

    
    vector<int> counts_{count_bra, count_ket};
    vector< vector<string> > string_vectors_{bra_classes, ket_classes};

    for (int ii=0; ii<counts_.size(); ++ii) {   // Bra: 0, ket: 1

        string tmp_perm = "";
        vector<string> tmp_string = string_vectors_[ii];
        int n_classes = string_vectors_[ii].size();
        //cout << ii << "  " << counts_[ii] << "   classes : " <<  n_classes << endl;
        
        if (1==n_classes) {
            // Already fully antisymmetrized. Do nothing
        }
        else if (counts_[ii]==n_classes) {
            if (format == PermutationFormat::Amc) {
                std::sort(tmp_string.begin(), tmp_string.end());
                for (size_t index = 0; index < tmp_string.size(); ++index) {
                    if (index != 0) tmp_perm += "/";
                    tmp_perm += tmp_string[index];
                }
            }
            else {
                for (const auto& cc : string_vectors_[ii]) tmp_perm += cc;
                std::sort(tmp_perm.begin(), tmp_perm.end());
            }
        }
        else {
            // Keep every equivalence class explicit.  This covers, e.g., a
            // four-index result partitioned into the three classes ab, c, d.
            // Such a partition requires P(ab|c|d), rather than collapsing the
            // last two classes into a two-set permutation.
            for (auto& class_indices : tmp_string) {
                std::sort(class_indices.begin(), class_indices.end());
            }
            std::sort(tmp_string.begin(), tmp_string.end(),
                [](const string& left, const string& right) {
                    if (left.size() != right.size()) return left.size() > right.size();
                    return left < right;
                }
            );
            const string separator =
                (format == PermutationFormat::Amc) ? "/" : "|";
            for (size_t index = 0; index < tmp_string.size(); ++index) {
                if (index != 0) tmp_perm += separator;
                tmp_perm += tmp_string[index];
            }
        }

        if (tmp_perm.size()>0) {
            perm_strings_[ii] = "P(" + tmp_perm +")";
        }
    }

    return perm_strings_;

}

void Wick::GetAmcString(
    vector<string>& tensor_terms,
    string& output_indices,
    vector<string>& permutation_operators,
    string& sign_string,
    string& sum_indices_string
) {
    this->FindExternalCluster();

    tensor_terms.clear();
    for (const auto& cluster : clusters) {
        if (cluster->IsExternal()) continue;
        const string indices = cluster->GetAmcIndicesString();
        string tensor = cluster->GetAmcTensorString();
        if (!indices.empty()) tensor += "_" + indices;
        tensor_terms.push_back(tensor);
    }

    output_indices = (external_cluster != nullptr)
        ? external_cluster->GetAmcIndicesString() : "";
    permutation_operators = FindPermutationClasses(PermutationFormat::Amc);
    sign_string = GetSignString();
    sum_indices_string = GetSumIndicesString();
}


string Wick::WrapEinsumPermutationOperators(
    string rhs,
    const vector<string>& bra_ket_perm
) const {

    for (size_t side = 0; side < bra_ket_perm.size() && side < 2; ++side) {
        const string& permutation = bra_ket_perm[side];
        if (
            permutation.size() < 4 || permutation[0] != 'P' ||
            permutation[1] != '(' || permutation.back() != ')'
        ) continue;

        const string permutation_class = permutation.substr(2, permutation.size() - 3);
        const size_t separator = permutation_class.find('|');

        // Index letters without the group separators; used only to confirm the
        // whole class is particles or holes (so we never mix the two).
        string indices = permutation_class;
        indices.erase(std::remove(indices.begin(), indices.end(), '|'), indices.end());
        const bool particles = std::all_of(
            indices.begin(), indices.end(), [](char index) {
                return std::find(
                    Particle_inds.begin(), Particle_inds.end(), string(1, index)
                ) != Particle_inds.end();
            }
        );
        const bool holes = std::all_of(
            indices.begin(), indices.end(), [](char index) {
                return std::find(
                    Hole_inds.begin(), Hole_inds.end(), string(1, index)
                ) != Hole_inds.end();
            }
        );
        if (!particles && !holes) continue;

        auto upper = [](string text) {
            std::transform(text.begin(), text.end(), text.begin(),
                [](unsigned char ch) { return std::toupper(ch); });
            return text;
        };

        // Class strings use no separator for a single group of equivalent
        // indices ("ab" = P(a/b), "abc" = P(a/b/c)) and a '|' between the two
        // sets of a one-vs-pair permutation ("ab|c" = P(ab/c), "bc|a" = P(bc/a)).
        string helper;
        if (separator == string::npos) {
            if (indices.size() == 2) helper = "p" + upper(indices);         // pAB / pIJ
            else if (indices.size() == 3) helper = "p" + upper(indices);    // pABC / pIJK
        }
        else if (permutation_class.find('|', separator + 1) == string::npos) {
            const string left = permutation_class.substr(0, separator);
            const string right = permutation_class.substr(separator + 1);
            if ((left.size() == 2 && right.size() == 1) ||
                (left.size() == 1 && right.size() == 2)) {
                // The singleton is encoded in the helper name, so P(ab/c) and
                // P(bc/a) map to distinct operators (pC_AB vs pA_BC).
                const string single = (left.size() == 1) ? left : right;
                string pair = (left.size() == 2) ? left : right;
                std::sort(pair.begin(), pair.end());
                helper = "p" + upper(single) + "_" + upper(pair);
            }
        }
        if (!helper.empty()) rhs = helper + "(" + rhs + ")";
    }

    return rhs;
}


/**
 * Python definitions of the antisymmetrizers used by the `einsum` output.
 *
 * Doubles residuals have axes (a, b, i, j); triples residuals (a, b, c, i, j,
 * k). Each operator is the signed sum of index permutations following the AMC
 * convention P(ij/k) = 1 - P(ik) - P(jk) and P(i/j/k) = the six permutations of
 * {i, j, k}. The one-vs-pair helpers encode the singleton (pA_BC vs pC_AB).
 */
string Wick::GetEinsumPermutationDefinitions() {
    std::ostringstream oss;
    oss <<
"# --- Permutation (antisymmetrizer) operators for the einsum equations ---\n"
"# Doubles axes: (a, b, i, j).  Triples axes: (a, b, c, i, j, k).\n"
"def pAB(x):\n"
"    return x - x.transpose(1, 0, 2, 3)\n"
"def pIJ(x):\n"
"    return x - x.transpose(0, 1, 3, 2)\n"
"def pA_BC(x):\n"
"    return x - x.transpose(1, 0, 2, 3, 4, 5) - x.transpose(2, 1, 0, 3, 4, 5)\n"
"def pB_AC(x):\n"
"    return x - x.transpose(1, 0, 2, 3, 4, 5) - x.transpose(0, 2, 1, 3, 4, 5)\n"
"def pC_AB(x):\n"
"    return x - x.transpose(2, 1, 0, 3, 4, 5) - x.transpose(0, 2, 1, 3, 4, 5)\n"
"def pI_JK(x):\n"
"    return x - x.transpose(0, 1, 2, 4, 3, 5) - x.transpose(0, 1, 2, 5, 4, 3)\n"
"def pJ_IK(x):\n"
"    return x - x.transpose(0, 1, 2, 4, 3, 5) - x.transpose(0, 1, 2, 3, 5, 4)\n"
"def pK_IJ(x):\n"
"    return x - x.transpose(0, 1, 2, 5, 4, 3) - x.transpose(0, 1, 2, 3, 5, 4)\n"
"def pABC(x):\n"
"    return (x\n"
"            - x.transpose(1, 0, 2, 3, 4, 5)\n"
"            - x.transpose(2, 1, 0, 3, 4, 5)\n"
"            - x.transpose(0, 2, 1, 3, 4, 5)\n"
"            + x.transpose(1, 2, 0, 3, 4, 5)\n"
"            + x.transpose(2, 0, 1, 3, 4, 5))\n"
"def pIJK(x):\n"
"    return (x\n"
"            - x.transpose(0, 1, 2, 4, 3, 5)\n"
"            - x.transpose(0, 1, 2, 5, 4, 3)\n"
"            - x.transpose(0, 1, 2, 3, 5, 4)\n"
"            + x.transpose(0, 1, 2, 4, 5, 3)\n"
"            + x.transpose(0, 1, 2, 5, 3, 4))\n"
"# --- End permutation operators ---\n";
    return oss.str();
}


/** Find the external cluster and store it in `external_cluster`. */
void Wick::FindExternalCluster() {
    for (auto &cl: clusters) {
        if (cl->IsExternal()) {
            external_cluster = cl;
            return;
        }
    }
}


/** Check whether the external vertex has a well-defined signature. */
bool Wick::HasExternalFixedSignature() {
    
    if (!HasExternalCluster()) return true;
    this->FindExternalCluster();
    return external_cluster->HasFixedMbSignature();
}


string Wick::GetSignString() const {
    string res = (sign==1) ? "" : "-";
    return res;
}

/** Count creation and annihilation operators in each internal cluster. */
// Development: diagnostic helper, not called in the main workflow.
vector<int> Wick::CountVertices() const {
    vector<int> vertex_counts;
    bool debug = false;  // Development: set to true for diagnostic output.
    for (const auto& cluster : clusters) {
        if (cluster->IsExternal()) continue;
        int nlegs=0, tmp=0;
        cluster->CountOperatorTypes(nlegs, tmp);
        if (nlegs<vertex_counts.size()) {
            vertex_counts[nlegs] += 1;
        }
        else {
            vertex_counts.resize(nlegs+1, 0);
            vertex_counts[nlegs] = 1;
        }
    }

    if (debug) {
        // Print the vertex counts for debugging
        cout << "Vertex counts: ";
        for (int i=0; i<vertex_counts.size(); ++i) {
            cout << "n=" << i << ": " << vertex_counts[i] << " ";
        }
        cout << std::endl;
    }
    return vertex_counts;
}

void Wick::GetDiagramStrings(
       string &contraction_string,
       string &permutation_string,
       string &sign_string,
       string &ext_string,
       string &sum_indices_string,
       bool show_external
   ) {

    vector<string> bra_ket_perm = this->FindPermutationClasses();
    permutation_string  = "";
    if (bra_ket_perm.size()>=1) for (const auto& cc: bra_ket_perm) {
        if (!cc.empty()) permutation_string += cc + " ";
    }

    contraction_string  = this->GetContractionString(show_external);
    sign_string         = this->GetSignString();
    sum_indices_string  = this->GetSumIndicesString();
    ext_string          = "";  // Placeholder for external string

}

void Wick::GetEinsumString(
    string &contraction_string,
    string &tensor_arguments,
    string &output_name,
    vector<string> &bra_ket_perm,
    string &sign_string,
    string &sum_indices_string,
    bool,
    const string& storage_convention
) {

    string normalized_convention = storage_convention;
    transform(
        normalized_convention.begin(), normalized_convention.end(),
        normalized_convention.begin(),
        [](unsigned char character) { return std::tolower(character); }
    );
    if (normalized_convention != "nulattice") {
        throw std::invalid_argument("Unsupported einsum storage convention: " + storage_convention);
    }

    this->FindExternalCluster();

    vector<string> contr_strings;
    vector<string> tensors;
    for (const auto cl: clusters) {
        if (cl->IsExternal()) continue;
        contr_strings.push_back( cl->GetEinsumIndicesString(normalized_convention) );
        tensors.push_back(cl->GetEinsumTensorString(normalized_convention));
    }
    if (external_cluster != nullptr) {
        contr_strings.push_back(external_cluster->GetIndicesString());
    }
    else {
        contr_strings.push_back("");
    }

    contraction_string  = "";
    for (int i=0; i<contr_strings.size()-1; ++i) {
        contraction_string += contr_strings[i];
        if (i!=contr_strings.size()-2) contraction_string += ", ";
    }

    string tmp = contr_strings.back();
    if (tmp.size()>0) {
        contraction_string += " -> " + tmp;
    }

    tensor_arguments = "";
    for (int i=0; i<tensors.size(); ++i) {
        tensor_arguments += tensors[i];
        if (i!=tensors.size()-1) tensor_arguments += ", ";
    }
    output_name = (external_cluster != nullptr)
        ? external_cluster->GetEinsumTensorString(normalized_convention) : "E";

    sign_string         = this->GetSignString();
    sum_indices_string  = this->GetSumIndicesString();

    bra_ket_perm = this->FindPermutationClasses();

}


// Development: diagnostic helper, not called in the main workflow.
void ExampleWick() {
    
    Wick wick;

    // Another example
    MbOperator Pext("ab,cd", "O", true);
    MbOperator V("pq,rs", "V");
    MbOperator T1("e,i", "T1");
    IntMat adj_matrix(3,3,arma::fill::zeros);
    adj_matrix(0,1) = 2;  // Pext -> V
    adj_matrix(1,0) = 1;  // V -> Pext
    adj_matrix(1,2) = 1;  // V -> T1
    adj_matrix(2,0) = 1;  // T1 -> V

    wick.Reset();
    wick.AddOperatorString(Pext);
    wick.AddOperatorString(V);
    wick.AddOperatorString(T1);
    wick.Contract(adj_matrix);
    cout << wick.GetContractionString(true) << endl;
}
