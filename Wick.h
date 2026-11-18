#pragma once

#include <armadillo>
#include <memory>
#include <string>
#include <vector>

using std::make_shared;
using std::shared_ptr;
using std::string;
using std::vector;

typedef arma::Mat<int> IntMat;

class Vertex;

enum class PermutationFormat { Latex, Amc };

struct AmcTerm {
    string result;
    string indices;
    string rhs;
};

const vector<string> Particle_inds = {"a", "b", "c", "d", "e", "f", "g", "h", "A", "B", "C", "D", "E", "F", "G", "H"};
const vector<string> Hole_inds     = {"i", "j", "k", "l", "m", "n", "o", "I", "J", "K", "L", "M", "N", "O"};
const vector<string> Generic_inds  = {"p", "q", "r", "s", "t", "u", "v", "w", "x", "y", "z", "P", "Q", "R", "S", "T", "U", "V", "W", "X", "Y", "Z"};


/** A creation or annihilation operator participating in a contraction. */
class FieldOp {
    
    public:
        FieldOp(
            const string& name_in="x", 
            bool is_creation_in=true, 
            bool is_fermionic_in=true
            ) 
        {
            Init(name_in, is_creation_in, is_fermionic_in);
        }

        /// Return the operator's symbolic string.
        string GetString() const;
        string GetName() const { return name; }
        void SetName(const string& name_in) { name = name_in; }

        /// Return the index kind (particle, hole, or generic).
        string GetIndexType() const;

        bool IsCreation() const { return is_creation; }
        bool IsFermionic() const { return is_fermionic; }
        bool IsContracted() const { return is_contracted; }

        void SetClusterNum(int num) { cluster_num = num; }
        int GetClusterNum() const { return cluster_num; }

        void SetOpNum(int num) { op_num = num; }
        int GetOpNum() const { return op_num; }

        void SetPosInCluster(int pos) { pos_in_cluster = pos; }
        int GetPosInCluster() const { return pos_in_cluster; }

        void SetEquivNum(int num) { equiv_num = num; }
        int GetEquivNum() const { return equiv_num; }

        void SetExternal(bool flag) { is_external = flag; }
        bool IsExternal() const { return is_external; }

        /// Record a contraction between this operator and another.
        void ContractedWith(const FieldOp& other);
        void SetContracted(bool flag) { is_contracted = flag; }

        void SetContractionPartner(int index) { contraction_partner = index; }
        int GetContractionPartner() const { return contraction_partner; }
        
    private:
        string name;
        bool is_creation;
        bool is_fermionic;

        int cluster_num;     // Number of the cluster to which the operator belongs
        int op_num;          // A number assigned to the operator for easy access in a list of operators
        int pos_in_cluster;  // Position of the operator within its cluster
        int equiv_num;       // Group in equivalence classes for permutation operators
        int contraction_partner;  // Index of the operator this one is contracted with

        bool is_contracted;
        bool is_external;

        void Init(const string& name_in="x", bool is_creation_in=true, bool is_fermionic_in=true) {
            name = name_in;
            is_creation = is_creation_in;
            is_fermionic = is_fermionic_in;
            cluster_num = -1;
            op_num = -1;
            pos_in_cluster = -1;
            equiv_num = -1;
            contraction_partner = -2;
            is_contracted = false;
            is_external = false;
        }

};



/** A many-body operator composed of field operators. */
class MbOperator {

    public:
        MbOperator(string name="") : name(name), is_external(false), has_fixed_signature(false) {}

        MbOperator(string mb_string, string name="", bool external=false);
        MbOperator(string mb_string, shared_ptr<Vertex> vertex);
        MbOperator(
            const vector<string>& bra_indices,
            const vector<string>& ket_indices,
            string name="",
            bool external=false
        );
        MbOperator(
            const vector<string>& bra_indices,
            const vector<string>& ket_indices,
            shared_ptr<Vertex> vertex
        );

        ~MbOperator() {}

        /// Return whether incoming and outgoing lines carry a consistent signature.
        bool HasMatchingSignature() const;
        bool HasFixedMbSignature() const { return has_fixed_signature; }

        /// Return the operator's symbolic string.
        string GetString() const;
        vector< shared_ptr<FieldOp> >& GetOperators() { return ops; }

        vector< shared_ptr<FieldOp> > GetCreationOperators() const      { return creation_ops; };
        vector< shared_ptr<FieldOp> > GetAnnihilationOperators() const  { return annihilation_ops; };

        /// Sort the creation or annihilation operators by name, tracking the sign.
        void SortOperatorsByName(bool are_creation, int &sign);

        /// Return the LaTeX tensor string, optionally including field operators.
        string GetTensorString(bool include_field_ops=false) const;
        /// Return the LaTeX index string.
        string GetIndicesString() const;
        /// Return the `opt_einsum` index string for the given storage convention.
        string GetEinsumIndicesString(const string& storage_convention="NuLattice") const;
        /// Return the `opt_einsum` tensor string for the given storage convention.
        string GetEinsumTensorString(const string& storage_convention="NuLattice") const;
        /// Return the AMC tensor string.
        string GetAmcTensorString() const;
        /// Return the AMC index string.
        string GetAmcIndicesString() const;

        void SetName(const string& name_in) { name = name_in; }

        bool IsExternal() const { return is_external; }

        /// Append a field operator to this many-body operator.
        void AddOperator(FieldOp& op);
        void AddOperator(const string& name, bool is_creation=true, bool is_fermionic=true);

    private:

        friend class Wick;

        vector< shared_ptr<FieldOp> > ops;
        string name;
        bool is_external;
        bool has_fixed_signature;  

        vector< shared_ptr<FieldOp> > creation_ops;
        vector< shared_ptr<FieldOp> > annihilation_ops;
        vector<int> creation_indices;
        vector<int> annihilation_indices;

        shared_ptr<Vertex> vertex; 

        void BuildFromMbString(
            const vector<string>& bra_indices,
            const vector<string>& ket_indices,
            bool external=false
        );

        int FindPermutationSign(const vector<int>& indices) const;
        void GetCreationAndAnnihilationOperators();
        void GetCreationAndAnnihilationStrings(string &cre_str, string &ann_str);

        void CountOperatorTypes(int &creation_count, int &annihilation_count) const;

};


struct WickCut {
    string holes;
    string particles;
    int external_crossings = 0;
    int external_flow = 0;
};

/** Summary of energy denominators and their time ordering. */
class DiagStats {
    public:
        void Reset();
        /// Record one energy denominator with its time direction.
        void AddDenominator(int direction);
        /// Return whether any denominator depends on the external frequency.
        bool IsDynamic() const { return omega_denominators > 0; }
        int GetOmegaDenominatorCount() const { return omega_denominators; }
        const vector<int>& GetTimeOrdering() const { return directions; }
        /// Return a human-readable summary of the denominators.
        string Print() const;

    private:
        vector<int> directions;
        int omega_denominators = 0;
};

/**
 * Perform Wick contractions for the operators associated with a diagram.
 *
 * Operator clusters are added first and then contracted according to an
 * adjacency matrix.
 */
class Wick {

    public:
        Wick()  { Init();  }
        ~Wick() { Reset(); }

        /** Contract the previously added operator clusters using `adj_matrix`. */
        bool Contract(const IntMat& adj_matrix);

        void AddOperatorString(MbOperator& op_string) { clusters.push_back(make_shared<MbOperator>(op_string)); }
        void AddOperatorString(shared_ptr<MbOperator> op_string_ptr) { clusters.push_back(op_string_ptr); }

        void SetDiagramType(string diag_type) {this->diag_type = diag_type; }
        const vector<WickCut>& GetDenominatorCuts() const { return denominator_cuts; }
        const vector<string>& GetEnergyDenominators() const { return energy_denominators; }
        const vector<int>& GetDenominatorDirections() const { return diag_stats.GetTimeOrdering(); }
        const DiagStats& GetDiagStats() const { return diag_stats; }
        int GetDenominatorSign() const { return denominator_sign; }

        /// Return the contracted expression as a single string.
        string GetContractionString(bool show_external=false) const;
        /// Produce the LaTeX pieces of the contracted expression.
        void GetDiagramStrings(
            string &contraction_string,
            string &permutation_string,
            string &sign_string,
            string &ext_string,
            string &sum_indices_string,
            bool show_external=false
        );

        /// Produce the `opt_einsum` pieces of the contracted expression.
        void GetEinsumString(
            string &contraction_string,
            string &tensor_arguments,
            string &output_name,
            vector<string> &bra_ket_perm,
            string &sign_string,
            string &sum_indices_string,
            bool show_external=false,
            const string& storage_convention="NuLattice"
        );

        /// Produce the AMC pieces of the contracted expression.
        void GetAmcString(
            vector<string>& tensor_terms,
            string& output_indices,
            vector<string>& permutation_operators,
            string& sign_string,
            string& sum_indices_string
        );

        string WrapEinsumPermutationOperators(
            string rhs,
            const vector<string>& bra_ket_perm
        ) const;

        /// Return Python definitions of the einsum permutation operators
        /// (pAB, pIJ, singleton-aware one-vs-pair, and full three-index pABC,
        /// pIJK). Emitted once before the diagrams in `einsum` mode.
        static string GetEinsumPermutationDefinitions();

        bool Ready() const { return contracted; }
        /// Return whether every operator found a contraction partner.
        bool IsFullyContracted() const;
        int GetSign() const { return sign; }
        bool HasMatchingSignature() const;

        void Reset() { Init(); }
    

    protected:
        
        vector< shared_ptr<MbOperator> > clusters;
        vector< shared_ptr<FieldOp> > flattened_ops;  // Flattened list of all operators for easy access
        int sign;
        bool contracted;
        shared_ptr<MbOperator> external_cluster;
        string diag_type = "Generic";
        vector<WickCut> denominator_cuts;
        vector<string> energy_denominators;
        vector<int> denominator_directions;
        DiagStats diag_stats;
        int denominator_sign = 1;

        void PrepareForContraction();
        bool HasHamiltonianCluster() const;
        bool HasExternalCluster() const;
        void FindExternalCluster();
        bool HasExternalFixedSignature();

        void Init();

        void ContractPair(
            FieldOp& op1, 
            FieldOp& op2, 
            int &sign,
            bool &can_match
        );

        bool CanMatch(const FieldOp& op1, const FieldOp& op2) const;
        bool CanonicalizeIndices();
        void SortIndices();
        bool CheckAdjacencyMatrix(const IntMat& adj_matrix) const;
        bool IsTimeOrdered() const;

        string GetString() const;
        string GetSignString() const;
        string GetSumIndicesString() const;

        vector<string> FindPermutationClasses(
            PermutationFormat format=PermutationFormat::Latex
        );
        
        vector<int> CountVertices() const;
        bool FindDenominators();

    private:
        
};

void ExampleWick();
