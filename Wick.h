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

/// Output syntax for antisymmetrizing permutation operators.
enum class PermutationFormat { Latex, Amc };

/** One term of an AMC equation, as produced by a single diagram. */
struct AmcTerm {
    /// Name of the result tensor: the external vertex, or `DE` for the energy.
    string result;
    /// Open indices of the result tensor; empty for the energy.
    string indices;
    /// Right-hand side: sign, permutation operators, and the summed tensor product.
    string rhs;
};

/// Index labels assigned to particle lines.
const vector<string> Particle_inds = {"a", "b", "c", "d", "e", "f", "g", "h", "A", "B", "C", "D", "E", "F", "G", "H"};
/// Index labels assigned to hole lines.
const vector<string> Hole_inds     = {"i", "j", "k", "l", "m", "n", "o", "I", "J", "K", "L", "M", "N", "O"};
/// Index labels assigned to generic lines (particle or hole).
const vector<string> Generic_inds  = {"p", "q", "r", "s", "t", "u", "v", "w", "x", "y", "z", "P", "Q", "R", "S", "T", "U", "V", "W", "X", "Y", "Z"};


/** A creation or annihilation operator participating in a contraction. */
class FieldOp {
    
    public:
        /// Create an operator with index label `name_in`.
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
        /// Return the index label.
        string GetName() const { return name; }
        /// Set the index label.
        void SetName(const string& name_in) { name = name_in; }

        /// Return the index kind from the label: `p` (particle), `h` (hole), `g` (generic), or `x` if unknown.
        string GetIndexType() const;

        /// Return whether this is a creation operator.
        bool IsCreation() const { return is_creation; }
        /// Return whether the operator is fermionic.
        bool IsFermionic() const { return is_fermionic; }
        /// Return whether the operator has been contracted.
        bool IsContracted() const { return is_contracted; }

        /// Set the index of the cluster (vertex) the operator belongs to.
        void SetClusterNum(int num) { cluster_num = num; }
        /// Return the index of the cluster (vertex) the operator belongs to.
        int GetClusterNum() const { return cluster_num; }

        /// Set the operator's position in the flattened operator list.
        void SetOpNum(int num) { op_num = num; }
        /// Return the operator's position in the flattened operator list.
        int GetOpNum() const { return op_num; }

        /// Set the operator's position within its cluster.
        void SetPosInCluster(int pos) { pos_in_cluster = pos; }
        /// Return the operator's position within its cluster.
        int GetPosInCluster() const { return pos_in_cluster; }

        /// Set the equivalence class used to build permutation operators.
        void SetEquivNum(int num) { equiv_num = num; }
        /// Return the equivalence class used to build permutation operators.
        int GetEquivNum() const { return equiv_num; }

        /// Mark the operator as belonging to the external vertex.
        void SetExternal(bool flag) { is_external = flag; }
        /// Return whether the operator belongs to the external vertex.
        bool IsExternal() const { return is_external; }

        /// Record a contraction between this operator and another.
        void ContractedWith(const FieldOp& other);
        /// Set whether the operator has been contracted.
        void SetContracted(bool flag) { is_contracted = flag; }

        /// Set the flattened-list index of the contraction partner.
        void SetContractionPartner(int index) { contraction_partner = index; }
        /// Return the flattened-list index of the contraction partner.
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
        /// Create an empty operator.
        MbOperator(string name="") : name(name), is_external(false), has_fixed_signature(false) {}

        /// Create an operator from a compact `bra,ket` string such as `ab,ij`.
        MbOperator(string mb_string, string name="", bool external=false);
        /**
         * Create an operator for `vertex` from a compact `bra,ket` string. The
         * name and external flag come from the vertex, and a non-Hamiltonian
         * vertex with a many-body signature fixes the allowed line kinds.
         */
        MbOperator(string mb_string, shared_ptr<Vertex> vertex);
        /// Create an operator from separate bra (creation) and ket (annihilation) index labels.
        MbOperator(
            const vector<string>& bra_indices,
            const vector<string>& ket_indices,
            string name="",
            bool external=false
        );
        /// Create an operator for `vertex` from separate bra and ket index labels.
        MbOperator(
            const vector<string>& bra_indices,
            const vector<string>& ket_indices,
            shared_ptr<Vertex> vertex
        );

        ~MbOperator() {}

        /// Return whether the contracted indices match the vertex's particle/hole signature (always true without a fixed signature).
        bool HasMatchingSignature() const;
        /// Return whether the vertex fixes which line kinds this operator accepts.
        bool HasFixedMbSignature() const { return has_fixed_signature; }

        /// Return the operator's symbolic string.
        string GetString() const;
        /// Return all field operators, in order.
        vector< shared_ptr<FieldOp> >& GetOperators() { return ops; }

        /// Return the creation operators.
        vector< shared_ptr<FieldOp> > GetCreationOperators() const      { return creation_ops; };
        /// Return the annihilation operators.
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

        /// Set the tensor name.
        void SetName(const string& name_in) { name = name_in; }

        /// Return whether the operator belongs to the external vertex.
        bool IsExternal() const { return is_external; }

        /// Append a field operator to this many-body operator.
        void AddOperator(FieldOp& op);
        /// Append a new field operator with the given index label.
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


/**
 * Lines crossing one cut between consecutive vertices of a time-ordered
 * diagram; each cut gives one energy denominator.
 */
struct WickCut {
    /// Index labels of the hole lines crossing the cut.
    string holes;
    /// Index labels of the particle lines crossing the cut.
    string particles;
    /// Number of external lines crossing the cut.
    int external_crossings = 0;
    /// Net direction of the external lines crossing the cut (+1 per forward line, -1 per backward line).
    int external_flow = 0;
};

/** Summary of energy denominators and their time ordering. */
class DiagStats {
    public:
        /// Clear all recorded denominators.
        void Reset();
        /// Record one energy denominator with its time direction.
        void AddDenominator(int direction);
        /// Return whether any denominator depends on the external frequency.
        bool IsDynamic() const { return omega_denominators > 0; }
        /// Return the number of denominators that contain the external frequency.
        int GetOmegaDenominatorCount() const { return omega_denominators; }  // Unused: not called anywhere in AutoGraph.
        /// Return the direction of each denominator: +1 or -1 for frequency-dependent ones, 0 otherwise.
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

        /// Add a copy of an operator cluster; clusters follow the row order of the matrix passed to `Contract`.
        void AddOperatorString(MbOperator& op_string) { clusters.push_back(make_shared<MbOperator>(op_string)); }  // Development: used only by ExampleWick.
        /// Add a shared operator cluster; clusters follow the row order of the matrix passed to `Contract`.
        void AddOperatorString(shared_ptr<MbOperator> op_string_ptr) { clusters.push_back(op_string_ptr); }

        /// Set the diagram type label; `TimeOrdered` enables energy denominators.
        void SetDiagramType(string diag_type) {this->diag_type = diag_type; }
        /// Return the cuts between consecutive vertices used for the energy denominators.
        const vector<WickCut>& GetDenominatorCuts() const { return denominator_cuts; }  // Unused: not called anywhere in AutoGraph.
        /// Return the LaTeX energy denominators, one per non-empty cut.
        const vector<string>& GetEnergyDenominators() const { return energy_denominators; }
        /// Return the direction of each energy denominator (+1/-1 frequency-dependent, 0 static).
        const vector<int>& GetDenominatorDirections() const { return diag_stats.GetTimeOrdering(); }  // Unused: not called anywhere in AutoGraph.
        /// Return the energy-denominator statistics.
        const DiagStats& GetDiagStats() const { return diag_stats; }
        /// Return the overall sign contributed by frequency-dependent denominators.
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

        /// Wrap an einsum right-hand side in the bra and ket permutation-operator calls given in `bra_ket_perm`.
        string WrapEinsumPermutationOperators(
            string rhs,
            const vector<string>& bra_ket_perm
        ) const;

        /// Return Python definitions of the einsum permutation operators
        /// (pAB, pIJ, singleton-aware one-vs-pair, and full three-index pABC,
        /// pIJK). Emitted once before the diagrams in `einsum` mode.
        static string GetEinsumPermutationDefinitions();

        /// Return whether `Contract` has completed.
        bool Ready() const { return contracted; }
        /// Return whether every operator found a contraction partner.
        bool IsFullyContracted() const;
        /// Return the fermionic sign of the contraction.
        int GetSign() const { return sign; }
        /// Return whether every cluster's contracted indices match its vertex signature.
        bool HasMatchingSignature() const;

        /// Remove all clusters and contraction results.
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

// Contract a small hard-coded example and print it (development check).
void ExampleWick();
