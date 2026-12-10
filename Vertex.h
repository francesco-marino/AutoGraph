#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

using std::shared_ptr;
using std::string;
using std::vector;


/**
 * An operator vertex with incoming and outgoing many-body lines.
 *
 * A vertex is a Hamiltonian vertex, an amplitude, or a virtual (external)
 * vertex that carries the open lines of the result. Its lines are either only
 * counted or, with a many-body signature such as `pp,hh`, also labelled as
 * particle (`p`), hole (`h`), or generic (`a`) lines.
 */
class Vertex {

    public:

        /// Create an empty vertex with unset line counts.
        Vertex();

        /**
         * Create a vertex from line counts, without a many-body signature.
         * For a virtual vertex, `Nin` and `Nout` are swapped.
         */
        Vertex(
            int Nin, int Nout, 
            bool virtual_flag=false, 
            const string& name="", 
            bool is_Hvertex=false, 
            const string& latex_name="x"
            ) { 
            Init(Nin, Nout, virtual_flag, is_Hvertex, name, latex_name);
        }

        /**
         * Create a vertex from a compact many-body signature such as `pp,hh`
         * (outgoing lines left of the comma, incoming lines right of it).
         * Throws `std::invalid_argument` if the signature has no comma.
         */
        Vertex(
            const string& mb_str_in, 
            bool virtual_flag=false, 
            bool is_Hvertex=false, 
            const string& name="", 
            const string& latex_name="x"
            ) { 
            Init(mb_str_in, virtual_flag, is_Hvertex, name, latex_name); 
        };

        ~Vertex() {};

        /// Return the number of incoming lines.
        int GetNin()  const { return Nin; }
        /// Return the number of outgoing lines.
        int GetNout() const { return Nout; }
        /// Return the (outgoing, incoming) line counts as written in the input, undoing the swap for virtual vertices.
        std::pair<int, int> GetMode() const;

        /// Return whether this is the virtual (external) vertex of a diagram.
        bool IsVirtual() const { return isvirtual; }
        /// Return whether this is a Hamiltonian vertex.
        bool IsHVertex() const { return is_Hvertex; }
        /// Mark or unmark this vertex as a Hamiltonian vertex.
        void SetHVertex(bool value) { is_Hvertex = value; }
        /// Return whether the vertex is an amplitude (neither virtual nor Hamiltonian).
        bool IsAmplitude() const { return (!isvirtual) && (!is_Hvertex); }

        /// Return whether the tensor is a rotational scalar (used in AMC declarations).
        bool IsScalar() const { return scalar; }
        /// Set whether the tensor is a rotational scalar.
        void SetScalar(bool value) { scalar = value; }

        /// Return whether two vertices have the same numbers of incoming and outgoing lines.
        bool IsEquivalentTo(const Vertex& other) const;
        /// Same as the reference overload, for a shared pointer.
        bool IsEquivalentTo(const shared_ptr<Vertex>& other) const;

        /**
         * Return whether this is a standard amplitude: each side holds only
         * particle, only hole, or only generic lines. Always false for
         * Hamiltonian vertices.
         */
        bool IsStandardAmplitude() const;

        /// Return the symbol used for the tensor in LaTeX and AMC output.
        string GetLatexSymbol() const { return this->latex_symbol; }
        /// Set the symbol used for the tensor in LaTeX and AMC output.
        void SetLatexSymbol(const string& symbol) { this->latex_symbol = symbol; }

        /// Return the vertex name from the input file.
        string GetName() const { return name; }
        /// Set the vertex name.
        void SetName(const string& name) { this->name = name; }

        /// Assign the vertex to a group of equivalent vertices within a diagram.
        void SetGroupNumber(int group) { this->ngroup = group; }
        /// Return the equivalence-group number, or -1 if unassigned.
        int GetGroupNumber() const { return this->ngroup; }

        /// Return the normalized many-body signature (outgoing,incoming), empty if none.
        string GetMbString() const { return mb_string; }
        /// Return the many-body signature exactly as it was given.
        string GetOrigMbString() const { return orig_mb_string; }

        /** Return an independent copy with a new many-body signature. */
        shared_ptr<Vertex> SetMbSignature(const string& mb_signature) const;

        /// Return whether the vertex lines carry particle/hole labels.
        bool HasMbSignature() const { return (mb_string.size()>0); }
        /// Return the incoming and outgoing index labels of the many-body signature.
        void GetSignature(vector<string> &In, vector<string> &Out) const;

        /// Return the numbers of outgoing and incoming generic (`a`) lines.
        void GetSignature(int &na_out, int &na_in) const;
        /// Return the numbers of outgoing and incoming particle and hole lines.
        void GetSignature(int &np_out, int &nh_out, int &np_in, int &nh_in) const;
        /// Return the numbers of outgoing and incoming particle, hole, and generic lines.
        void GetSignature(int &np_out, int &nh_out, int &na_out, int &np_in, int &nh_in, int &na_in) const;

        /**
         * Return the excitation level, half of the net number of created
         * particle-hole pairs (1 for `p,h`, 2 for `pp,hh`). It is -1 for a
         * vertex without a many-body signature.
         */
        int GetExcitationLevel() const { return excitation_level; }
        

    protected:

        int Nin, Nout;
        bool is_Hvertex;
        bool isvirtual;
        bool scalar = true;

        vector<string> out_sign, in_sign;
        int excitation_level;

        string name;
        string latex_symbol;

        string orig_mb_string;
        string mb_string;

        int np_out, nh_out, np_in, nh_in;
        int na_out, na_in;

        int ngroup; // Allow for assigning a group number to the vertex, for example, to identify equivalent vertices in a diagram.


        void Init(int Nin, int Nout, bool virtual_flag=false, bool is_Hvertex=false,  const string& name="", const string& latex_name="x");
        void Init(const string& mb_str_in, bool virtual_flag=false, bool is_Hvertex=false, const string& name="", const string& latex_name="x") ;
         
        void CreateFromMbString(const string& mb_str_in);
        int ComputeExcitationLevel();

        void InitNull();

    private:

};


// Print the line counts of a few sample vertices (development check).
void TestVertices();
