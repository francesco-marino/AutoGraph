#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

using std::shared_ptr;
using std::string;
using std::vector;


/** An operator vertex with incoming and outgoing many-body lines. */
class Vertex {

    public:

        Vertex();

        Vertex(
            int Nin, int Nout, 
            bool virtual_flag=false, 
            const string& name="", 
            bool is_Hvertex=false, 
            const string& latex_name="x"
            ) { 
            Init(Nin, Nout, virtual_flag, is_Hvertex, name, latex_name); 
        }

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

        int GetNin()  const { return Nin; }
        int GetNout() const { return Nout; }
        std::pair<int, int> GetMode() const;

        bool IsVirtual() const { return isvirtual; }
        bool IsHVertex() const { return is_Hvertex; }
        void SetHVertex(bool value) { is_Hvertex = value; }
        bool IsAmplitude() const { return (!isvirtual) && (!is_Hvertex); }

        bool IsScalar() const { return scalar; }
        void SetScalar(bool value) { scalar = value; }

        bool IsEquivalentTo(const Vertex& other) const;
        bool IsEquivalentTo(const shared_ptr<Vertex>& other) const;

        /** Return whether particles and holes occupy opposite sides of an amplitude. */
        bool IsStandardAmplitude() const;

        string GetLatexSymbol() const { return this->latex_symbol; }
        void SetLatexSymbol(const string& symbol) { this->latex_symbol = symbol; }
        
        string GetName() const { return name; }
        void SetName(const string& name) { this->name = name; }

        void SetGroupNumber(int group) { this->ngroup = group; }
        int GetGroupNumber() const { return this->ngroup; }

        string GetMbString() const { return mb_string; }  
        string GetOrigMbString() const { return orig_mb_string; } 

        /** Return an independent copy with a new many-body signature. */
        shared_ptr<Vertex> SetMbSignature(const string& mb_signature) const;

        bool HasMbSignature() const { return (mb_string.size()>0); }
        void GetSignature(vector<string> &In, vector<string> &Out) const;

        void GetSignature(int &na_out, int &na_in) const;
        void GetSignature(int &np_out, int &nh_out, int &np_in, int &nh_in) const;
        void GetSignature(int &np_out, int &nh_out, int &na_out, int &np_in, int &nh_in, int &na_in) const;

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


/** Single-particle basis convention used when enumerating vertex signatures. */
enum class Formalism { ParticleHole, Bogoliubov };


/**
 * Enumerate and store every vertex signature of a given body rank.
 *
 * Particle-hole: mode (k,k) over p/h legs, deduplicated by Hermitian conjugation.
 * Bogoliubov: 2k all-`a` legs split across the two sides in every way.
 */
class VertexCatalog {

    public:

        VertexCatalog() = default;
        VertexCatalog(int body_rank, Formalism formalism = Formalism::ParticleHole);

        /** Build and store the signatures for a body rank and formalism. */
        void Generate(int body_rank, Formalism formalism = Formalism::ParticleHole);

        int Size() const { return static_cast<int>(vertices.size()); }
        const Vertex& At(int i) const { return vertices.at(i); }
        const vector<Vertex>& GetVertices() const { return vertices; }

        vector<Vertex>::const_iterator begin() const { return vertices.begin(); }
        vector<Vertex>::const_iterator end()   const { return vertices.end(); }

    private:

        vector<Vertex> vertices;

        /** Return the distinct leg compositions of one side (canonical p-before-h order). */
        static vector<string> SideCompositions(int n_legs, Formalism formalism);
};


void TestVertices();
