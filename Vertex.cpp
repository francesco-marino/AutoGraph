
#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using std::cout;
using std::endl;
using std::string;
using std::vector;

#include "Parser.h"
#include "Vertex.h"

Vertex::Vertex() {
    InitNull();
}

void Vertex::CreateFromMbString(const string& mb_str_in) {

    out_sign = vector<string>();
    in_sign  = vector<string>();

    this->orig_mb_string = mb_str_in;   // Keep track of the original mb string for reference

    if (!ProcessMbString(mb_str_in, out_sign, in_sign, isvirtual)) {
        throw std::invalid_argument(
            "Invalid many-body signature (expected bra,ket): " + mb_str_in
        );
    }

    this->Nout = out_sign.size();
    this->Nin  = in_sign.size();
    
    std::ostringstream tmp;
    for (const auto & cc : out_sign) tmp << cc;
    tmp << ",";
    for (const auto & cc : in_sign)  tmp << cc;
    this->mb_string = tmp.str();

    return;
}


void Vertex::Init(
    const string& mb_str_in, 
    bool virtual_flag/*=false*/, 
    bool is_Hvertex/*=false*/,  
    const string& name/*=""*/, 
    const string& latex_name/*="x"*/
    ) {
    this->InitNull();
    this->isvirtual = virtual_flag;
    this->is_Hvertex = is_Hvertex;
    this->name = name;
    this->latex_symbol = latex_name;
    this->CreateFromMbString(mb_str_in);
    this->excitation_level = ComputeExcitationLevel();
}


void Vertex::Init(
    int Nin, int Nout, 
    bool virtual_flag/*=false*/, 
    bool is_Hvertex/*=false*/,  
    const string& name/*=""*/, 
    const string& latex_name/*="x"*/
    ) {

    this->InitNull();
    this->isvirtual = virtual_flag;
    this->Nin  = Nin;
    this->Nout = Nout;
    if (isvirtual) { std::swap(this->Nin, this->Nout); }
    // HERE FM: Check if to swap the in/out signs as well, or just the numbers.
    
    this->is_Hvertex = is_Hvertex;
    this->name = name;
    this->latex_symbol = latex_name;
    this->out_sign = vector<string>();
    this->in_sign  = vector<string>();

    this->mb_string = "";
    this->orig_mb_string = "";
    
}


void Vertex::InitNull() {
    this->scalar = true;
    this->excitation_level = -1;
    this->ngroup = -1;
    this->np_out = -1;
    this->nh_out = -1;
    this->np_in  = -1;
    this->nh_in  = -1;
    this->na_out = -1;
    this->na_in  = -1;
    return;
}

shared_ptr<Vertex> Vertex::SetMbSignature(const string& mb_signature) const {
    auto signed_vertex = std::make_shared<Vertex>(
        mb_signature, isvirtual, is_Hvertex, name, latex_symbol
    );
    signed_vertex->SetScalar(scalar);
    signed_vertex->SetGroupNumber(ngroup);
    return signed_vertex;
}

int Vertex::ComputeExcitationLevel() {

    // Count the number of 
    np_out = std::count(out_sign.begin(), out_sign.end(), "p");
    nh_out = std::count(out_sign.begin(), out_sign.end(), "h");
    np_in  = std::count(in_sign.begin(), in_sign.end(), "p");
    nh_in  = std::count(in_sign.begin(), in_sign.end(), "h");

    na_out = std::count(out_sign.begin(), out_sign.end(), "a");
    na_in  = std::count(in_sign.begin(), in_sign.end(), "a");

    int exc = (np_out - np_in) - (nh_out - nh_in);
    exc = exc /2;
    return exc;
}

void Vertex::GetSignature(vector<string> &In, vector<string> &Out) const {
    Out = this->out_sign;
    In  = this->in_sign;
}

void Vertex::GetSignature(int &na_out, int &na_in) const {
    na_out = this->na_out;
    na_in = this->na_in;
}

void Vertex::GetSignature(
    int &np_out, int &nh_out, 
    int &np_in, int &nh_in
    ) const {

    np_out = this->np_out;
    nh_out = this->nh_out;
    np_in  = this->np_in;
    nh_in  = this->nh_in;
}


 void Vertex::GetSignature(
    int &np_out, int &nh_out, int &na_out, 
    int &np_in,  int &nh_in,  int &na_in
    ) const {

    np_out = this->np_out;
    nh_out = this->nh_out;
    na_out = this->na_out;
    np_in  = this->np_in;
    nh_in  = this->nh_in;
    na_in  = this->na_in;
 }


bool Vertex::IsEquivalentTo(const Vertex& other) const {
    bool res = (this->Nin == other.Nin) && (this->Nout == other.Nout);
    return res;
}

bool Vertex::IsEquivalentTo(const shared_ptr<Vertex>& other) const {
    return IsEquivalentTo(*other);
}

/**
 * Check for a standard CC amplitude with particles and holes on opposite sides,
 * or for an amplitude containing only `a` indices as in Bogoliubov CC.
 */
bool Vertex::IsStandardAmplitude() const {
    if (is_Hvertex) return false;

    if (Nout!=np_out && Nout!=nh_out && Nout!=na_out) return false;
    if (Nin!=np_in   && Nin!=nh_in   && Nin!=na_in)   return false;

    return true;
}

std::pair<int, int> Vertex::GetMode() const {
    return isvirtual ? std::make_pair(Nin, Nout)
    : std::make_pair(Nout, Nin);
}


VertexCatalog::VertexCatalog(int body_rank, Formalism formalism) {
    Generate(body_rank, formalism);
}

/** Distinct leg compositions of one side, canonical p-before-h (all `a` in Bogoliubov). */
vector<string> VertexCatalog::SideCompositions(int n_legs, Formalism formalism) {
    vector<string> compositions;
    if (formalism == Formalism::Bogoliubov) {
        compositions.push_back(string(n_legs, 'a'));
        return compositions;
    }
    for (int n_p = n_legs; n_p >= 0; --n_p) {
        compositions.push_back(string(n_p, 'p') + string(n_legs - n_p, 'h'));
    }
    return compositions;
}

/** Enumerate all vertex signatures of the requested body rank and formalism. */
void VertexCatalog::Generate(int body_rank, Formalism formalism) {
    vertices.clear();
    if (body_rank < 0) return;

    if (formalism == Formalism::Bogoliubov) {
        // Rank-2k quasiparticle operator: split 2k `a` legs across the two sides.
        const int total_legs = 2 * body_rank;
        for (int n_out = total_legs; n_out >= 0; --n_out) {
            const string mb = string(n_out, 'a') + "," + string(total_legs - n_out, 'a');
            vertices.push_back(Vertex(mb, false, false, mb));
        }
        return;
    }

    // Particle-hole: mode (k,k), deduplicated by Hermitian conjugation (side swap).
    const vector<string> sides = SideCompositions(body_rank, formalism);
    for (size_t i = 0; i < sides.size(); ++i) {
        for (size_t j = i; j < sides.size(); ++j) {
            const string mb = sides[i] + "," + sides[j];
            vertices.push_back(Vertex(mb, false, false, mb));
        }
    }
}

void TestVertices() {
    vector<Vertex> vertices;
    vertices.push_back( Vertex("p,h") );
    vertices.push_back( Vertex("pp,hh") );
    vertices.push_back( Vertex("ppp,hhh") );
    vertices.push_back( Vertex("p,") );
    vertices.push_back( Vertex("pp,h") );
    vertices.push_back( Vertex("hh,pp") );
    vertices.push_back( Vertex("ph,hp") );
    vertices.push_back( Vertex("pp,hp") );

    for (const auto& vert: vertices) {
        vector<string> in, out;
        vert.GetSignature(in, out);
        std::cout << "Vertex: " << vert.GetMbString() << " | Nout: " << vert.GetNout() << "  Nin: " << vert.GetNin() << " Excitation level: " << vert.GetExcitationLevel() << std::endl;
    }
    return;
}
