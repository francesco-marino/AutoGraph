#include <algorithm>
#include <cctype>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "DataStructures.h"
#include "DiagramManager.h"
#include "Parallel.h"

using std::cout;
using namespace arma;

namespace {

bool IsAmcIdentifier(const string& name) {
    if (name.empty() || !std::isalpha(static_cast<unsigned char>(name.front()))) {
        return false;
    }
    return std::all_of(name.begin() + 1, name.end(), [](unsigned char c) {
        return std::isalnum(c);
    });
}

string EscapeAmcString(const string& value) {
    string escaped;
    for (char c : value) {
        if (c == '\\' || c == '"') escaped += '\\';
        if (c == '\n') escaped += "\\n";
        else escaped += c;
    }
    return escaped;
}

}


DiagramManager::DiagramManager() { 
    Cleanup(); 
    GetMpiRank(ntasks, rank); 
}


DiagramManager::~DiagramManager() { 
    Cleanup(); 
}

void DiagramManager::Build(
    bool only_connected/*=true*/,
    bool allow_self_loop/*=false*/
    ) {

    double tstart = GetTime();

    if (!CheckVertices()) { return; }
    this->BuildAllowedConnections(allow_self_loop);
    this->EnumerateDiagrams(only_connected, allow_self_loop);
    this->PostProcessDiagrams();

    elapsed_time = GetTime() - tstart;
}


// Lists all possible diagrams. First the adjacency matrices are determined from the 
// set of vertices. Then a selection procedure for the specific class of diagrams (eg coupled-cluster, mbpt)
// is performed.
void DiagramManager::EnumerateDiagrams(
    bool only_connected, 
    bool allow_self_loop
    ) {
    
    bool debug = false;
    int n = vertices.size();

    // Sum( Row(i) ) = Nout(i)
    // Sum( Col(j) ) = Nin(j)

    // The first row acts as a pivot. We generate here the possible first rows.
    vector< vector<int> > sequences = generate_sequences(n, vertices[0]->GetNout());

    vector<int> pivot_indices;
    if (allow_self_loop) { 
        for (int i=0; i<static_cast<int>(sequences.size()); ++i) { 
            pivot_indices.push_back(i);
        }
    }  
    else { 
        // Require that the first element of the first row is 0 (no self-connected vertex)
        pivot_indices = select_by_condition(sequences, {0}, {0}); 
    }

    // Generate possible sequences for each column
    vector< vector< vector<int> > > all_columns_sequences;
    for (int j=0; j<n; ++j) {
        all_columns_sequences.push_back( GeneratePossibleColumns(j) );
    }


    // The algorithm first iterates over all possible first rows (pivots).
    // For each first row, it generates all possible combinations of columns
    // that satisfy the conditions imposed by the first row.
    // Each combination is then checked to ensure that all row and column sums
    // match the required Nin and Nout values for each vertex.

    for (auto pivot_ind: pivot_indices) {

        vector<int> first_row = sequences[pivot_ind];
        IntMat adj_matrix = IntMat(n, n, fill::zeros);
        bool empty_col = false;

        // Fix the first row (pivot)
        adj_matrix.row(0) = conv_to<arma::Row<int>>::from(first_row);

        // We now iterate over columns and require that the j-th column has a sequence that is compatible with the first row, 
        // i.e. the 0-th element in the column must match the j-th element in the first row, 
        // and the j-th element in the column must be 0 (a vertex cannot be connected to itself).
        vector< vector<int> > all_columns;

        for (int j=0; j<n; ++j) {

            vector<int> condition_indices = {0, j};
            vector<int> condition_values  = {first_row[j], 0};
            if (allow_self_loop) { condition_indices = {0}; condition_values = { first_row[j] }; }

            vector<int> col_indices = select_by_condition(all_columns_sequences[j], condition_indices, condition_values);
            if (col_indices.size() == 0) { 
                empty_col = true; 
                break; 
            }
            all_columns.push_back(col_indices);
        }
        if (empty_col) { continue; }


        // all_columns stores a list of possible choices for each column:
        // all_columns[0] refers to the first column, etc.
        // We now generate all combinations by making a Cartesian product.
        
        vector< vector<int> > column_combinations = cartesian_product(all_columns);

        for (const auto& col_comb: column_combinations) {

            // Each combination of columns is used to fill the candidate matrix (column by column).
            IntMat candidate_matrix = adj_matrix;
            bool valid = true;

            for (int j=0; j<n; ++j) {
                int col_index = col_comb[j];
                candidate_matrix.col(j) = conv_to<arma::Col<int>>::from( all_columns_sequences[j][col_index] );
            }

            // Check that sum of each row and column is equal to 'sum'
            for (int i=0; i<n; ++i) {
                if (arma::accu(candidate_matrix.row(i)) != vertices[i]->GetNout() || 
                    arma::accu(candidate_matrix.col(i)) != vertices[i]->GetNin()
                ) {
                    valid = false;
                    break;
                }
            }
            if ( !valid ) { continue; }

            // The adjacency matrix is ready. A Diagram object is now created and pushed
            // to the internal allocation.
            this->PushDiagram(candidate_matrix, only_connected);

        }

    }

    for (const auto& diag : diagrams) { 
        this->adjacency_matrices.push_back( diag->GetAdjacencyMatrix() );
    }

    return;
}

// Constructs a table of vertices that may be connected to each other
void DiagramManager::BuildAllowedConnections(bool allow_self_loop) {

    int n = vertices.size();
    for (int i=0; i<n; ++i) {
        vector<bool> row;
        for (int j=0; j<n; ++j) {
            bool tmp = this->CanVerticesConnect(i, j);
            if (!allow_self_loop && i==j) tmp = false;
            row.push_back(tmp);
        }
        connection_allowed.push_back(row);
    }

    return;
}


void DiagramManager::PushDiagram(const IntMat& mat, bool only_connected) {
    
    shared_ptr<Diagram> diag = CreateDiagram(mat, this->vertices);
    diag->SetWantConnected(only_connected); // FM: Set if we want just connected diagrams or not. This is used in the validity check of the diagram.
    diag->Build();

    if (!diag->IsValid()) { return; }
    if (only_connected && !diag->IsConnected())  { return; }
         
    diag->Process();
    if (!diag->IsValid()) return;   // Check again after processing.
    if (diag->GetDiagramExpression().empty()) return; // Check if the diagram has a valid expression.
    diag->SetIdentifier( diagrams.size() );
    
    // Add to internal storage
    this->diagrams.push_back( move(diag) );
    
}


// Return a list of possible values for a given column.
// (The constraint imposed by the pivot row is implemented later.)
vector< vector<int> > DiagramManager::GeneratePossibleColumns(int col_num) {
    int n = vertices.size();
    vector< vector<int> > col_seq = generate_sequences(n, vertices[col_num]->GetNin());

    vector<int> condition_indices;
    vector<int> condition_values;
    for (int i=0; i<n; ++i) {
        if (!connection_allowed[i][col_num]) {
            condition_indices.push_back(i);
            condition_values.push_back(0);
        }
    }

    if (!condition_indices.empty()) {
        vector<int> col_indices = select_by_condition(
            col_seq, condition_indices, condition_values
        );
        vector<vector<int>> res;
        for (auto ind : col_indices) res.push_back( col_seq[ind] );
        col_seq = res;
    }

    return col_seq;
}


void DiagramManager::AssignVertices(const vector< shared_ptr<Vertex> >& vertices_in) {
    vertices.clear();
    for (const auto& v : vertices_in) {
        vertices.push_back(make_shared<Vertex>(*v));
    }
}

void DiagramManager::AssignVertices(const vector<Vertex>& vertices_in) {
    vertices.clear();
    for (const auto& v : vertices_in) {
        vertices.push_back(make_shared<Vertex>(v));
    }
}


void DiagramManager::Build(
    vector<Vertex> vertices_in, 
    bool only_connected) {

    this->ResetVertices();
    this->AssignVertices(vertices_in);
    this->DiagramManager::Build(only_connected);

    return;
}


void DiagramManager::PrintAdjacencyMatrices() const {
    
    for (int ind=0; ind<diagrams.size(); ++ind) {
        //cout << "Matrix " << ind+1 << ":\n";
        cout << diagrams[ind]->GetAdjacencyMatrixString();
        cout << "\n";
    }
    cout << "\n";
    return;
}

void DiagramManager::PrintMatrices() const {

    // Iterate over diagrams to print their adjacency matrices
    for (int ind=0; ind<diagrams.size(); ++ind) {
        cout << "Matrix " << ind+1 << ":\n";
        diagrams[ind]->PrintMat();
        cout << "\n";
    }

    return;
}

void DiagramManager::Print() const {
    // Print details of each diagram
    if (0==diagrams.size()) {
        cout << "No diagrams to display.\n";
        return;
    }
    for (int ind=0; ind<diagrams.size(); ++ind) {
        cout << "Diagram " << ind+1 << ":\n";
        diagrams[ind]->Print();
        cout << "\n";
    }
    return;
}

void DiagramManager::SummarizeDiagrams() const {
    for (auto & diag: diagrams) {
        cout << diag->GetVertexString() << "\n";
        cout << diag->CountLoops() << endl;
        // cout << diag->PrintStructure();
    }
}

string DiagramManager::GetLatexExpressions(bool show_ext) const {
    string tmp;
    for (const auto& diag: diagrams) {
        if (!diag->CanGenerateLatexExpr()) continue;
        string tmp_expr = diag->GetDiagramExpression(show_ext);
        if (tmp_expr.empty()) continue;
        tmp += tmp_expr + "  \\\\ \n";
    }
    return tmp;
}


string DiagramManager::GetEinsumExpressions(const string& storage_convention) const {
    string tmp;
    for (const auto& diag: diagrams) {
        if (!diag->CanGenerateLatexExpr()) continue;
        string tmp_expr = diag->GetEinsumExpression(storage_convention);
        if (tmp_expr.empty()) continue;
        tmp += tmp_expr + "\n";
    }
    return tmp;
}

string DiagramManager::GetAmcExpressions() const {
    vector<AmcTerm> terms;
    vector<Vertex> declaration_vertices;
    CollectAmcTerms(terms, declaration_vertices);
    return FormatAmcExpressions(terms, declaration_vertices);
}

void DiagramManager::CollectAmcTerms(
    vector<AmcTerm>& terms, vector<Vertex>& declaration_vertices
) const {
    for (const auto& diag : diagrams) {
        if (!diag->CanGenerateLatexExpr()) continue;
        const auto& diagram_vertices = diag->GetVertices();
        for (const auto& vertex : diagram_vertices) {
            declaration_vertices.push_back(*vertex);
        }
        AmcTerm term;
        if (diag->GetAmcTerm(term)) terms.push_back(std::move(term));
    }
}

string DiagramManager::FormatAmcExpressions(
    const vector<AmcTerm>& terms, const vector<Vertex>& input_vertices
) {
    std::map<string, Vertex> declarations;
    std::map<string, bool> declaration_is_external;
    vector<string> declaration_order;
    std::map<string, vector<string>> equations;

    for (const auto& vertex : input_vertices) {
        const string& name = vertex.GetName();
        if (!IsAmcIdentifier(name)) {
            throw std::invalid_argument("Invalid AMC tensor identifier: " + name);
        }
        const auto inserted = declarations.emplace(name, vertex);
        if (inserted.second) declaration_order.push_back(name);
        const auto role = declaration_is_external.emplace(name, vertex.IsVirtual());
        const auto& declared = inserted.first->second;
        if (!role.second && role.first->second != vertex.IsVirtual()) {
            throw std::invalid_argument(
                "AMC result identifier collides with input tensor: " + name
            );
        }
        if (!inserted.second &&
            (declared.GetMode() != vertex.GetMode() ||
             declared.GetLatexSymbol() != vertex.GetLatexSymbol() ||
             declared.IsScalar() != vertex.IsScalar())) {
            throw std::invalid_argument("Conflicting AMC declaration: " + name);
        }
    }
    for (const auto& term : terms) {
        const string lhs = term.indices.empty()
            ? term.result : term.result + "_" + term.indices;
        equations[lhs].push_back(term.rhs);
    }

    if (equations.empty()) return "";
    if (declarations.empty()) {
        throw std::invalid_argument("AMC output contains no declared tensors.");
    }

    std::ostringstream output;
    const bool has_energy = equations.find("DE") != equations.end();
    if (has_energy) {
        if (declarations.find("DE") != declarations.end()) {
            throw std::invalid_argument("AMC energy result identifier collides with tensor: DE");
        }
        output << "declare DE {\n"
               << "    mode=0,\n"
               << "    latex=\"{\\Delta E_{CC}}\",\n"
               << "    scalar=False\n"
               << "}\n\n";
    }
    for (const auto& name : declaration_order) {
        const Vertex& vertex = declarations.at(name);
        const auto mode = vertex.GetMode();
        output << "declare " << name << " {\n"
               << "    mode=(" << mode.first << "," << mode.second << "),\n";
        output << "    latex=\"" << EscapeAmcString(vertex.GetLatexSymbol()) << "\",\n"
               << "    scalar=" << (vertex.IsScalar() ? "True" : "False") << "\n"
               << "}\n\n";
    }

    for (auto& equation : equations) {
        auto& terms = equation.second;
        std::sort(terms.begin(), terms.end());
        output << equation.first << " = " << terms.front();
        for (size_t i = 1; i < terms.size(); ++i) {
            if (!terms[i].empty() && terms[i].front() == '-') {
                output << "\n    - " << terms[i].substr(1);
            }
            else {
                output << "\n    + " << terms[i];
            }
        }
        output << ";\n\n";
    }
    return output.str();
}

void DiagramManager::Cleanup() {
    vertices.clear();
    connection_allowed.clear();

    for (auto& mat : adjacency_matrices) { mat.clear(); }
    adjacency_matrices.clear();

    elapsed_time = 0.0;

    for (auto& diag : diagrams) { diag->Cleanup(); } 
    diagrams.clear();
}
