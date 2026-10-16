#include <iostream>
#include <vector>

#include "CoupledClusterDiagram.h"
#include "DiagramManager.h"
#include "Config.h"
#include "Parallel.h"
#include "Vertex.h"

using namespace std;


int main(int argc, char** argv) {

    int ntasks;
    int rank;
    InitializeMpi();
    GetMpiRank(ntasks, rank);

    const ProgramOptions options = ParseProgramOptions(argc, argv);
    if (rank == 0 && options.show_help) {
        cout << "Usage: ./Main.exe <input-file> [--format=latex|einsum|amc]\n"
             << "\n"
             << "Formats:\n"
             << "  latex   Symbolic LaTeX equations (default).\n"
             << "  einsum  opt_einsum-style Python contractions.\n"
             << "  amc     AMC tensor declarations and equations.\n";
    }
    else if (rank == 0 && !options.error.empty()) {
        cerr << options.error << "\n"
             << "Run ./Main.exe --help for usage.\n";
    }
    else if (!options.input_filename.empty()) {

        const string& config_filename = options.input_filename;
        const string& format = options.format;

        if (format != "amc") {
            cout << "Reading input from file: " << config_filename << endl;
        }
        ConfigReader config_reader(config_filename);
        config_reader.Read();

        vector<DiagramSpecification> diagram_structs = config_reader.GetDiagramStructs();
        CoupledClusterDiagramManager cc_manager;
        vector<AmcTerm> amc_terms;
        vector<Vertex> amc_vertices;
        
        int n_diags = 0;
        int n_diags_total = 0;

        const bool time_diags = true;
        double time_start = GetTime();
       
        for (const auto& diag_struct : diagram_structs) {

            cc_manager.Reset();
            cc_manager.Build(
                diag_struct.vertices, !diag_struct.include_disconnected
            );
            n_diags = cc_manager.GetNumberOfDiagrams() ;
            if (0==n_diags) continue;

            n_diags_total += n_diags;

            if (format == "amc") {
                cc_manager.CollectAmcTerms(amc_terms, amc_vertices);
                continue;
            }

            string expr;
            if (format != "einsum") {
                expr = cc_manager.GetLatexExpressions(true);
            }
            else if (format == "einsum") {
                expr = cc_manager.GetEinsumExpressions();
            }
            if (expr.size()==0) continue;
            cout << expr;
        }
        if (format == "amc" && !amc_terms.empty()) {
            cout << DiagramManager::FormatAmcExpressions(amc_terms, amc_vertices);
        }
        if (0==rank && format != "amc") {
            cout << "Total number of diagrams generated: " << n_diags_total << endl << endl;
            if (time_diags) cout << "Time = " << GetTime() - time_start << " s" << endl;
        }
    }

    
    FinalizeMpi();
    return 0;
}
