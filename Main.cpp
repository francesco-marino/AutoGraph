#include <iostream>
#include <vector>

#include "CoupledClusterDiagram.h"
#include "DiagramManager.h"
#include "Config.h"
#include "Parallel.h"
#include "TimeOrderedDiagram.h"
#include "Vertex.h"
#include "Wick.h"

using namespace std;


int main(int argc, char** argv) {

    const ProgramOptions options = ProgramOptions::Parse(argc, argv);
    const bool help_was_printed = options.PrintHelp();
    if (!help_was_printed && !options.error.empty()) {
        cerr << options.error << "\n"
             << "Run ./Main.exe --help for usage.\n";
    }
    else if (!help_was_printed && !options.input_filename.empty()) {

        const string& config_filename = options.input_filename;
        const string& format = options.format;

        if (format != "amc") {
            cout << "Reading input from file: " << config_filename << endl;
        }
        ConfigReader config_reader(config_filename);
        config_reader.Read();

        vector<DiagramSpecification> diagram_structs = config_reader.GetDiagramStructs();
        CoupledClusterDiagramManager cc_manager;
        TimeOrderedDiagramManager time_ordered_manager;
        vector<AmcTerm> amc_terms;
        vector<Vertex> amc_vertices;
        
        int n_diags = 0;
        int n_diags_total = 0;

        const bool time_diags = true;
        double time_start = GetTime();

        // Emit the permutation-operator definitions once, before the diagrams.
        if (format == "einsum") {
            cout << Wick::GetEinsumPermutationDefinitions();
        }

        for (const auto& diag_struct : diagram_structs) {
            DiagramManager& manager = diag_struct.time_ordered
                ? static_cast<DiagramManager&>(time_ordered_manager)
                : static_cast<DiagramManager&>(cc_manager);

            manager.Reset();
            manager.Build(
                diag_struct.vertices, !diag_struct.include_disconnected
            );
            n_diags = manager.GetNumberOfDiagrams() ;
            if (0==n_diags) continue;

            n_diags_total += n_diags;

            if (format == "amc") {
                manager.CollectAmcTerms(amc_terms, amc_vertices);
                continue;
            }

            string expr;
            if (format != "einsum") {
                expr = manager.GetLatexExpressions(true);
            }
            else if (format == "einsum") {
                expr = manager.GetEinsumExpressions();
            }
            if (expr.size()==0) continue;
            cout << expr;
        }
        if (format == "amc" && !amc_terms.empty()) {
            cout << DiagramManager::FormatAmcExpressions(amc_terms, amc_vertices);
        }
        if (format != "amc") {
            cout << "Total number of diagrams generated: " << n_diags_total << endl << endl;
            if (time_diags) cout << "Time = " << GetTime() - time_start << " s" << endl;
        }
    }

    
    return 0;
}
