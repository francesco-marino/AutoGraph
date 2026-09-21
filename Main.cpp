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

    if (argc > 1) {

        string config_filename = string(argv[1]);
        cout << "Reading input from file: " << config_filename << endl;
        ConfigReader config_reader(config_filename);
        config_reader.Read();

        vector< vector<Vertex> > diagram_structs = config_reader.GetDiagramStructs();
        cout << "Number of diagram structures read from config: " << diagram_structs.size() << endl;
        CoupledClusterDiagramManager cc_manager;
        
        int n_diags = 0;
        int n_diags_total = 0;

        // Options
        bool include_disconnected = false;
        bool include_3n = false;    // Include contributions from 3-body interactions in the diagrams. 
        const bool time_diags = true;
        
        
        config_reader.GetOptions(include_disconnected, include_3n);
       
        for (const auto& diag_struct : diagram_structs) {
            
            if (!include_3n && Includes3BodyVertex(diag_struct)) {
                continue;
            }

            cc_manager.Reset();
            cc_manager.Build(diag_struct, !include_disconnected);
            n_diags = cc_manager.GetNumberOfDiagrams() ;
            if (time_diags && rank == 0) {
                cout << "Diagram build time: " << cc_manager.GetElapsedTime() << " s" << endl;
            }
            if (0==n_diags) continue;

            n_diags_total += n_diags;

            const auto& expr = cc_manager.GetLatexExpressions(true);
            if (expr.size()==0) continue;
            cout << expr << endl;
        }
        if (0==rank) {
            cout << "Total number of diagrams generated: " << n_diags_total << endl << endl;
        }

    } else if (rank == 0) {
        cout << "Usage: ./Main.exe <input-file>" << endl;
    }

    
    FinalizeMpi();
    return 0;
}


