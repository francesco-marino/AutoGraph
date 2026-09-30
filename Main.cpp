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

        vector<DiagramSpecification> diagram_structs = config_reader.GetDiagramStructs();
        cout << "Number of diagram structures read from config: " << diagram_structs.size() << endl;
        CoupledClusterDiagramManager cc_manager;
        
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

            const auto& expr = cc_manager.GetLatexExpressions(true);
            if (expr.size()==0) continue;
            cout << expr << endl;
        }
        if (0==rank) {
            cout << "Total number of diagrams generated: " << n_diags_total << endl << endl;
            if (time_diags) cout << "Time = " << GetTime() - time_start << " s" << endl;
        }


    } else if (rank == 0) {
        cout << "Usage: ./Main.exe <input-file>" << endl;
    }

    
    FinalizeMpi();
    return 0;
}
