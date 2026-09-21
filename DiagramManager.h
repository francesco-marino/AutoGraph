#pragma once

#include <armadillo>
#include <memory>
#include <vector>

#include "DataStructures.h"
#include "Diagram.h"
#include "Parallel.h"
#include "Vertex.h"

using std::vector; 
using std::string;
using std::shared_ptr;
using std::make_shared;

class DiagramManager {

    public:

        DiagramManager();
        ~DiagramManager();

        void Build(vector<Vertex> vertices_in, bool only_connected=true);
        virtual void Build(bool only_connected=true, bool allow_self_loop=false);


        void PrintAdjacencyMatrices() const;
        void PrintMatrices() const;
        void Print() const;
        void SummarizeDiagrams() const;
        virtual string GetLatexExpressions(bool show_ext=false) const;

        void Reset() { Cleanup(); }

        vector<IntMat> GetAdjacencyMatrices() const { return adjacency_matrices; }
        vector< shared_ptr<Vertex> >& GetVertices() { return vertices; }

        vector< shared_ptr<Diagram> >& GetDiagrams() { return diagrams; }
        shared_ptr<Diagram>& GetDiagram(int index) { return diagrams[index]; }
        int GetNumberOfDiagrams() const { return diagrams.size(); }
        double GetElapsedTime() const { return elapsed_time; }


    protected:

        int rank, ntasks;
        
        vector< shared_ptr<Vertex> > vertices;
        vector< shared_ptr<Diagram> > diagrams;
        vector<IntMat> adjacency_matrices;
        double elapsed_time;


        void AssignVertices(const vector< shared_ptr<Vertex> >& vertices_in);
        void AssignVertices(const vector<Vertex>& vertices_in);

        void PushDiagram(const IntMat& mat, bool only_connected);

        // Factory method to create Diagram instances
        virtual shared_ptr<Diagram> CreateDiagram(const IntMat& mat, const vector< shared_ptr<Vertex> >& vertices_in) const = 0;

        virtual void PostProcessDiagrams() = 0; // TODO HERE Change name

        virtual void Cleanup();
        void ResetVertices() { vertices.clear(); }
       
     private:

        void EnumerateDiagrams(
            bool only_connected=false, 
            bool allow_self_loop=false
            );

};
