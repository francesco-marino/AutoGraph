#pragma once

int InitializeMpi(int argc=-1, char **argv=NULL) ;
int FinalizeMpi() ;

void MpiBarrier();
double GetTime(void);
void GetMpiRank(int &ntasks, int &rank);
