#ifndef IMPEDANCEMATRIX_H
#define IMPEDANCEMATRIX_H

#include "SimulationState.hpp"

void ImpedanceMatrix(SimulationState& S);

void Gosub135(
    SimulationState& S,
    double X2, double Y2, double Z2,
    double V1, double V2, double V3,
    int FVS,
    double& T1,
    double& T2
    );

void Gosub113(
    SimulationState& S,
    double X1, double Y1, double Z1,
    double& X2, double& Y2, double& Z2,
    double& V1, double& V2, double& V3
    );

void Gosub102( SimulationState& S, double& T1, double& T2);

void Gosub87( SimulationState& S, double& T1, double& T2);

void Sub_273_312(
    SimulationState& S,
    GeometryData g,
    int J1, int J2,
    double T1, double T2,
    double& U1, double& U2
    );

void Beta_247_315(
    SimulationState& S,
    int J1,
    int J2,
    double T5,
    double T6,
    double T7
    );


void buildZ(SimulationState& S);

void KernelEval(
    SimulationState& S,
    double X2, double Y2, double Z2,
    double V1, double V2, double V3,
    double T,
    double I6u,
    double& T3,
    double& T4
    );

double EllipticIntegral(double B);

void Factorization(SimulationState& S);

void MatSolve(SimulationState& S);

void SourceData(SimulationState& S);

#endif

