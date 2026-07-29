$PROB Two-compartment oral PK with first-order absorption and linear elimination

$PARAM
KA = 1.2
CL = 5
VC = 20
Q  = 3
VP = 30

$CMT AGUT ACENT APERI AELIM

$ODE
double CP_ODE = ACENT / VC;
double CPP_ODE = APERI / VP;
double RABS_ODE = KA * AGUT;
double RELIM_ODE = CL * CP_ODE;
double R_C_TO_P_ODE = Q * CP_ODE;
double R_P_TO_C_ODE = Q * CPP_ODE;

dxdt_AGUT = -RABS_ODE;
dxdt_ACENT = RABS_ODE - RELIM_ODE - R_C_TO_P_ODE + R_P_TO_C_ODE;
dxdt_APERI = R_C_TO_P_ODE - R_P_TO_C_ODE;
dxdt_AELIM = RELIM_ODE;

$TABLE
double CP = ACENT / VC;
double CPP = APERI / VP;
double RABS = KA * AGUT;
double RELIM = CL * CP;
double R_C_TO_P = Q * CP;
double R_P_TO_C = Q * CPP;
double DCPDT = (RABS - RELIM - R_C_TO_P + R_P_TO_C) / VC;
double DCDT = DCPDT;

$CAPTURE CP CPP DCDT DCPDT RABS RELIM R_C_TO_P R_P_TO_C

