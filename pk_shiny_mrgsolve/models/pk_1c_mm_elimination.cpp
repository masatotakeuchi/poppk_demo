$PROB One-compartment oral PK with first-order absorption and Michaelis-Menten elimination

$PARAM
KA   = 1.2
V    = 20
VMAX = 20
KM   = 2

$CMT AGUT ACENT AELIM

$ODE
double CP_ODE = ACENT / V;
double RABS_ODE = KA * AGUT;
double RELIM_ODE = VMAX * CP_ODE / (KM + CP_ODE);

dxdt_AGUT = -RABS_ODE;
dxdt_ACENT = RABS_ODE - RELIM_ODE;
dxdt_AELIM = RELIM_ODE;

$TABLE
double CP = ACENT / V;
double CPP = 0.0;
double RABS = KA * AGUT;
double RELIM = VMAX * CP / (KM + CP);
double R_C_TO_P = 0.0;
double R_P_TO_C = 0.0;
double DCPDT = (RABS - RELIM) / V;
double DCDT = DCPDT;

$CAPTURE CP CPP DCDT DCPDT RABS RELIM R_C_TO_P R_P_TO_C

