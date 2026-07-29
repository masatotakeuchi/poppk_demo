$PROB One-compartment oral PK with Michaelis-Menten absorption and linear elimination

$PARAM
VMAXA = 100
KMA   = 100
CL    = 5
V     = 20

$CMT AGUT ACENT AELIM

$ODE
double AGUT_POS_ODE = AGUT > 0.0 ? AGUT : 0.0;
double CP_ODE = ACENT / V;
double RABS_ODE = VMAXA * AGUT_POS_ODE / (KMA + AGUT_POS_ODE);
double RELIM_ODE = CL * CP_ODE;

dxdt_AGUT = -RABS_ODE;
dxdt_ACENT = RABS_ODE - RELIM_ODE;
dxdt_AELIM = RELIM_ODE;

$TABLE
double AGUT_POS_TABLE = AGUT > 0.0 ? AGUT : 0.0;
double CP = ACENT / V;
double CPP = 0.0;
double RABS = VMAXA * AGUT_POS_TABLE / (KMA + AGUT_POS_TABLE);
double RELIM = CL * CP;
double R_C_TO_P = 0.0;
double R_P_TO_C = 0.0;
double DCPDT = (RABS - RELIM) / V;
double DCDT = DCPDT;

$CAPTURE CP CPP DCDT DCPDT RABS RELIM R_C_TO_P R_P_TO_C
