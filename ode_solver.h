#ifndef ODE_SOLVER_H
#define ODE_SOLVER_H

void su_rk4(double*, double*, int, double, double, double*, void su_derivs(double, double *, double *));
double su_rkqc(double*, double*, int, double*, double, double, double*, double*, double*, int);
int su_odeint(double*, int, double, double, double, double, double, int);

#endif
