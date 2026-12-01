#include <stdio.h>
#include <math.h>
#include "ode_solver.h"
#include "variables.h"
#include "mssm_rge.h"



//
//  Fourth order runge--kutta numerical algorithms solving differential equations by numerical recipes.
//  Needed by the routines above for the rges.
//  ------------------------------------------------------------------------------------------------------------------------------------

void su_rk4(double y[], double dydx[], int n, double x, double h, double yout[], void su_derivs(double, double *, double *))
{
    static int nmax = 31;
    double yt[nmax + 1], dyt[nmax + 1], dym[nmax + 1];
    double hh, h6, xh;

    hh = h / 2.0;
    h6 = h / 6.0;
    xh = x + hh;
    for (int i = 1; i <= n; i++)
        yt[i] = y[i] + hh * dydx[i];

    su_derivs(xh, yt, dyt);
    for (int i = 1; i <= n; i++)
        yt[i] = y[i] + hh * dyt[i];

    su_derivs(xh, yt, dym);
    for (int i = 1; i <= n; i++)
    {
        yt[i] = y[i] + h * dym[i];
        dym[i] = dyt[i] + dym[i];
    }
    su_derivs(x + h, yt, dyt);

    for (int i = 1; i <= n; i++)
        yout[i] = y[i] + h6 * (dydx[i] + dyt[i] + 2 * dym[i]);
}


//
// Fourth order runge-kutta numerical algorithms solving differential equations by numerical recipes
// Needed by the su_odeint above
// ---------------------------------------------------------------------------------------------------------------------------------------------

double su_rkqc(double y[], double dydx[], int n, double *x, double htry, double eps, double yscal[], double *hdid, double *hnext, int choice)
{
    static int nmax = 31;
    static double fcor = 0.066666666666666667;
    static double one = 1.0;
    static double safety = 0.90;
    static double errcon = 6.0e-6;

    double ysav[nmax + 1], dysav[nmax + 1], ytemp[nmax + 1];

    double pgrow = -0.20;
    double pshrnk = -0.25;
    double xsav = *x;

    double h, hh, errmax;

    void (*su_derivs)(double, double *, double *);

    if (choice == 1)
        su_derivs = su_deriv1;
    else if (choice == 2)
        su_derivs = su_deriv2;

    for (int i = 1; i <= n; i++)
    {
        ysav[i] = y[i];
        dysav[i] = dydx[i];
    }
    h = htry;

    while (1)
    {
        hh = h / 2;
        su_rk4(ysav, dysav, n, xsav, hh, ytemp, su_derivs);
        *x = xsav + hh;

        su_derivs(*x, ytemp, dydx);
        su_rk4(ytemp, dydx, n, *x, hh, y, su_derivs);

        *x = xsav + h;
        if (*x == xsav)
        {
            // pause 'stepsize not significant in rkqc.'
            // write(*,'(a)') 'stepsize not significant in rkqc.'
            iflop = 1;
            return 0;
        }

        su_rk4(ysav, dysav, n, xsav, h, ytemp, su_derivs);
        errmax = 0.0;
        for (int i = 1; i <= n; i++)
        {
            ytemp[i] = y[i] - ytemp[i];
            errmax = (errmax > fabs(ytemp[i] / yscal[i]))? errmax : fabs(ytemp[i] / yscal[i]);
        }
        errmax = errmax / eps;
        if (errmax > one)
        {
            h = safety * h * pow(errmax, pshrnk);

            continue;
        }
        else
        {
            *hdid = h;
            if (errmax > errcon)
                *hnext = safety * h * pow(errmax, pgrow);
            else
                *hnext = 4 * h;
            break;
        }
    }
    for (int i = 1; i <= n; i++)
        y[i] = y[i] + ytemp[i] * fcor;

    return 0;
}


//
// The following routines are for the rge evolution of the parameters  																													su_rkqc(y,		dydx,		nvar,x,		h1,	eps,yscal,	hdid,		hnext,su_derivs)
// ---------------------------------------------------------------------------------------------------------------------

int su_odeint(double ystart[], int nvar, double x1, double x2, double eps, double h1, double hmin, int choice)
{
    // No evolution is needed when the endpoints coincide.
    if (x1 == x2) {
        iflop = 0;
        return 0;
    }

    //	y,dydx,nvar,x,h,eps,yscal,hdid,hnext,su_derivs
    // -----------------------------------------------------------------
    // this is the main subroutine (from numerical recipes) integrating
    // (coupled) ordinary differential equation

    int nok, nbad;
    static int maxstp = 100000;
    static int nmax = 31;
    static double two = 2.0;
    static double zero = 0.0;
    static double tiny = 1.e-30;
    double xsav;
    double yscal[nmax + 1], y[nmax + 1], dydx[nmax + 1];

    double x = x1;
    double h = copysign(fabs(h1), x2 - x1);
    double dxsav = 0.0;
    double xp[201],yp[32][201];
    int kmax = 0, kount = 0;

    nok = 0;
    nbad = 0;


    void (*su_derivs)(double, double *, double *);

    if (choice == 1)
        su_derivs = su_deriv1;
    else if (choice == 2)
        su_derivs = su_deriv2;

    for (int i = 1; i <= nvar; i++)
        y[i] = ystart[i];

    xsav = x - dxsav * two;
    for (int nstp = 1; nstp <= maxstp; nstp++)
    {
        su_derivs(x, y, dydx);

        for (int i = 1; i <= nvar; i++)
            yscal[i] = fabs(y[i]) + fabs(h * dydx[i]) + tiny;

        if (kmax > 0)
        {
            if (fabs(x - xsav) > fabs(dxsav))
            {
                if (kount < kmax - 1)
                {
                    kount = kount + 1;
                    xp[kount] = x;
                    for (int i = 1; i <= nvar; i++)
                        yp[i][kount] = y[i];
                    xsav = x;
                }
            }
        }

        if ((x + h - x2) * (x + h - x1) > zero)
            h = x2 - x;

        // New modif to speed up rge integration in the safe zone far from gut:

        double hdid, hnext;

        if (x < log(1.0e14))
            su_rkqc(y, dydx, nvar, &x, h, eps, yscal, &hdid, &hnext, choice);
        else
            su_rkqc(y, dydx, nvar, &x, h1, eps, yscal, &hdid, &hnext, choice);

        if (hdid == h)
            nok = nok + 1;
        else
            nbad = nbad + 1;

        if ((x - x2) * (x2 - x1) >= zero)
        {
            for (int i = 1; i <= nvar; i++)
                ystart[i] = y[i];

            if (kmax != 0)
            {
                kount = kount + 1;
                xp[kount] = x;

                for (int i = 1; i <= nvar; i++)
                    yp[i][kount] = y[i];
            }
            return 0;
        }
        // if(fabs(hnext) < hmin) pause 'stepsize smaller than minimum.'
        iflop = 0;
        if (fabs(hnext) < hmin) // write(*,'(a)') 'stepsize smaller than minimum.'
            iflop = 1;

        h = hnext;
    }
    iflop = 1;
    return 0;
}
