//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//  subroutines for the dominant two-loop radiative corrections to the
//  Higgs masses, consitently in DRbar scheme for SuSpect >= 2.3 interface
//  Routines written by P. Slavich
//  last modif: 05/12/2005 (J-L Kneur) 
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
#include "twoloophiggs.h"
#include "qcd_running.h"
#include <math.h>

using std::complex;


void su_DSZHiggs(double t,double mg,double T1,double T2,double st,double ct,double q,double mu,double tanb,double v2,double gs, int OS,double *S11,double *S22,double *S12)
{

//     Two-loop O(a_t a_s) corrections to the CP-even Higgs mass matrix. 
//     Routine written by P. Slavich (e-mail: slavich@mppmu.mpg.de).
//     Based on G. Degrassi, P. Slavich and F. Zwirner, 
//     Nucl. Phys. B611 (2001) 403 [hep-ph/0105096].
//
//     Last update:  24/02/2004: mg is given as input instead of mg^2;
//                               value of pi corrected (10th digit);
//                               unused variables cleaned up.
//                   22/10/2002: gs is given as input.
//     
//
//     I/O PARAMETERS:
//     t = m_top^2, mg = m_gluino, T1 = m_stop1^2, T2 = m_stop2^2,
//     st = sin(theta_stop), ct = cos(theta_stop), q = Q^2 (ren. scale),
//     mu = Higgs mixing parameter, tanb = tan(beta), v2 = v^2, 
//     gs = strong coupling constant,
//     OS = renormalization scheme for 1-loop (0 = DRbar, 1 = On-Shell),
//     Sij = 2-loop corrections to the CP-even Higgs mass matrix elements.


    double ht, k, mt, pi;
    double A, X, sb, s2t, c2t;
    double F1, F2, F3, sF2, sF3;
    double DF1, DF2, DF3, DsF2, DsF3;
    double F2_s, sF2_A, sF3_A;
    double osdr;

    pi = 3.1415926535898;
    mt = sqrt(t);
    s2t = 2.0*ct*st;
    c2t = (ct*ct) - (st*st);
    X = (T1 - T2)*s2t/2.0/mt; // eq. (19) of DSZ
    A = X - mu/tanb;                // notice the sign convention for mu
    sb = sin(atan(tanb));
    ht = sqrt(2.0/v2)*mt/sb;
    k = 4.0*(gs*gs)/((16.0*(pi*pi))*(16.0*(pi*pi))); // gs^2/(16 Pi^2)^2 CF Nc

    strfuncs(t, mg, T1, T2, s2t, c2t, q, &F1, &F2, &F3);
    strsfuncs(mg, T1, T2, q, A, &sF2, &sF3);
    strdfuncs(t, mg, T1, T2, s2t, c2t, q, A, X, &DF1, &DF2, &DF3, &DsF2, &DsF3);
    osdr = 1.0*OS;

    if (s2t != 0 && A != 0)
    {
        *S11 = 0.5*(ht*ht)*(mu*mu)*(s2t*s2t)*(F3 + osdr*DF3); // eq. (25)
        *S12 = 0.5*(ht*ht)*mu*A*(s2t*s2t)*(F3 + sF3 + osdr*(DF3 + DsF3))
             + (ht*ht)*mt*mu*s2t*(F2 + osdr*DF2); // eq. (26)
        *S22 = 0.5*(ht*ht)*(A*A)*(s2t*s2t)*(F3 + 2.0*sF3 + osdr*(DF3 + 2.0*DsF3))
             + 2.0*(ht*ht)*mt*A*s2t*(F2 + sF2 + osdr*(DF2 + DsF2))
             + 2.0*(ht*ht)*(mt*mt)*(F1 + osdr*DF1); // eq. (27)
    }
    // Some functions have poles at s2t=0 or A=0; use their residues.
    else if (s2t == 0 && A == 0)
    {
        *S11 = 0.0;
        *S12 = 0.0;
        *S22 = 2*(ht*ht)*(mt*mt)*(F1 + osdr*DF1);
    }
    else if (s2t == 0 && A != 0)
    {
        strresfuncs(t, mg, T1, T2, q, &F2_s, &sF2_A, &sF3_A);
        *S11 = 0.0;
        *S12 = (ht*ht)*mt*mu*(F2_s + osdr*DF2);
        *S22 = 2.0*(ht*ht)*(mt*mt)*(F1 + osdr*DF1)
             + 2.0*(ht*ht)*mt*A*(F2_s + osdr*DF2);
    }
    else if (s2t != 0 && A == 0)
    {
        strresfuncs(t, mg, T1, T2, q, &F2_s, &sF2_A, &sF3_A);
        *S11 = 0.5*(ht*ht)*(mu*mu)*(s2t*s2t)*(F3 + osdr*DF3);
        *S12 = 0.5*(ht*ht)*mu*(s2t*s2t)*(sF3_A + osdr*DsF3)
             + (ht*ht)*mt*mu*s2t*(F2 + osdr*DF2);
        *S22 = 2.0*(ht*ht)*(mt*mt)*(F1 + osdr*DF1)
             + 2.0*(ht*ht)*mt*s2t*(sF2_A + osdr*DsF2);
    }

    *S11 = k*(*S11);
    *S12 = k*(*S12);
    *S22 = k*(*S22);
}
      
void strfuncs(double t, double mg, double T1, double T2, double s2t, double c2t, double q, double *F1, double *F2, double *F3)
{
    *F1 = strF1ab(t, T1, T2, s2t, c2t, q) + strF1c(t, mg, T1, s2t, q) + strF1c(t, mg, T2, -s2t, q);
    *F2 = strF2ab(T1, T2, s2t, c2t, q) + strF2c(t, mg, T1, T2, s2t, q) - strF2c(t, mg, T2, T1, -s2t, q);
    *F3 = strF3ab(T1, T2, s2t, c2t, q) + strF3c(t, mg, T1, T2, s2t, q) + strF3c(t, mg, T2, T1, -s2t, q);
}

            
double strF1ab(double t, double T1, double T2, double s2t, double c2t, double q)
{
    double strF1ab = // eq. (32)
        -6*(1.0 - log(t/q)) + 5*log(T1*T2/(t*t))
        + (log(T1*T2/(t*t))*log(T1*T2/(t*t)))
        + 8*(log(t/q)*log(t/q))
        - 4*(log(T1/q)*log(T1/q))
        - 4*(log(T2/q)*log(T2/q))
        - (c2t*c2t)*(2.0 - log(T1/q) - log(T2/q)
                           - (log(T1/T2)*log(T1/T2)))
        - (s2t*s2t)*(T1/T2*(1.0 - log(T1/q))
                           + T2/T1*(1.0 - log(T2/q)));

    return strF1ab;
}
      

double strF1c(double t, double mg, double T1, double s2t, double q)
{
    double mt = sqrt(t);
    double g = mg*mg;
    double del = (g*g) + (t*t) + (T1*T1) - 2*(g*t + g*T1 + t*T1);

    double result = // eq. (A1)
        4*(t + g - mg*mt*s2t)/T1*(1.0 - log(g/q))
        + 4*log(t/g) - 2*log(T1/g)
        + 2.0/del*(4*(g*g)*log(T1/g)
          + ((g*g) - (T1*T1) + t*(10*g + 3*t + 2*t*g/T1 - 2*(t*t)/T1))*log(t/g))
        + 2*mg/mt*s2t*((log(T1/q)*log(T1/q)) + 2*log(t/q)*log(T1/q))
        + 4*mg/mt*s2t/del*(g*(T1 - t - g)*log(T1/g)
          + t*(T1 - 3*g - 2*t - (t*g - (t*t))/T1)*log(t/g))
        + (4*g*(t + g - T1 - 2*mg*mt*s2t)/del - 4*mg/mt*s2t)*phi(t, T1, g);

    return result;
}

double strF2ab(double T1, double T2, double s2t, double c2t, double q)
{
    double strF2ab = 5*log(T1/T2)
        - 3*((log(T1/q)*log(T1/q)) - (log(T2/q)*log(T2/q)))
        + (c2t*c2t)*(5*log(T1/T2)
          - (T1 + T2)/(T1 - T2)*(log(T1/T2)*log(T1/T2))
          - 2/(T1 - T2)*(T1*log(T1/q) - T2*log(T2/q))*log(T1/T2))
        + (s2t*s2t)*(T1/T2*(1.0 - log(T1/q)) - T2/T1*(1.0 - log(T2/q))); // eq. (33)

    return strF2ab;
}

double strF2c(double t, double mg, double T1, double T2, double s2t, double q)
{
    double mt = sqrt(t);
    double g = mg*mg;
    double del = (g*g) + (t*t) + (T1*T1) - 2*(g*t + g*T1 + t*T1);

    double result = // eq. (A2)
        4*(t + g)/T1 - 4*mg/mt*s2t/(T1 - T2)*(3*T1 - t*T2/T1)
        + 2*mg/mt*s2t/(T1 - T2)*((4*t + 5*T1 + T2)*log(T1/q) - 2*t*T2/T1*log(g/q))
        - 4*(g + t)/T1*log(g/q) - 2*log(T1/g)
        + 2.0/del*(2*g*(g + t - T1)*log(T1/g)
          + 2*t*(3*g + 2*t - T1 + (g*t - (t*t))/T1)*log(t/g))
        - 4*mg*mt*s2t/del/T1*(2*g*T1*log(T1/g)
          - (((t - T1)*(t - T1)) - g*(t + T1))*log(t/g))
        - 8*mg*mt/s2t/(T1 - T2)*(log(T1/q) - log(t/q)*log(T1/q))
        - mg/mt*s2t/(T1 - T2)*((T1 + T2)*(log(T1/q)*log(T1/q))
          + (10*t - 2*g + T1 + T2)*log(t/q)*log(T1/q)
          + (2*g - 2*t + T1 + T2)*log(T1/q)*log(g/q))
        + (8*g*t/del - 8*mg*mt/s2t/(T1 - T2)
          + 2*s2t/mg/mt/(T1 - T2)*(4*g*t - del)
          + s2t/mg/mt/del*((T1 - g - t)*(T1 - g - t)*(T1 - g - t)))*phi(t, T1, g);

    return result;
}
      
double strF3ab(double T1, double T2, double s2t, double c2t, double q)
{
    double strF3ab = // eq. (34)
        (3 + 9*(c2t*c2t))*(2.0 - (T1 + T2)/(T1 - T2)*log(T1/T2))
        + 4.0 - (3.0 + 13*(c2t*c2t))/(T1 - T2)*(T1*log(T1/q) - T2*log(T2/q))
        + 3*(T1 + T2)/(T1 - T2)*((log(T1/q)*log(T1/q)) - (log(T2/q)*log(T2/q)))
        - (c2t*c2t)*(4.0 - (((T1 + T2)/(T1 - T2))*((T1 + T2)/(T1 - T2)))*(log(T1/T2)*log(T1/T2))
          - 6*(T1 + T2)/((T1 - T2)*(T1 - T2))*(T1*log(T1/q) - T2*log(T2/q))*log(T1/T2))
        - (s2t*s2t)*(T1/T2 + T2/T1 + 2*log(T1*T2/(q*q))
          - (T1*T1)/T2/(T1 - T2)*log(T1/q)
          + (T2*T2)/T1/(T1 - T2)*log(T2/q));

    return strF3ab;
}
      
double strF3c(double t, double mg, double T1, double T2, double s2t, double q)
{
    double mt = sqrt(t);
    double g = mg*mg;
    double del = (g*g) + (t*t) + (T1*T1) - 2*(g*t + g*T1 + t*T1);

    double result = // eq. (A3)
        -4*T2/T1/(T1 - T2)*(g + t)
        + 4*mg*mt*s2t/((T1 - T2)*(T1 - T2))*(21*T1 - (T2*T2)/T1)
        + 4.0/(T1 - T2)*(g*T2/T1*log(g/q) - 2*(t + g)*log(T1/q))
        - 24*mg*mt*s2t/((T1 - T2)*(T1 - T2))*(3*T1 + T2)*log(T1/q)
        + 4*t/T1/del*(2*g*T1*log(T1/q) - g*(g - t + T1)*log(g/q)
          + (g*(t + T1) - ((t - T1)*(t - T1)))*log(t/q))
        - 4*mg*mt*s2t/T1/del*(t*(g - t + T1)*log(t/q)
          - g*(g - t - T1)*log(g/q) + T1*(g + t - T1)*log(T1/q))
        + 2*(2*g + 2*t - T1 - T2)/(T1 - T2)*log(g*t/(q*q))*log(T1/q)
        + 12*mg*mt*s2t/((T1 - T2)*(T1 - T2))*(2*(g - t)*log(g/t)*log(T1/q)
          + (T1 + T2)*log(t*g/(q*q))*log(T1/q))
        + 8*mg*mt/s2t/((T1 - T2)*(T1 - T2))
          *(-8*T1 + 2*(3*T1 + T2)*log(T1/q) - 2*(g - t)*log(g/t)*log(T1/q)
          - (T1 + T2)*log(t*g/(q*q))*log(T1/q))
        - ((8/s2t - 12*s2t)*mt/mg/((T1 - T2)*(T1 - T2))*(2*del + (g + t - T1)*(T1 - T2))
          + (4*del + 8*g*t)/g/(T1 - T2) + 2*(g + t - T1)/g
          - 4*t*(g + t - T1 - 2*mg*mt*s2t)/del)*phi(t, T1, g);

    return result;
}

void strsfuncs(double mg, double T1, double T2, double q, double A, double *sF2, double *sF3)
{
    // Shift to the Fi functions due to the renormalization of A.
    *sF2 = mg/A*2.0*((log(T2/q)*log(T2/q)) - (log(T1/q)*log(T1/q))); // eq. (35)
    *sF3 = mg/A*(8.0 - 2.0*(T1 + T2)/(T1 - T2)*((log(T2/q)*log(T2/q)) - (log(T1/q)*log(T1/q)))
          + 8.0/(T1 - T2)*(T2*log(T2/q) - T1*log(T1/q))); // eq. (36)
}


void strresfuncs(double t, double mg, double T1, double T2, double q, double *F2_s, double *sF2_A, double *sF3_A)
{
    // Residues of some singular functions for s2t=0 and A=0.
    double mt = sqrt(t);
    double g = mg*mg;

    *F2_s = -8*mg*mt/(T1 - T2)*((log(T1/q) - log(t/q)*log(T1/q) + phi(t, T1, g))
             - (log(T2/q) - log(t/q)*log(T2/q) + phi(t, T2, g)));
    *sF2_A = mg*2.0*((log(T2/q)*log(T2/q)) - (log(T1/q)*log(T1/q)));
    *sF3_A = mg*(8.0 - 2.0*(T1 + T2)/(T1 - T2)*((log(T2/q)*log(T2/q)) - (log(T1/q)*log(T1/q)))
              + 8.0/(T1 - T2)*(T2*log(T2/q) - T1*log(T1/q)));
}
      
void strdfuncs(double t, double mg, double T1, double T2, double s2t, double c2t, double q, double At, double X,
               double *DF1, double *DF2, double *DF3, double *DsF2, double *DsF3)
{
    // Shift of the parameters from DRbar to On-Shell scheme.
    double g, mt;
    double msdr;
    double F1o, F2o, F3o, dm1, dm2, dmt, dAt, dth, ds2t;

    msdr = -5.0;
    mt = sqrt(t);
    g = mg*mg;

    F1o = log(T1/q) + log(T2/q) - 2.0*log(t/q); // eq. (31)
    F2o = log(T1/q) - log(T2/q);
    F3o = 2.0 - (T1 + T2)/(T1 - T2)*(log(T1/q) - log(T2/q));

    dmt = mt*(3*log(t/q) + msdr + 0.5*(2*g/t*(log(g/q) - 1.0) - T1/t*(log(T1/q) - 1.0)
          - T2/t*(log(T2/q) - 1.0) + (g + t - T1 - 2*s2t*mg*mt)/t*myB0(t, g, T1, q)
          + (g + t - T2 + 2*s2t*mg*mt)/t*myB0(t, g, T2, q))); // eq. (B2)

    dm1 = T1*(3*log(T1/q) - 7.0 - (c2t*c2t)*(log(T1/q) - 1.0)
          - (s2t*s2t)*T2/T1*(log(T2/q) - 1.0)
          + 2*(g/T1*(log(g/q) - 1.0) + t/T1*(log(t/q) - 1.0)
          + (T1 - g - t + 2*s2t*mg*mt)/T1*myB0(T1, t, g, q))); // eq. (B3)

    dm2 = T2*(3*log(T2/q) - 7.0 - (c2t*c2t)*(log(T2/q) - 1.0)
          - (s2t*s2t)*T1/T2*(log(T1/q) - 1.0)
          + 2*(g/T2*(log(g/q) - 1.0) + t/T2*(log(t/q) - 1.0)
          + (T2 - g - t - 2*s2t*mg*mt)/T2*myB0(T2, t, g, q))); // eq. (B4)

//     On-Shell theta-stop: asymmetric definition used in FeynHiggs
//     dth = (4.0*mg*mt*c2t*myB0(T1,t,g,q) + c2t*s2t*(T2*(1.0-log(T2/q))-T1*(1.0-log(T1/q))))/(T1-T2)      

//     On-Shell theta-stop: eq. (B6)-(B7) of DSZ 
    dth = (4.0*mg*mt*c2t*(myB0(T1, t, g, q) + myB0(T2, t, g, q))
          + 2.0*c2t*s2t*(T2*(1.0 - log(T2/q)) - T1*(1.0 - log(T1/q))))/2.0/(T1 - T2);

    ds2t = 2.0*c2t*dth;
    dAt = ((dm1 - dm2)/(T1 - T2) + ds2t/s2t - dmt/mt)*X; // eq. (B8)

    *DF1 = dm1/T1 + dm2/T2 - 4.0*dmt/mt + 4.0*dmt/mt*F1o; // eq. (37)
    *DF2 = dm1/T1 - dm2/T2 + (3.0*dmt/mt + ds2t/s2t)*F2o; // eq. (38)
    *DF3 = (2.0*T1*T2/((T1 - T2)*(T1 - T2))*log(T1/T2) - (T1 + T2)/(T1 - T2))
           *(dm1/T1 - dm2/T2) + (2.0*dmt/mt + 2.0*ds2t/s2t)*F3o; // eq. (39)

    *DsF2 = dAt/At*F2o; // eq. (40)
    *DsF3 = dAt/At*F3o; // eq. (41)

    // Residues of some singular functions for s2t=0 and A=0.
    if (s2t == 0.0)
    {
        *DF2 = ds2t*F2o;
        *DsF2 = ds2t*X/At*F2o;
    }

    if (At == 0.0)
    {
        *DsF2 = dAt*F2o;
        *DsF3 = dAt*F3o;
    }
}


void su_DSZodd(double t, double mg, double T1, double T2, double st, double ct, double q, double mu, double tanb,
               double v2, double gs, double *DMA)
{

//     Two-loop O(a_t a_s) corrections to the CP-odd Higgs mass in the
//     DRbar scheme. Written by P. Slavich (e-mail: slavich@mppmu.mpg.de).
//     Based on G. Degrassi, P. Slavich and F. Zwirner,
//     Nucl. Phys. B611 (2001) 403 [hep-ph/0105096].
//
//     Last update:  24/02/2004: mg is given as input instead of mg^2;
//                               value of pi corrected (10th digit);
//                               unused variables cleaned up;
//                               some formulae simplified.
//                   22/10/2002: gs is given as input.
//
//
//     I/O PARAMETERS:
//     t = m_top^2, mg = m_gluino, T1 = m_stop1^2, T2 = m_stop2^2,
//     st = sin(theta_stop), ct = cos(theta_stop), q = Q^2 (ren. scale),
//     mu = Higgs mixing parameter, tanb = tan(beta), v2 = v^2,
//     gs = strong coupling constant,
//     DMA = 2-loop corrections to the CP-odd Higgs mass.

    double ht, k, mt, pi;
    double A, X, sb, cb, s2t;
    double FA, FA_A;

    pi = 3.1415926535898;
    mt = sqrt(t);
    s2t = 2.0*ct*st;
    X = (T1 - T2)*s2t/2.0/mt; // eq. (19) of DSZ
    A = X - mu/tanb;           // notice the sign convention for mu
    sb = sin(atan(tanb));
    cb = cos(atan(tanb));
    ht = sqrt(2.0/v2)*mt/sb;
    k = 4.0*(gs*gs)/((16.0*(pi*pi))*(16.0*(pi*pi))); // gs^2/(16 Pi^2)^2 CF Nc

    strfuncsodd(t, mg, T1, T2, s2t, q, A, &FA, &FA_A);

    if (A != 0.0)
        *DMA = (ht*ht)*mu*A/(T1 - T2)/sb/cb*FA; // eq. (C1)
    else
        *DMA = (ht*ht)*mu/(T1 - T2)/sb/cb*FA_A;

    *DMA = k*(*DMA);
}
      
void strfuncsodd(double t, double mg, double T1, double T2, double s2t, double q, double A, double *FA, double *FA_A)
{
    *FA = strFAab(T1, T2, s2t, q) + strFAc(t, mg, T1, T2, s2t, A, q) - strFAc(t, mg, T2, T1, -s2t, A, q);
    *FA_A = strresFAc(t, mg, T1, q) - strresFAc(t, mg, T2, q);
}
          
double strFAab(double T1, double T2, double s2t, double q)
{
    double strFAab = // eq. (C4)
        (8.0 - (s2t*s2t)*(2.0 - (T1 + T2)/(T1 - T2)*log(T1/T2)))
        *(T1*(1.0 - log(T1/q)) - T2*(1.0 - log(T2/q)))
        + 2.0*(T1*(log(T1/q)*log(T1/q)) - T2*(log(T2/q)*log(T2/q)))
        + 2.0/(T1 - T2)*((T1*log(T1/q) - T2*log(T2/q))*(T1*log(T1/q) - T2*log(T2/q)));

    return strFAab;
}
      
double strFAc(double t, double mg, double T1, double T2, double s2t, double A, double q)
{
    double mt = sqrt(t);
    double g = mg*mg;
    double del = (g*g) + (t*t) + (T1*T1) - 2*(g*t + g*T1 + t*T1);

    double result = // eq. (C5)
        16.0*T1/(T1 - T2)*mg*mt*s2t - 4.0*(g + t)*log(T1/q)
        - 2.0*mg/A*T1*(5.0 - 4.0*log(T1/q))
        - 4.0*mg*mt*s2t*(3.0*T1 + T2)/(T1 - T2)*log(T1/q)
        + 2.0*(g + t - T1)*log(t*g/(q*q))*log(T1/q)
        + 2.0*T1*(1.0 + mg/A)*log(g/q)*log(t/q)
        - 2.0*mg/A*((g - t)*log(g/t) + T1*log(t*g/(q*q)))*log(T1/q)
        + 2.0*mg*mt*s2t/(T1 - T2)*(2.0*(g - t)*log(g/t) + (T1 + T2)*log(t*g/(q*q)))*log(T1/q)
        - (4.0*t + 2.0*del/g*(1.0 + mg/A)
          - 2.0*mt/mg*s2t/(T1 - T2)*(2.0*del + (g + t - T1)*(T1 - T2)))*phi(t, T1, g);

    return result;
}


double strresFAc(double t, double mg, double T1, double q)
{
    double g = mg*mg;
    double del = (g*g) + (t*t) + (T1*T1) - 2*(g*t + g*T1 + t*T1);

    double strresFAc = -2.0*mg*T1*(5.0 - 4.0*log(T1/q)) + 2.0*mg*T1*log(g/q)*log(t/q)
        - 2.0*mg*((g - t)*log(g/t) + T1*log(t*g/(q*q)))*log(T1/q) - 2*del/mg*phi(t, T1, g);

    return strresFAc;
}


void su_ewsb2loop(double t, double mg, double T1, double T2, double st, double ct, double q, double mu, double tanb,
                  double vv, double gs, double *S1, double *S2)
{
//     Two-loop O(a_t a_s) corrections to the Higgs tadpoles. 
//     Written by P. Slavich (e-mail: slavich@mppmu.mpg.de).
//     Based on A. Dedes and P. Slavich, 
//     Nucl. Phys. B657 (2003) 333 [hep-ph/0212132].
//
//     Last update:  24/02/2004: mg is given as input instead of mg^2;
//                               value of pi corrected (10th digit);
//                               unused variables cleaned up.
//     Last update:  12/12/2002.
//
//     I/O PARAMETERS:
//     t = m_top^2, g = m_gluino^2, T1 = m_stop1^2, T2 = m_stop2^2,
//     st = sin(theta_stop), ct = cos(theta_stop), q = Q^2 (ren. scale),
//     mu = Higgs mixing parameter, tanb = tan(beta), vv = v^2,
//     gs = strong coupling constant
//     Si = 1/vi*dVeff/dvi = 2-loop corrections to the Higgs tadpoles.
//
//     Notice: we assume that the 1-loop part is computed in terms of 
//             running (DRbar) parameters, evaluated at the scale Q.


    double k, mt;
    double A, X, sb, cb, s2t, c2t, v1, v2;
    double F2l, G2l, pi;

    pi = 3.1415926535898;
    mt = sqrt(t);
    s2t = 2.0*ct*st;
    c2t = (ct*ct) - (st*st);
    X = (T1 - T2)*s2t/2.0/mt;
    A = X - mu/tanb; // notice the sign convention for mu
    sb = sin(atan(tanb));
    cb = cos(atan(tanb));
    v1 = sqrt(vv)*cb;
    v2 = sqrt(vv)*sb;
    k = 4.0*(gs*gs)/((16.0*(pi*pi))*(16.0*(pi*pi))); // gs^2/(16 Pi^2)^2 CF Nc

    strfuncstad(t, mg, T1, T2, s2t, c2t, q, &F2l, &G2l);

    *S1 = mt*mu/tanb*s2t*F2l;
    *S1 = (*S1)/(v1*v1);
    *S2 = mt*A*s2t*F2l + 2.0*(mt*mt)*G2l;
    *S2 = (*S2)/(v2*v2);
    *S1 = k*(*S1);
    *S2 = k*(*S2);
}

     
void strfuncstad(double t, double mg, double T1, double T2, double s2t, double c2t, double q, double *F2l, double *G2l)
{
    double mt = sqrt(t);
    double g = mg*mg;

    *F2l = 4*mg*mt*(1 + 4*(c2t*c2t))/s2t - (2*(T1 - T2) + 4*mg*mt/s2t)*log(g/q)*log(t/q)
           - 2*(4 - (s2t*s2t))*(T1 - T2)
           + (4*T1*T2 - (s2t*s2t)*((T1 + T2)*(T1 + T2)))/(T1 - T2)*log(T1/q)*log(T2/q)
           + strF2lc(t, mg, T1, T2, s2t, c2t, q) - strF2lc(t, mg, T2, T1, -s2t, c2t, q);

    *G2l = 5*mg/mt*s2t*(T1 - T2) - 10*(T1 + T2 - 2*t) - 4*g + 12*t*((log(t/q)*log(t/q)) - 2*log(t/q))
           + (4*g - s2t*mg/mt*(T1 - T2))*log(g/q)*log(t/q)
           + (s2t*s2t)*(T1 + T2)*log(T1/q)*log(T2/q)
           + strG2lc(t, mg, T1, T2, s2t, q) + strG2lc(t, mg, T2, T1, -s2t, q);
}

double strF2lc(double t, double mg, double T1, double T2, double s2t, double c2t, double q)
{
    double mt = sqrt(t);
    double g = mg*mg;
    double del = (g*g) + (t*t) + (T1*T1) - 2*(g*t + g*T1 + t*T1);

    double strF2lc = (4*(g + t + 2*T1) - (s2t*s2t)*(3*T1 + T2) - 4*s2t*mg*mt
        - 16*mg*mt*T1*(c2t*c2t)/s2t/(T1 - T2))*log(T1/q)
        + T1/(T1 - T2)*((s2t*s2t)*(T1 + T2) - 2*(2*T1 - T2))*(log(T1/q)*log(T1/q))
        + 2*(T1 - g - t + mg*mt*s2t
          + 2*(c2t*c2t)*mg*mt*T1/s2t/(T1 - T2))*log(g*t/(q*q))*log(T1/q)
        + 4*mg*mt*(c2t*c2t)*(t - g)/s2t/(T1 - T2)*log(t/g)*log(T1/q)
        + ((2*del + 4*g*t)/T1 - 2*mg*mt*s2t/T1*(g + t - T1)
          + 4*(c2t*c2t)*mg*mt/T1/(T1 - T2)/s2t*del)*phi(g, t, T1);

    return strF2lc;
}


double strG2lc(double t, double mg, double T1, double T2, double s2t, double q)
{
    double mt = sqrt(t);
    double g = mg*mg;
    double del = (g*g) + (t*t) + (T1*T1) - 2*(g*t + g*T1 + t*T1);

    double strG2lc = (4*(g + t + 2*T1) + (s2t*s2t)*(T1 - T2) - 4*mg/mt*s2t*(t + T1))*log(T1/q)
        + (mg/mt*s2t*(5*t - g + T1) - 2*(g + 2*t))*log(t/q)*log(T1/q)
        + (mg/mt*s2t*(g - t + T1) - 2*g)*log(g/q)*log(T1/q)
        - (2 + (s2t*s2t))*T1*(log(T1/q)*log(T1/q))
        + (2*g/T1*(g + t - T1 - 2*mg*mt*s2t) + mg/mt*s2t*del/T1)*phi(g, t, T1);

    return strG2lc;
}

//
//     Two-loop O(a_t^2 + at ab + ab^2) corrections to the Higgs masses 
//     and to the minimization conditions of the effective potential. 
//     Written by P. Slavich (e-mail: slavich@mppmu.mpg.de).
//     Based on A. Dedes, G. Degrassi and P. Slavich, hep-ph/0305127.
//
//     Last update:  25/09/2003: numerical value of Pi corrected (10th digit)
//                   17/09/2003: error corrected in F1q, F6q and FAq;
//                               optimization: calls to makederiv reduced to 2
//                   20/07/2003: routines optimized, bug for mu<0 corrected
//
//     I/O PARAMETERS:
//     t = m_top^2, b = m_bot^2, A0 = m_A^2, T1 = m_stop1^2, T2 = m_stop2^2,
//     B1 = m_sbot1^2, B2 = m_sbot2^2, st = sin(theta_stop), 
//     ct = cos(theta_stop), sb = sin(theta_sbot), cb = cos(theta_sbot),
//     q = Q^2 (ren. scale), mu = Higgs mixing parameter, tanb = tan(beta), 
//     vv = v^2,
//     Sij = 2-loop corrections to the CP-even Higgs mass matrix elements,
//     Si = 1/vi*dVeff/dvi = 2-loop corrections to the Higgs tadpoles,
//     DMA = 2-loop corrections to the CP-odd Higgs mass.
//
//     Notice: we assume that the 1-loop part is computed in terms of 
//             running (DRbar) parameters, evaluated at the scale Q. The 
//             parameters in the bottom/sbottom sector should be computed 
//             in term of the "resummed" bottom Yukawa coupling.
//
//

void su_DDSHiggs(double t, double b, double A0, double T1, double T2, double B1, double B2, double st, double ct,
                 double sb, double cb, double q, double mu, double tanb, double vv, double *S11, double *S12, double *S22)
{
    double c2t, s2t, c2b, s2b, At, Ab, Xt, Xb, mt, mb, cbe, sbe, ht, hb, pi, k;
    double F1t, F2t, F3t, F4t, F1b, F2b, F3b, F4b, F5, F6, Ft, Fb, Gt, Gb, FAp;

    pi = 3.14159265358979;
    mt = sqrt(t);
    mb = sqrt(b);
    s2t = 2.0*ct*st;
    s2b = 2.0*cb*sb;
    c2t = (ct*ct) - (st*st);
    c2b = (cb*cb) - (sb*sb);
    Xt = (T1 - T2)*s2t/2.0/mt;
    Xb = (B1 - B2)*s2b/2.0/mb;
    At = Xt - mu/tanb;
    Ab = Xb - mu*tanb;
    sbe = sin(atan(tanb));
    cbe = cos(atan(tanb));
    ht = sqrt(2.0/vv)*mt/sbe;
    hb = sqrt(2.0/vv)*mb/cbe;
    k = 3.0/((16.0*(pi*pi))*(16.0*(pi*pi)));

    makefuncs(t, b, A0, T1, T2, B1, B2, s2t, c2t, s2b, c2b, q, mu, vv, tanb,
              &F1t, &F2t, &F3t, &F4t, &F1b, &F2b, &F3b, &F4b, &F5, &F6, &Ft, &Fb, &Gt, &Gb, &FAp);

    *S11 = 0.5*(ht*ht)*(mu*mu)*(s2t*s2t)*F3t + 2.0*(hb*hb)*(mb*mb)*F1b
           + 2.0*(hb*hb)*Ab*mb*s2b*F2b + 0.5*(hb*hb)*(Ab*Ab)*(s2b*s2b)*F3b
           + 2.0*hb*ht*mb*mu*s2t*F4t + ht*hb*mu*Ab*s2t*s2b*F5;

    *S12 = (ht*ht)*mu*mt*s2t*F2t + 0.5*(ht*ht)*At*mu*(s2t*s2t)*F3t
           + (hb*hb)*mu*mb*s2b*F2b + 0.5*(hb*hb)*Ab*mu*(s2b*s2b)*F3b
           + ht*hb*mb*At*s2t*F4t + hb*ht*mt*Ab*s2b*F4b
           + 0.5*ht*hb*s2t*s2b*(At*Ab + (mu*mu))*F5 + 2.0*ht*hb*mt*mb*F6;

    *S22 = 0.5*(hb*hb)*(mu*mu)*(s2b*s2b)*F3b + 2.0*(ht*ht)*(mt*mt)*F1t
           + 2.0*(ht*ht)*At*mt*s2t*F2t + 0.5*(ht*ht)*(At*At)*(s2t*s2t)*F3t
           + 2.0*ht*hb*mt*mu*s2b*F4b + hb*ht*mu*At*s2b*s2t*F5;

    *S11 = k*(*S11);
    *S12 = k*(*S12);
    *S22 = k*(*S22);
}

      
void su_DDSodd(double t, double b, double A0, double T1, double T2, double B1, double B2, double st, double ct,
               double sb, double cb, double q, double mu, double tanb, double vv, double *DMA)
{
    double c2t, s2t, c2b, s2b, At, Ab, Xt, Xb, mt, mb, cbe, sbe, ht, hb, pi, k;
    double F1t, F2t, F3t, F4t, F1b, F2b, F3b, F4b, F5, F6, Ft, Fb, Gt, Gb, FAp;

    pi = 3.14159265358979;
    mt = sqrt(t);
    mb = sqrt(b);
    s2t = 2.0*ct*st;
    s2b = 2.0*cb*sb;
    c2t = (ct*ct) - (st*st);
    c2b = (cb*cb) - (sb*sb);
    Xt = (T1 - T2)*s2t/2.0/mt;
    Xb = (B1 - B2)*s2b/2.0/mb;
    At = Xt - mu/tanb;
    Ab = Xb - mu*tanb;
    sbe = sin(atan(tanb));
    cbe = cos(atan(tanb));
    ht = sqrt(2.0/vv)*mt/sbe;
    hb = sqrt(2.0/vv)*mb/cbe;
    k = 3.0/((16.0*(pi*pi))*(16.0*(pi*pi)));

    makefuncs(t, b, A0, T1, T2, B1, B2, s2t, c2t, s2b, c2b, q, mu, vv, tanb,
              &F1t, &F2t, &F3t, &F4t, &F1b, &F2b, &F3b, &F4b, &F5, &F6, &Ft, &Fb, &Gt, &Gb, &FAp);

    *DMA = -((ht*ht)*mu*At/(T1 - T2)*Ft + (hb*hb)*mu*Ab/(B1 - B2)*Fb + 2.0*ht*hb*FAp)/sbe/cbe;
    *DMA = k*(*DMA);
}


      
void su_DDStad(double t, double b, double A0, double T1, double T2, double B1, double B2, double st, double ct,
               double sb, double cb, double q, double mu, double tanb, double vv, double *S1, double *S2)
{
    double c2t, s2t, c2b, s2b, At, Ab, Xt, Xb, mt, mb, cbe, sbe, pi, k;
    double F1t, F2t, F3t, F4t, F1b, F2b, F3b, F4b, F5, F6, Ft, Fb, Gt, Gb, FAp;
    double v1, v2;

    pi = 3.14159265358979;
    mt = sqrt(t);
    mb = sqrt(b);
    s2t = 2.0*ct*st;
    s2b = 2.0*cb*sb;
    c2t = (ct*ct) - (st*st);
    c2b = (cb*cb) - (sb*sb);
    Xt = (T1 - T2)*s2t/2.0/mt;
    Xb = (B1 - B2)*s2b/2.0/mb;
    At = Xt - mu/tanb;
    Ab = Xb - mu*tanb;
    sbe = sin(atan(tanb));
    cbe = cos(atan(tanb));
    k = 3.0/((16.0*(pi*pi))*(16.0*(pi*pi)));

    makefuncs(t, b, A0, T1, T2, B1, B2, s2t, c2t, s2b, c2b, q, mu, vv, tanb,
              &F1t, &F2t, &F3t, &F4t, &F1b, &F2b, &F3b, &F4b, &F5, &F6, &Ft, &Fb, &Gt, &Gb, &FAp);

    v1 = sqrt(vv)*cbe;
    v2 = sqrt(vv)*sbe;
    *S1 = mt*mu/tanb*s2t*Ft + mb*Ab*s2b*Fb + 2.0*(mb*mb)*Gb;
    *S2 = mb*mu*tanb*s2b*Fb + mt*At*s2t*Ft + 2.0*(mt*mt)*Gt;
    *S1 = k*(*S1)/(v1*v1);
    *S2 = k*(*S2)/(v2*v2);
}

      



void makefuncs(double t,double b,double A0,double T1,double T2,double B1,double B2,double s2t,double c2t,double s2b,double c2b,
          double q,double mu,double vv,double tanb,double *F1t,double *F2t,double *F3t,double *F4t,double *F1b,double *F2b,double *F3b,double *F4b,double *F5,double *F6,
          double *Ft,double *Fb,double *Gt,double *Gb,double *FAp)
{
    struct Derivatives deriv;



    double D1b,DB1,DB2,Dc2b,DB1B1,DB2B2,Dbb,Dc2bc2b,DB1b,DB2b,DB1B2, Dbc2b,DB1c2b,DB2c2b,Dtc2b;
    double Xt,Xb,At,Ab;
    makederiv(b,t,A0,B1,B2,T1,T2,s2b,c2b,s2t,c2t, q,mu,vv,1.0/tanb, &deriv);
    D1b = deriv.D1t;
    DB1 = deriv.DT1;
    DB2 = deriv.DT2;
    Dc2b = deriv.Dc2t;
    DB1B1 = deriv.DT1T1;
    DB2B2 = deriv.DT2T2;
    Dbb = deriv.Dtt;
    Dc2bc2b = deriv.Dc2tc2t;
    DB1b = deriv.DT1t;
    DB2b = deriv.DT2t;
    DB1B2 = deriv.DT1T2;
    Dbc2b = deriv.Dtc2t;
    DB1c2b = deriv.DT1c2t;
    DB2c2b = deriv.DT2c2t;
    Dtc2b = deriv.Dbc2t;
    makederiv(t,b,A0,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb, &deriv);
    (*F1t) = deriv.Dtt + deriv.DT1T1 + deriv.DT2T2 + 2.0*(deriv.DT1t + deriv.DT2t + deriv.DT1T2) + (deriv.Dcptpb + deriv.Dcptmptt + deriv.Dcptptb - 2.0*deriv.Dsptmpttsptptb)/4.0/(t*t);
    (*F2t) = deriv.DT1T1 - deriv.DT2T2 + deriv.DT1t - deriv.DT2t - 4.0*(c2t*c2t)/(T1-T2)*(deriv.Dtc2t + deriv.DT1c2t + deriv.DT2c2t) - (deriv.Dcptmptt - deriv.Dsptmpttsptptb)/(s2t*s2t)/t/(T1-T2);
    (*F3t) = deriv.DT1T1 + deriv.DT2T2 - 2.0*deriv.DT1T2 - 2.0/(T1-T2)*(deriv.DT1-deriv.DT2) + 16.0*(c2t*c2t)/((T1-T2)*(T1-T2))*((c2t*c2t)*deriv.Dc2tc2t + 2.0*deriv.Dc2t)
        -8.0*(c2t*c2t)/(T1-T2)*(deriv.DT1c2t-deriv.DT2c2t) + 4.0/pow(s2t, 4)/((T1-T2)*(T1-T2))*(deriv.Dcptmptt + deriv.Dcpbptt + deriv.Dcpttptb);
    (*F4t) = deriv.DT1b + deriv.DT1B1 + deriv.DT1B2 - deriv.DT2b - deriv.DT2B1 - deriv.DT2B2 -4.0*(c2t*c2t)/(T1-T2)*(deriv.DB1c2t + deriv.DB2c2t + deriv.Dbc2t)
        -(deriv.Dcpbptt + deriv.Dsptmpttspbmptb - deriv.Dspbmptbspbptt) /b/(s2t*s2t)/(T1-T2);
    (*F1b) = Dbb + DB1B1 + DB2B2 + 2.0*(DB1b + DB2b + DB1B2) + (deriv.Dcptpb + deriv.Dcpbmptb + deriv.Dcpbptt - 2.0*deriv.Dspbmptbspbptt)/4.0/(b*b);
    (*F2b) = DB1B1 - DB2B2 + DB1b - DB2b - 4.0*(c2b*c2b)/(B1-B2)*(Dbc2b + DB1c2b + DB2c2b) - (deriv.Dcpbmptb - deriv.Dspbmptbspbptt)/(s2b*s2b)/b/(B1-B2);
    (*F3b) = DB1B1 + DB2B2 - 2.0*DB1B2 - 2.0/(B1-B2)*(DB1-DB2) + 16.0*(c2b*c2b)/((B1-B2)*(B1-B2))*((c2b*c2b)*Dc2bc2b + 2.0*Dc2b)
        -8.0*(c2b*c2b)/(B1-B2)*(DB1c2b-DB2c2b) + 4.0/pow(s2b, 4)/((B1-B2)*(B1-B2))*(deriv.Dcpbmptb + deriv.Dcptptb + deriv.Dcpttptb);
    (*F4b) = deriv.DB1t + deriv.DT1B1 - deriv.DT1B2 - deriv.DB2t + deriv.DT2B1 - deriv.DT2B2 -4.0*(c2b*c2b)/(B1-B2)*(deriv.DT1c2b + deriv.DT2c2b + Dtc2b) -(deriv.Dcptptb + deriv.Dsptmpttspbmptb - deriv.Dsptmpttsptptb) /t/(s2b*s2b)/(B1-B2);
    (*F5)  = deriv.DT1B1 - deriv.DT1B2 - deriv.DT2B1 + deriv.DT2B2 + 16.0*(c2t*c2t)*(c2b*c2b)/(T1-T2)/(B1-B2)*deriv.Dc2tc2b - 4.0*(c2t*c2t)/(T1-T2)*(deriv.DB1c2t-deriv.DB2c2t)
        - 4.0*(c2b*c2b)/(B1-B2)*(deriv.DT1c2b-deriv.DT2c2b) - 4.0/(s2b*s2b)/(s2t*s2t)/(T1-T2)/(B1-B2)* (deriv.Dcpttptb-deriv.Dsptmpttspbmptb + deriv.Dspbmptbspbptt + deriv.Dsptmpttsptptb);
    (*F6) = deriv.Dtb + deriv.DT1b + deriv.DT2b + deriv.DB1t + deriv.DB2t + deriv.DT1B1 + deriv.DT1B2 + deriv.DT2B1 + deriv.DT2B2 - (deriv.Dcptpb - deriv.Dsptmpttspbmptb)/4.0/b/t;
    (*Ft) = deriv.DT1 - deriv.DT2 - 4.0*(c2t*c2t)/(T1-T2)*deriv.Dc2t;
    (*Gt) = deriv.D1t + deriv.DT1 + deriv.DT2;
    (*Fb) = DB1 - DB2 - 4.0*(c2b*c2b)/(B1-B2)*Dc2b;
    (*Gb) = D1b + DB1 + DB2;
    Xt = (T1-T2)*s2t/2.0/sqrt(t);
    Xb = (B1-B2)*s2b/2.0/sqrt(b);
    At = Xt - mu/tanb;
    Ab = Xb - mu*tanb;
    (*FAp) = deriv.Dcptpb/4.0/sqrt(b)/sqrt(t)+4.0*((At*Ab - (mu*mu))*(At*Ab - (mu*mu)))*sqrt(t)*sqrt(b)/(s2t*s2t)/(s2b*s2b)/((T1-T2)*(T1-T2))/((B1-B2)*(B1-B2))*deriv.Dcpttptb
        +sqrt(t)/sqrt(b)/(s2t*s2t)/((T1-T2)*(T1-T2))*((At*At)*deriv.Dcpbptt + (mu*mu)/(tanb*tanb)*deriv.Dcptmptt)
        +sqrt(b)/sqrt(t)/(s2b*s2b)/((B1-B2)*(B1-B2))*((Ab*Ab)*deriv.Dcptptb + (mu*mu)*(tanb*tanb)*deriv.Dcpbmptb)
        -2.0*mu/s2t/s2b/(T1-T2)/(B1-B2)*(At*tanb*deriv.Dspbmptbspbptt + Ab/tanb*deriv.Dsptmpttsptptb+ mu*deriv.Dsptmpttspbmptb);
    return;

}

void makederiv(double t,double b,double A0,double T1,double T2,double B1,double B2,double s2t,double c2t,double s2b,double c2b, double q,double mu,double vv,double tanb, struct Derivatives *deriv)
{



    double Nc = 3.0;
    double mt = sqrt(t);
    double mb = sqrt(b);
    double sbe = sin(atan(tanb));
    double cbe = cos(atan(tanb));
    double ht = sqrt(2.0/vv)*mt/sbe;
    double hb = sqrt(2.0/vv)*mb/cbe;
    double Xt = (T1-T2)*s2t/2.0/mt;
    double Xb = (B1-B2)*s2b/2.0/mb;
    double Yt  = Xt - mu/sbe/cbe;
    double Yb  = Xb - mu/sbe/cbe;
    double mu2 = (mu*mu);
    double Logt = log(t/q);
    double Logb = log(b/q);
    double Logmu2 = log(mu2/q);
    double LogA0 = log(A0/q);
    double LogT1 = log(T1/q);
    double LogT2 = log(T2/q);
    double LogB1 = log(B1/q);
    double LogB2 = log(B2/q);
    double phimu2tT1 = phi(mu2,t,T1);
    double phimu2tT2 = phi(mu2,t,T2);
    double phiB1tmu2 = phi(B1,t,mu2);
    double phiB2tmu2 = phi(B2,t,mu2);
    double phiT1bmu2 = phi(T1,b,mu2);
    double phiT2bmu2 = phi(T2,b,mu2);
    double phiA0T1T1 = phi(A0,T1,T1);
    double phiA0T1T2 = phi(A0,T1,T2);
    double phiA0T2T2 = phi(A0,T2,T2);
    double phiA0B1B1 = phi(A0,B1,B1);
    double phiA0B2B2 = phi(A0,B2,B2);
    double phiA0B1T1 = phi(A0,B1,T1);
    double phiA0B1T2 = phi(A0,B1,T2);
    double phiA0B2T1 = phi(A0,B2,T1);
    double phiA0B2T2 = phi(A0,B2,T2);
    double phiA0tt = phi(A0,t,t);
    double phiA0bt = phi(A0,b,t);
    double deltmu2tT1 = delt(mu2,t,T1);
    double deltmu2tT2 = delt(mu2,t,T2);
    double deltB1tmu2 = delt(B1,t,mu2);
    double deltB2tmu2 = delt(B2,t,mu2);
    double deltT1bmu2 = delt(T1,b,mu2);
    double deltT2bmu2 = delt(T2,b,mu2);
    double deltA0T1T1 = delt(A0,T1,T1);
    double deltA0T1T2 = delt(A0,T1,T2);
    double deltA0T2T2 = delt(A0,T2,T2);
    double deltA0B1B1 = delt(A0,B1,B1);
    double deltA0B2B2 = delt(A0,B2,B2);
    double deltA0B1T1 = delt(A0,B1,T1);
    double deltA0B1T2 = delt(A0,B1,T2);
    double deltA0B2T1 = delt(A0,B2,T1);
    double deltA0B2T2 = delt(A0,B2,T2);
    double deltA0tt = delt(A0,t,t);
    double deltA0bt = delt(A0,b,t);
    double Li2T1T2 = Li2(1.0-T1/T2);
    double Li2T1B1 = Li2(1.0-T1/B1);
    double Li2T2B1 = Li2(1.0-T2/B1);
    double Li2T1B2 = Li2(1.0-T1/B2);
    double Li2T2B2 = Li2(1.0-T2/B2);
    double Li2bt = Li2(1.0-b/t);
    double tmp1 = 2.0 - LogA0 - Logb + 2*Logt;
    double tmp2 = 2.0 - LogB1 - Logmu2 + 2*Logt;
    double tmp3 = 2.0 - LogB2 - Logmu2 + 2*Logt;
    double tmp4 = 2.0 - Logb - Logmu2 + 2*LogT1;
    double tmp5 = 2.0 - Logb - Logmu2 + 2*LogT2;
    double tmp6 = 0.25*(hb*hb)/c2t - 0.25*(ht*ht)/c2t;
    double tmp7 = -(0.25*(hb*hb)/c2t) + 0.25*(ht*ht)/c2t;
    double tmp8 = (c2t*c2t) - 0.5*((-1.0 + Nc)*(s2t*s2t));
    double tmp9 = (cbe*cbe)*(ht*ht) + (hb*hb)*(sbe*sbe);
    double tmp10 = (cbe*cbe)*(hb*hb) + (ht*ht)*(sbe*sbe);
    double tmp11 = -(0.5*((cbe*cbe)*(ht*ht)*mb*mt*s2b*s2t)) - 0.5*((hb*hb)*mb*mt*s2b*s2t*(sbe*sbe));
    double tmp12 = 0.5*((cbe*cbe)*(ht*ht)*mb*mt*s2b*s2t) + 0.5*((hb*hb)*mb*mt*s2b*s2t*(sbe*sbe));
    double tmp13 = -(0.5*((cbe*cbe)*(hb*hb)*mb*mt*s2b*s2t)) - 0.5*((ht*ht)*mb*mt*s2b*s2t*(sbe*sbe));
    double tmp14 = 0.5*((cbe*cbe)*(hb*hb)*mb*mt*s2b*s2t) + 0.5*((ht*ht)*mb*mt*s2b*s2t*(sbe*sbe));
    double tmp15 = 2.0/(t*t) - (2*(-1.0 + Logt))/(t*t);
    double tmp16 = 2.0/(t*t) - (2*Logt)/(t*t);
    double tmp17 = 2.0/(T1*T1) - (2*LogT1)/(T1*T1);
    double tmp18 = 2.0/(T2*T2) - (2*LogT2)/(T2*T2);
    double tmp19 = -(0.0625*(B1*(-1.0 + LogB1)*(-1.0 + LogT1)*T1)/(c2b*c2t)) + 0.0625*(B2*(-1.0 + LogB2)*(-1.0 + LogT1)*T1)/(c2b*c2t) + 0.0625*(B1*(-1.0 + LogB1)*(-1.0 + LogT2)*T2)/(c2b*c2t) - 0.0625*(B2*(-1.0 + LogB2)*(-1.0 + LogT2)*T2)/(c2b*c2t);
    double tmp20 = 0.25*((1.0 + c2b)*(1.0 + c2t)) + 0.25*(mb*s2b*s2t)/mt - 0.25*((1.0 + c2b)*s2t*Xb)/mt;
    double tmp21 = 0.0625*b/(c2b*c2t) + 0.125*(mb*mt)/(s2b*s2t) + 0.0625*t/(c2b*c2t) - 0.125*(mb*Xb)/(c2t*s2b) + 0.125*(mt*Xb)/(c2b*s2t) - 0.0625*(Xb*Xb)/(c2b*c2t);
    double tmp22 = -(0.0625*b/(c2b*c2t)) - 0.125*(mb*mt)/(s2b*s2t) - 0.0625*t/(c2b*c2t) + 0.125*(mb*Xb)/(c2t*s2b) - 0.125*(mt*Xb)/(c2b*s2t) + 0.0625*(Xb*Xb)/(c2b*c2t);
    double tmp23 = 0.25*Xb/c2b - 0.25*Xt/c2b;
    double tmp24 = -(0.25*Xb/c2b) + 0.25*Xt/c2b;
    double tmp25 = 0.125*Xb/(c2t*c2t*c2t) - 0.125*Xt/(c2t*c2t*c2t);
    double tmp26 = -(0.125*Xb/(c2t*c2t*c2t)) + 0.125*Xt/(c2t*c2t*c2t);
    double tmp27 = 0.25*Xb/c2t - 0.25*Xt/c2t;
    double tmp28 = -(0.25*Xb/c2t) + 0.25*Xt/c2t;
    double tmp29 = 0.25*((1.0 + c2b)*(1.0 + c2t)) + 0.25*(mb*s2b*s2t)/mt + 0.25*((1.0 + c2b)*s2t*Xt)/mt;
    double tmp30 = (-2*mt*Xt)/s2t - (Xt*Xt);
    double tmp31 = (2*mt*Xt)/s2t - (Xt*Xt);
    double tmp32 = 0.0625*b/(c2b*c2t) + 0.125*(mb*mt)/(s2b*s2t) + 0.0625*t/(c2b*c2t) + 0.125*(mb*Xt)/(c2t*s2b) - 0.125*(mt*Xt)/(c2b*s2t) - 0.0625*(Xt*Xt)/(c2b*c2t);
    double tmp33 = -(0.0625*b/(c2b*c2t)) - 0.125*(mb*mt)/(s2b*s2t) - 0.0625*t/(c2b*c2t) - 0.125*(mb*Xt)/(c2t*s2b) + 0.125*(mt*Xt)/(c2b*s2t) + 0.0625*(Xt*Xt)/(c2b*c2t);
    double tmp34 = 4*t - 4*mt*s2t*Xt + (s2t*s2t)*(Xt*Xt);
    double tmp35 = 4*t + 4*mt*s2t*Xt + (s2t*s2t)*(Xt*Xt);
    double tmp36 = 0.25*((1.0 + c2b)*(1.0 + c2t)) + 0.25*(mb*s2b*s2t)/mt - 0.25*((1.0 + c2b)*s2t*Yb)/mt;
    double tmp37 = 0.0625*b/(c2b*c2t) + 0.125*(mb*mt)/(s2b*s2t) + 0.0625*t/(c2b*c2t) - 0.125*(mb*Yb)/(c2t*s2b) + 0.125*(mt*Yb)/(c2b*s2t) - 0.0625*(Yb*Yb)/(c2b*c2t);
    double tmp38 = -(0.0625*b/(c2b*c2t)) - 0.125*(mb*mt)/(s2b*s2t) - 0.0625*t/(c2b*c2t) + 0.125*(mb*Yb)/(c2t*s2b) - 0.125*(mt*Yb)/(c2b*s2t) + 0.0625*(Yb*Yb)/(c2b*c2t);
    double tmp39 = 0.25*Yb/c2b - 0.25*Yt/c2b;
    double tmp40 = -(0.25*Yb/c2b) + 0.25*Yt/c2b;
    double tmp41 = 0.125*Yb/(c2t*c2t*c2t) - 0.125*Yt/(c2t*c2t*c2t);
    double tmp42 = -(0.125*Yb/(c2t*c2t*c2t)) + 0.125*Yt/(c2t*c2t*c2t);
    double tmp43 = 0.25*Yb/c2t - 0.25*Yt/c2t;
    double tmp44 = -(0.25*Yb/c2t) + 0.25*Yt/c2t;
    double tmp45 = 0.25*((1.0 + c2b)*(1.0 + c2t)) + 0.25*(mb*s2b*s2t)/mt + 0.25*((1.0 + c2b)*s2t*Yt)/mt;
    double tmp46 = (-2*mt*Yt)/s2t - (Yt*Yt);
    double tmp47 = (2*mt*Yt)/s2t - (Yt*Yt);
    double tmp48 = 0.0625*b/(c2b*c2t) + 0.125*(mb*mt)/(s2b*s2t) + 0.0625*t/(c2b*c2t) + 0.125*(mb*Yt)/(c2t*s2b) - 0.125*(mt*Yt)/(c2b*s2t) - 0.0625*(Yt*Yt)/(c2b*c2t);
    double tmp49 = -(0.0625*b/(c2b*c2t)) - 0.125*(mb*mt)/(s2b*s2t) - 0.0625*t/(c2b*c2t) - 0.125*(mb*Yt)/(c2t*s2b) + 0.125*(mt*Yt)/(c2b*s2t) + 0.0625*(Yt*Yt)/(c2b*c2t);
    double tmp50 = 4*t - 4*mt*s2t*Yt + (s2t*s2t)*(Yt*Yt);
    double tmp51 = 4*t + 4*mt*s2t*Yt + (s2t*s2t)*(Yt*Yt);
    double tmp52 = 0.0625*(1.0 -c2b)/(c2t*c2t*c2t) -0.0625*(1.0 +c2b)/(c2t*c2t*c2t);
    double tmp53 = -(0.0625*(1.0 - c2b)/(c2t*c2t*c2t)) + 0.0625*(1.0 + c2b)/(c2t*c2t*c2t);
    double tmp54 = 0.125*(1.0 - c2b)/c2t - 0.125*(1.0 + c2b)/c2t;
    double tmp55 = -(0.125*(1.0 - c2b)/c2t) + 0.125*(1.0 + c2b)/c2t;
    double tmp56 = 0.25*((1.0 + c2b)*(1.0 - c2t)) + 0.25*((1.0 - c2b)*(1.0 + c2t));
    double tmp57 = 0.125*(1.0 - c2t)/c2b - 0.125*(1.0 + c2t)/c2b;
    double tmp58 = -(0.125*(1.0 - c2t)/c2b) + 0.125*(1.0 + c2t)/c2b;
    double tmp59 = 0.25*((1.0 - c2b)*(1.0 - c2t)) + 0.25*((1.0 + c2b)*(1.0 + c2t));
    double tmp60 = 0.5*((1.0 + c2b)*(hb*hb)) +0.5*((1.0 -c2b)*(ht*ht));
    double tmp61 = 0.5*((1.0 - c2b)*(hb*hb)) +0.5*((1.0 +c2b)*(ht*ht));
    double tmp62 = 0.5*((1.0 + c2t)*(hb*hb)) + 0.5*((1.0 - c2t)*(ht*ht));
    double tmp63 = 0.5*((1.0 - c2t)*(hb*hb)) + 0.5*((1.0 + c2t)*(ht*ht));
    double tmp64 = (A0 - b)/b + LogA0 - Logb - t/b;
    double tmp65 = (-LogA0 + Logt)*(A0 - t) + (-LogA0 + Logt)*t;
    double tmp66 = (A0 - b)*(-LogA0 + Logb) + (-LogA0 - Logb + 2*Logt)*t;
    double tmp67 = (-LogB1 + Logmu2)*(B1 - mu2) + (-LogB1 - Logmu2 + 2*Logt)*t;
    double tmp68 = (-LogB2 + Logmu2)*(B2 - mu2) + (-LogB2 - Logmu2 + 2*Logt)*t;
    double tmp69 = b*(-LogA0 + 2*Logb - Logt) + (LogA0 - Logt)*(-A0 + t);
    double tmp70 = (-LogA0 + Logt)*t + (LogA0 - Logt)*(-A0 + t);
    double tmp71 = B1*(2*LogB1 - Logmu2 - Logt) + (Logmu2 - Logt)*(-mu2 + t);
    double tmp72 = B2*(2*LogB2 - Logmu2 - Logt) + (Logmu2 - Logt)*(-mu2 + t);
    double tmp73 = Logmu2 - Logt - B1/t - (-mu2 + t)/t;
    double tmp74 = Logmu2 - Logt - B2/t - (-mu2 + t)/t;
    double tmp75 = 2*B1*LogB1 - 2*B2*LogB2 - 0.5*(deltB1tmu2*phiB1tmu2)/mu2 + 0.5*(deltB2tmu2*phiB2tmu2)/mu2 + 0.5*(Logmu2*Logt*(B1 - mu2 - t)) - 0.5*(Logmu2*Logt*(B2 - mu2 - t)) + 0.5*(LogB1*Logt*(-B1 + mu2 - t)) - 0.5*(LogB2*Logt*(-B2 + mu2 - t)) + 0.5*(LogB1*Logmu2*(-B1 - mu2 + t)) - 0.5*(LogB2*Logmu2*(-B2 - mu2 + t)) - 2.5*(B1 + mu2 + t) + 2.5*(B2 + mu2 + t);
    double tmp76 = -5*b + 4*b*Logb + (Logt*Logt)*(b - t) - 5*t - 2*Li2bt*(-b + t) + Logt*(-2*b*Logb + 4*t);
    double tmp77 = -6.0 +4*Logt +(2.0 -2*Logt)*Logt + (4*t - 2*Logt*t)/t;
    double tmp78 = -Logb + Logmu2 - (b - mu2)/b - T1/b;
    double tmp79 = 2*(-1.0 + LogT1)*T1 + 2*((-1.0 + LogT1)*(-1.0 + LogT1))*T1;
    double tmp80 = (-LogA0 + LogT1)*(A0 - T1) + (-LogA0 + LogT1)*T1;
    double tmp81 = (A0 - B1)*(-LogA0 + LogB1) + (-LogA0 - LogB1 + 2*LogT1)*T1;
    double tmp82 = (A0 - B2)*(-LogA0 + LogB2) + (-LogA0 - LogB2 + 2*LogT1)*T1;
    double tmp83 = (-Logb + Logmu2)*(b - mu2) + (-Logb - Logmu2 + 2*LogT1)*T1;
    double tmp84 = (Logmu2 - Logt)*(-mu2 + t) + (-Logmu2 - Logt + 2*LogT1)*T1;
    double tmp85 = B1*(-LogA0 + 2*LogB1 - LogT1) + (LogA0 - LogT1)*(-A0 + T1);
    double tmp86 = B2*(-LogA0 + 2*LogB2 - LogT1) + (LogA0 - LogT1)*(-A0 + T1);
    double tmp87 = (-LogA0 + LogT1)*T1 + (LogA0 - LogT1)*(-A0 + T1);
    double tmp88 = 2*A0*LogA0 + 2*B1*LogB1 + 2*LogT1*T1 + 0.5*(LogB1*LogT1*(A0 - B1 - T1)) + 0.5*(LogA0*LogT1*(-A0 + B1 - T1)) - 0.5*(deltA0B1T1*phiA0B1T1)/T1 + 0.5*(LogA0*LogB1*(-A0 - B1 + T1)) - 2.5*(A0 + B1 + T1);
    double tmp89 = 2*A0*LogA0 + 2*B2*LogB2 + 2*LogT1*T1 + 0.5*(LogB2*LogT1*(A0 - B2 - T1)) + 0.5*(LogA0*LogT1*(-A0 + B2 - T1)) - 0.5*(deltA0B2T1*phiA0B2T1)/T1 + 0.5*(LogA0*LogB2*(-A0 - B2 + T1)) - 2.5*(A0 + B2 + T1);
    double tmp90 = b*(2*Logb - Logmu2 - LogT1) + (Logmu2 - LogT1)*(-mu2 + T1);
    double tmp91 = (-Logmu2 + 2*Logt - LogT1)*t + (Logmu2 - LogT1)*(-mu2 + T1);
    double tmp92 = 2*b*Logb + 2*Logmu2*mu2 + 2*LogT1*T1 - 0.5*(deltT1bmu2*phiT1bmu2)/mu2 + 0.5*(Logmu2*LogT1*(b - mu2 - T1)) + 0.5*(Logb*LogT1*(-b + mu2 - T1)) + 0.5*(Logb*Logmu2*(-b - mu2 + T1)) - 2.5*(b + mu2 + T1);
    double tmp93 = 2*A0*LogA0 - A0*LogA0*LogT1 + 4*LogT1*T1 + 0.5*((LogT1*LogT1)*(A0 - 2*T1)) - 0.5*(deltA0T1T1*phiA0T1T1)/T1 - 2.5*(A0 + 2*T1);
    double tmp94 = -10*T1 + 4*LogT1*T1 + LogT1*(4*T1 - 2*LogT1*T1);
    double tmp95 = -6.0 + 4*LogT1 + (2.0 - 2*LogT1)*LogT1 + (4*T1 - 2*LogT1*T1)/T1;
    double tmp96 = (-LogA0 + 2*LogT1 - LogT2)*T1 + (-LogA0 + LogT2)*(A0 - T2);
    double tmp97 = -Logb + Logmu2 - (b - mu2)/b - T2/b;
    double tmp98 = 2*(-1.0 + LogT2)*T2 + 2*((-1.0 + LogT2)*(-1.0 + LogT2))*T2;
    double tmp99 = (-LogA0 + LogT2)*(A0 - T2) + (-LogA0 + LogT2)*T2;
    double tmp100 = (A0 - B1)*(-LogA0 + LogB1) + (-LogA0 - LogB1 + 2*LogT2)*T2;
    double tmp101 = (A0 - B2)*(-LogA0 + LogB2) + (-LogA0 - LogB2 + 2*LogT2)*T2;
    double tmp102 = (-Logb + Logmu2)*(b - mu2) + (-Logb - Logmu2 + 2*LogT2)*T2;
    double tmp103 = (Logmu2 - Logt)*(-mu2 + t) + (-Logmu2 - Logt + 2*LogT2)*T2;
    double tmp104 = (LogA0 - LogT1)*(-A0 + T1) + (-LogA0 - LogT1 + 2*LogT2)*T2;
    double tmp105 = B1*(-LogA0 + 2*LogB1 - LogT2) + (LogA0 - LogT2)*(-A0 + T2);
    double tmp106 = B2*(-LogA0 + 2*LogB2 - LogT2) + (LogA0 - LogT2)*(-A0 + T2);
    double tmp107 = (-LogA0 + LogT2)*T2 + (LogA0 - LogT2)*(-A0 + T2);
    double tmp108 = 2*A0*LogA0 + 2*B1*LogB1 + 2*LogT2*T2 + 0.5*(LogB1*LogT2*(A0 - B1 - T2)) + 0.5*(LogA0*LogT2*(-A0 + B1 - T2)) - 0.5*(deltA0B1T2*phiA0B1T2)/T2 + 0.5*(LogA0*LogB1*(-A0 - B1 + T2)) - 2.5*(A0 + B1 + T2);
    double tmp109 = 2*A0*LogA0 + 2*B2*LogB2 + 2*LogT2*T2 + 0.5*(LogB2*LogT2*(A0 - B2 - T2)) + 0.5*(LogA0*LogT2*(-A0 + B2 - T2)) - 0.5*(deltA0B2T2*phiA0B2T2)/T2 + 0.5*(LogA0*LogB2*(-A0 - B2 + T2)) - 2.5*(A0 + B2 + T2);
    double tmp110 = b*(2*Logb - Logmu2 - LogT2) + (Logmu2 - LogT2)*(-mu2 + T2);
    double tmp111 = (-Logmu2 + 2*Logt - LogT2)*t + (Logmu2 - LogT2)*(-mu2 + T2);
    double tmp112 = 2*b*Logb + 2*Logmu2*mu2 + 2*LogT2*T2 - 0.5*(deltT2bmu2*phiT2bmu2)/mu2 + 0.5*(Logmu2*LogT2*(b - mu2 - T2)) + 0.5*(Logb*LogT2*(-b + mu2 - T2)) + 0.5*(Logb*Logmu2*(-b - mu2 + T2)) - 2.5*(b + mu2 + T2);
    double tmp113 = 2*LogT1*T1 - 2*LogT2*T2 - 0.5*(deltT1bmu2*phiT1bmu2)/mu2 + 0.5*(deltT2bmu2*phiT2bmu2)/mu2 + 0.5*(Logmu2*LogT1*(b - mu2 - T1)) + 0.5*(Logb*LogT1*(-b + mu2 - T1)) + 0.5*(Logb*Logmu2*(-b - mu2 + T1)) - 2.5*(b + mu2 + T1) - 0.5*(Logmu2*LogT2*(b - mu2 - T2)) - 0.5*(Logb*LogT2*(-b + mu2 - T2)) - 0.5*(Logb*Logmu2*(-b - mu2 + T2)) + 2.5*(b + mu2 + T2);
    double tmp114 = 2*A0*LogA0 - A0*LogA0*LogT2 + 4*LogT2*T2 + 0.5*((LogT2*LogT2)*(A0 - 2*T2)) - 0.5*(deltA0T2T2*phiA0T2T2)/T2 - 2.5*(A0 + 2*T2);
    double tmp115 = -10*T2 + 4*LogT2*T2 + LogT2*(4*T2 - 2*LogT2*T2);
    double tmp116 = -6.0 + 4*LogT2 + (2.0 - 2*LogT2)*LogT2 + (4*T2 - 2*LogT2*T2)/T2;
    double tmp117 = 0.25*((1.0 - c2b)*(1.0 + c2t)) - 0.25*(mb*s2b*s2t)/mt - 0.25*((1.0 - c2b)*s2t*Xb)/mt;
    double tmp118 = 0.25*((1.0 - c2b)*(1.0 - c2t)) + 0.25*(mb*s2b*s2t)/mt + 0.25*((1.0 - c2b)*s2t*Xb)/mt;
    double tmp119 = 0.25*((1.0 + c2b)*(1.0 - c2t)) - 0.25*(mb*s2b*s2t)/mt + 0.25*((1.0 + c2b)*s2t*Xb)/mt;
    double tmp120 = 0.25*(b*(1.0 + c2b)*(1.0 - c2t)) - 0.5*(mb*mt*s2b*s2t) + 0.25*((1.0 - c2b)*(1.0 + c2t)*t) + 0.5*((1.0 -c2t)*mb*s2b*Xb) -0.5*((1.0 - c2b)*mt*s2t*Xb) + 0.25*((1.0 - c2b)*(1.0 - c2t)*(Xb*Xb));
    double tmp121 = 0.25*(b*(1.0 - c2b)*(1.0 - c2t)) + 0.5*(mb*mt*s2b*s2t) + 0.25*((1.0 + c2b)*(1.0 + c2t)*t) - 0.5*((1.0 - c2t)*mb*s2b*Xb) - 0.5*((1.0 + c2b)*mt*s2t*Xb) + 0.25*((1.0 + c2b)*(1.0 - c2t)*(Xb*Xb));
    double tmp122 = -(0.125*(b*(1.0 + c2b))/c2t) + 0.25*(mb*mt*s2b)/s2t + 0.125*((1.0 - c2b)*t)/c2t - 0.25*(mb*s2b*Xb)/c2t + 0.25*((1.0 - c2b)*mt*Xb)/s2t - 0.125*((1.0 - c2b)*(Xb*Xb))/c2t;
    double tmp123 = 0.125*(b*(1.0 + c2b))/c2t - 0.25*(mb*mt*s2b)/s2t - 0.125*((1.0 - c2b)*t)/c2t + 0.25*(mb*s2b*Xb)/c2t - 0.25*((1.0 - c2b)*mt*Xb)/s2t + 0.125*((1.0 - c2b)*(Xb*Xb))/c2t;
    double tmp124 = -(0.125*(b*(1.0 - c2b))/c2t) - 0.25*(mb*mt*s2b)/s2t + 0.125*((1.0 + c2b)*t)/c2t + 0.25*(mb*s2b*Xb)/c2t + 0.25*((1.0 + c2b)*mt*Xb)/s2t - 0.125*((1.0 + c2b)*(Xb*Xb))/c2t;
    double tmp125 = 0.125*(b*(1.0 - c2b))/c2t + 0.25*(mb*mt*s2b)/s2t - 0.125*((1.0 + c2b)*t)/c2t - 0.25*(mb*s2b*Xb)/c2t - 0.25*((1.0 + c2b)*mt*Xb)/s2t + 0.125*((1.0 + c2b)*(Xb*Xb))/c2t;
    double tmp126 = 0.25*(b*(1.0 + c2b)*(1.0 + c2t)) + 0.5*(mb*mt*s2b*s2t) + 0.25*((1.0 - c2b)*(1.0 - c2t)*t) + 0.5*((1.0 + c2t)*mb*s2b*Xb) +0.5*((1.0 -c2b)*mt*s2t*Xb) + 0.25*((1.0 - c2b)*(1.0 + c2t)*(Xb*Xb));
    double tmp127 = 0.25*(b*(1.0 - c2b)*(1.0 + c2t)) - 0.5*(mb*mt*s2b*s2t) + 0.25*((1.0 + c2b)*(1.0 - c2t)*t) - 0.5*((1.0 + c2t)*mb*s2b*Xb) +0.5*((1.0 +c2b)*mt*s2t*Xb) + 0.25*((1.0 + c2b)*(1.0 + c2t)*(Xb*Xb));
    double tmp128 = 0.5*((1.0 + c2b)*Xb) + 0.5*((1.0 - c2b)*Xt);
    double tmp129 = 0.5*((1.0 - c2b)*Xb) + 0.5*((1.0 + c2b)*Xt);
    double tmp130 = 0.5*((1.0 + c2t)*Xb) + 0.5*((1.0 - c2t)*Xt);
    double tmp131 = 0.5*((1.0 - c2t)*Xb) + 0.5*((1.0 + c2t)*Xt);
    double tmp132 = 0.25*((1.0 - c2b)*(1.0 - c2t)) + 0.25*(mb*s2b*s2t)/mt - 0.25*((1.0 - c2b)*s2t*Xt)/mt;
    double tmp133 = 0.25*((1.0 - c2b)*(1.0 + c2t)) - 0.25*(mb*s2b*s2t)/mt + 0.25*((1.0 - c2b)*s2t*Xt)/mt;
    double tmp134 = 0.25*((1.0 + c2b)*(1.0 - c2t)) - 0.25*(mb*s2b*s2t)/mt - 0.25*((1.0 + c2b)*s2t*Xt)/mt;
    double tmp135 = 0.25*(b*(1.0 + c2b)*(1.0 - c2t)) - 0.5*(mb*mt*s2b*s2t) + 0.25*((1.0 -c2b)*(1.0 + c2t)*t) - 0.5*((1.0 -c2t)*mb*s2b*Xt) + 0.5*((1.0 -c2b)*mt*s2t*Xt) + 0.25*((1.0 -c2b)*(1.0 - c2t)*(Xt*Xt));
    double tmp136 = 0.25*(b*(1.0 - c2b)*(1.0 - c2t)) + 0.5*(mb*mt*s2b*s2t) + 0.25*((1.0 + c2b)*(1.0 + c2t)*t) + 0.5*((1.0 - c2t)*mb*s2b*Xt) + 0.5*((1.0 + c2b)*mt*s2t*Xt) + 0.25*((1.0 + c2b)*(1.0 - c2t)*(Xt*Xt));
    double tmp137 = -(0.125*(b*(1.0 + c2b))/c2t) + 0.25*(mb*mt*s2b)/s2t + 0.125*((1.0 - c2b)*t)/c2t + 0.25*(mb*s2b*Xt)/c2t - 0.25*((1.0 - c2b)*mt*Xt)/s2t - 0.125*((1.0 - c2b)*(Xt*Xt))/c2t;
    double tmp138 = 0.125*(b*(1.0 + c2b))/c2t - 0.25*(mb*mt*s2b)/s2t - 0.125*((1.0 - c2b)*t)/c2t - 0.25*(mb*s2b*Xt)/c2t + 0.25*((1.0 - c2b)*mt*Xt)/s2t + 0.125*((1.0 - c2b)*(Xt*Xt))/c2t;
    double tmp139 = -(0.125*(b*(1.0 - c2b))/c2t) - 0.25*(mb*mt*s2b)/s2t + 0.125*((1.0 + c2b)*t)/c2t - 0.25*(mb*s2b*Xt)/c2t - 0.25*((1.0 + c2b)*mt*Xt)/s2t - 0.125*((1.0 + c2b)*(Xt*Xt))/c2t;
    double tmp140 = 0.125*(b*(1.0 - c2b))/c2t + 0.25*(mb*mt*s2b)/s2t - 0.125*((1.0 + c2b)*t)/c2t + 0.25*(mb*s2b*Xt)/c2t + 0.25*((1.0 + c2b)*mt*Xt)/s2t + 0.125*((1.0 + c2b)*(Xt*Xt))/c2t;
    double tmp141 = 0.25*(b*(1.0 + c2b)*(1.0 + c2t)) + 0.5*(mb*mt*s2b*s2t) + 0.25*((1.0 - c2b)*(1.0 - c2t)*t) - 0.5*((1.0 +c2t)*mb*s2b*Xt) - 0.5*((1.0 -c2b)*mt*s2t*Xt) + 0.25*((1.0 - c2b)*(1.0 + c2t)*(Xt*Xt));
    double tmp142 = 0.25*(b*(1.0 - c2b)*(1.0 + c2t)) - 0.5*(mb*mt*s2b*s2t) + 0.25*((1 + c2b)*(1 - c2t)*t) + 0.5*((1 + c2t)*mb*s2b*Xt) - 0.5*((1 + c2b)*mt*s2t*Xt) + 0.25*((1 + c2b)*(1 + c2t)*(Xt*Xt));
    double tmp143 = 0.25*((1 - c2b)*(1 + c2t)) - 0.25*(mb*s2b*s2t)/mt - 0.25*((1 - c2b)*s2t*Yb)/mt;
    double tmp144 = 0.25*((1 - c2b)*(1 - c2t)) + 0.25*(mb*s2b*s2t)/mt + 0.25*((1 - c2b)*s2t*Yb)/mt;
    double tmp145 = 0.25*((1 + c2b)*(1 - c2t)) - 0.25*(mb*s2b*s2t)/mt + 0.25*((1 + c2b)*s2t*Yb)/mt;
    double tmp146 = 0.25*(b*(1 + c2b)*(1 - c2t)) - 0.5*(mb*mt*s2b*s2t) + 0.25*((1 - c2b)*(1 + c2t)*t) + 0.5*((1 - c2t)*mb*s2b*Yb) - 0.5*((1 - c2b)*mt*s2t*Yb) + 0.25*((1 - c2b)*(1 - c2t)*(Yb*Yb));
    double tmp147 = 0.25*(b*(1 - c2b)*(1 - c2t)) + 0.5*(mb*mt*s2b*s2t) + 0.25*((1 + c2b)*(1 + c2t)*t) - 0.5*((1 - c2t)*mb*s2b*Yb) - 0.5*((1 + c2b)*mt*s2t*Yb) + 0.25*((1 + c2b)*(1 - c2t)*(Yb*Yb));
    double tmp148 = -(0.125*(b*(1 + c2b))/c2t) + 0.25*(mb*mt*s2b)/s2t + 0.125*((1 - c2b)*t)/c2t - 0.25*(mb*s2b*Yb)/c2t + 0.25*((1 - c2b)*mt*Yb)/s2t - 0.125*((1 - c2b)*(Yb*Yb))/c2t;
    double tmp149 = 0.125*(b*(1 + c2b))/c2t - 0.25*(mb*mt*s2b)/s2t - 0.125*((1 - c2b)*t)/c2t + 0.25*(mb*s2b*Yb)/c2t - 0.25*((1 - c2b)*mt*Yb)/s2t + 0.125*((1 - c2b)*(Yb*Yb))/c2t;
    double tmp150 = -(0.125*(b*(1 - c2b))/c2t) - 0.25*(mb*mt*s2b)/s2t + 0.125*((1 + c2b)*t)/c2t + 0.25*(mb*s2b*Yb)/c2t + 0.25*((1 + c2b)*mt*Yb)/s2t - 0.125*((1 + c2b)*(Yb*Yb))/c2t;
    double tmp151 = 0.125*(b*(1 - c2b))/c2t + 0.25*(mb*mt*s2b)/s2t - 0.125*((1 + c2b)*t)/c2t - 0.25*(mb*s2b*Yb)/c2t - 0.25*((1 + c2b)*mt*Yb)/s2t + 0.125*((1 + c2b)*(Yb*Yb))/c2t;
    double tmp152 = 0.25*(b*(1 + c2b)*(1 + c2t)) + 0.5*(mb*mt*s2b*s2t) + 0.25*((1 - c2b)*(1 - c2t)*t) + 0.5*((1 + c2t)*mb*s2b*Yb) + 0.5*((1 - c2b)*mt*s2t*Yb) + 0.25*((1 - c2b)*(1 + c2t)*(Yb*Yb));
    double tmp153 = 0.25*(b*(1 - c2b)*(1 + c2t)) - 0.5*(mb*mt*s2b*s2t) + 0.25*((1 + c2b)*(1 - c2t)*t) - 0.5*((1 + c2t)*mb*s2b*Yb) + 0.5*((1 + c2b)*mt*s2t*Yb) + 0.25*((1 + c2b)*(1 + c2t)*(Yb*Yb));
    double tmp154 = 0.5*((1 + c2b)*Yb) + 0.5*((1 - c2b)*Yt);
    double tmp155 = 0.5*((1 - c2b)*Yb) + 0.5*((1 + c2b)*Yt);
    double tmp156 = 0.5*((1 + c2t)*Yb) + 0.5*((1 - c2t)*Yt);
    double tmp157 = 0.5*((1 - c2t)*Yb) + 0.5*((1 + c2t)*Yt);
    double tmp158 = 0.25*((1 - c2b)*(1 - c2t)) + 0.25*(mb*s2b*s2t)/mt - 0.25*((1 - c2b)*s2t*Yt)/mt;
    double tmp159 = 0.25*((1 - c2b)*(1 + c2t)) - 0.25*(mb*s2b*s2t)/mt + 0.25*((1 - c2b)*s2t*Yt)/mt;
    double tmp160 = 0.25*((1 + c2b)*(1 - c2t)) - 0.25*(mb*s2b*s2t)/mt - 0.25*((1 + c2b)*s2t*Yt)/mt;
    double tmp161 = 0.25*(b*(1 + c2b)*(1 - c2t)) - 0.5*(mb*mt*s2b*s2t) + 0.25*((1 - c2b)*(1 + c2t)*t) - 0.5*((1 - c2t)*mb*s2b*Yt) + 0.5*((1 - c2b)*mt*s2t*Yt) + 0.25*((1 - c2b)*(1 - c2t)*(Yt*Yt));
    double tmp162 = 0.25*(b*(1 - c2b)*(1 - c2t)) + 0.5*(mb*mt*s2b*s2t) + 0.25*((1 + c2b)*(1 + c2t)*t) + 0.5*((1 - c2t)*mb*s2b*Yt) + 0.5*((1 + c2b)*mt*s2t*Yt) + 0.25*((1 + c2b)*(1 - c2t)*(Yt*Yt));
    double tmp163 = -(0.125*(b*(1 + c2b))/c2t) + 0.25*(mb*mt*s2b)/s2t + 0.125*((1 - c2b)*t)/c2t + 0.25*(mb*s2b*Yt)/c2t - 0.25*((1 - c2b)*mt*Yt)/s2t - 0.125*((1 - c2b)*(Yt*Yt))/c2t;
    double tmp164 = 0.125*(b*(1 + c2b))/c2t - 0.25*(mb*mt*s2b)/s2t - 0.125*((1 - c2b)*t)/c2t - 0.25*(mb*s2b*Yt)/c2t + 0.25*((1 - c2b)*mt*Yt)/s2t + 0.125*((1 - c2b)*(Yt*Yt))/c2t;
    double tmp165 = -(0.125*(b*(1 - c2b))/c2t) - 0.25*(mb*mt*s2b)/s2t + 0.125*((1 + c2b)*t)/c2t - 0.25*(mb*s2b*Yt)/c2t - 0.25*((1 + c2b)*mt*Yt)/s2t - 0.125*((1 + c2b)*(Yt*Yt))/c2t;
    double tmp166 = 0.125*(b*(1 - c2b))/c2t + 0.25*(mb*mt*s2b)/s2t - 0.125*((1 + c2b)*t)/c2t + 0.25*(mb*s2b*Yt)/c2t + 0.25*((1 + c2b)*mt*Yt)/s2t + 0.125*((1 + c2b)*(Yt*Yt))/c2t;
    double tmp167 = 0.25*(b*(1 + c2b)*(1 + c2t)) + 0.5*(mb*mt*s2b*s2t) + 0.25*((1 - c2b)*(1 - c2t)*t) - 0.5*((1 + c2t)*mb*s2b*Yt) - 0.5*((1 - c2b)*mt*s2t*Yt) + 0.25*((1 - c2b)*(1 + c2t)*(Yt*Yt));
    double tmp168 = 0.25*(b*(1 - c2b)*(1 + c2t)) - 0.5*(mb*mt*s2b*s2t) + 0.25*((1 + c2b)*(1 - c2t)*t) + 0.5*((1 + c2t)*mb*s2b*Yt) - 0.5*((1 + c2b)*mt*s2t*Yt) + 0.25*((1 + c2b)*(1 + c2t)*(Yt*Yt));
    double tmp169 = -Li2T1B1 - 0.5*((-LogB1 + LogT1)*(-LogB1 + LogT1));
    double tmp170 = -Li2T1B2 - 0.5*((-LogB2 + LogT1)*(-LogB2 + LogT1));
    double tmp171 = -Li2T1T2 - 0.5*((LogT1 - LogT2)*(LogT1 - LogT2));
    double tmp172 = -Li2T2B1 - 0.5*((-LogB1 + LogT2)*(-LogB1 + LogT2));
    double tmp173 = -Li2T2B2 - 0.5*((-LogB2 + LogT2)*(-LogB2 + LogT2));
    double tmp174 = -A0 + ((A0 - t)*(A0 - t))/b - t;
    double tmp175 = -A0 + ((A0 - t)*(A0 - t))/t - t;
    double tmp176 = -A0 + ((A0 - T1)*(A0 - T1))/B1 - T1;
    double tmp177 = -A0 + ((A0 - T1)*(A0 - T1))/B2 - T1;
    double tmp178 = -A0 + ((A0 - T1)*(A0 - T1))/T1 - T1;
    double tmp179 = -A0 - T1 + ((A0 - T1)*(A0 - T1))/T2;
    double tmp180 = -A0 + ((A0 - T2)*(A0 - T2))/B1 - T2;
    double tmp181 = -A0 + ((A0 - T2)*(A0 - T2))/B2 - T2;
    double tmp182 = -A0 + ((A0 - T2)*(A0 - T2))/T2 - T2;
    double tmp183 = (cbe*cbe)*(hb*hb)*tmp119 + (ht*ht)*(sbe*sbe)*tmp133 - cbe*hb*ht*sbe*((mb*tmp56)/mt - 0.5*(s2b*s2t) - 0.5*(s2b*tmp130)/mt);
    double tmp184 = (cbe*cbe)*(hb*hb)*tmp118 + (ht*ht)*(sbe*sbe)*tmp29 - cbe*hb*ht*sbe*((mb*tmp59)/mt + 0.5*(s2b*s2t) + 0.5*(s2b*tmp130)/mt);
    double tmp185 = (cbe*cbe)*(hb*hb)*tmp127 + (ht*ht)*(sbe*sbe)*tmp135 - cbe*hb*ht*sbe*(mb*s2t*tmp128 - mt*s2b*tmp130 + 2*mb*mt*tmp56 - 0.5*(s2b*s2t*(b + t)) - 0.5*(s2b*s2t*Xb*Xt));
    double tmp186 = (cbe*cbe)*(hb*hb)*tmp126 + (ht*ht)*(sbe*sbe)*tmp136 - cbe*hb*ht*sbe*(mb*s2t*tmp129 + mt*s2b*tmp130 + 2*mb*mt*tmp59 + 0.5*(s2b*s2t*(b + t)) + 0.5*(s2b*s2t*Xb*Xt));
    double tmp187 = (ht*ht)*(sbe*sbe)*tmp132 + (cbe*cbe)*(hb*hb)*tmp20 - cbe*hb*ht*sbe*((mb*tmp59)/mt + 0.5*(s2b*s2t) - 0.5*(s2b*tmp131)/mt);
    double tmp188 = (cbe*cbe)*(hb*hb)*tmp117 + (ht*ht)*(sbe*sbe)*tmp134 - cbe*hb*ht*sbe*((mb*tmp56)/mt - 0.5*(s2b*s2t) + 0.5*(s2b*tmp131)/mt);
    double tmp189 = (cbe*cbe)*(hb*hb)*tmp121 + (ht*ht)*(sbe*sbe)*tmp141 - cbe*hb*ht*sbe*(-(mb*s2t*tmp128) - mt*s2b*tmp131 + 2*mb*mt*tmp59 + 0.5*(s2b*s2t*(b + t)) + 0.5*(s2b*s2t*Xb*Xt));
    double tmp190 = (cbe*cbe)*(hb*hb)*tmp120 + (ht*ht)*(sbe*sbe)*tmp142 - cbe*hb*ht*sbe*(-(mb*s2t*tmp129) + mt*s2b*tmp131 + 2*mb*mt*tmp56 - 0.5*(s2b*s2t*(b + t)) - 0.5*(s2b*s2t*Xb*Xt));
    double tmp191 = (hb*hb)*(sbe*sbe)*tmp145 + (cbe*cbe)*(ht*ht)*tmp159 + cbe*hb*ht*sbe*((mb*tmp56)/mt - 0.5*(s2b*s2t) - 0.5*(s2b*tmp156)/mt);
    double tmp192 = (hb*hb)*(sbe*sbe)*tmp144 + (cbe*cbe)*(ht*ht)*tmp45 + cbe*hb*ht*sbe*((mb*tmp59)/mt + 0.5*(s2b*s2t) + 0.5*(s2b*tmp156)/mt);
    double tmp193 = (hb*hb)*(sbe*sbe)*tmp153 + (cbe*cbe)*(ht*ht)*tmp161 + cbe*hb*ht*sbe*(mb*s2t*tmp154 - mt*s2b*tmp156 + 2*mb*mt*tmp56 - 0.5*(s2b*s2t*(b + t)) - 0.5*(s2b*s2t*Yb*Yt));
    double tmp194 = (hb*hb)*(sbe*sbe)*tmp152 + (cbe*cbe)*(ht*ht)*tmp162 + cbe*hb*ht*sbe*(mb*s2t*tmp155 + mt*s2b*tmp156 + 2*mb*mt*tmp59 + 0.5*(s2b*s2t*(b + t)) + 0.5*(s2b*s2t*Yb*Yt));
    double tmp195 = (cbe*cbe)*(ht*ht)*tmp158 + (hb*hb)*(sbe*sbe)*tmp36 + cbe*hb*ht*sbe*((mb*tmp59)/mt + 0.5*(s2b*s2t) - 0.5*(s2b*tmp157)/mt);
    double tmp196 = (hb*hb)*(sbe*sbe)*tmp143 + (cbe*cbe)*(ht*ht)*tmp160 + cbe*hb*ht*sbe*((mb*tmp56)/mt - 0.5*(s2b*s2t) + 0.5*(s2b*tmp157)/mt);
    double tmp197 = (hb*hb)*(sbe*sbe)*tmp147 + (cbe*cbe)*(ht*ht)*tmp167 + cbe*hb*ht*sbe*(-(mb*s2t*tmp154) - mt*s2b*tmp157 + 2*mb*mt*tmp59 + 0.5*(s2b*s2t*(b + t)) + 0.5*(s2b*s2t*Yb*Yt));
    double tmp198 = (hb*hb)*(sbe*sbe)*tmp146 + (cbe*cbe)*(ht*ht)*tmp168 + cbe*hb*ht*sbe*(-(mb*s2t*tmp155) + mt*s2b*tmp157 + 2*mb*mt*tmp56 - 0.5*(s2b*s2t*(b + t)) - 0.5*(s2b*s2t*Yb*Yt));
    double tmp199 = (cbe*cbe)*(hb*hb)*tmp125 + (ht*ht)*(sbe*sbe)*tmp137 - cbe*hb*ht*sbe*(-(mt*s2b*tmp27) + 2*mb*mt*tmp54 + 0.25*(s2b*(b + t))/s2t - 0.5*(mb*tmp128)/s2t + 0.25*(s2b*Xb*Xt)/s2t);
    double tmp200 = (cbe*cbe)*(hb*hb)*tmp123 + (ht*ht)*(sbe*sbe)*tmp139 - cbe*hb*ht*sbe*(mt*s2b*tmp27 + 2*mb*mt*tmp55 - 0.25*(s2b*(b + t))/s2t - 0.5*(mb*tmp129)/s2t - 0.25*(s2b*Xb*Xt)/s2t);
    double tmp201 = (cbe*cbe)*(hb*hb)*tmp124 + (ht*ht)*(sbe*sbe)*tmp138 - cbe*hb*ht*sbe*(-(mt*s2b*tmp28) + 2*mb*mt*tmp55 - 0.25*(s2b*(b + t))/s2t + 0.5*(mb*tmp128)/s2t - 0.25*(s2b*Xb*Xt)/s2t);
    double tmp202 = (cbe*cbe)*(hb*hb)*tmp122 + (ht*ht)*(sbe*sbe)*tmp140 - cbe*hb*ht*sbe*(mt*s2b*tmp28 + 2*mb*mt*tmp54 + 0.25*(s2b*(b + t))/s2t + 0.5*(mb*tmp129)/s2t + 0.25*(s2b*Xb*Xt)/s2t);
    double tmp203 = (hb*hb)*(sbe*sbe)*tmp151 + (cbe*cbe)*(ht*ht)*tmp163 + cbe*hb*ht*sbe*(-(mt*s2b*tmp43) + 2*mb*mt*tmp54 + 0.25*(s2b*(b + t))/s2t - 0.5*(mb*tmp154)/s2t + 0.25*(s2b*Yb*Yt)/s2t);
    double tmp204 = (hb*hb)*(sbe*sbe)*tmp149 + (cbe*cbe)*(ht*ht)*tmp165 + cbe*hb*ht*sbe*(mt*s2b*tmp43 + 2*mb*mt*tmp55 - 0.25*(s2b*(b + t))/s2t - 0.5*(mb*tmp155)/s2t - 0.25*(s2b*Yb*Yt)/s2t);
    double tmp205 = (hb*hb)*(sbe*sbe)*tmp150 + (cbe*cbe)*(ht*ht)*tmp164 + cbe*hb*ht*sbe*(-(mt*s2b*tmp44) + 2*mb*mt*tmp55 - 0.25*(s2b*(b + t))/s2t + 0.5*(mb*tmp154)/s2t - 0.25*(s2b*Yb*Yt)/s2t);
    double tmp206 = (hb*hb)*(sbe*sbe)*tmp148 + (cbe*cbe)*(ht*ht)*tmp166 + cbe*hb*ht*sbe*(mt*s2b*tmp44 + 2*mb*mt*tmp54 + 0.25*(s2b*(b + t))/s2t + 0.5*(mb*tmp155)/s2t + 0.25*(s2b*Yb*Yt)/s2t);
    double tmp207 = ((b*b)*(Logb - Logt))/(((1 - b/t)*(1 - b/t))*pow(t, 4)) + b/((1 - b/t)*(t*t*t)) + (2*b*(Logb - Logt))/((1 - b/t)*(t*t*t));
    double tmp208 = (-2*b*(Logb - Logt))/((1 - b/t)*(t*t)) + (-2 - 2*Logb)/t + (2*Logt)/t - (2*(Logb - Logt))/((1 - b/t)*t) + (2*b*(Logb - Logt)*(-b + t))/(((1 - b/t)*(1 - b/t))*(t*t*t)) + (2*(-b + t))/((1 - b/t)*(t*t)) + (2*(Logb - Logt)*(-b + t))/((1 - b/t)*(t*t));
    double tmp209 = -1 + 2*Li2bt + 4*Logb + (-2 - 2*Logb)*Logt + (Logt*Logt) - (2*(Logb - Logt)*(-b + t))/((1 - b/t)*t);
    double tmp210 = -5 - 2*Li2bt + 4*Logt - (Logt*Logt) + (2*Logt*(b - t))/t + (2*b*(Logb - Logt)*(-b + t))/((1 - b/t)*(t*t)) + (-2*b*Logb + 4*t)/t;
    double tmp211 = -1 + 4*LogB1 + (-2 - 2*LogB1)*LogT1 + (LogT1*LogT1) - (2*(LogB1 - LogT1)*(-B1 + T1))/((1 - B1/T1)*T1) + 2*tmp169;
    double tmp212 = -1 + 4*LogB2 + (-2 - 2*LogB2)*LogT1 + (LogT1*LogT1) - (2*(LogB2 - LogT1)*(-B2 + T1))/ ((1 - B2/T1)*T1) + 2*tmp170;
    double tmp213 = -5 + 4*LogT1 - (LogT1*LogT1) + (2*LogT1*(B1 - T1))/T1 + (2*B1*(LogB1 - LogT1)*(-B1 + T1))/((1 - B1/T1)*(T1*T1)) + (-2*B1*LogB1 + 4*T1)/T1 - 2*tmp169;
    double tmp214 = -5 + 4*LogT1 - (LogT1*LogT1) + (2*LogT1*(B2 - T1))/T1 + (2*B2*(LogB2 - LogT1)*(-B2 + T1))/((1 - B2/T1)*(T1*T1)) + (-2*B2*LogB2 + 4*T1)/T1 - 2*tmp170;
    double tmp215 = -1 + 4*LogB1 + (-2 - 2*LogB1)*LogT2 + (LogT2*LogT2) - (2*(LogB1 - LogT2)*(-B1 + T2))/((1 - B1/T2)*T2) + 2*tmp172;
    double tmp216 = -1 + 4*LogB2 + (-2 - 2*LogB2)*LogT2 + (LogT2*LogT2) - (2*(LogB2 - LogT2)*(-B2 + T2))/ ((1 - B2/T2)*T2) + 2*tmp173;
    double tmp217 = -5 + 4*LogT2 - (LogT2*LogT2) + (2*LogT2*(B1 - T2))/T2 + (2*B1*(LogB1 - LogT2)*(-B1 + T2))/((1 - B1/T2)*(T2*T2)) + (-2*B1*LogB1 + 4*T2)/T2 - 2*tmp172;
    double tmp218 = -5 + 4*LogT2 - (LogT2*LogT2) + (2*LogT2*(B2 - T2))/T2 + (2*B2*(LogB2 - LogT2)*(-B2 + T2))/((1 - B2/T2)*(T2*T2)) + (-2*B2*LogB2 + 4*T2)/T2 - 2*tmp173;
    double tmp219 = -1 + (LogT1*LogT1) + LogT1*(-2 - 2*LogT2) + 4*LogT2 - (2*(-LogT1 + LogT2)*(T1 - T2))/(T1*(1 - T2/T1)) + 2*tmp171;
    double tmp220 = -5 + 4*LogT1 - (LogT1*LogT1) + (2*LogT1*(-T1 + T2))/T1 + (4*T1 - 2*LogT2*T2)/T1 + (2*(-LogT1 + LogT2)*(T1 - T2)*T2)/((T1*T1)*(1 - T2/T1)) - 2*tmp171;
    double tmp221 = -0.5 + 2*LogT1 - (phiA0T1T2*(-A0 + T1 - T2))/T2 - 0.5*(LogA0*LogT1) + 0.5*(LogA0*LogT2) - 0.5*(LogT1*LogT2) + 0.5*(LogT2*(A0 - T1 - T2))/T1 + 0.5*(LogA0*(-A0 - T1 + T2))/T1 - 0.5*(deltA0T1T2*((phiA0T1T2*(A0 - T1 + T2))/deltA0T1T2 + (T2*tmp96)/(deltA0T1T2*T1)))/T2;
    double tmp222 = -0.5 + 2*LogT2 - (phiA0B1T2*(-A0 - B1 + T2))/T2 + 0.5*(LogA0*LogB1) - 0.5*(LogA0*LogT2) - 0.5*(LogB1*LogT2) + 0.5*(LogB1*(A0 - B1 - T2))/T2 + 0.5*(LogA0*(-A0 + B1 - T2))/T2 - 0.5*(deltA0B1T2*((B1*phiA0B1T2*(A0 + B1 - T2))/ (deltA0B1T2*T2) + (B1*tmp100)/(deltA0B1T2*T2)))/B1;
    double tmp223 = -0.5 + 2*LogT2 - (phiA0B2T2*(-A0 - B2 + T2))/T2 + 0.5*(LogA0*LogB2) - 0.5*(LogA0*LogT2) - 0.5*(LogB2*LogT2) + 0.5*(LogB2*(A0 - B2 - T2))/T2 + 0.5*(LogA0*(-A0 + B2 - T2))/T2 - 0.5*(deltA0B2T2*((B2*phiA0B2T2*(A0 + B2 - T2))/ (deltA0B2T2*T2) + (B2*tmp101)/(deltA0B2T2*T2)))/B2;
    double tmp224 = -0.5 + 2*LogT2 - (phiT2bmu2*(-b - mu2 + T2))/mu2 + 0.5*(Logb*Logmu2) - 0.5*(Logb*LogT2) - 0.5*(Logmu2*LogT2) + 0.5*(Logmu2*(b - mu2 - T2))/T2 + 0.5*(Logb*(-b + mu2 - T2))/T2 - 0.5*(deltT2bmu2*((phiT2bmu2*(b + mu2 - T2))/deltT2bmu2 + (mu2*tmp102)/(deltT2bmu2*T2)))/mu2;
    double tmp225 = 0.5 - 2*LogT2 + (phiT2bmu2*(-b - mu2 + T2))/mu2 - 0.5*(Logb*Logmu2) + 0.5*(Logb*LogT2) + 0.5*(Logmu2*LogT2) - 0.5*(Logmu2*(b - mu2 - T2))/T2 - 0.5*(Logb*(-b + mu2 - T2))/T2 + 0.5*(deltT2bmu2*((phiT2bmu2*(b + mu2 - T2))/deltT2bmu2 + (mu2*tmp102)/(deltT2bmu2*T2)))/mu2;
    double tmp226 = -(phiT2bmu2/deltT2bmu2) - (2*phiT2bmu2*(b + mu2 - T2)*(-b - mu2 + T2))/ (deltT2bmu2*deltT2bmu2) - (mu2*tmp102)/(deltT2bmu2*(T2*T2)) - (2*mu2*(-b - mu2 + T2)*tmp102)/((deltT2bmu2*deltT2bmu2)*T2) + ((b + mu2 - T2)*((phiT2bmu2*(b + mu2 - T2))/deltT2bmu2 + (mu2*tmp102)/(deltT2bmu2*T2)))/deltT2bmu2 + (mu2*tmp5)/(deltT2bmu2*T2);
    double tmp227 = phiT2bmu2/deltT2bmu2 - (2*phiT2bmu2*(b - mu2 - T2)*(b + mu2 - T2))/ (deltT2bmu2*deltT2bmu2) - (2*mu2*(b - mu2 - T2)*tmp102)/ ((deltT2bmu2*deltT2bmu2)*T2) + ((b + mu2 - T2)*((phiT2bmu2*(-b + mu2 + T2))/deltT2bmu2 + (mu2*tmp110)/(b*deltT2bmu2)))/deltT2bmu2 + (mu2*tmp97)/(deltT2bmu2*T2);
    double tmp228 = -0.5 + 2*Logt - (phimu2tT2*(-mu2 + t - T2))/T2 - 0.5*(Logmu2*Logt) + 0.5*(Logmu2*LogT2) - 0.5*(Logt*LogT2) + 0.5*(LogT2*(mu2 - t - T2))/t + 0.5*(Logmu2*(-mu2 - t + T2))/t - 0.5*(deltmu2tT2*((mu2*phimu2tT2*(mu2 - t + T2))/(deltmu2tT2*T2) + (mu2*tmp111)/(deltmu2tT2*t)))/mu2;
    double tmp229 = -0.5 + 2*Logt - (phiA0bt*(-A0 - b + t))/t + 0.5*(LogA0*Logb) - 0.5*(LogA0*Logt) - 0.5*(Logb*Logt) + 0.5*(Logb*(A0 - b - t))/t + 0.5*(LogA0*(-A0 + b - t))/t - 0.5*(deltA0bt*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/b;
    double tmp230 = -((b*phiA0bt)/(deltA0bt*t)) - (2*b*phiA0bt*(A0 + b - t)*(-A0 - b + t))/ ((deltA0bt*deltA0bt)*t) + (b*tmp1)/(deltA0bt*t) - (b*tmp66)/(deltA0bt*(t*t)) - (2*b*(-A0 - b + t)*tmp66)/((deltA0bt*deltA0bt)*t) + ((A0 + b - t)*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/deltA0bt;
    double tmp231 = -0.5 + 2*Logt - (phiB1tmu2*(-B1 - mu2 + t))/mu2 + 0.5*(LogB1*Logmu2) - 0.5*(LogB1*Logt) - 0.5*(Logmu2*Logt) + 0.5*(Logmu2*(B1 - mu2 - t))/t + 0.5*(LogB1*(-B1 + mu2 - t))/t - 0.5*(deltB1tmu2*((phiB1tmu2*(B1 + mu2 - t))/deltB1tmu2 + (mu2*tmp67)/(deltB1tmu2*t)))/mu2;
    double tmp232 = -(phiB1tmu2/deltB1tmu2) - (2*phiB1tmu2*(B1 + mu2 - t)*(-B1 - mu2 + t))/ (deltB1tmu2*deltB1tmu2) + (mu2*tmp2)/(deltB1tmu2*t) - (mu2*tmp67)/(deltB1tmu2*(t*t)) - (2*mu2*(-B1 - mu2 + t)*tmp67)/((deltB1tmu2*deltB1tmu2)*t) +  ((B1 + mu2 - t)*((phiB1tmu2*(B1 + mu2 - t))/deltB1tmu2 + (mu2*tmp67)/(deltB1tmu2*t)))/deltB1tmu2;
    double tmp233 = phiB1tmu2/deltB1tmu2 - (2*phiB1tmu2*(-B1 - mu2 + t)*(-B1 + mu2 + t))/ (deltB1tmu2*deltB1tmu2) + ((-B1 + mu2 + t)* ((phiB1tmu2*(B1 + mu2 - t))/deltB1tmu2 + (mu2*tmp67)/(deltB1tmu2*t)))/deltB1tmu2 - (2*mu2*(-B1 - mu2 + t)*tmp71)/(B1*(deltB1tmu2*deltB1tmu2)) + (mu2*tmp73)/(B1*deltB1tmu2);
    double tmp234 = -0.5 + 2*Logt - (phiB2tmu2*(-B2 - mu2 + t))/mu2 + 0.5*(LogB2*Logmu2) - 0.5*(LogB2*Logt) - 0.5*(Logmu2*Logt) + 0.5*(Logmu2*(B2 - mu2 - t))/t + 0.5*(LogB2*(-B2 + mu2 - t))/t - 0.5*(deltB2tmu2*((phiB2tmu2*(B2 + mu2 - t))/deltB2tmu2 + (mu2*tmp68)/(deltB2tmu2*t)))/mu2;
    double tmp235 = -((phiB1tmu2*(-B1 - mu2 + t))/mu2) + (phiB2tmu2*(-B2 - mu2 + t))/mu2 + 0.5*(LogB1*Logmu2) - 0.5*(LogB2*Logmu2) - 0.5*(LogB1*Logt) + 0.5*(LogB2*Logt) + 0.5*(Logmu2*(B1 - mu2 - t))/t - 0.5*(Logmu2*(B2 - mu2 - t))/t + 0.5*(LogB1*(-B1 + mu2 - t))/t - 0.5*(LogB2*(-B2 + mu2 - t))/t - 0.5*(deltB1tmu2*((phiB1tmu2*(B1 + mu2 - t))/deltB1tmu2 + (mu2*tmp67)/(deltB1tmu2*t)))/mu2 + 0.5*(deltB2tmu2*((phiB2tmu2*(B2 + mu2 - t))/deltB2tmu2 + (mu2*tmp68)/(deltB2tmu2*t)))/mu2;
    double tmp236 = -(phiB2tmu2/deltB2tmu2) - (2*phiB2tmu2*(B2 + mu2 - t)*(-B2 - mu2 + t))/ (deltB2tmu2*deltB2tmu2) + (mu2*tmp3)/(deltB2tmu2*t) - (mu2*tmp68)/(deltB2tmu2*(t*t)) - (2*mu2*(-B2 - mu2 + t)*tmp68)/((deltB2tmu2*deltB2tmu2)*t) + ((B2 + mu2 - t)*((phiB2tmu2*(B2 + mu2 - t))/deltB2tmu2 + (mu2*tmp68)/(deltB2tmu2*t)))/deltB2tmu2;
    double tmp237 = phiB2tmu2/deltB2tmu2 - (2*phiB2tmu2*(-B2 - mu2 + t)*(-B2 + mu2 + t))/(deltB2tmu2*deltB2tmu2) + ((-B2 + mu2 + t)* ((phiB2tmu2*(B2 + mu2 - t))/deltB2tmu2 + (mu2*tmp68)/(deltB2tmu2*t)))/deltB2tmu2 - (2*mu2*(-B2 - mu2 + t)*tmp72)/(B2*(deltB2tmu2*deltB2tmu2)) + (mu2*tmp74)/(B2*deltB2tmu2);
    double tmp238 = -0.5 + 2*LogT1 - (phiA0B1T1*(-A0 - B1 + T1))/T1 + 0.5*(LogA0*LogB1) - 0.5*(LogA0*LogT1) - 0.5*(LogB1*LogT1) + 0.5*(LogB1*(A0 - B1 - T1))/T1 + 0.5*(LogA0*(-A0 + B1 - T1))/T1 - 0.5*(deltA0B1T1*((B1*phiA0B1T1*(A0 + B1 - T1))/ (deltA0B1T1*T1) + (B1*tmp81)/(deltA0B1T1*T1)))/B1;
    double tmp239 = -0.5 + 2*LogT1 - (phiA0B2T1*(-A0 - B2 + T1))/T1 + 0.5*(LogA0*LogB2) - 0.5*(LogA0*LogT1) - 0.5*(LogB2*LogT1) + 0.5*(LogB2*(A0 - B2 - T1))/T1 + 0.5*(LogA0*(-A0 + B2 - T1))/T1 - 0.5*(deltA0B2T1*((B2*phiA0B2T1*(A0 + B2 - T1))/ (deltA0B2T1*T1) + (B2*tmp82)/(deltA0B2T1*T1)))/B2;
    double tmp240 = -0.5 + 2*LogT1 - (phiT1bmu2*(-b - mu2 + T1))/mu2 + 0.5*(Logb*Logmu2) - 0.5*(Logb*LogT1) - 0.5*(Logmu2*LogT1) + 0.5*(Logmu2*(b - mu2 - T1))/T1 + 0.5*(Logb*(-b + mu2 - T1))/T1 - 0.5*(deltT1bmu2*((phiT1bmu2*(b + mu2 - T1))/deltT1bmu2 + (mu2*tmp83)/(deltT1bmu2*T1)))/mu2;
    double tmp241 = -(phiT1bmu2/deltT1bmu2) - (2*phiT1bmu2*(b + mu2 - T1)*(-b - mu2 + T1))/ (deltT1bmu2*deltT1bmu2) + (mu2*tmp4)/(deltT1bmu2*T1) - (mu2*tmp83)/(deltT1bmu2*(T1*T1)) - (2*mu2*(-b - mu2 + T1)*tmp83)/((deltT1bmu2*deltT1bmu2)*T1) + ((b + mu2 - T1)*((phiT1bmu2*(b + mu2 - T1))/deltT1bmu2 + (mu2*tmp83)/(deltT1bmu2*T1)))/deltT1bmu2;
    double tmp242 = phiT1bmu2/deltT1bmu2 - (2*phiT1bmu2*(b - mu2 - T1)*(b + mu2 - T1))/ (deltT1bmu2*deltT1bmu2) + (mu2*tmp78)/(deltT1bmu2*T1) - (2*mu2*(b - mu2 - T1)*tmp83)/((deltT1bmu2*deltT1bmu2)*T1) + ((b + mu2 - T1)*((phiT1bmu2*(-b + mu2 + T1))/deltT1bmu2 + (mu2*tmp90)/(b*deltT1bmu2)))/deltT1bmu2;
    double tmp243 = -0.5 + 2*Logt - (phimu2tT1*(-mu2 + t - T1))/T1 - 0.5*(Logmu2*Logt) + 0.5*(Logmu2*LogT1) - 0.5*(Logt*LogT1) + 0.5*(LogT1*(mu2 - t - T1))/t + 0.5*(Logmu2*(-mu2 - t + T1))/t - 0.5*(deltmu2tT1*((mu2*phimu2tT1*(mu2 - t + T1))/(deltmu2tT1*T1) + (mu2*tmp91)/(deltmu2tT1*t)))/mu2;
    double tmp244 = 2/T1 - Logb/T1 - Logmu2/T1 - 0.5*(Logmu2*(b - mu2 - T1))/(T1*T1) - 0.5*(Logb*(-b + mu2 - T1))/(T1*T1) - 0.5*(2*phiT1bmu2 + deltT1bmu2*tmp241 + 4*(-b - mu2 + T1)* ((phiT1bmu2*(b + mu2 - T1))/deltT1bmu2 + (mu2*tmp83)/(deltT1bmu2*T1)))/mu2;
    deriv->D1t = -(tmp109*tmp195) - tmp108*tmp196 - 2*hb*ht*mt*mu*s2b*tmp235 - (hb*ht*mu*s2b*tmp75)/mt
        + tmp61*(-(B1*(-1 + LogB1)) + 2*B1*LogB1 - B1*(-1 + LogB1)*(-1 + Logt) + (-1 + Logmu2)*mu2 + 2*Logmu2*mu2 + (-1 + Logmu2)*(-1 + Logt)*mu2 + 2*Logt*t - (B1 - mu2 - t)*tmp231 - 0.5*(deltB1tmu2*phiB1tmu2)/mu2 + 0.5*(Logmu2*Logt*(B1 - mu2 - t)) + 0.5*(LogB1*Logt*(-B1 + mu2 - t)) + 0.5*(LogB1*Logmu2*(-B1 - mu2 + t)) - 2.5*(B1 + mu2 + t) )
        + tmp60*(-(B2*(-1 + LogB2)) + 2*B2*LogB2 - B2*(-1 + LogB2)*(-1 + Logt) + (-1 + Logmu2)*mu2 + 2*Logmu2*mu2 + (-1 + Logmu2)*(-1 + Logt)*mu2 + 2*Logt*t - (B2 - mu2 - t)*tmp234 - 0.5*(deltB2tmu2*phiB2tmu2)/mu2 + 0.5*(Logmu2*Logt*(B2 - mu2 - t)) + 0.5*(LogB2*Logt*(-B2 + mu2 - t)) + 0.5*(LogB2*Logmu2*(-B2 - mu2 + t)) - 2.5*(B2 + mu2 + t) )
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) -  5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*tmp183)
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*tmp184)
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*tmp187)
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*tmp188)
        - 4*cbe*hb*ht*mb*mt*sbe*(0.5 - 2*Logt + (phiA0bt*(-A0 - b + t))/t - 0.5*(LogA0*Logb) + 0.5*(LogA0*Logt)
        + 0.5*(Logb*Logt) - 0.5*(Logb*(A0 - b - t))/t - 0.5*(LogA0*(-A0 + b - t))/t + 0.5*tmp210 + 0.5*(deltA0bt*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/b)
        - (2*cbe*hb*ht*mb*sbe*(-2*A0*LogA0 - 2*b*Logb - 2*Logt*t - 0.5*(Logb*Logt*(A0 - b - t)) - 0.5*(LogA0*Logt*(-A0 + b - t)) + 0.5*(deltA0bt*phiA0bt)/t
        - 0.5*(LogA0*Logb*(-A0 - b + t)) + 2.5*(A0 + b + t) + 0.5*tmp76))/mt + tmp10*(b*(-1 + Logb) + b*(-1 + Logb)*(-1 + Logt) + 0.5*((b + t)*tmp210) + 0.5*tmp76);
    deriv->D1t = deriv->D1t - tmp192*tmp88 - tmp191*tmp89
        + tmp9*(-(A0*(-1 + LogA0)) + 2*A0*LogA0 + b*(-1 + Logb) + 2*b*Logb - A0*(-1 + LogA0)*(-1 + Logt) + b*(-1 + Logb)*(-1 + Logt) + 2*Logt*t - (A0 - b - t)*tmp229 + 0.5*(Logb*Logt*(A0 - b - t))
        + 0.5*(LogA0*Logt*(-A0 + b - t)) - 0.5*(deltA0bt*phiA0bt)/t + 0.5*(LogA0*Logb*(-A0 - b + t)) - 2.5*(A0 + b + t))
        + (ht*ht)*(2*(-1 + Logmu2)*mu2 + 4*Logmu2*mu2 + 2*(-1 + Logmu2)*(-1 + Logt)*mu2 + 4*Logt*t - (-1 + LogT1)*T1 - (-1 + Logt)*(-1 + LogT1)*T1
        + 2*LogT1*T1 - (-1 + LogT2)*T2 - (-1 + Logt)*(-1 + LogT2)*T2 + 2*LogT2*T2 - (-mu2 - t + T2)*tmp228 - (-mu2 - t + T1)*tmp243
        + (sbe*sbe)*(-10*t + 2*(-1 + Logt)*t + 2*((-1 + Logt)*(-1 + Logt))*t + 4*Logt*t + Logt*(4*t - 2*Logt*t) + t*tmp77)
        + 0.5*(Logt*LogT1*(mu2 - t - T1)) + 0.5*(Logmu2*LogT1*(-mu2 + t - T1)) - 0.5*(deltmu2tT1*phimu2tT1)/T1 + 0.5*(Logmu2*Logt*(-mu2 - t + T1)) - 2.5*(mu2 + t + T1)
        + 0.5*(Logt*LogT2*(mu2 - t - T2)) + 0.5*(Logmu2*LogT2*(-mu2 + t - T2)) - 0.5*(deltmu2tT2*phimu2tT2)/T2 + 0.5*(Logmu2*Logt*(-mu2 - t + T2)) - 2.5*(mu2 + t + T2)
        + (cbe*cbe)*(-2*A0*(-1 + LogA0) - 2*A0*(-1 + LogA0)*(-1 + Logt) + 2*(-1 + Logt)*t + 2*((-1 + Logt)*(-1 + Logt))*t + 2*(2*A0*LogA0 - A0*LogA0*Logt + 4*Logt*t
        + 0.5*((Logt*Logt)*(A0 - 2*t)) - 0.5*(deltA0tt*phiA0tt)/t - 2.5*(A0 + 2*t))
        - (A0 - 2*t)*(-1 + 4*Logt - (Logt*Logt) - (A0*LogA0)/t + (2*A0*phiA0tt)/t + (Logt*(A0 - 2*t))/t + 0.5*(deltA0tt*phiA0tt)/(t*t)
        - 0.5*(deltA0tt*((A0*phiA0tt)/deltA0tt + (phiA0tt*tmp175)/deltA0tt + tmp65/deltA0tt + tmp70/deltA0tt))/t)))
        - 0.25*((ht*ht)*((cbe*cbe)*tmp114*(4 - (2*s2t*Yt)/mt) + (cbe*cbe)*tmp93*(4 + (2*s2t*Yt)/mt) + 0.5*((sbe*sbe)*tmp115*(4 - (2*s2t*Xt)/mt)) + 0.5*((sbe*sbe)*tmp94*(4 + (2*s2t*Xt)/mt))));
    deriv->DT1 = -(tmp194*tmp238) - tmp193*tmp239 - 2*hb*ht*mb*mu*s2t*tmp240 + (hb*hb)*(0.25*(B1*(1 - c2b)*(1 + c2t)*(-1 + LogB1))
        + 0.25*(B2*(1 + c2b)*(1 + c2t)*(-1 + LogB2)) + (sbe*sbe)*(0.5*(A0*(1 + c2t)*(-1 + LogA0)) + 0.5*(A0*(1 + c2t)*(-1 + LogA0)*(-1 + LogT1)))
        + 0.25*(B1*(1 - c2b)*(1 + c2t)*(-1 + LogB1)*(-1 + LogT1)) + 0.25*(B2*(1 + c2b)*(1 + c2t)*(-1 + LogB2)*(-1 + LogT1)))
        + tmp62*(-(b*(-1 + Logb)) - 2*b*Logb - b*(-1 + Logb)*(-1 + LogT1) - (-1 + Logmu2)*mu2 - 2*Logmu2*mu2 - (-1 + Logmu2)*(-1 + LogT1)*mu2
        - 2*LogT1*T1 - (-b - mu2 + T1)*tmp240 + 0.5*(deltT1bmu2*phiT1bmu2)/mu2 - 0.5*(Logmu2*LogT1*(b - mu2 - T1))
        - 0.5*(Logb*LogT1*(-b + mu2 - T1)) - 0.5*(Logb*Logmu2*(-b - mu2 + T1)) + 2.5*(b + mu2 + T1)) - 0.5*(tmp186*tmp213) - 0.5*(tmp185*tmp214)
        + (ht*ht)*((-1 + LogT2)*T2*tmp8 + (-1 + LogT1)*(-1 + LogT2)*T2*tmp8 + (cbe*cbe)*(A0*(-1 + LogA0)*(1 + 0.5*(1 - c2t)) + A0*(-1 + LogA0)*(-1 + LogT1)*(1 + 0.5*(1 - c2t)))
        + 0.25*(B1*(1 + c2b)*(1 - c2t)*(-1 + LogB1)) + 0.25*(B2*(1 - c2b)*(1 - c2t)*(-1 + LogB2)) + 0.25*(B1*(1 + c2b)*(1 - c2t)*(-1 + LogB1)*(-1 + LogT1))
        + 0.25*(B2*(1 - c2b)*(1 - c2t)*(-1 + LogB2)*(-1 + LogT1)) + 0.25*((1 + Nc)*(s2t*s2t)*tmp79)) + (ht*ht)*(-((-1 + Logmu2)*mu2) - 2*Logmu2*mu2
        - (-1 + Logmu2)*(-1 + LogT1)*mu2 - (-1 + Logt)*t - 2*Logt*t - (-1 + Logt)*(-1 + LogT1)*t - 2*LogT1*T1
        - 0.5*(Logt*LogT1*(mu2 - t - T1)) - 0.5*(Logmu2*LogT1*(-mu2 + t - T1)) + 0.5*(deltmu2tT1*phimu2tT1)/T1 - 0.5*(Logmu2*Logt*(-mu2 - t + T1))
        + 2.5*(mu2 + t + T1) - (-mu2 - t + T1)*(-0.5 + 2*LogT1 - (phimu2tT1*(-mu2 - t + T1))/T1 + 0.5*(Logmu2*Logt) - 0.5*(Logmu2*LogT1) - 0.5*(Logt*LogT1) + 0.5*(Logt*(mu2 - t - T1))/T1
        + 0.5*(Logmu2*(-mu2 + t - T1))/T1 - 0.5*(deltmu2tT1*((mu2*phimu2tT1*(mu2 + t - T1))/(deltmu2tT1*T1) + (mu2*tmp84)/(deltmu2tT1*T1)))/mu2));
    deriv->DT1 = deriv->DT1
        - 0.25* ((ht*ht)*((1 + (c2t*c2t))*(sbe*sbe)*tmp220*(Xt*Xt) + 2*(1 + (c2t*c2t))*(cbe*cbe)*tmp221*(Yt*Yt)
        + (cbe*cbe)*tmp51*(-1 + 4*LogT1 - (LogT1*LogT1) - (A0*LogA0)/T1 + (2*A0*phiA0T1T1)/T1 + (LogT1*(A0 - 2*T1))/T1 + 0.5*(deltA0T1T1*phiA0T1T1)/(T1*T1)
        - 0.5*(deltA0T1T1* ((A0*phiA0T1T1)/deltA0T1T1 + (phiA0T1T1*tmp178)/deltA0T1T1 + tmp80/deltA0T1T1 + tmp87/deltA0T1T1))/T1)
        + 0.5*((sbe*sbe)*tmp35*tmp95)));
    deriv->DT2 =
        - (tmp198*tmp222) - tmp197*tmp223 - 2*hb*ht*mb*mu*s2t*tmp225 + (hb*hb)*(0.25*(B1*(1 - c2b)*(1 - c2t)*(-1 + LogB1))
        + 0.25*(B2*(1 + c2b)*(1 - c2t)*(-1 + LogB2)) + (sbe*sbe)*(0.5*(A0*(1 - c2t)*(-1 + LogA0)) + 0.5*(A0*(1 - c2t)*(-1 + LogA0)*(-1 + LogT2)))
        + 0.25*(B1*(1 - c2b)*(1 - c2t)*(-1 + LogB1)*(-1 + LogT2)) + 0.25*(B2*(1 + c2b)*(1 - c2t)*(-1 + LogB2)*(-1 + LogT2))) + tmp63*(-(b*(-1 + Logb)) - 2*b*Logb
        - b*(-1 + Logb)*(-1 + LogT2) - (-1 + Logmu2)*mu2 - 2*Logmu2*mu2 - (-1 + Logmu2)*(-1 + LogT2)*mu2 - 2*LogT2*T2 - (-b - mu2 + T2)*tmp224
        + 0.5*(deltT2bmu2*phiT2bmu2)/mu2 - 0.5*(Logmu2*LogT2*(b - mu2 - T2)) - 0.5*(Logb*LogT2*(-b + mu2 - T2)) - 0.5*(Logb*Logmu2*(-b - mu2 + T2))
        + 2.5*(b + mu2 + T2)) + (ht*ht)*(-((-1 + Logmu2)*mu2) - 2*Logmu2*mu2 - (-1 + Logmu2)*(-1 + LogT2)*mu2 - (-1 + Logt)*t - 2*Logt*t
        - (-1 + Logt)*(-1 + LogT2)*t - 2*LogT2*T2 - 0.5*(Logt*LogT2*(mu2 - t - T2)) - 0.5*(Logmu2*LogT2*(-mu2 + t - T2))
        + 0.5*(deltmu2tT2*phimu2tT2)/T2 - 0.5*(Logmu2*Logt*(-mu2 - t + T2)) + 2.5*(mu2 + t + T2) - (-mu2 - t + T2)*(-0.5 + 2*LogT2 - (phimu2tT2*(-mu2 - t + T2))/T2
        + 0.5*(Logmu2*Logt) - 0.5*(Logmu2*LogT2) - 0.5*(Logt*LogT2) + 0.5*(Logt*(mu2 - t - T2))/T2
        + 0.5*(Logmu2*(-mu2 + t - T2))/T2 - 0.5*(deltmu2tT2*((mu2*phimu2tT2*(mu2 + t - T2))/(deltmu2tT2*T2) + (mu2*tmp103)/(deltmu2tT2*T2)))/mu2))
        - 0.5*(tmp190*tmp217) - 0.5*(tmp189*tmp218) + (ht*ht)*((-1 + LogT1)*T1*tmp8 + (-1 + LogT1)*(-1 + LogT2)*T1*tmp8 + (cbe*cbe)*(A0*(-1 + LogA0)*(1 + 0.5*(1 + c2t))
        + A0*(-1 + LogA0)*(-1 + LogT2)*(1 + 0.5*(1 + c2t))) + 0.25*(B1*(1 + c2b)*(1 + c2t)*(-1 + LogB1)) + 0.25*(B2*(1 - c2b)*(1 + c2t)*(-1 + LogB2))
        + 0.25*(B1*(1 + c2b)*(1 + c2t)*(-1 + LogB1)*(-1 + LogT2)) + 0.25*(B2*(1 - c2b)*(1 + c2t)*(-1 + LogB2)*(-1 + LogT2)) + 0.25*((1 + Nc)*(s2t*s2t)*tmp98));
    deriv->DT2 = deriv->DT2
        - 0.25*((ht*ht)*((1 + (c2t*c2t))*(sbe*sbe)*tmp219*(Xt*Xt) + 2*(1 + (c2t*c2t))*(cbe*cbe)*(Yt*Yt)*(-0.5 + 2*LogT2 - (phiA0T1T2*(-A0 - T1 + T2))/T2
        + 0.5*(LogA0*LogT1) - 0.5*(LogA0*LogT2) - 0.5*(LogT1*LogT2) + 0.5*(deltA0T1T2*phiA0T1T2)/(T2*T2) + 0.5*(LogT1*(A0 - T1 - T2))/T2
        + 0.5*(LogA0*(-A0 + T1 - T2))/T2 - 0.5*(deltA0T1T2*(tmp104/deltA0T1T2 + (phiA0T1T2*tmp179)/deltA0T1T2))/T2) + 0.5*((sbe*sbe)*tmp116*tmp34)
        + (cbe*cbe)*tmp50*(-1 + 4*LogT2 - (LogT2*LogT2) - (A0*LogA0)/T2 + (2*A0*phiA0T2T2)/T2 + (LogT2*(A0 - 2*T2))/T2
        + 0.5*(deltA0T2T2*phiA0T2T2)/(T2*T2) - 0.5*(deltA0T2T2*((A0*phiA0T2T2)/deltA0T2T2 + tmp107/deltA0T2T2 + (phiA0T2T2*tmp182)/deltA0T2T2 + tmp99/deltA0T2T2))/T2)));
    deriv->Dc2t = (hb*ht*mb*mu*tmp113)/s2t
        - tmp109*tmp205 - tmp108*tmp206 + (b*(-1 + Logb)*(-1 + Logmu2)*mu2 - b*(-1 + Logb)*(-1 + LogT2)*T2 - (-1 + Logmu2)*(-1 + LogT2)*mu2*T2 - (-b - mu2 + T2)*tmp112)*tmp7 - tmp204*tmp88
        - tmp203*tmp89 + tmp6*(b*(-1 + Logb)*(-1 + Logmu2)*mu2 - b*(-1 + Logb)*(-1 + LogT1)*T1 - (-1 + Logmu2)*(-1 + LogT1)*mu2*T1 - (-b - mu2 + T1)*tmp92)
        + (hb*hb)*(0.125*(B1*(1 - c2b)*(-1 + LogB1)*(-1 + LogT1)*T1)/c2t + 0.125*(B2*(1 + c2b)*(-1 + LogB2)*(-1 + LogT1)*T1)/c2t
        + (sbe*sbe)*(0.25*(A0*(-1 + LogA0)*(-1 + LogT1)*T1)/c2t - 0.25*(A0*(-1 + LogA0)*(-1 + LogT2)*T2)/c2t)
        - 0.125*(B1*(1 - c2b)*(-1 + LogB1)*(-1 + LogT2)*T2)/c2t - 0.125*(B2*(1 + c2b)*(-1 + LogB2)*(-1 + LogT2)*T2)/c2t) + (ht*ht)*((-1 + LogT1)*(-1 + LogT2)*T1*T2*(1 + 0.5*(-1 + Nc))
        - 0.125*(B1*(1 + c2b)*(-1 + LogB1)*(-1 + LogT1)*T1)/c2t - 0.125*(B2*(1 - c2b)*(-1 + LogB2)*(-1 + LogT1)*T1)/c2t + (cbe*cbe)*(-(0.25*(A0*(-1 + LogA0)*(-1 + LogT1)*T1)/c2t) + 0.25*(A0*(-1 + LogA0)*(-1 + LogT2)*T2)/c2t)
        + 0.125*(B1*(1 + c2b)*(-1 + LogB1)*(-1 + LogT2)*T2)/c2t + 0.125*(B2*(1 - c2b)*(-1 + LogB2)*(-1 + LogT2)*T2)/c2t - 0.25*((1 + Nc)*(((-1 + LogT1)*(-1 + LogT1))*(T1*T1)
        + ((-1 + LogT2)*(-1 + LogT2))*(T2*T2)))) - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1
        + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*tmp199) - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1
        + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*tmp200) - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2
        + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*tmp201) - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2
        + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*tmp202);
    deriv->Dc2t = deriv->Dc2t
        - 0.25*((ht*ht)*((cbe*cbe)*tmp114*tmp47 + (cbe*cbe)*tmp46*tmp93 + (sbe*sbe)*(-5*T1 - 5*T2 + 4*LogT2*T2 + (LogT1*LogT1)*(-T1 + T2) + LogT1*(4*T1 - 2*LogT2*T2) - 2*(T1 - T2)*tmp171)*(Xt*Xt)
        + 2*(cbe*cbe)*(Yt*Yt)* (2*A0*LogA0 + 2*LogT1*T1 + 2*LogT2*T2 + 0.5*(LogT1*LogT2*(A0 - T1 - T2)) + 0.5*(LogA0*LogT2*(-A0 + T1 - T2)) - 0.5*(deltA0T1T2*phiA0T1T2)/T2
        + 0.5*(LogA0*LogT1*(-A0 - T1 + T2)) - 2.5*(A0 + T1 + T2)) + 0.5*((sbe*sbe)*tmp115*tmp31) + 0.5*((sbe*sbe)*tmp30*tmp94)));
    deriv->DT1T1 = -2*hb*ht*mb*mu*s2t*tmp244
        + (hb*hb)*(0.25*(B1*(1 - c2b)*(1 + c2t)*(-1 + LogB1))/T1 + 0.25*(B2*(1 + c2b)*(1 + c2t)*(-1 + LogB2))/T1 + 0.5*(A0*(1 + c2t)*(-1 + LogA0)*(sbe*sbe))/T1)
        + (ht*ht)*(((-1 + LogT2)*T2*tmp8)/T1 + (A0*(cbe*cbe)*(-1 + LogA0)*(1 + 0.5*(1 - c2t)))/T1 + 0.25*(B1*(1 + c2b)*(1 - c2t)*(-1 + LogB1))/T1
        + 0.25*(B2*(1 - c2b)*(1 - c2t)*(-1 + LogB2))/T1 + 0.25*((1 + Nc)*(s2t*s2t)*(8*(-1 + LogT1) + 2*((-1 + LogT1)*(-1 + LogT1))
        + (2/(T1*T1) - (2*(-1 + LogT1))/(T1*T1))*(T1*T1)))) - 0.5*(((4*B2*(LogB2 - LogT1))/((1 - B2/T1)*(T1*T1)) + 8/T1 - (4*LogT1)/T1
        - 2*(((B2*B2)*(LogB2 - LogT1))/(((1 - B2/T1)*(1 - B2/T1))*pow(T1, 4)) + B2/((1 - B2/T1)*(T1*T1*T1))
        + (2*B2*(LogB2 - LogT1))/((1 - B2/T1)*(T1*T1*T1)))*(-B2 + T1) - (-2*B2*LogB2 + 4*T1)/(T1*T1)
        + (B2 - T1)*tmp17)*tmp185) - 0.5*(((4*B1*(LogB1 - LogT1))/((1 - B1/T1)*(T1*T1)) + 8/T1 - (4*LogT1)/T1
        - 2*(((B1*B1)*(LogB1 - LogT1))/(((1 - B1/T1)*(1 - B1/T1))*pow(T1, 4)) + B1/((1 - B1/T1)*(T1*T1*T1))
        + (2*B1*(LogB1 - LogT1))/((1 - B1/T1)*(T1*T1*T1)))*(-B1 + T1) - (-2*B1*LogB1 + 4*T1)/(T1*T1)
        + (B1 - T1)*tmp17)*tmp186) - tmp194*(2/T1 - LogA0/T1 - LogB1/T1 - 0.5*(LogB1*(A0 - B1 - T1))/(T1*T1) - 0.5*(LogA0*(-A0 + B1 - T1))/(T1*T1)
        - 0.5*((2*B1*phiA0B1T1)/T1 + 4*(-A0 - B1 + T1)*((B1*phiA0B1T1*(A0 + B1 - T1))/(deltA0B1T1*T1) + (B1*tmp81)/(deltA0B1T1*T1))
        + deltA0B1T1*((B1*(2 - LogA0 - LogB1 + 2*LogT1))/(deltA0B1T1*T1) - (B1*phiA0B1T1)/(deltA0B1T1*T1)
        - (2*B1*phiA0B1T1*(A0 + B1 - T1)*(-A0 - B1 + T1))/((deltA0B1T1*deltA0B1T1)*T1) - (B1*tmp81)/(deltA0B1T1*(T1*T1)) - (2*B1*(-A0 - B1 + T1)*tmp81)/((deltA0B1T1*deltA0B1T1)*T1)
        + ((A0 + B1 - T1)*((B1*phiA0B1T1*(A0 + B1 - T1))/(deltA0B1T1*T1) + (B1*tmp81)/(deltA0B1T1*T1)))/deltA0B1T1))/B1);
    deriv->DT1T1 = deriv->DT1T1 - tmp193*(2/T1 - LogA0/T1 - LogB2/T1 - 0.5*(LogB2*(A0 - B2 - T1))/(T1*T1) - 0.5*(LogA0*(-A0 + B2 - T1))/(T1*T1) - 0.5*((2*B2*phiA0B2T1)/T1
        + 4*(-A0 - B2 + T1)*((B2*phiA0B2T1*(A0 + B2 - T1))/(deltA0B2T1*T1) + (B2*tmp82)/(deltA0B2T1*T1)) + deltA0B2T1*((B2*(2 - LogA0 - LogB2 + 2*LogT1))/(deltA0B2T1*T1)
        - (B2*phiA0B2T1)/(deltA0B2T1*T1) - (2*B2*phiA0B2T1*(A0 + B2 - T1)*(-A0 - B2 + T1))/((deltA0B2T1*deltA0B2T1)*T1) - (B2*tmp82)/(deltA0B2T1*(T1*T1))
        - (2*B2*(-A0 - B2 + T1)*tmp82)/((deltA0B2T1*deltA0B2T1)*T1) + ((A0 + B2 - T1)*((B2*phiA0B2T1*(A0 + B2 - T1))/(deltA0B2T1*T1)
        + (B2*tmp82)/(deltA0B2T1*T1)))/deltA0B2T1))/B2) + tmp62*(-((b*(-1 + Logb))/T1) - ((-1 + Logmu2)*mu2)/T1 - (-b - mu2 + T1)*tmp244
        + 2*(0.5 - 2*LogT1 + (phiT1bmu2*(-b - mu2 + T1))/mu2 - 0.5*(Logb*Logmu2) + 0.5*(Logb*LogT1) + 0.5*(Logmu2*LogT1) - 0.5*(Logmu2*(b - mu2 - T1))/T1
        - 0.5*(Logb*(-b + mu2 - T1))/T1 + 0.5*(deltT1bmu2*((phiT1bmu2*(b + mu2 - T1))/deltT1bmu2 + (mu2*tmp83)/(deltT1bmu2*T1)))/mu2));
    deriv->DT1T1 = deriv->DT1T1 + (ht*ht)* (-(((-1 + Logmu2)*mu2)/T1) - ((-1 + Logt)*t)/T1 + 2*(0.5 - 2*LogT1 + (phimu2tT1*(-mu2 - t + T1))/T1 - 0.5*(Logmu2*Logt) + 0.5*(Logmu2*LogT1)
        + 0.5*(Logt*LogT1) - 0.5*(Logt*(mu2 - t - T1))/T1 - 0.5*(Logmu2*(-mu2 + t - T1))/T1 + 0.5*(deltmu2tT1*((mu2*phimu2tT1*(mu2 + t - T1))/(deltmu2tT1*T1) + (mu2*tmp84)/(deltmu2tT1*T1)))/mu2)
        - (-mu2 - t + T1)*(2/T1 - Logmu2/T1 - Logt/T1 - 0.5*(Logt*(mu2 - t - T1))/(T1*T1) - 0.5*(Logmu2*(-mu2 + t - T1))/(T1*T1) - 0.5*((2*mu2*phimu2tT1)/T1
        + 4*(-mu2 - t + T1)* ((mu2*phimu2tT1*(mu2 + t - T1))/(deltmu2tT1*T1) + (mu2*tmp84)/(deltmu2tT1*T1)) + deltmu2tT1*(((2 - Logmu2 - Logt + 2*LogT1)*mu2)/(deltmu2tT1*T1)
        - (mu2*phimu2tT1)/(deltmu2tT1*T1) - (2*mu2*phimu2tT1*(mu2 + t - T1)*(-mu2 - t + T1))/((deltmu2tT1*deltmu2tT1)*T1) - (mu2*tmp84)/(deltmu2tT1*(T1*T1))
        - (2*mu2*(-mu2 - t + T1)*tmp84)/((deltmu2tT1*deltmu2tT1)*T1) + ((mu2 + t - T1)*((mu2*phimu2tT1*(mu2 + t - T1))/(deltmu2tT1*T1) + (mu2*tmp84)/(deltmu2tT1*T1)))/deltmu2tT1 ))/mu2));
    deriv->DT1T1 = deriv->DT1T1 - 0.25*((ht*ht)*((1 + (c2t*c2t))*(sbe*sbe)*(8/T1 - (4*LogT1)/T1 - (4*T1 - 2*LogT2*T2)/(T1*T1)
        + (4*(-LogT1 + LogT2)*T2)/((T1*T1)*(1 - T2/T1)) - 2*(T1 - T2)*(((-LogT1 + LogT2)*(T2*T2))/(pow(T1, 4)*((1 - T2/T1)*(1 - T2/T1)))
        + T2/((T1*T1*T1)*(1 - T2/T1)) + (2*(-LogT1 + LogT2)*T2)/((T1*T1*T1)*(1 - T2/T1))) + (-T1 + T2)*tmp17)*(Xt*Xt)
        + 0.5*((sbe*sbe)*(4/T1 + (2*(2 - 2*LogT1))/T1 - (2*LogT1)/T1 - (4*T1 - 2*LogT1*T1)/(T1*T1))*tmp35) + (cbe*cbe)*tmp51*(-((deltA0T1T1*phiA0T1T1)/(T1*T1*T1))
        + (A0*LogA0)/(T1*T1) + 4/T1 - (4*LogT1)/T1 + (-4*A0*phiA0T1T1 + deltA0T1T1*((A0*phiA0T1T1)/deltA0T1T1 + (phiA0T1T1*tmp178)/deltA0T1T1
        + tmp80/deltA0T1T1 + tmp87/deltA0T1T1))/(T1*T1) + 0.5*((A0 - 2*T1)*tmp17) - 0.5*(-8*A0*((A0*phiA0T1T1)/deltA0T1T1 + (phiA0T1T1*tmp178)/deltA0T1T1
        + tmp80/deltA0T1T1 + tmp87/deltA0T1T1) + deltA0T1T1*((4*(A0*A0)*phiA0T1T1)/(deltA0T1T1*deltA0T1T1) + (phiA0T1T1*(-1 - ((A0 - T1)*(A0 - T1))/(T1*T1)
        - (2*(A0 - T1))/T1))/deltA0T1T1 + (1 + (A0 - T1)/T1)/deltA0T1T1 + (1 - (-A0 + T1)/T1)/deltA0T1T1 + (4*A0*phiA0T1T1*tmp178)/(deltA0T1T1*deltA0T1T1)
        + (4*A0*tmp80)/(deltA0T1T1*deltA0T1T1) + (4*A0*tmp87)/(deltA0T1T1*deltA0T1T1) + (A0*((A0*phiA0T1T1)/deltA0T1T1 + (phiA0T1T1*tmp178)/deltA0T1T1
        + tmp80/deltA0T1T1 + tmp87/deltA0T1T1))/deltA0T1T1 + (tmp178*((A0*phiA0T1T1)/deltA0T1T1 + (phiA0T1T1*tmp178)/deltA0T1T1
        + tmp80/deltA0T1T1 + tmp87/deltA0T1T1))/deltA0T1T1))/T1) + 2*(1 + (c2t*c2t))*(cbe*cbe)*(Yt*Yt)*(2/T1 - LogA0/T1 - LogT2/T1
        - 0.5*(LogT2*(A0 - T1 - T2))/(T1*T1) - 0.5*(LogA0*(-A0 - T1 + T2))/(T1*T1) - 0.5*(2*phiA0T1T2 + 4*(-A0 + T1 - T2)*((phiA0T1T2*(A0 - T1 + T2))/deltA0T1T2
        + (T2*tmp96)/(deltA0T1T2*T1)) + deltA0T1T2*(-(phiA0T1T2/deltA0T1T2) + ((2 - LogA0 + 2*LogT1 - LogT2)*T2)/(deltA0T1T2*T1)
        - (2*phiA0T1T2*(-A0 + T1 - T2)*(A0 - T1 + T2))/(deltA0T1T2*deltA0T1T2) - (T2*tmp96)/(deltA0T1T2*(T1*T1)) -(2*(-A0 + T1 - T2)*T2*tmp96)/((deltA0T1T2*deltA0T1T2)*T1)
        + ((A0 - T1 + T2)*((phiA0T1T2*(A0 - T1 + T2))/deltA0T1T2 + (T2*tmp96)/(deltA0T1T2*T1)))/deltA0T1T2))/T2)));
    deriv->DT2T2 =
        (hb*hb)*(0.25*(B1*(1 - c2b)*(1 - c2t)*(-1 + LogB1))/T2 + 0.25*(B2*(1 + c2b)*(1 - c2t)*(-1 + LogB2))/T2 + 0.5*(A0*(1 - c2t)*(-1 + LogA0)*(sbe*sbe))/T2)
        + (ht*ht)*(-(((-1 + Logmu2)*mu2)/T2) - ((-1 + Logt)*t)/T2 + 2*(0.5 - 2*LogT2 + (phimu2tT2*(-mu2 - t + T2))/T2 - 0.5*(Logmu2*Logt) + 0.5*(Logmu2*LogT2)
        + 0.5*(Logt*LogT2) - 0.5*(Logt*(mu2 - t - T2))/T2 - 0.5*(Logmu2*(-mu2 + t - T2))/T2 + 0.5*(deltmu2tT2*((mu2*phimu2tT2*(mu2 + t - T2))/(deltmu2tT2*T2)
        + (mu2*tmp103)/(deltmu2tT2*T2)))/mu2) - (-mu2 - t + T2)*(2/T2 - Logmu2/T2 - Logt/T2 - 0.5*(Logt*(mu2 - t - T2))/(T2*T2) - 0.5*(Logmu2*(-mu2 + t - T2))/(T2*T2)
        - 0.5*((2*mu2*phimu2tT2)/T2 + 4*(-mu2 - t + T2)*((mu2*phimu2tT2*(mu2 + t - T2))/(deltmu2tT2*T2) + (mu2*tmp103)/(deltmu2tT2*T2))
        + deltmu2tT2*(((2 - Logmu2 - Logt + 2*LogT2)*mu2)/(deltmu2tT2*T2) - (mu2*phimu2tT2)/(deltmu2tT2*T2) - (2*mu2*phimu2tT2*(mu2 + t - T2)*(-mu2 - t + T2))/((deltmu2tT2*deltmu2tT2)*T2)
        - (mu2*tmp103)/(deltmu2tT2*(T2*T2)) - (2*mu2*(-mu2 - t + T2)*tmp103)/((deltmu2tT2*deltmu2tT2)*T2) + ((mu2 + t - T2)*((mu2*phimu2tT2*(mu2 + t - T2))/(deltmu2tT2*T2)
        + (mu2*tmp103)/(deltmu2tT2*T2)))/deltmu2tT2))/mu2)) - 0.5*(((4*B2*(LogB2 - LogT2))/((1 - B2/T2)*(T2*T2)) + 8/T2 - (4*LogT2)/T2
        - 2*(((B2*B2)*(LogB2 - LogT2))/(((1 - B2/T2)*(1 - B2/T2))*pow(T2, 4)) +B2/((1 - B2/T2)*(T2*T2*T2)) + (2*B2*(LogB2 - LogT2))/((1 - B2/T2)*(T2*T2*T2)))*(-B2 + T2)
        - (-2*B2*LogB2 + 4*T2)/(T2*T2) + (B2 - T2)*tmp18)*tmp189) - 0.5*(((4*B1*(LogB1 - LogT2))/((1 - B1/T2)*(T2*T2)) + 8/T2
        - (4*LogT2)/T2 - 2*(((B1*B1)*(LogB1 - LogT2))/(((1 - B1/T2)*(1 - B1/T2))*pow(T2, 4)) + B1/((1 - B1/T2)*(T2*T2*T2))
        + (2*B1*(LogB1 - LogT2))/((1 - B1/T2)*(T2*T2*T2)))*(-B1 + T2) - (-2*B1*LogB1 + 4*T2)/(T2*T2) + (B1 - T2)*tmp18)*tmp190);
    deriv->DT2T2 = deriv->DT2T2 - tmp198*(2/T2 - LogA0/T2 - LogB1/T2 - 0.5*(LogB1*(A0 - B1 - T2))/(T2*T2) - 0.5*(LogA0*(-A0 + B1 - T2))/(T2*T2)
        - 0.5*((2*B1*phiA0B1T2)/T2 + 4*(-A0 - B1 + T2)*((B1*phiA0B1T2*(A0 + B1 - T2))/(deltA0B1T2*T2) +(B1*tmp100)/(deltA0B1T2*T2))
        + deltA0B1T2*((B1*(2 - LogA0 - LogB1 + 2*LogT2))/(deltA0B1T2*T2) - (B1*phiA0B1T2)/(deltA0B1T2*T2)
        - (2*B1*phiA0B1T2*(A0 + B1 - T2)*(-A0 - B1 + T2))/((deltA0B1T2*deltA0B1T2)*T2) - (B1*tmp100)/(deltA0B1T2*(T2*T2))
        - (2*B1*(-A0 - B1 + T2)*tmp100)/((deltA0B1T2*deltA0B1T2)*T2) + ((A0 + B1 - T2)*((B1*phiA0B1T2*(A0 + B1 - T2))/(deltA0B1T2*T2)
        + (B1*tmp100)/(deltA0B1T2*T2)))/deltA0B1T2))/B1) - tmp197*(2/T2 - LogA0/T2 - LogB2/T2 - 0.5*(LogB2*(A0 - B2 - T2))/(T2*T2)
        - 0.5*(LogA0*(-A0 + B2 - T2))/(T2*T2) - 0.5*((2*B2*phiA0B2T2)/T2 + 4*(-A0 - B2 + T2)*((B2*phiA0B2T2*(A0 + B2 - T2))/(deltA0B2T2*T2)
        + (B2*tmp101)/(deltA0B2T2*T2)) + deltA0B2T2*((B2*(2 - LogA0 - LogB2 + 2*LogT2))/(deltA0B2T2*T2) - (B2*phiA0B2T2)/(deltA0B2T2*T2)
        - (2*B2*phiA0B2T2*(A0 + B2 - T2)*(-A0 - B2 + T2))/((deltA0B2T2*deltA0B2T2)*T2) - (B2*tmp101)/(deltA0B2T2*(T2*T2))
        - (2*B2*(-A0 - B2 + T2)*tmp101)/((deltA0B2T2*deltA0B2T2)*T2) + ((A0 + B2 - T2)*((B2*phiA0B2T2*(A0 + B2 - T2))/(deltA0B2T2*T2)
        + (B2*tmp101)/(deltA0B2T2*T2)))/deltA0B2T2))/B2) + tmp63*(-((b*(-1 + Logb))/T2) - ((-1 + Logmu2)*mu2)/T2 + 2*tmp225
        - (-b - mu2 + T2)*(2/T2 - Logb/T2 - Logmu2/T2 - 0.5*(Logmu2*(b - mu2 - T2))/(T2*T2) - 0.5*(Logb*(-b + mu2 - T2))/(T2*T2)
        - 0.5*(2*phiT2bmu2 + 4*(-b - mu2 + T2)*((phiT2bmu2*(b + mu2 - T2))/deltT2bmu2 + (mu2*tmp102)/(deltT2bmu2*T2))
        + deltT2bmu2*tmp226)/mu2)) - 2*hb*ht*mb*mu*s2t*(-2/T2 + Logb/T2 + Logmu2/T2 + 0.5*(Logmu2*(b - mu2 - T2))/(T2*T2)
        + 0.5*(Logb*(-b + mu2 - T2))/(T2*T2) + 0.5*(2*phiT2bmu2 + 4*(-b - mu2 + T2)*((phiT2bmu2*(b + mu2 - T2))/deltT2bmu2
        + (mu2*tmp102)/(deltT2bmu2*T2)) + deltT2bmu2*tmp226)/mu2);
    deriv->DT2T2 = deriv->DT2T2 + (ht*ht)*(((-1 + LogT1)*T1*tmp8)/T2 + (A0*(cbe*cbe)*(-1 + LogA0)*(1 + 0.5*(1 + c2t)))/T2
        + 0.25*(B1*(1 + c2b)*(1 + c2t)*(-1 + LogB1))/T2 + 0.25*(B2*(1 - c2b)*(1 + c2t)*(-1 + LogB2))/T2
        + 0.25*((1 + Nc)*(s2t*s2t)*(8*(-1 + LogT2) + 2*((-1 + LogT2)*(-1 + LogT2)) + (2/(T2*T2) - (2*(-1 + LogT2))/(T2*T2))*(T2*T2))));
    deriv->DT2T2 = deriv->DT2T2 - 0.25*((ht*ht)*((1 + (c2t*c2t))*(sbe*sbe)*(4/T2 - (2*LogT1)/T2 + (4*(-LogT1 + LogT2))/(T1*(1 - T2/T1))
        - 2*(T1 - T2)*((-LogT1 + LogT2)/((T1*T1)*((1 - T2/T1)*(1 - T2/T1))) + 1/(T1*T2*(1 - T2/T1))))*(Xt*Xt)
        + 2*(1 + (c2t*c2t))*(cbe*cbe)*(Yt*Yt)*(-((deltA0T1T2*phiA0T1T2)/(T2*T2*T2)) + 2/T2
        - LogA0/T2 - LogT1/T2 + (2*phiA0T1T2*(-A0 - T1 + T2) + deltA0T1T2*(tmp104/deltA0T1T2 + (phiA0T1T2*tmp179)/deltA0T1T2))/(T2*T2)
        - 0.5*(LogT1*(A0 - T1 - T2))/(T2*T2) - 0.5*(LogA0*(-A0 + T1 - T2))/(T2*T2) - 0.5*(2*phiA0T1T2 + 4*(-A0 - T1 + T2)*(tmp104/deltA0T1T2 + (phiA0T1T2*tmp179)/deltA0T1T2)
        + deltA0T1T2*((2 - LogA0 - LogT1 + 2*LogT2)/deltA0T1T2 - (phiA0T1T2*((A0 - T1)*(A0 - T1)))/(deltA0T1T2*(T2*T2))
        - (2*(-A0 - T1 + T2)*tmp104)/(deltA0T1T2*deltA0T1T2) - (2*phiA0T1T2*(-A0 - T1 + T2)*tmp179)/(deltA0T1T2*deltA0T1T2)
        + (tmp179*(tmp104/deltA0T1T2 + (phiA0T1T2*tmp179)/deltA0T1T2))/deltA0T1T2))/T2) + 0.5*((sbe*sbe)*(4/T2 + (2*(2 - 2*LogT2))/T2
        - (2*LogT2)/T2 - (4*T2 - 2*LogT2*T2)/(T2*T2))*tmp34) + (cbe*cbe)*tmp50*(-((deltA0T2T2*phiA0T2T2)/(T2*T2*T2))
        + (A0*LogA0)/(T2*T2) + 4/T2 - (4*LogT2)/T2 + (-4*A0*phiA0T2T2 + deltA0T2T2*((A0*phiA0T2T2)/deltA0T2T2 + tmp107/deltA0T2T2
        + (phiA0T2T2*tmp182)/deltA0T2T2 + tmp99/deltA0T2T2))/(T2*T2) + 0.5*((A0 - 2*T2)*tmp18)
        - 0.5*(-8*A0* ((A0*phiA0T2T2)/deltA0T2T2 +  tmp107/deltA0T2T2 + (phiA0T2T2*tmp182)/deltA0T2T2 + tmp99/deltA0T2T2)
        + deltA0T2T2* ((4*(A0*A0)*phiA0T2T2)/(deltA0T2T2*deltA0T2T2) + (phiA0T2T2* (-1 - ((A0 - T2)*(A0 - T2))/(T2*T2)
        - (2*(A0 - T2))/T2))/deltA0T2T2 + (1 + (A0 - T2)/T2)/deltA0T2T2 + (1 - (-A0 + T2)/T2)/deltA0T2T2 + (4*A0*tmp107)/(deltA0T2T2*deltA0T2T2)
        + (4*A0*phiA0T2T2*tmp182)/(deltA0T2T2*deltA0T2T2) + (4*A0*tmp99)/(deltA0T2T2*deltA0T2T2)
        + (A0*((A0*phiA0T2T2)/deltA0T2T2 + tmp107/deltA0T2T2 + (phiA0T2T2*tmp182)/deltA0T2T2 + tmp99/deltA0T2T2))/deltA0T2T2
        + (tmp182*((A0*phiA0T2T2)/deltA0T2T2 + tmp107/deltA0T2T2 + (phiA0T2T2*tmp182)/deltA0T2T2 + tmp99/deltA0T2T2))/deltA0T2T2))/T2)));
    double tmp245 = (2*(-1 + Logmu2)*mu2)/t - ((-1 + LogT1)*T1)/t - ((-1 + LogT2)*T2)/t + 2*tmp228 + 2*tmp243 +  (sbe*sbe)*(8*(-1 + Logt) + 2*((-1 + Logt)*(-1 + Logt))
        + t*(4/t + (2*(2 - 2*Logt))/t - (2*Logt)/t - (4*t - 2*Logt*t)/(t*t)) + (t*t)*tmp15 + 2*tmp77) - (-mu2 - t + T2)*(2/t - Logmu2/t - LogT2/t
        - 0.5*(LogT2*(mu2 - t - T2))/(t*t) - 0.5*(Logmu2*(-mu2 - t + T2))/(t*t) - 0.5*((2*mu2*phimu2tT2)/T2
        + 4*(-mu2 + t - T2)*((mu2*phimu2tT2*(mu2 - t + T2))/(deltmu2tT2*T2) + (mu2*tmp111)/(deltmu2tT2*t))
        + deltmu2tT2*(((2 - Logmu2 + 2*Logt - LogT2)*mu2)/(deltmu2tT2*t) - (mu2*phimu2tT2)/(deltmu2tT2*T2)
        - (2*mu2*phimu2tT2*(-mu2 + t - T2)*(mu2 - t + T2))/((deltmu2tT2*deltmu2tT2)*T2) - (mu2*tmp111)/(deltmu2tT2*(t*t))
        - (2*mu2*(-mu2 + t - T2)*tmp111)/((deltmu2tT2*deltmu2tT2)*t) + ((mu2 - t + T2)*((mu2*phimu2tT2*(mu2 - t + T2))/(deltmu2tT2*T2)
        + (mu2*tmp111)/(deltmu2tT2*t)))/deltmu2tT2))/mu2) + (cbe*cbe)*(8*(-1 + Logt) + 2*((-1 + Logt)*(-1 + Logt))
        - (2*A0*(-1 + LogA0))/t + (t*t)*tmp15 + 4*(-1 + 4*Logt - (Logt*Logt) - (A0*LogA0)/t + (2*A0*phiA0tt)/t + (Logt*(A0 - 2*t))/t
        + 0.5*(deltA0tt*phiA0tt)/(t*t) - 0.5*(deltA0tt*((A0*phiA0tt)/deltA0tt + (phiA0tt*tmp175)/deltA0tt + tmp65/deltA0tt + tmp70/deltA0tt))/t)
        - (A0 - 2*t)*(-((deltA0tt*phiA0tt)/(t*t*t)) + (A0*LogA0)/(t*t) + 4/t - (4*Logt)/t + (-4*A0*phiA0tt + deltA0tt*((A0*phiA0tt)/deltA0tt
        + (phiA0tt*tmp175)/deltA0tt + tmp65/deltA0tt + tmp70/deltA0tt))/(t*t) + 0.5*((A0 - 2*t)*tmp16) - 0.5*(-8*A0*((A0*phiA0tt)/deltA0tt
        + (phiA0tt*tmp175)/deltA0tt + tmp65/deltA0tt + tmp70/deltA0tt) + deltA0tt*((4*(A0*A0)*phiA0tt)/(deltA0tt*deltA0tt) + (phiA0tt*(-1 - ((A0 - t)*(A0 - t))/(t*t)
        - (2*(A0 - t))/t))/deltA0tt + (1 + (A0 - t)/t)/deltA0tt + (1 - (-A0 + t)/t)/deltA0tt + (4*A0*phiA0tt*tmp175)/(deltA0tt*deltA0tt)
        + (4*A0*tmp65)/(deltA0tt*deltA0tt) + (4*A0*tmp70)/(deltA0tt*deltA0tt) + (A0*((A0*phiA0tt)/deltA0tt + (phiA0tt*tmp175)/deltA0tt
        + tmp65/deltA0tt + tmp70/deltA0tt))/deltA0tt + (tmp175*((A0*phiA0tt)/deltA0tt + (phiA0tt*tmp175)/deltA0tt + tmp65/deltA0tt + tmp70/deltA0tt))/deltA0tt))/t));
    tmp245 = tmp245 - (-mu2 - t + T1)*(2/t - Logmu2/t - LogT1/t - 0.5*(LogT1*(mu2 - t - T1))/(t*t) - 0.5*(Logmu2*(-mu2 - t + T1))/(t*t)
        - 0.5*((2*mu2*phimu2tT1)/T1 + 4*(-mu2 + t - T1)*((mu2*phimu2tT1*(mu2 - t + T1))/(deltmu2tT1*T1)
        + (mu2*tmp91)/(deltmu2tT1*t)) + deltmu2tT1*(((2 - Logmu2 + 2*Logt - LogT1)*mu2)/(deltmu2tT1*t)
        - (mu2*phimu2tT1)/(deltmu2tT1*T1) - (2*mu2*phimu2tT1*(-mu2 + t - T1)*(mu2 - t + T1))/((deltmu2tT1*deltmu2tT1)*T1)
        - (mu2*tmp91)/(deltmu2tT1*(t*t)) - (2*mu2*(-mu2 + t - T1)*tmp91)/((deltmu2tT1*deltmu2tT1)*t)
        + ((mu2 - t + T1)*((mu2*phimu2tT1*(mu2 - t + T1))/ (deltmu2tT1*T1) + (mu2*tmp91)/(deltmu2tT1*t)))/deltmu2tT1))/mu2);
    deriv->Dtt = (ht*ht)*tmp245 + tmp10*(-5 - 2*Li2bt + 4*Logt - (Logt*Logt) + (b*(-1 + Logb))/t + (2*Logt*(b - t))/t + (2*b*(Logb - Logt)*(-b + t))/((1 - b/t)*(t*t))
        + (-2*b*Logb + 4*t)/t + 0.5*((b + t)*((4*b*(Logb - Logt))/((1 - b/t)*(t*t)) + 8/t - (4*Logt)/t - (-2*b*Logb + 4*t)/(t*t) + (b - t)*tmp16 - 2*(-b + t)*tmp207)))
        + tmp61*(-((B1*(-1 + LogB1))/t) + ((-1 + Logmu2)*mu2)/t + 2*tmp231 - (B1 - mu2 - t)*(2/t - LogB1/t - Logmu2/t - 0.5*(Logmu2*(B1 - mu2 - t))/(t*t)
        - 0.5*(LogB1*(-B1 + mu2 - t))/(t*t) - 0.5*(2*phiB1tmu2 + deltB1tmu2*tmp232 + 4*(-B1 - mu2 + t)*((phiB1tmu2*(B1 + mu2 - t))/deltB1tmu2 + (mu2*tmp67)/(deltB1tmu2*t)))/mu2))
        + tmp60*(-((B2*(-1 + LogB2))/t) + ((-1 + Logmu2)*mu2)/t + 2*tmp234 - (B2 - mu2 - t)*(2/t - LogB2/t - Logmu2/t - 0.5*(Logmu2*(B2 - mu2 - t))/(t*t)
        - 0.5*(LogB2*(-B2 + mu2 - t))/(t*t) - 0.5*(2*phiB2tmu2 + deltB2tmu2*tmp236 + 4*(-B2 - mu2 + t)*((phiB2tmu2*(B2 + mu2 - t))/deltB2tmu2 + (mu2*tmp68)/(deltB2tmu2*t)))/mu2))
        - 2*hb*ht*mu*s2b*(tmp235/mt + mt*(-(LogB1/t) + LogB2/t
        - 0.5*(Logmu2*(B1 - mu2 - t))/(t*t) + 0.5*(Logmu2*(B2 - mu2 - t))/(t*t) - 0.5*(LogB1*(-B1 + mu2 - t))/(t*t) + 0.5*(LogB2*(-B2 + mu2 - t))/(t*t)
        - 0.5*(2*phiB1tmu2 + deltB1tmu2*tmp232 + 4*(-B1 - mu2 + t)*((phiB1tmu2*(B1 + mu2 - t))/deltB1tmu2 + (mu2*tmp67)/(deltB1tmu2*t)))/mu2
        + 0.5*(2*phiB2tmu2 + deltB2tmu2*tmp236 + 4*(-B2 - mu2 + t)*((phiB2tmu2*(B2 + mu2 - t))/deltB2tmu2 + (mu2*tmp68)/(deltB2tmu2*t)))/mu2) - 0.25*tmp75/pow(t, 1.5));
    deriv->Dtt = deriv->Dtt + tmp9*(-((A0*(-1 + LogA0))/t) + (b*(-1 + Logb))/t + 2*tmp229 - (A0 - b - t)*(2/t - LogA0/t - Logb/t -0.5*(Logb*(A0 - b - t))/(t*t)
        - 0.5*(LogA0*(-A0 + b - t))/(t*t) - 0.5*((2*b*phiA0bt)/t + deltA0bt*tmp230 + 4*(-A0 - b + t)*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/b))
        - 4*cbe*hb*ht*mb*sbe*((0.5 - 2*Logt + (phiA0bt*(-A0 - b + t))/t - 0.5*(LogA0*Logb) + 0.5*(LogA0*Logt) + 0.5*(Logb*Logt) - 0.5*(Logb*(A0 - b - t))/t - 0.5*(LogA0*(-A0 + b - t))/t + 0.5*tmp210
        + 0.5*(deltA0bt*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/b)/mt + mt*(-2/t + LogA0/t + Logb/t
        + 0.5*(Logb*(A0 - b - t))/(t*t) + 0.5*(LogA0*(-A0 + b - t))/(t*t) + 0.5*((4*b*(Logb - Logt))/((1 - b/t)*(t*t)) + 8/t - (4*Logt)/t - (-2*b*Logb + 4*t)/(t*t) + (b - t)*tmp16 - 2*(-b + t)*tmp207)
        + 0.5*((2*b*phiA0bt)/t + deltA0bt*tmp230 + 4*(-A0 - b + t)*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/b)
        - 0.25*(-2*A0*LogA0 - 2*b*Logb - 2*Logt*t - 0.5*(Logb*Logt*(A0 - b - t)) - 0.5*(LogA0*Logt*(-A0 + b - t)) + 0.5*(deltA0bt*phiA0bt)/t - 0.5*(LogA0*Logb*(-A0 - b + t)) + 2.5*(A0 + b + t) + 0.5*tmp76)/pow(t, 1.5))
        + 0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*(cbe*hb*ht*sbe* (0.25*(s2b*tmp130)/pow(t, 1.5) - 0.5*(mb*tmp56)/pow(t, 1.5))
        - (cbe*cbe)*(hb*hb)*(0.125*(mb*s2b*s2t)/pow(t, 1.5) - 0.125*((1 + c2b)*s2t*Xb)/pow(t, 1.5)) - (ht*ht)*(sbe*sbe)*(0.125*(mb*s2b*s2t)/pow(t, 1.5) - 0.125*((1 - c2b)*s2t*Xt)/pow(t, 1.5))));
    deriv->Dtt =  deriv->Dtt + tmp89*(-(cbe*hb*ht*sbe*(0.25*(s2b*tmp156)/pow(t, 1.5) - 0.5*(mb*tmp56)/pow(t, 1.5)))- (hb*hb)*(sbe*sbe)*(0.125*(mb*s2b*s2t)/pow(t, 1.5)
        - 0.125*((1 + c2b)*s2t*Yb)/pow(t, 1.5)) - (cbe*cbe)*(ht*ht)*(0.125*(mb*s2b*s2t)/pow(t, 1.5) - 0.125*((1 - c2b)*s2t*Yt)/pow(t, 1.5)))
        + 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)* (cbe*hb*ht*sbe*(0.25*(s2b*tmp131)/pow(t, 1.5)
        - 0.5*(mb*tmp59)/pow(t, 1.5)) - (cbe*cbe)*(hb*hb)*(-(0.125*(mb*s2b*s2t)/pow(t, 1.5)) + 0.125*((1 + c2b)*s2t*Xb)/pow(t, 1.5))
        - (ht*ht)*(sbe*sbe)*(-(0.125*(mb*s2b*s2t)/pow(t, 1.5)) + 0.125*((1 - c2b)*s2t*Xt)/pow(t, 1.5)))) + 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1
        + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*(cbe*hb*ht*sbe*(-(0.25*(s2b*tmp130)/pow(t, 1.5)) - 0.5*(mb*tmp59)/pow(t, 1.5))
        - (cbe*cbe)*(hb*hb)*(-(0.125*(mb*s2b*s2t)/pow(t, 1.5)) - 0.125*((1 - c2b)*s2t*Xb)/pow(t, 1.5)) - (ht*ht)*(sbe*sbe)*(-(0.125*(mb*s2b*s2t)/pow(t, 1.5))
        - 0.125*((1 + c2b)*s2t*Xt)/pow(t, 1.5)))) +  0.5*((-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2
        + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*(cbe*hb*ht*sbe*(-(0.25*(s2b*tmp131)/pow(t, 1.5)) - 0.5*(mb*tmp56)/pow(t, 1.5))
        - (cbe*cbe)*(hb*hb)*(0.125*(mb*s2b*s2t)/pow(t, 1.5) + 0.125*((1 - c2b)*s2t*Xb)/pow(t, 1.5)) - (ht*ht)*(sbe*sbe)*(0.125*(mb*s2b*s2t)/pow(t, 1.5)
        + 0.125*((1 + c2b)*s2t*Xt)/pow(t, 1.5)))) - 0.25*((ht*ht)*(((cbe*cbe)*s2t*tmp114*Yt)/pow(t, 1.5) - ((cbe*cbe)*s2t*tmp93*Yt)/pow(t, 1.5)
        + 0.5*(s2t*(sbe*sbe)*tmp115*Xt)/pow(t, 1.5) - 0.5*(s2t*(sbe*sbe)*tmp94*Xt)/pow(t, 1.5)));
    deriv->Dtt = deriv->Dtt
        + tmp109*(-(cbe*hb*ht*sbe*(0.25*(s2b*tmp157)/pow(t, 1.5) - 0.5*(mb*tmp59)/pow(t, 1.5)))
        - (hb*hb)*(sbe*sbe)* (-(0.125*(mb*s2b*s2t)/pow(t, 1.5)) + 0.125*((1 + c2b)*s2t*Yb)/pow(t, 1.5))
        - (cbe*cbe)*(ht*ht)*(-(0.125*(mb*s2b*s2t)/pow(t, 1.5)) + 0.125*((1 - c2b)*s2t*Yt)/pow(t, 1.5)))
        + tmp88*(-(cbe*hb*ht*sbe*(-(0.25*(s2b*tmp156)/pow(t, 1.5)) - 0.5*(mb*tmp59)/pow(t, 1.5)))
        - (hb*hb)*(sbe*sbe)*(-(0.125*(mb*s2b*s2t)/pow(t, 1.5)) - 0.125*((1 - c2b)*s2t*Yb)/pow(t, 1.5))
        - (cbe*cbe)*(ht*ht)*(-(0.125*(mb*s2b*s2t)/pow(t, 1.5)) - 0.125*((1 + c2b)*s2t*Yt)/pow(t, 1.5)))
        + tmp108*(-(cbe*hb*ht*sbe*(-(0.25*(s2b*tmp157)/pow(t, 1.5)) - 0.5*(mb*tmp56)/pow(t, 1.5)))
        - (hb*hb)*(sbe*sbe)*(0.125*(mb*s2b*s2t)/pow(t, 1.5) + 0.125*((1 - c2b)*s2t*Yb)/pow(t, 1.5))
        - (cbe*cbe)*(ht*ht)*(0.125*(mb*s2b*s2t)/pow(t, 1.5) + 0.125*((1 + c2b)*s2t*Yt)/pow(t, 1.5)));
    deriv->Dc2tc2t =
        (b*(-1 + Logb)*(-1 + Logmu2)*mu2 - b*(-1 + Logb)*(-1 + LogT2)*T2 - (-1 + Logmu2)*(-1 + LogT2)*mu2*T2
        -  (-b - mu2 + T2)*tmp112)*(0.125*(hb*hb)/(c2t*c2t*c2t) - 0.125*(ht*ht)/(c2t*c2t*c2t))
        +  (b*(-1 + Logb)*(-1 + Logmu2)*mu2 - b*(-1 + Logb)*(-1 + LogT1)*T1 - (-1 + Logmu2)*(-1 + LogT1)*mu2*T1
        -  (-b - mu2 + T1)*tmp92)*(-(0.125*(hb*hb)/(c2t*c2t*c2t)) + 0.125*(ht*ht)/(c2t*c2t*c2t))
        + (ht*ht)*(0.0625*(B1*(1 + c2b)*(-1 + LogB1)*(-1 + LogT1)*T1)/(c2t*c2t*c2t)
        + 0.0625*(B2*(1 - c2b)*(-1 + LogB2)*(-1 + LogT1)*T1)/(c2t*c2t*c2t)
        + (cbe*cbe)*(0.125*(A0*(-1 + LogA0)*(-1 + LogT1)*T1)/(c2t*c2t*c2t)
        - 0.125*(A0*(-1 + LogA0)*(-1 + LogT2)*T2)/(c2t*c2t*c2t))
        - 0.0625*(B1*(1 + c2b)*(-1 + LogB1)*(-1 + LogT2)*T2)/(c2t*c2t*c2t)
        - 0.0625*(B2*(1 - c2b)*(-1 + LogB2)*(-1 + LogT2)*T2)/(c2t*c2t*c2t))
        + (hb*hb)*(-(0.0625*(B1*(1 - c2b)*(-1 + LogB1)*(-1 + LogT1)*T1)/(c2t*c2t*c2t))
        - 0.0625*(B2*(1 + c2b)*(-1 + LogB2)*(-1 + LogT1)*T1)/(c2t*c2t*c2t)
        + (sbe*sbe)*(-(0.125*(A0*(-1 + LogA0)*(-1 + LogT1)*T1)/(c2t*c2t*c2t))
        + 0.125*(A0*(-1 + LogA0)*(-1 + LogT2)*T2)/(c2t*c2t*c2t))
        + 0.0625*(B1*(1 - c2b)*(-1 + LogB1)*(-1 + LogT2)*T2)/(c2t*c2t*c2t)
        + 0.0625*(B2*(1 + c2b)*(-1 + LogB2)*(-1 + LogT2)*T2)/(c2t*c2t*c2t)) + 0.5*(hb*ht*mb*mu*tmp113)/(s2t*s2t*s2t)
        + 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2)
        - 2*(-B2 + T2)*tmp173)*(-((cbe*cbe)*(hb*hb)*(0.0625*(b*(1 - c2b))/(c2t*c2t*c2t) - 0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        - 0.0625*((1 + c2b)*t)/(c2t*c2t*c2t) - 0.125*(mb*s2b*Xb)/(c2t*c2t*c2t)
        + 0.125*((1 + c2b)*mt*Xb)/(s2t*s2t*s2t) + 0.0625*((1 + c2b)*(Xb*Xb))/(c2t*c2t*c2t)))
        + cbe*hb*ht*sbe*(-(mt*s2b*tmp25) + 2*mb*mt*tmp52 - 0.125*(s2b*(b + t))/(s2t*s2t*s2t)
        + 0.25*(mb*tmp128)/(s2t*s2t*s2t) - 0.125*(s2b*Xb*Xt)/(s2t*s2t*s2t))
        - (ht*ht)*(sbe*sbe)*(-(0.0625*(b*(1 + c2b))/(c2t*c2t*c2t)) - 0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        + 0.0625*((1 - c2b)*t)/(c2t*c2t*c2t) + 0.125*(mb*s2b*Xt)/(c2t*c2t*c2t)
        + 0.125*((1 - c2b)*mt*Xt)/(s2t*s2t*s2t) - 0.0625*((1 - c2b)*(Xt*Xt))/(c2t*c2t*c2t))));
    deriv->Dc2tc2t = deriv->Dc2tc2t + 0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*(-((cbe*cbe)*(hb*hb)*(-(0.0625*(b*(1 - c2b))/(c2t*c2t*c2t))
        + 0.125*(mb*mt*s2b)/(s2t*s2t*s2t) + 0.0625*((1 + c2b)*t)/(c2t*c2t*c2t) + 0.125*(mb*s2b*Xb)/(c2t*c2t*c2t) - 0.125*((1 + c2b)*mt*Xb)/(s2t*s2t*s2t) - 0.0625*((1 + c2b)*(Xb*Xb))/(c2t*c2t*c2t)))
        + cbe*hb*ht*sbe*(-(mt*s2b*tmp26) + 2*mb*mt*tmp53 + 0.125*(s2b*(b + t))/(s2t*s2t*s2t) - 0.25*(mb*tmp128)/(s2t*s2t*s2t) + 0.125*(s2b*Xb*Xt)/(s2t*s2t*s2t))
        - (ht*ht)*(sbe*sbe)*(0.0625*(b*(1 + c2b))/(c2t*c2t*c2t) + 0.125*(mb*mt*s2b)/(s2t*s2t*s2t) - 0.0625*((1 - c2b)*t)/(c2t*c2t*c2t) - 0.125*(mb*s2b*Xt)/(c2t*c2t*c2t)
        - 0.125*((1 - c2b)*mt*Xt)/(s2t*s2t*s2t) + 0.0625*((1 - c2b)*(Xt*Xt))/(c2t*c2t*c2t)))) + 0.5*((-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2)
        - 2*(-B1 + T2)*tmp172)*(-((cbe*cbe)*(hb*hb)*(0.0625*(b*(1 + c2b))/(c2t*c2t*c2t) + 0.125*(mb*mt*s2b)/(s2t*s2t*s2t) - 0.0625*((1 - c2b)*t)/(c2t*c2t*c2t) + 0.125*(mb*s2b*Xb)/(c2t*c2t*c2t)
        + 0.125*((1 - c2b)*mt*Xb)/(s2t*s2t*s2t) + 0.0625*((1 - c2b)*(Xb*Xb))/(c2t*c2t*c2t))) + cbe*hb*ht*sbe*(mt*s2b*tmp25 + 2*mb*mt*tmp53 + 0.125*(s2b*(b + t))/(s2t*s2t*s2t)
        + 0.25*(mb*tmp129)/(s2t*s2t*s2t) + 0.125*(s2b*Xb*Xt)/(s2t*s2t*s2t)) - (ht*ht)*(sbe*sbe)*(-(0.0625*(b*(1 - c2b))/(c2t*c2t*c2t)) + 0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        + 0.0625*((1 + c2b)*t)/(c2t*c2t*c2t) - 0.125*(mb*s2b*Xt)/(c2t*c2t*c2t) + 0.125*((1 + c2b)*mt*Xt)/(s2t*s2t*s2t) - 0.0625*((1 + c2b)*(Xt*Xt))/(c2t*c2t*c2t))));
    deriv->Dc2tc2t = deriv->Dc2tc2t
        + tmp109*(-((hb*hb)*(sbe*sbe)*(0.0625*(b*(1 - c2b))/(c2t*c2t*c2t) - 0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        - 0.0625*((1 + c2b)*t)/(c2t*c2t*c2t) - 0.125*(mb*s2b*Yb)/(c2t*c2t*c2t)
        + 0.125*((1 + c2b)*mt*Yb)/(s2t*s2t*s2t) + 0.0625*((1 + c2b)*(Yb*Yb))/(c2t*c2t*c2t)))
        - cbe*hb*ht*sbe*(-(mt*s2b*tmp41) + 2*mb*mt*tmp52 - 0.125*(s2b*(b + t))/(s2t*s2t*s2t) + 0.25*(mb*tmp154)/(s2t*s2t*s2t)
        - 0.125*(s2b*Yb*Yt)/(s2t*s2t*s2t))- (cbe*cbe)*(ht*ht)*(-(0.0625*(b*(1 + c2b))/(c2t*c2t*c2t)) - 0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        + 0.0625*((1 - c2b)*t)/(c2t*c2t*c2t) + 0.125*(mb*s2b*Yt)/(c2t*c2t*c2t)
        + 0.125*((1 - c2b)*mt*Yt)/(s2t*s2t*s2t) - 0.0625*((1 - c2b)*(Yt*Yt))/(c2t*c2t*c2t)))
        - 0.25*((ht*ht)*(((cbe*cbe)*mt*tmp114*Yt)/(s2t*s2t*s2t) - ((cbe*cbe)*mt*tmp93*Yt)/(s2t*s2t*s2t)
        + 0.5*(mt*(sbe*sbe)*tmp115*Xt)/(s2t*s2t*s2t) - 0.5*(mt*(sbe*sbe)*tmp94*Xt)/(s2t*s2t*s2t)))
        + 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1)
        - 2*(-B1 + T1)*tmp169)*(-((cbe*cbe)*(hb*hb)*(-(0.0625*(b*(1 + c2b))/(c2t*c2t*c2t)) - 0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        + 0.0625*((1 - c2b)*t)/(c2t*c2t*c2t) - 0.125*(mb*s2b*Xb)/(c2t*c2t*c2t)
        - 0.125*((1 - c2b)*mt*Xb)/(s2t*s2t*s2t) - 0.0625*((1 - c2b)*(Xb*Xb))/(c2t*c2t*c2t)))
        + cbe*hb*ht*sbe*(mt*s2b*tmp26 + 2*mb*mt*tmp52
        - 0.125*(s2b*(b + t))/(s2t*s2t*s2t) - 0.25*(mb*tmp129)/(s2t*s2t*s2t) - 0.125*(s2b*Xb*Xt)/(s2t*s2t*s2t))
        - (ht*ht)*(sbe*sbe)*(0.0625*(b*(1 - c2b))/(c2t*c2t*c2t) - 0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        - 0.0625*((1 + c2b)*t)/(c2t*c2t*c2t) + 0.125*(mb*s2b*Xt)/(c2t*c2t*c2t)
        - 0.125*((1 + c2b)*mt*Xt)/(s2t*s2t*s2t) + 0.0625*((1 + c2b)*(Xt*Xt))/(c2t*c2t*c2t))));
    deriv->Dc2tc2t = deriv->Dc2tc2t +  tmp89*(-((hb*hb)*(sbe*sbe)* (-(0.0625*(b*(1 - c2b))/(c2t*c2t*c2t)) + 0.125*(mb*mt*s2b)/(s2t*s2t*s2t) + 0.0625*((1 + c2b)*t)/(c2t*c2t*c2t) + 0.125*(mb*s2b*Yb)/(c2t*c2t*c2t)
        - 0.125*((1 + c2b)*mt*Yb)/(s2t*s2t*s2t) - 0.0625*((1 + c2b)*(Yb*Yb))/(c2t*c2t*c2t))) - cbe*hb*ht*sbe*(-(mt*s2b*tmp42) + 2*mb*mt*tmp53 + 0.125*(s2b*(b + t))/(s2t*s2t*s2t)
        - 0.25*(mb*tmp154)/(s2t*s2t*s2t) + 0.125*(s2b*Yb*Yt)/(s2t*s2t*s2t))- (cbe*cbe)*(ht*ht)*(0.0625*(b*(1 + c2b))/(c2t*c2t*c2t) +  0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        - 0.0625*((1 - c2b)*t)/(c2t*c2t*c2t) - 0.125*(mb*s2b*Yt)/(c2t*c2t*c2t) - 0.125*((1 - c2b)*mt*Yt)/(s2t*s2t*s2t) + 0.0625*((1 - c2b)*(Yt*Yt))/(c2t*c2t*c2t)))
        + tmp108*(-((hb*hb)*(sbe*sbe)*(0.0625*(b*(1 + c2b))/(c2t*c2t*c2t) + 0.125*(mb*mt*s2b)/(s2t*s2t*s2t) - 0.0625*((1 - c2b)*t)/(c2t*c2t*c2t) + 0.125*(mb*s2b*Yb)/(c2t*c2t*c2t)
        + 0.125*((1 - c2b)*mt*Yb)/(s2t*s2t*s2t) + 0.0625*((1 - c2b)*(Yb*Yb))/(c2t*c2t*c2t))) - cbe*hb*ht*sbe*(mt*s2b*tmp41 + 2*mb*mt*tmp53 + 0.125*(s2b*(b + t))/(s2t*s2t*s2t)
        + 0.25*(mb*tmp155)/(s2t*s2t*s2t) + 0.125*(s2b*Yb*Yt)/(s2t*s2t*s2t))- (cbe*cbe)*(ht*ht)*(-(0.0625*(b*(1 - c2b))/(c2t*c2t*c2t)) + 0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        + 0.0625*((1 + c2b)*t)/(c2t*c2t*c2t) - 0.125*(mb*s2b*Yt)/(c2t*c2t*c2t) + 0.125*((1 + c2b)*mt*Yt)/(s2t*s2t*s2t) - 0.0625*((1 + c2b)*(Yt*Yt))/(c2t*c2t*c2t)))
        + tmp88*(-((hb*hb)*(sbe*sbe)*(-(0.0625*(b*(1 + c2b))/(c2t*c2t*c2t)) - 0.125*(mb*mt*s2b)/(s2t*s2t*s2t) + 0.0625*((1 - c2b)*t)/(c2t*c2t*c2t) - 0.125*(mb*s2b*Yb)/(c2t*c2t*c2t)
        - 0.125*((1 - c2b)*mt*Yb)/(s2t*s2t*s2t) - 0.0625*((1 - c2b)*(Yb*Yb))/(c2t*c2t*c2t))) - cbe*hb*ht*sbe*(mt*s2b*tmp42 + 2*mb*mt*tmp52
        - 0.125*(s2b*(b + t))/(s2t*s2t*s2t) - 0.25*(mb*tmp155)/(s2t*s2t*s2t) - 0.125*(s2b*Yb*Yt)/(s2t*s2t*s2t))-(cbe*cbe)*(ht*ht)*(0.0625*(b*(1 - c2b))/(c2t*c2t*c2t) - 0.125*(mb*mt*s2b)/(s2t*s2t*s2t)
        - 0.0625*((1 + c2b)*t)/(c2t*c2t*c2t) + 0.125*(mb*s2b*Yt)/(c2t*c2t*c2t) - 0.125*((1 + c2b)*mt*Yt)/(s2t*s2t*s2t) + 0.0625*((1 + c2b)*(Yt*Yt))/(c2t*c2t*c2t)));
    deriv->DT1t = -(tmp192*tmp238) - tmp191*tmp239 - 0.5*(tmp184*tmp213) - 0.5*(tmp183*tmp214) + (ht*ht)*(1 - 3*Logt + Logmu2*Logt
        - (-1 + Logt)*(-1 + LogT1) + LogT1 - Logmu2*LogT1 + (phimu2tT1*(-mu2 + t - T1))/T1 - (phimu2tT1*(-mu2 - t + T1))/T1
        - 0.5*(LogT1*(mu2 - t - T1))/t + 0.5*(Logt*(mu2 - t - T1))/T1 + 0.5*(Logmu2*(-mu2 + t - T1))/T1 - 0.5*(Logmu2*(-mu2 - t + T1))/t
        - 0.5*(deltmu2tT1*((mu2*phimu2tT1*(mu2 + t - T1))/(deltmu2tT1*T1) + (mu2*tmp84)/(deltmu2tT1*T1)))/mu2
        + 0.5*(deltmu2tT1*((mu2*phimu2tT1*(mu2 - t + T1))/(deltmu2tT1*T1) + (mu2*tmp91)/(deltmu2tT1*t)))/mu2
        - (-mu2 - t + T1)*(phimu2tT1/T1 - ((-mu2 + t - T1)*((mu2*phimu2tT1*(mu2 + t - T1))/(deltmu2tT1*T1) + (mu2*tmp84)/(deltmu2tT1*T1)))/mu2
        - ((-mu2 - t + T1)*((mu2*phimu2tT1*(mu2 - t + T1))/(deltmu2tT1*T1) + (mu2*tmp91)/(deltmu2tT1*t)))/mu2
        + 0.5*Logmu2/t - 0.5*LogT1/t + 0.5*Logmu2/T1 - 0.5*Logt/T1 + 0.5*(mu2 - t - T1)/(t*T1)
        - 0.5*(deltmu2tT1*((mu2*phimu2tT1)/(deltmu2tT1*T1) - (2*mu2*phimu2tT1*(-mu2 + t - T1)*(mu2 + t - T1))/((deltmu2tT1*deltmu2tT1)*T1)
        + (mu2*(Logmu2 - Logt - (-mu2 + t)/t - T1/t))/(deltmu2tT1*T1) - (2*mu2*(-mu2 + t - T1)*tmp84)/((deltmu2tT1*deltmu2tT1)*T1)
        + ((mu2 + t - T1)*((mu2*phimu2tT1*(mu2 - t + T1))/(deltmu2tT1*T1) + (mu2*tmp91)/(deltmu2tT1*t)))/deltmu2tT1))/mu2)) -
        0.25*((ht*ht)*((cbe*cbe)*(4 + (2*s2t*Yt)/mt)*(-1 + 4*LogT1 - (LogT1*LogT1) - (A0*LogA0)/T1 + (2*A0*phiA0T1T1)/T1 + (LogT1*(A0 - 2*T1))/T1 + 0.5*(deltA0T1T1*phiA0T1T1)/(T1*T1) -
        0.5*(deltA0T1T1*((A0*phiA0T1T1)/deltA0T1T1 + (phiA0T1T1*tmp178)/deltA0T1T1 + tmp80/deltA0T1T1 + tmp87/deltA0T1T1))/T1) + 0.5*((sbe*sbe)*tmp95*(4 + (2*s2t*Xt)/mt))));
    deriv->DT2t = - (tmp196*tmp222) - tmp195*tmp223 + (ht*ht)*(1 - 3*Logt + Logmu2*Logt - (-1 + Logt)*(-1 + LogT2) + LogT2 - Logmu2*LogT2 + (phimu2tT2*(-mu2 + t - T2))/T2 - (phimu2tT2*(-mu2 - t + T2))/T2
        - 0.5*(LogT2*(mu2 - t - T2))/t + 0.5*(Logt*(mu2 - t - T2))/T2 + 0.5*(Logmu2*(-mu2 + t - T2))/T2 - 0.5*(Logmu2*(-mu2 - t + T2))/t - 0.5*(deltmu2tT2*((mu2*phimu2tT2*(mu2 + t - T2))/(deltmu2tT2*T2)
        + (mu2*tmp103)/(deltmu2tT2*T2)))/mu2 + 0.5*(deltmu2tT2*((mu2*phimu2tT2*(mu2 - t + T2))/(deltmu2tT2*T2) + (mu2*tmp111)/(deltmu2tT2*t)))/mu2
        - (-mu2 - t + T2)*(phimu2tT2/T2 - ((-mu2 + t - T2)*((mu2*phimu2tT2*(mu2 + t - T2))/(deltmu2tT2*T2) + (mu2*tmp103)/(deltmu2tT2*T2)))/mu2
        - ((-mu2 - t + T2)*((mu2*phimu2tT2*(mu2 - t + T2))/(deltmu2tT2*T2) + (mu2*tmp111)/(deltmu2tT2*t)))/mu2
        + 0.5*Logmu2/t - 0.5*LogT2/t + 0.5*Logmu2/T2 - 0.5*Logt/T2 + 0.5*(mu2 - t - T2)/(t*T2) - 0.5*(deltmu2tT2*((mu2*phimu2tT2)/(deltmu2tT2*T2)
        - (2*mu2*phimu2tT2*(-mu2 + t - T2)*(mu2 + t - T2))/((deltmu2tT2*deltmu2tT2)*T2) +  (mu2*(Logmu2 - Logt - (-mu2 + t)/t - T2/t))/(deltmu2tT2*T2)
        - (2*mu2*(-mu2 + t - T2)*tmp103)/((deltmu2tT2*deltmu2tT2)*T2) + ((mu2 + t - T2)*((mu2*phimu2tT2*(mu2 - t + T2))/(deltmu2tT2*T2) + (mu2*tmp111)/(deltmu2tT2*t)))/deltmu2tT2))/mu2))
        - 0.5*(tmp188*tmp217) - 0.5*(tmp187*tmp218) - 0.25*((ht*ht)*((cbe*cbe)*(4 - (2*s2t*Yt)/mt)*(-1 + 4*LogT2 - (LogT2*LogT2) - (A0*LogA0)/T2 + (2*A0*phiA0T2T2)/T2 + (LogT2*(A0 - 2*T2))/T2
        + 0.5*(deltA0T2T2*phiA0T2T2)/(T2*T2) - 0.5*(deltA0T2T2*((A0*phiA0T2T2)/deltA0T2T2 + tmp107/deltA0T2T2 + (phiA0T2T2*tmp182)/deltA0T2T2 + tmp99/deltA0T2T2))/T2)
        + 0.5*((sbe*sbe)*tmp116*(4 - (2*s2t*Xt)/mt))));
    deriv->DT1T2 = (ht*ht)*((c2t*c2t) + (-1 + LogT1)*tmp8 + (-1 + LogT2)*tmp8 + (-1 + LogT1)*(-1 + LogT2)*tmp8 - 0.5*((-1 + Nc)*(s2t*s2t))) - 0.25*((ht*ht)*((1 + (c2t*c2t))*(sbe*sbe)*((2*LogT1)/T1
        + (-2 - 2*LogT2)/T1 + (2*(-LogT1 + LogT2)*(T1 - T2)*T2)/((T1*T1*T1)*((1 - T2/T1)*(1 - T2/T1))) - (2*(-LogT1 + LogT2))/(T1*(1 - T2/T1)) + (2*(T1 - T2))/((T1*T1)*(1 - T2/T1))
        + (2*(-LogT1 + LogT2)*(T1 - T2))/((T1*T1)*(1 - T2/T1)) - (2*(-LogT1 + LogT2)*T2)/((T1*T1)*(1 - T2/T1)))*(Xt*Xt) + 2*(1 + (c2t*c2t))*(cbe*cbe)*(Yt*Yt)*((phiA0T1T2*(-A0 + T1 - T2))/(T2*T2)
        + phiA0T1T2/T2 - ((-A0 + T1 - T2)*(tmp104/deltA0T1T2 + (phiA0T1T2*tmp179)/deltA0T1T2))/T2 - ((-A0 - T1 + T2)*((phiA0T1T2*(A0 - T1 + T2))/deltA0T1T2 + (T2*tmp96)/(deltA0T1T2*T1)))/T2
        + 0.5*LogA0/T1 - 0.5*LogT2/T1 + 0.5*LogA0/T2 - 0.5*LogT1/T2 + 0.5*(A0 - T1 - T2)/(T1*T2) + 0.5*(deltA0T1T2*((phiA0T1T2*(A0 - T1 + T2))/deltA0T1T2 + (T2*tmp96)/(deltA0T1T2*T1)))/(T2*T2)
        - 0.5*(deltA0T1T2*(phiA0T1T2/deltA0T1T2 + ((LogA0 - LogT2 - T1/T2 + (A0 - T2)/T2)*T2)/(deltA0T1T2*T1) - (2*phiA0T1T2*(-A0 - T1 + T2)*(A0 - T1 + T2))/(deltA0T1T2*deltA0T1T2)
        + ((A0 - T1 + T2)*(tmp104/deltA0T1T2 + (phiA0T1T2*tmp179)/deltA0T1T2))/deltA0T1T2 + tmp96/(deltA0T1T2*T1) -(2*T2*(-A0 - T1 + T2)*tmp96)/((deltA0T1T2*deltA0T1T2)*T1)))/T2)));
    deriv->Dtc2t =
        -(0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1
        +  LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*(-(cbe*hb*ht*sbe*((mb*tmp54)/mt + 0.25*s2b/s2t - 0.5*(s2b*tmp27)/mt))
        + (cbe*cbe)*(hb*hb)*(-(0.125*(1 + c2b)/c2t) + 0.125*(mb*s2b)/(mt*s2t) - 0.125*((1 + c2b)*Xb)/(mt*s2t))
        + (ht*ht)*(sbe*sbe)*(0.125*(1 - c2b)/c2t + 0.125*(mb*s2b)/(mt*s2t) - 0.125*((1 - c2b)*Xt)/(mt*s2t)))))
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2
        + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*(-(cbe*hb*ht*sbe*((mb*tmp55)/mt - 0.25*s2b/s2t - 0.5*(s2b*tmp28)/mt))
        + (cbe*cbe)*(hb*hb)*(0.125*(1 + c2b)/c2t - 0.125*(mb*s2b)/(mt*s2t) + 0.125*((1 + c2b)*Xb)/(mt*s2t))
        + (ht*ht)*(sbe*sbe)*(-(0.125*(1 - c2b)/c2t) - 0.125*(mb*s2b)/(mt*s2t) + 0.125*((1 - c2b)*Xt)/(mt*s2t))))
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1
        + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*(-(cbe*hb*ht*sbe*((mb*tmp55)/mt - 0.25*s2b/s2t + 0.5*(s2b*tmp27)/mt))
        + (cbe*cbe)*(hb*hb)*(-(0.125*(1 - c2b)/c2t) - 0.125*(mb*s2b)/(mt*s2t) - 0.125*((1 - c2b)*Xb)/(mt*s2t))
        + (ht*ht)*(sbe*sbe)*(0.125*(1 + c2b)/c2t - 0.125*(mb*s2b)/(mt*s2t) - 0.125*((1 + c2b)*Xt)/(mt*s2t))))
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2
        + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*(-(cbe*hb*ht*sbe*((mb*tmp54)/mt + 0.25*s2b/s2t + 0.5*(s2b*tmp28)/mt))
        + (cbe*cbe)*(hb*hb)*(0.125*(1 - c2b)/c2t + 0.125*(mb*s2b)/(mt*s2t) +0.125*((1 - c2b)*Xb)/(mt*s2t))
        + (ht*ht)*(sbe*sbe)*(-(0.125*(1 + c2b)/c2t) + 0.125*(mb*s2b)/(mt*s2t) + 0.125*((1 + c2b)*Xt)/(mt*s2t))));
    deriv->Dtc2t = deriv->Dtc2t
        - tmp89*(cbe*hb*ht*sbe*((mb*tmp54)/mt + 0.25*s2b/s2t - 0.5*(s2b*tmp43)/mt)
        + (hb*hb)*(sbe*sbe)*(-(0.125*(1 + c2b)/c2t) + 0.125*(mb*s2b)/(mt*s2t) - 0.125*((1 + c2b)*Yb)/(mt*s2t))
        + (cbe*cbe)*(ht*ht)*(0.125*(1 - c2b)/c2t + 0.125*(mb*s2b)/(mt*s2t) - 0.125*((1 - c2b)*Yt)/(mt*s2t)))
        - tmp109*(cbe*hb*ht*sbe*((mb*tmp55)/mt - 0.25*s2b/s2t - 0.5*(s2b*tmp44)/mt)
        + (hb*hb)*(sbe*sbe)*(0.125*(1 + c2b)/c2t - 0.125*(mb*s2b)/(mt*s2t) + 0.125*((1 + c2b)*Yb)/(mt*s2t))
        + (cbe*cbe)*(ht*ht)*(-(0.125*(1 - c2b)/c2t) - 0.125*(mb*s2b)/(mt*s2t) + 0.125*((1 - c2b)*Yt)/(mt*s2t)))
        - tmp88*(cbe*hb*ht*sbe*((mb*tmp55)/mt - 0.25*s2b/s2t + 0.5*(s2b*tmp43)/mt)
        + (hb*hb)*(sbe*sbe)*(-(0.125*(1 - c2b)/c2t) - 0.125*(mb*s2b)/(mt*s2t) - 0.125*((1 - c2b)*Yb)/(mt*s2t))
        + (cbe*cbe)*(ht*ht)*(0.125*(1 + c2b)/c2t - 0.125*(mb*s2b)/(mt*s2t) - 0.125*((1 + c2b)*Yt)/(mt*s2t)))
        - tmp108*(cbe*hb*ht*sbe*((mb*tmp54)/mt + 0.25*s2b/s2t + 0.5*(s2b*tmp44)/mt)
        + (hb*hb)*(sbe*sbe)*(0.125*(1 - c2b)/c2t + 0.125*(mb*s2b)/(mt*s2t) + 0.125*((1 - c2b)*Yb)/(mt*s2t))
        + (cbe*cbe)*(ht*ht)*(-(0.125*(1 + c2b)/c2t) + 0.125*(mb*s2b)/(mt*s2t) + 0.125*((1 + c2b)*Yt)/(mt*s2t)))
        - 0.25*((ht*ht)*(((cbe*cbe)*tmp114*Yt)/(mt*s2t) - ((cbe*cbe)*tmp93*Yt)/(mt*s2t) + 0.5*((sbe*sbe)*tmp115*Xt)/(mt*s2t) - 0.5*((sbe*sbe)*tmp94*Xt)/(mt*s2t)));
    deriv->DT1c2t =
        - (tmp204*tmp238) - tmp203*tmp239 + (hb*ht*mb*mu*tmp240)/s2t + (hb*hb)*(0.125*(B1*(1 - c2b)*(-1 + LogB1))/c2t + 0.125*(B2*(1 + c2b)*(-1 + LogB2))/c2t
        + (sbe*sbe)*(0.25*(A0*(-1 + LogA0))/c2t + 0.25*(A0*(-1 + LogA0)*(-1 + LogT1))/c2t) + 0.125*(B1*(1 - c2b)*(-1 + LogB1)*(-1 + LogT1))/c2t
        + 0.125*(B2*(1 + c2b)*(-1 + LogB2)*(-1 + LogT1))/c2t) + tmp6*(-(b*(-1 + Logb)) - 2*b*Logb - b*(-1 + Logb)*(-1 + LogT1) - (-1 + Logmu2)*mu2 - 2*Logmu2*mu2
        - (-1 + Logmu2)*(-1 + LogT1)*mu2 - 2*LogT1*T1 - (-b - mu2 + T1)*tmp240 + 0.5*(deltT1bmu2*phiT1bmu2)/mu2 - 0.5*(Logmu2*LogT1*(b - mu2 - T1))
        - 0.5*(Logb*LogT1*(-b + mu2 - T1)) - 0.5*(Logb*Logmu2*(-b - mu2 + T1)) + 2.5*(b + mu2 + T1)) - 0.5*(tmp200*tmp213) - 0.5*(tmp199*tmp214)
        + (ht*ht)*(-(0.125*(B1*(1 + c2b)*(-1 + LogB1))/c2t) - 0.125*(B2*(1 - c2b)*(-1 + LogB2))/c2t + (cbe*cbe)*(-(0.25*(A0*(-1 + LogA0))/c2t) - 0.25*(A0*(-1 + LogA0)*(-1 + LogT1))/c2t)
        - 0.125*(B1*(1 + c2b)*(-1 + LogB1)*(-1 + LogT1))/c2t - 0.125*(B2*(1 - c2b)*(-1 + LogB2)*(-1 + LogT1))/c2t + (-1 + LogT2)*T2*(1 + 0.5*(-1 + Nc))
        + (-1 + LogT1)*(-1 + LogT2)*T2*(1 + 0.5*(-1 + Nc)) - 0.25*((1 + Nc)*tmp79)) - 0.25*((ht*ht)*((sbe*sbe)*tmp220*(Xt*Xt) + 2*(cbe*cbe)*tmp221*(Yt*Yt)
        + (cbe*cbe)*tmp46*(-1 + 4*LogT1 - (LogT1*LogT1) - (A0*LogA0)/T1 + (2*A0*phiA0T1T1)/T1 + (LogT1*(A0 - 2*T1))/T1
        + 0.5*(deltA0T1T1*phiA0T1T1)/(T1*T1) - 0.5*(deltA0T1T1*((A0*phiA0T1T1)/deltA0T1T1 + (phiA0T1T1*tmp178)/deltA0T1T1 + tmp80/deltA0T1T1 + tmp87/deltA0T1T1))/T1)
        + 0.5*((sbe*sbe)*tmp30*tmp95)));
    deriv->DT2c2t = -(tmp206*tmp222) - tmp205*tmp223 + (hb*ht*mb*mu*tmp225)/s2t + (hb*hb)*(-(0.125*(B1*(1 - c2b)*(-1 + LogB1))/c2t)
        - 0.125*(B2*(1 + c2b)*(-1 + LogB2))/c2t + (sbe*sbe)*(-(0.25*(A0*(-1 + LogA0))/c2t) - 0.25*(A0*(-1 + LogA0)*(-1 + LogT2))/c2t)
        - 0.125*(B1*(1 - c2b)*(-1 + LogB1)*(-1 + LogT2))/c2t - 0.125*(B2*(1 + c2b)*(-1 + LogB2)*(-1 + LogT2))/c2t) +  tmp7*(-(b*(-1 + Logb)) - 2*b*Logb
        - b*(-1 + Logb)*(-1 + LogT2) - (-1 + Logmu2)*mu2 - 2*Logmu2*mu2 - (-1 + Logmu2)*(-1 + LogT2)*mu2 - 2*LogT2*T2 - (-b - mu2 + T2)*tmp224
        + 0.5*(deltT2bmu2*phiT2bmu2)/mu2 - 0.5*(Logmu2*LogT2*(b - mu2 - T2)) - 0.5*(Logb*LogT2*(-b + mu2 - T2)) - 0.5*(Logb*Logmu2*(-b - mu2 + T2)) + 2.5*(b + mu2 + T2))
        - 0.5*(tmp202*tmp217) - 0.5*(tmp201*tmp218) + (ht*ht)*(0.125*(B1*(1 + c2b)*(-1 + LogB1))/c2t + 0.125*(B2*(1 - c2b)*(-1 + LogB2))/c2t
        + (cbe*cbe)*(0.25*(A0*(-1 + LogA0))/c2t + 0.25*(A0*(-1 + LogA0)*(-1 + LogT2))/c2t) + 0.125*(B1*(1 + c2b)*(-1 + LogB1)*(-1 + LogT2))/c2t
        + 0.125*(B2*(1 - c2b)*(-1 + LogB2)*(-1 + LogT2))/c2t + (-1 + LogT1)*T1*(1 + 0.5*(-1 + Nc)) + (-1 + LogT1)*(-1 + LogT2)*T1*(1 + 0.5*(-1 + Nc))
        - 0.25*((1 + Nc)*tmp98)) - 0.25*((ht*ht)*((sbe*sbe)*tmp219*(Xt*Xt) + 2*(cbe*cbe)*(Yt*Yt)*(-0.5 + 2*LogT2 - (phiA0T1T2*(-A0 - T1 + T2))/T2
        + 0.5*(LogA0*LogT1) - 0.5*(LogA0*LogT2) - 0.5*(LogT1*LogT2) + 0.5*(deltA0T1T2*phiA0T1T2)/(T2*T2) + 0.5*(LogT1*(A0 - T1 - T2))/T2
        + 0.5*(LogA0*(-A0 + T1 - T2))/T2 - 0.5*(deltA0T1T2*(tmp104/deltA0T1T2 + (phiA0T1T2*tmp179)/deltA0T1T2))/T2) + 0.5*((sbe*sbe)*tmp116*tmp31)
        + (cbe*cbe)*tmp47*(-1 + 4*LogT2 - (LogT2*LogT2) - (A0*LogA0)/T2 + (2*A0*phiA0T2T2)/T2 + (LogT2*(A0 - 2*T2))/T2 + 0.5*(deltA0T2T2*phiA0T2T2)/(T2*T2)
        - 0.5*(deltA0T2T2*((A0*phiA0T2T2)/deltA0T2T2 + tmp107/deltA0T2T2 + (phiA0T2T2*tmp182)/deltA0T2T2 + tmp99/deltA0T2T2))/T2)));
    deriv->Dtb = tmp10*(-1 + Logb + (-1 + Logb)*(-1 + Logt) + Logt + 0.5*((b + t)*tmp208) + 0.5*tmp209 + 0.5*tmp210)- tmp108*(-(0.125*((cbe*cbe)*(ht*ht)*s2b*s2t)/(mb*mt))
        - 0.125*((hb*hb)*s2b*s2t*(sbe*sbe))/(mb*mt) + 0.5*(cbe*hb*ht*sbe*tmp56)/(mb*mt)) - tmp109*(0.125*((cbe*cbe)*(ht*ht)*s2b*s2t)/(mb*mt)
        + 0.125*((hb*hb)*s2b*s2t*(sbe*sbe))/(mb*mt) + 0.5*(cbe*hb*ht*sbe*tmp59)/(mb*mt)) - (2*cbe*hb*ht*mt*sbe*(0.5 - 2*Logt + (phiA0bt*(-A0 - b + t))/t
        - 0.5*(LogA0*Logb) + 0.5*(LogA0*Logt) +  0.5*(Logb*Logt) - 0.5*(Logb*(A0 - b - t))/t - 0.5*(LogA0*(-A0 + b - t))/t + 0.5*tmp210
        + 0.5*(deltA0bt*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/b))/mb - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1
        + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*(-(0.125*((cbe*cbe)*(hb*hb)*s2b*s2t)/(mb*mt)) - 0.125*((ht*ht)*s2b*s2t*(sbe*sbe))/(mb*mt)
        - 0.5*(cbe*hb*ht*sbe*tmp56)/(mb*mt))) - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2)
        - 2*(-B1 + T2)*tmp172)*(-(0.125*((cbe*cbe)*(hb*hb)*s2b*s2t)/(mb*mt)) - 0.125*((ht*ht)*s2b*s2t*(sbe*sbe))/(mb*mt) - 0.5*(cbe*hb*ht*sbe*tmp56)/(mb*mt)))
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*(0.125*((cbe*cbe)*(hb*hb)*s2b*s2t)/(mb*mt)
        + 0.125*((ht*ht)*s2b*s2t*(sbe*sbe))/(mb*mt) - 0.5*(cbe*hb*ht*sbe*tmp59)/(mb*mt))) - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2
        + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*(0.125*((cbe*cbe)*(hb*hb)*s2b*s2t)/(mb*mt) + 0.125*((ht*ht)*s2b*s2t*(sbe*sbe))/(mb*mt)
        - 0.5*(cbe*hb*ht*sbe*tmp59)/(mb*mt)));
    deriv->Dtb = deriv->Dtb - tmp89*(-(0.125*((cbe*cbe)*(ht*ht)*s2b*s2t)/(mb*mt)) - 0.125*((hb*hb)*s2b*s2t*(sbe*sbe))/(mb*mt) + 0.5*(cbe*hb*ht*sbe*tmp56)/(mb*mt))
        - tmp88*(0.125*((cbe*cbe)*(ht*ht)*s2b*s2t)/(mb*mt) + 0.125*((hb*hb)*s2b*s2t*(sbe*sbe))/(mb*mt) + 0.5*(cbe*hb*ht*sbe*tmp59)/(mb*mt))
        - (2*cbe*hb*ht*mb*sbe*(0.5 - 2*Logb + (phiA0bt*(-A0 + b - t))/t + 0.5*(LogA0*Logb) - 0.5*(LogA0*Logt) +0.5*(Logb*Logt) - 0.5*(Logt*(A0 - b - t))/b
        - 0.5*(deltA0bt*phiA0bt)/(b*t) - 0.5*(LogA0*(-A0 - b + t))/b + 0.5*tmp209 + 0.5*(deltA0bt*((b*phiA0bt*tmp174)/(deltA0bt*t) + tmp69/deltA0bt))/b))/mt
        - 4*cbe*hb*ht*mb*mt*sbe*(-(phiA0bt/t) - (phiA0bt*(-A0 - b + t))/(b*t) + ((-A0 + b - t)*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/b
        + ((-A0 - b + t)*((b*phiA0bt*tmp174)/(deltA0bt*t) + tmp69/deltA0bt))/b - 0.5*LogA0/b + 0.5*Logt/b - 0.5*LogA0/t + 0.5*Logb/t - 0.5*(A0 - b - t)/(b*t) + 0.5*tmp208
        - 0.5*(deltA0bt*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/(b*b) + 0.5*(deltA0bt*((b*phiA0bt)/(deltA0bt*t)
        - (2*b*phiA0bt*(-A0 + b - t)*(A0 + b - t))/((deltA0bt*deltA0bt)*t) + (b*tmp64)/(deltA0bt*t) + tmp66/(deltA0bt*t) - (2*b*(-A0 + b - t)*tmp66)/((deltA0bt*deltA0bt)*t)
        + ((A0 + b - t)*((b*phiA0bt*tmp174)/(deltA0bt*t) + tmp69/deltA0bt))/deltA0bt))/b)
        - (cbe*hb*ht*sbe*(-2*A0*LogA0 - 2*b*Logb - 2*Logt*t - 0.5*(Logb*Logt*(A0 - b - t)) - 0.5*(LogA0*Logt*(-A0 + b - t))
        + 0.5*(deltA0bt*phiA0bt)/t - 0.5*(LogA0*Logb*(-A0 - b + t)) + 2.5*(A0 + b + t) + 0.5*tmp76))/(mb*mt);
    deriv->Dtb = deriv->Dtb + tmp9*(-2 + 3*Logb + (-1 + Logb)*(-1 + Logt) + 3*Logt - Logb*Logt - (phiA0bt*(-A0 + b - t))/t - (phiA0bt*(-A0 - b + t))/t
        + 0.5*(Logt*(A0 - b - t))/b + 0.5*(deltA0bt*phiA0bt)/(b*t) + 0.5*(Logb*(A0 - b - t))/t + 0.5*(LogA0*(-A0 + b - t))/t + 0.5*(LogA0*(-A0 - b + t))/b
        - 0.5*(deltA0bt*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/b - 0.5*(deltA0bt*((b*phiA0bt*tmp174)/(deltA0bt*t)
        + tmp69/deltA0bt))/b - (A0 - b - t)*(phiA0bt/t + (phiA0bt*(-A0 - b + t))/(b*t) - ((-A0 + b - t)*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t)
        + (b*tmp66)/(deltA0bt*t)))/b - ((-A0 - b + t)*((b*phiA0bt*tmp174)/(deltA0bt*t) + tmp69/deltA0bt))/b + 0.5*LogA0/b - 0.5*Logt/b + 0.5*LogA0/t - 0.5*Logb/t
        + 0.5*(A0 - b - t)/(b*t) + 0.5*(deltA0bt*((b*phiA0bt*(A0 + b - t))/(deltA0bt*t) + (b*tmp66)/(deltA0bt*t)))/(b*b)
        - 0.5*(deltA0bt*((b*phiA0bt)/(deltA0bt*t) - (2*b*phiA0bt*(-A0 + b - t)*(A0 + b - t))/((deltA0bt*deltA0bt)*t) + (b*tmp64)/(deltA0bt*t)
        + tmp66/(deltA0bt*t) - (2*b*(-A0 + b - t)*tmp66)/((deltA0bt*deltA0bt)*t) + ((A0 + b - t)*((b*phiA0bt*tmp174)/(deltA0bt*t) + tmp69/deltA0bt))/deltA0bt))/b));
    deriv->DT1b = -((hb*ht*mu*s2t*tmp240)/mb) - 2*hb*ht*mb*mu*s2t*(phiT1bmu2/mu2 - ((b - mu2 - T1)*((phiT1bmu2*(b + mu2 - T1))/deltT1bmu2 + (mu2*tmp83)/(deltT1bmu2*T1)))/mu2
        - ((-b - mu2 + T1)*((phiT1bmu2*(-b + mu2 + T1))/deltT1bmu2 + (mu2*tmp90)/(b*deltT1bmu2)))/mu2 + 0.5*Logmu2/b - 0.5*LogT1/b - 0.5*Logb/T1 + 0.5*Logmu2/T1
        + 0.5*(-b + mu2 - T1)/(b*T1) - 0.5*(deltT1bmu2*tmp242)/mu2) + tmp62*(1 - 3*Logb + Logb*Logmu2 - (-1 + Logb)*(-1 + LogT1) + LogT1 - Logmu2*LogT1
        + (phiT1bmu2*(b - mu2 - T1))/mu2 - (phiT1bmu2*(-b - mu2 + T1))/mu2 - 0.5*(LogT1*(-b + mu2 - T1))/b + 0.5*(Logmu2*(b - mu2 - T1))/T1
        + 0.5*(Logb*(-b + mu2 - T1))/T1 - 0.5*(Logmu2*(-b - mu2 + T1))/b - (-b - mu2 + T1)*(phiT1bmu2/mu2 - ((b - mu2 - T1)*((phiT1bmu2*(b + mu2 - T1))/deltT1bmu2
        + (mu2*tmp83)/(deltT1bmu2*T1)))/mu2 - ((-b - mu2 + T1)*((phiT1bmu2*(-b + mu2 + T1))/deltT1bmu2 + (mu2*tmp90)/(b*deltT1bmu2)))/mu2
        + 0.5*Logmu2/b - 0.5*LogT1/b - 0.5*Logb/T1 + 0.5*Logmu2/T1 + 0.5*(-b + mu2 - T1)/(b*T1) - 0.5*(deltT1bmu2*tmp242)/mu2)
        - 0.5*(deltT1bmu2*((phiT1bmu2*(b + mu2 - T1))/deltT1bmu2 + (mu2*tmp83)/(deltT1bmu2*T1)))/mu2 + 0.5*(deltT1bmu2*((phiT1bmu2*(-b + mu2 + T1))/deltT1bmu2
        + (mu2*tmp90)/(b*deltT1bmu2)))/mu2) - 0.5*(tmp214*(-(cbe*hb*ht*sbe*((mt*tmp56)/mb - 0.5*(s2b*s2t) + 0.5*(s2t*tmp128)/mb))
        + (cbe*cbe)*(hb*hb)*(0.25*((1 - c2b)*(1 + c2t)) - 0.25*(mt*s2b*s2t)/mb - 0.25*((1 + c2t)*s2b*Xb)/mb) + (ht*ht)*(sbe*sbe)*(0.25*((1 + c2b)*(1 - c2t))
        - 0.25*(mt*s2b*s2t)/mb - 0.25*((1 - c2t)*s2b*Xt)/mb) ));
    deriv->DT1b = deriv->DT1b - tmp239*(cbe*hb*ht*sbe*((mt*tmp56)/mb - 0.5*(s2b*s2t) + 0.5*(s2t*tmp154)/mb) + (hb*hb)*(sbe*sbe)*(0.25*((1 - c2b)*(1 + c2t))
        - 0.25*(mt*s2b*s2t)/mb - 0.25*((1 + c2t)*s2b*Yb)/mb)+ (cbe*cbe)*(ht*ht)*(0.25*((1 + c2b)*(1 - c2t)) - 0.25*(mt*s2b*s2t)/mb
        - 0.25*((1 - c2t)*s2b*Yt)/mb)) - tmp238*(cbe*hb*ht*sbe*((mt*tmp59)/mb + 0.5*(s2b*s2t) + 0.5*(s2t*tmp155)/mb)+ (hb*hb)*(sbe*sbe)*(0.25*((1 + c2b)*(1 + c2t)) + 0.25*(mt*s2b*s2t)/mb
        + 0.25*((1 + c2t)*s2b*Yb)/mb) + (cbe*cbe)*(ht*ht)*(0.25*((1 - c2b)*(1 - c2t)) + 0.25*(mt*s2b*s2t)/mb + 0.25*((1 - c2t)*s2b*Yt)/mb))
        - 0.5*(tmp213*(-(cbe*hb*ht*sbe*((mt*tmp59)/mb + 0.5*(s2b*s2t) + 0.5*(s2t*tmp129)/mb)) + (cbe*cbe)*(hb*hb)*(0.25*((1 + c2b)*(1 + c2t))
        + 0.25*(mt*s2b*s2t)/mb + 0.25*((1 + c2t)*s2b*Xb)/mb) + (ht*ht)*(sbe*sbe)*(0.25*((1 - c2b)*(1 - c2t)) + 0.25*(mt*s2b*s2t)/mb + 0.25*((1 - c2t)*s2b*Xt)/mb)));
    deriv->DT2b = -((hb*ht*mu*s2t*tmp225)/mb) + tmp63*(1 - 3*Logb + Logb*Logmu2 - (-1 + Logb)*(-1 + LogT2) + LogT2 - Logmu2*LogT2 + (phiT2bmu2*(b - mu2 - T2))/mu2
        - (phiT2bmu2*(-b - mu2 + T2))/mu2 - 0.5*(LogT2*(-b + mu2 - T2))/b + 0.5*(Logmu2*(b - mu2 - T2))/T2 + 0.5*(Logb*(-b + mu2 - T2))/T2
        - 0.5*(Logmu2*(-b - mu2 + T2))/b -0.5*(deltT2bmu2*((phiT2bmu2*(b + mu2 - T2))/deltT2bmu2 + (mu2*tmp102)/(deltT2bmu2*T2)))/mu2
        + 0.5*(deltT2bmu2*((phiT2bmu2*(-b + mu2 + T2))/deltT2bmu2 + (mu2*tmp110)/(b*deltT2bmu2)))/mu2 - (-b - mu2 + T2)*(phiT2bmu2/mu2
        - ((b - mu2 - T2)*((phiT2bmu2*(b + mu2 - T2))/deltT2bmu2 + (mu2*tmp102)/(deltT2bmu2*T2)))/mu2
        - ((-b - mu2 + T2)*((phiT2bmu2*(-b + mu2 + T2))/deltT2bmu2 + (mu2*tmp110)/(b*deltT2bmu2)))/mu2
        + 0.5*Logmu2/b - 0.5*LogT2/b - 0.5*Logb/T2 + 0.5*Logmu2/T2 + 0.5*(-b + mu2 - T2)/(b*T2) - 0.5*(deltT2bmu2*tmp227)/mu2))
        - 2*hb*ht*mb*mu*s2t*(-(phiT2bmu2/mu2) + ((b - mu2 - T2)*((phiT2bmu2*(b + mu2 - T2))/deltT2bmu2 + (mu2*tmp102)/(deltT2bmu2*T2)))/mu2
        + ((-b - mu2 + T2)*((phiT2bmu2*(-b + mu2 + T2))/deltT2bmu2 + (mu2*tmp110)/(b*deltT2bmu2)))/mu2 - 0.5*Logmu2/b + 0.5*LogT2/b + 0.5*Logb/T2
        - 0.5*Logmu2/T2 - 0.5*(-b + mu2 - T2)/(b*T2) + 0.5*(deltT2bmu2*tmp227)/mu2) - 0.5*(tmp218*(-(cbe*hb*ht*sbe*((mt*tmp59)/mb + 0.5*(s2b*s2t)
        - 0.5*(s2t*tmp128)/mb)) + (cbe*cbe)*(hb*hb)*(0.25*((1 - c2b)*(1 - c2t)) + 0.25*(mt*s2b*s2t)/mb - 0.25*((1 - c2t)*s2b*Xb)/mb)
        + (ht*ht)*(sbe*sbe)*(0.25*((1 + c2b)*(1 + c2t)) + 0.25*(mt*s2b*s2t)/mb - 0.25*((1 + c2t)*s2b*Xt)/mb)));
    deriv->DT2b = deriv->DT2b - tmp223*(cbe*hb*ht*sbe*((mt*tmp59)/mb + 0.5*(s2b*s2t) - 0.5*(s2t*tmp154)/mb)
        + (hb*hb)*(sbe*sbe)*(0.25*((1 - c2b)*(1 - c2t)) + 0.25*(mt*s2b*s2t)/mb - 0.25*((1 - c2t)*s2b*Yb)/mb)
        + (cbe*cbe)*(ht*ht)*(0.25*((1 + c2b)*(1 + c2t)) + 0.25*(mt*s2b*s2t)/mb - 0.25*((1 + c2t)*s2b*Yt)/mb))
        - tmp222*(cbe*hb*ht*sbe*((mt*tmp56)/mb - 0.5*(s2b*s2t) - 0.5*(s2t*tmp155)/mb)+ (hb*hb)*(sbe*sbe)*(0.25*((1 + c2b)*(1 - c2t))
        - 0.25*(mt*s2b*s2t)/mb + 0.25*((1 - c2t)*s2b*Yb)/mb) + (cbe*cbe)*(ht*ht)*(0.25*((1 - c2b)*(1 + c2t))
        - 0.25*(mt*s2b*s2t)/mb + 0.25*((1 + c2t)*s2b*Yt)/mb))- 0.5*(tmp217*(-(cbe*hb*ht*sbe*((mt*tmp56)/mb - 0.5*(s2b*s2t)
        - 0.5*(s2t*tmp129)/mb)) + (cbe*cbe)*(hb*hb)*(0.25*((1 + c2b)*(1 - c2t)) - 0.25*(mt*s2b*s2t)/mb + 0.25*((1 - c2t)*s2b*Xb)/mb)
        + (ht*ht)*(sbe*sbe)*(0.25*((1 - c2b)*(1 + c2t)) - 0.25*(mt*s2b*s2t)/mb + 0.25*((1 + c2t)*s2b*Xt)/mb)));
    deriv->DB1t = - (tmp196*(-0.5 + 2*LogB1 - (phiA0B1T2*(-A0 + B1 - T2))/T2 - 0.5*(LogA0*LogB1) + 0.5*(LogA0*LogT2) - 0.5*(LogB1*LogT2)
        + 0.5*(LogT2*(A0 - B1 - T2))/B1 + 0.5*(deltA0B1T2*phiA0B1T2)/(B1*T2) + 0.5*(LogA0*(-A0 - B1 + T2))/B1
        - 0.5*(deltA0B1T2*(tmp105/deltA0B1T2 + (B1*phiA0B1T2*tmp180)/(deltA0B1T2*T2)))/B1)) - 0.5*(tmp184*tmp211) - 0.5*(tmp188*tmp215)
        - 2*hb*ht*mt*mu*s2b*(phiB1tmu2/mu2 - ((B1 - mu2 - t)*((phiB1tmu2*(B1 + mu2 - t))/deltB1tmu2 + (mu2*tmp67)/(deltB1tmu2*t)))/mu2
        - ((-B1 - mu2 + t)*((phiB1tmu2*(-B1 + mu2 + t))/deltB1tmu2 + (mu2*tmp71)/(B1*deltB1tmu2)))/mu2 + 0.5*Logmu2/B1 - 0.5*Logt/B1
        - 0.5*LogB1/t + 0.5*Logmu2/t + 0.5*(-B1 + mu2 - t)/(B1*t) - 0.5*(deltB1tmu2*tmp233)/mu2) - (hb*ht*mu*s2b*(-0.5 + 2*LogB1
        - (phiB1tmu2*(B1 - mu2 - t))/mu2 - 0.5*(LogB1*Logmu2) - 0.5*(LogB1*Logt) + 0.5*(Logmu2*Logt) + 0.5*(Logt*(-B1 + mu2 - t))/B1
        + 0.5*(Logmu2*(-B1 - mu2 + t))/B1 - 0.5*(deltB1tmu2*((phiB1tmu2*(-B1 + mu2 + t))/deltB1tmu2 + (mu2*tmp71)/(B1*deltB1tmu2)))/mu2))/mt
        + tmp61*(1 + LogB1 - LogB1*Logmu2 - (-1 + LogB1)*(-1 + Logt) - 3*Logt + Logmu2*Logt - (phiB1tmu2*(B1 - mu2 - t))/mu2
        + (phiB1tmu2*(-B1 - mu2 + t))/mu2 + 0.5*(Logt*(-B1 + mu2 - t))/B1 - 0.5*(Logmu2*(B1 - mu2 - t))/t - 0.5*(LogB1*(-B1 + mu2 - t))/t
        + 0.5*(Logmu2*(-B1 - mu2 + t))/B1 - (B1 - mu2 - t)*(phiB1tmu2/mu2 - ((B1 - mu2 - t)*((phiB1tmu2*(B1 + mu2 - t))/deltB1tmu2 + (mu2*tmp67)/(deltB1tmu2*t)))/mu2
        - ((-B1 - mu2 + t)*((phiB1tmu2*(-B1 + mu2 + t))/deltB1tmu2 + (mu2*tmp71)/(B1*deltB1tmu2)))/mu2
        + 0.5*Logmu2/B1 - 0.5*Logt/B1 - 0.5*LogB1/t + 0.5*Logmu2/t + 0.5*(-B1 + mu2 - t)/(B1*t) - 0.5*(deltB1tmu2*tmp233)/mu2)
        + 0.5*(deltB1tmu2*((phiB1tmu2*(B1 + mu2 - t))/deltB1tmu2 + (mu2*tmp67)/(deltB1tmu2*t)))/mu2
        - 0.5*(deltB1tmu2*((phiB1tmu2*(-B1 + mu2 + t))/deltB1tmu2 + (mu2*tmp71)/(B1*deltB1tmu2)))/mu2);
    deriv->DB1t = deriv->DB1t
        - tmp192*(-0.5 + 2*LogB1 - (phiA0B1T1*(-A0 + B1 - T1))/T1 - 0.5*(LogA0*LogB1) + 0.5*(LogA0*LogT1) - 0.5*(LogB1*LogT1) + 0.5*(LogT1*(A0 - B1 - T1))/B1
        + 0.5*(deltA0B1T1*phiA0B1T1)/(B1*T1) + 0.5*(LogA0*(-A0 - B1 + T1))/B1 - 0.5*(deltA0B1T1*((B1*phiA0B1T1*tmp176)/(deltA0B1T1*T1) + tmp85/deltA0B1T1))/B1);
    deriv->DB2t = -(tmp195*(-0.5 + 2*LogB2 - (phiA0B2T2*(-A0 + B2 - T2))/T2 - 0.5*(LogA0*LogB2) + 0.5*(LogA0*LogT2) - 0.5*(LogB2*LogT2) + 0.5*(LogT2*(A0 - B2 - T2))/B2
        + 0.5*(deltA0B2T2*phiA0B2T2)/(B2*T2) + 0.5*(LogA0*(-A0 - B2 + T2))/B2 - 0.5*(deltA0B2T2*(tmp106/deltA0B2T2 + (B2*phiA0B2T2*tmp181)/(deltA0B2T2*T2)))/B2))
        - 0.5*(tmp183*tmp212) - 0.5*(tmp187*tmp216) - 2*hb*ht*mt*mu*s2b*(-(phiB2tmu2/mu2) + ((B2 - mu2 - t)*((phiB2tmu2*(B2 + mu2 - t))/deltB2tmu2 + (mu2*tmp68)/(deltB2tmu2*t)))/mu2
        + ((-B2 - mu2 + t)*((phiB2tmu2*(-B2 + mu2 + t))/deltB2tmu2 + (mu2*tmp72)/(B2*deltB2tmu2)))/mu2 - 0.5*Logmu2/B2 + 0.5*Logt/B2 + 0.5*LogB2/t
        - 0.5*Logmu2/t - 0.5*(-B2 + mu2 - t)/(B2*t) + 0.5*(deltB2tmu2*tmp237)/mu2) + tmp60*(1 + LogB2 - LogB2*Logmu2 - (-1 + LogB2)*(-1 + Logt) - 3*Logt + Logmu2*Logt
        - (phiB2tmu2*(B2 - mu2 - t))/mu2 + (phiB2tmu2*(-B2 - mu2 + t))/mu2 + 0.5*(Logt*(-B2 + mu2 - t))/B2 - 0.5*(Logmu2*(B2 - mu2 - t))/t - 0.5*(LogB2*(-B2 + mu2 - t))/t
        + 0.5*(Logmu2*(-B2 - mu2 + t))/B2 - (B2 - mu2 - t)*(phiB2tmu2/mu2 - ((B2 - mu2 - t)*((phiB2tmu2*(B2 + mu2 - t))/deltB2tmu2 + (mu2*tmp68)/(deltB2tmu2*t)))/mu2
        - ((-B2 - mu2 + t)*((phiB2tmu2*(-B2 + mu2 + t))/deltB2tmu2 + (mu2*tmp72)/(B2*deltB2tmu2)))/mu2 + 0.5*Logmu2/B2 - 0.5*Logt/B2 - 0.5*LogB2/t
        + 0.5*Logmu2/t + 0.5*(-B2 + mu2 - t)/(B2*t) - 0.5*(deltB2tmu2*tmp237)/mu2) + 0.5*(deltB2tmu2*((phiB2tmu2*(B2 + mu2 - t))/deltB2tmu2 + (mu2*tmp68)/(deltB2tmu2*t)))/mu2
        - 0.5*(deltB2tmu2*((phiB2tmu2*(-B2 + mu2 + t))/deltB2tmu2 + (mu2*tmp72)/(B2*deltB2tmu2)))/mu2) - (hb*ht*mu*s2b*(0.5 - 2*LogB2 + (phiB2tmu2*(B2 - mu2 - t))/mu2
        + 0.5*(LogB2*Logmu2) + 0.5*(LogB2*Logt) - 0.5*(Logmu2*Logt) - 0.5*(Logt*(-B2 + mu2 - t))/B2 - 0.5*(Logmu2*(-B2 - mu2 + t))/B2 + 0.5*(deltB2tmu2*((phiB2tmu2*(-B2 + mu2 + t))/deltB2tmu2
        + (mu2*tmp72)/(B2*deltB2tmu2)))/mu2))/mt;
    deriv->DB2t = deriv->DB2t - tmp191* (-0.5 + 2*LogB2 - (phiA0B2T1*(-A0 + B2 - T1))/T1 - 0.5*(LogA0*LogB2) + 0.5*(LogA0*LogT1) - 0.5*(LogB2*LogT1) + 0.5*(LogT1*(A0 - B2 - T1))/B2
        + 0.5*(deltA0B2T1*phiA0B2T1)/(B2*T1) + 0.5*(LogA0*(-A0 - B2 + T1))/B2 - 0.5*(deltA0B2T1*((B2*phiA0B2T1*tmp177)/(deltA0B2T1*T1) + tmp86/deltA0B2T1))/B2);
    deriv->DT1B1 =
        (ht*ht)*(0.25*((1 + c2b)*(1 - c2t)) + 0.25*((1 + c2b)*(1 - c2t)*(-1 + LogB1)) + 0.25*((1 + c2b)*(1 - c2t)*(-1 + LogT1)) + 0.25*((1 + c2b)*(1 - c2t)*(-1 + LogB1)*(-1 + LogT1)))
        + (hb*hb)*(0.25*((1 - c2b)*(1 + c2t)) + 0.25*((1 - c2b)*(1 + c2t)*(-1 + LogB1)) + 0.25*((1 - c2b)*(1 + c2t)*(-1 + LogT1)) + 0.25*((1 - c2b)*(1 + c2t)*(-1 + LogB1)*(-1 + LogT1)))
        - 0.5*(((-2*B1*(LogB1 - LogT1))/((1 - B1/T1)*(T1*T1)) + (-2 - 2*LogB1)/T1 + (2*LogT1)/T1 - (2*(LogB1 - LogT1))/((1 - B1/T1)*T1) +(2*B1*(LogB1 - LogT1)*(-B1 + T1))/(((1 - B1/T1)*(1 - B1/T1))*(T1*T1*T1))
        + (2*(-B1 + T1))/((1 - B1/T1)*(T1*T1)) + (2*(LogB1 - LogT1)*(-B1 + T1))/((1 - B1/T1)*(T1*T1)))*tmp186) - tmp194*(phiA0B1T1/T1 + (phiA0B1T1*(-A0 - B1 + T1))/(B1*T1)
        - ((-A0 + B1 - T1)*((B1*phiA0B1T1*(A0 + B1 - T1))/(deltA0B1T1*T1) + (B1*tmp81)/(deltA0B1T1*T1)))/B1 - ((-A0 - B1 + T1)*((B1*phiA0B1T1*tmp176)/(deltA0B1T1*T1) + tmp85/deltA0B1T1))/B1 + 0.5*LogA0/B1
        - 0.5*LogT1/B1 + 0.5*LogA0/T1 - 0.5*LogB1/T1 + 0.5*(A0 - B1 - T1)/(B1*T1) + 0.5*(deltA0B1T1*((B1*phiA0B1T1*(A0 + B1 - T1))/(deltA0B1T1*T1) + (B1*tmp81)/(deltA0B1T1*T1)))/(B1*B1)
        - 0.5*(deltA0B1T1*((B1*phiA0B1T1)/(deltA0B1T1*T1) - (2*B1*phiA0B1T1*(-A0 + B1 - T1)*(A0 + B1 - T1))/((deltA0B1T1*deltA0B1T1)*T1) + (B1*((A0 - B1)/B1 + LogA0 - LogB1 - T1/B1))/(deltA0B1T1*T1)
        + tmp81/(deltA0B1T1*T1) - (2*B1*(-A0 + B1 - T1)*tmp81)/((deltA0B1T1*deltA0B1T1)*T1) + ((A0 + B1 - T1)*((B1*phiA0B1T1*tmp176)/(deltA0B1T1*T1) + tmp85/deltA0B1T1))/deltA0B1T1))/B1);
    deriv->DT2B1 = (hb*hb)*(0.25*((1 - c2b)*(1 - c2t)) + 0.25*((1 - c2b)*(1 - c2t)*(-1 + LogB1)) + 0.25*((1 - c2b)*(1 - c2t)*(-1 + LogT2)) + 0.25*((1 - c2b)*(1 - c2t)*(-1 + LogB1)*(-1 + LogT2)))
        + (ht*ht)*(0.25*((1 + c2b)*(1 + c2t)) + 0.25*((1 + c2b)*(1 + c2t)*(-1 + LogB1)) + 0.25*((1 + c2b)*(1 + c2t)*(-1 + LogT2)) + 0.25*((1 + c2b)*(1 + c2t)*(-1 + LogB1)*(-1 + LogT2)))
        - tmp198*(phiA0B1T2/T2 + (phiA0B1T2*(-A0 - B1 + T2))/(B1*T2) - ((-A0 + B1 - T2)*((B1*phiA0B1T2*(A0 + B1 - T2))/(deltA0B1T2*T2) + (B1*tmp100)/(deltA0B1T2*T2)))/B1
        - ((-A0 - B1 + T2)*(tmp105/deltA0B1T2 + (B1*phiA0B1T2*tmp180)/(deltA0B1T2*T2)))/B1 + 0.5*LogA0/B1 - 0.5*LogT2/B1 + 0.5*LogA0/T2 - 0.5*LogB1/T2 + 0.5*(A0 - B1 - T2)/(B1*T2)
        + 0.5*(deltA0B1T2*((B1*phiA0B1T2*(A0 + B1 - T2))/(deltA0B1T2*T2) + (B1*tmp100)/(deltA0B1T2*T2)))/(B1*B1) - 0.5*(deltA0B1T2*((B1*phiA0B1T2)/(deltA0B1T2*T2)
        - (2*B1*phiA0B1T2*(-A0 + B1 - T2)*(A0 + B1 - T2))/((deltA0B1T2*deltA0B1T2)*T2) + (B1*((A0 - B1)/B1 + LogA0 - LogB1 - T2/B1))/(deltA0B1T2*T2) + tmp100/(deltA0B1T2*T2)
        - (2*B1*(-A0 + B1 - T2)*tmp100)/((deltA0B1T2*deltA0B1T2)*T2) + ((A0 + B1 - T2)*(tmp105/deltA0B1T2 + (B1*phiA0B1T2*tmp180)/(deltA0B1T2*T2)))/deltA0B1T2))/B1)
        - 0.5*(((-2*B1*(LogB1 - LogT2))/((1 - B1/T2)*(T2*T2)) + (-2 - 2*LogB1)/T2 + (2*LogT2)/T2 - (2*(LogB1 - LogT2))/((1 - B1/T2)*T2) + (2*B1*(LogB1 - LogT2)*(-B1 + T2))/(((1 - B1/T2)*(1 - B1/T2))*(T2*T2*T2))
        + (2*(-B1 + T2))/((1 - B1/T2)*(T2*T2)) + (2*(LogB1 - LogT2)*(-B1 + T2))/((1 - B1/T2)*(T2*T2)))*tmp190);
    deriv->DT1B2 = (ht*ht)*(0.25*((1 - c2b)*(1 - c2t)) + 0.25*((1 - c2b)*(1 - c2t)*(-1 + LogB2)) + 0.25*((1 - c2b)*(1 - c2t)*(-1 + LogT1)) + 0.25*((1 - c2b)*(1 - c2t)*(-1 + LogB2)*(-1 + LogT1)))
        + (hb*hb)*(0.25*((1 + c2b)*(1 + c2t)) + 0.25*((1 + c2b)*(1 + c2t)*(-1 + LogB2)) + 0.25*((1 + c2b)*(1 + c2t)*(-1 + LogT1)) + 0.25*((1 + c2b)*(1 + c2t)*(-1 + LogB2)*(-1 + LogT1)))
        - 0.5*(((-2*B2*(LogB2 - LogT1))/((1 - B2/T1)*(T1*T1)) + (-2 - 2*LogB2)/T1 + (2*LogT1)/T1 - (2*(LogB2 - LogT1))/((1 - B2/T1)*T1) + (2*B2*(LogB2 - LogT1)*(-B2 + T1))/(((1 - B2/T1)*(1 - B2/T1))*(T1*T1*T1))
        + (2*(-B2 + T1))/((1 - B2/T1)*(T1*T1)) + (2*(LogB2 - LogT1)*(-B2 + T1))/((1 - B2/T1)*(T1*T1)))*tmp185)
        - tmp193*(phiA0B2T1/T1 + (phiA0B2T1*(-A0 - B2 + T1))/(B2*T1) - ((-A0 + B2 - T1)*((B2*phiA0B2T1*(A0 + B2 - T1))/(deltA0B2T1*T1) + (B2*tmp82)/(deltA0B2T1*T1)))/B2
        - ((-A0 - B2 + T1)*((B2*phiA0B2T1*tmp177)/(deltA0B2T1*T1) + tmp86/deltA0B2T1))/B2 + 0.5*LogA0/B2 - 0.5*LogT1/B2 + 0.5*LogA0/T1 - 0.5*LogB2/T1 + 0.5*(A0 - B2 - T1)/(B2*T1)
        + 0.5*(deltA0B2T1*((B2*phiA0B2T1*(A0 + B2 - T1))/(deltA0B2T1*T1) + (B2*tmp82)/(deltA0B2T1*T1)))/(B2*B2)
        - 0.5*(deltA0B2T1*((B2*phiA0B2T1)/(deltA0B2T1*T1) - (2*B2*phiA0B2T1*(-A0 + B2 - T1)*(A0 + B2 - T1))/((deltA0B2T1*deltA0B2T1)*T1)
        + (B2*((A0 - B2)/B2 + LogA0 - LogB2 - T1/B2))/(deltA0B2T1*T1) + tmp82/(deltA0B2T1*T1) - (2*B2*(-A0 + B2 - T1)*tmp82)/((deltA0B2T1*deltA0B2T1)*T1)
        + ((A0 + B2 - T1)*((B2*phiA0B2T1*tmp177)/(deltA0B2T1*T1) + tmp86/deltA0B2T1))/deltA0B2T1))/B2);
    deriv->DT2B2 =
        (hb*hb)*(0.25*((1 + c2b)*(1 - c2t)) + 0.25*((1 + c2b)*(1 - c2t)*(-1 + LogB2)) + 0.25*((1 + c2b)*(1 - c2t)*(-1 + LogT2)) + 0.25*((1 + c2b)*(1 - c2t)*(-1 + LogB2)*(-1 + LogT2)))
        + (ht*ht)*(0.25*((1 - c2b)*(1 + c2t)) + 0.25*((1 - c2b)*(1 + c2t)*(-1 + LogB2)) + 0.25*((1 - c2b)*(1 + c2t)*(-1 + LogT2)) + 0.25*((1 - c2b)*(1 + c2t)*(-1 + LogB2)*(-1 + LogT2)))
        - tmp197*(phiA0B2T2/T2 + (phiA0B2T2*(-A0 - B2 + T2))/(B2*T2) - ((-A0 + B2 - T2)*((B2*phiA0B2T2*(A0 + B2 - T2))/(deltA0B2T2*T2) + (B2*tmp101)/(deltA0B2T2*T2)))/B2
        - ((-A0 - B2 + T2)*(tmp106/deltA0B2T2 + (B2*phiA0B2T2*tmp181)/(deltA0B2T2*T2)))/B2 + 0.5*LogA0/B2 - 0.5*LogT2/B2 + 0.5*LogA0/T2 - 0.5*LogB2/T2 + 0.5*(A0 - B2 - T2)/(B2*T2)
        + 0.5*(deltA0B2T2*((B2*phiA0B2T2*(A0 + B2 - T2))/(deltA0B2T2*T2) + (B2*tmp101)/(deltA0B2T2*T2)))/(B2*B2) - 0.5*(deltA0B2T2*((B2*phiA0B2T2)/(deltA0B2T2*T2)
        - (2*B2*phiA0B2T2*(-A0 + B2 - T2)*(A0 + B2 - T2))/((deltA0B2T2*deltA0B2T2)*T2) + (B2*((A0 - B2)/B2 + LogA0 - LogB2 - T2/B2))/(deltA0B2T2*T2) + tmp101/(deltA0B2T2*T2)
        - (2*B2*(-A0 + B2 - T2)*tmp101)/((deltA0B2T2*deltA0B2T2)*T2) + ((A0 + B2 - T2)*(tmp106/deltA0B2T2 + (B2*phiA0B2T2*tmp181)/(deltA0B2T2*T2)))/deltA0B2T2))/B2)
        - 0.5*(((-2*B2*(LogB2 - LogT2))/((1 - B2/T2)*(T2*T2)) + (-2 - 2*LogB2)/T2 + (2*LogT2)/T2 - (2*(LogB2 - LogT2))/((1 - B2/T2)*T2) + (2*B2*(LogB2 - LogT2)*(-B2 + T2))/(((1 - B2/T2)*(1 - B2/T2))*(T2*T2*T2))
        + (2*(-B2 + T2))/((1 - B2/T2)*(T2*T2)) + (2*(LogB2 - LogT2)*(-B2 + T2))/((1 - B2/T2)*(T2*T2)))*tmp189);
    deriv->Dbc2t =
        tmp7*(2*b*Logb + (-1 + Logmu2)*mu2 + (-1 + Logb)*(-1 + Logmu2)*mu2 + 2*Logmu2*mu2 - (-1 + LogT2)*T2 - (-1 + Logb)*(-1 + LogT2)*T2
        +  2*LogT2*T2 - 0.5*(deltT2bmu2*phiT2bmu2)/mu2 + 0.5*(Logmu2*LogT2*(b - mu2 - T2)) + 0.5*(Logb*LogT2*(-b + mu2 - T2))
        +  0.5*(Logb*Logmu2*(-b - mu2 + T2)) -  2.5*(b + mu2 + T2) - (-b - mu2 + T2)*(-0.5 + 2*Logb - (phiT2bmu2*(b - mu2 - T2))/mu2
        -  0.5*(Logb*Logmu2) - 0.5*(Logb*LogT2) + 0.5*(Logmu2*LogT2) + 0.5*(LogT2*(-b + mu2 - T2))/b + 0.5*(Logmu2*(-b - mu2 + T2))/b
        -  0.5*(deltT2bmu2*((phiT2bmu2*(-b + mu2 + T2))/deltT2bmu2 + (mu2*tmp110)/(b*deltT2bmu2)))/mu2)) +  0.5*(hb*ht*mu*tmp113)/(mb*s2t)
        +  tmp6*(2*b*Logb + (-1 + Logmu2)*mu2 + (-1 + Logb)*(-1 + Logmu2)*mu2 + 2*Logmu2*mu2 - (-1 + LogT1)*T1 - (-1 + Logb)*(-1 + LogT1)*T1
        +  2*LogT1*T1 - 0.5*(deltT1bmu2*phiT1bmu2)/mu2 + 0.5*(Logmu2*LogT1*(b - mu2 - T1)) + 0.5*(Logb*LogT1*(-b + mu2 - T1))
        +  0.5*(Logb*Logmu2*(-b - mu2 + T1)) - 2.5*(b + mu2 + T1) -  (-b - mu2 + T1)*(-0.5 + 2*Logb - (phiT1bmu2*(b - mu2 - T1))/mu2
        - 0.5*(Logb*Logmu2) - 0.5*(Logb*LogT1) +  0.5*(Logmu2*LogT1) + 0.5*(LogT1*(-b + mu2 - T1))/b + 0.5*(Logmu2*(-b - mu2 + T1))/b
        -  0.5*(deltT1bmu2*((phiT1bmu2*(-b + mu2 + T1))/deltT1bmu2 + (mu2*tmp90)/(b*deltT1bmu2)))/mu2))
        +  (hb*ht*mb*mu*(-((phiT1bmu2*(b - mu2 - T1))/mu2) + (phiT2bmu2*(b - mu2 - T2))/mu2 - 0.5*(Logb*LogT1)
        +  0.5*(Logmu2*LogT1) + 0.5*(Logb*LogT2) - 0.5*(Logmu2*LogT2) + 0.5*(LogT1*(-b + mu2 - T1))/b
        +  0.5*(Logmu2*(-b - mu2 + T1))/b - 0.5*(LogT2*(-b + mu2 - T2))/b - 0.5*(Logmu2*(-b - mu2 + T2))/b
        +  0.5*(deltT2bmu2*((phiT2bmu2*(-b + mu2 + T2))/deltT2bmu2 + (mu2*tmp110)/(b*deltT2bmu2)))/mu2
        -  0.5*(deltT1bmu2*((phiT1bmu2*(-b + mu2 + T1))/deltT1bmu2 +  (mu2*tmp90)/(b*deltT1bmu2)))/mu2))/s2t;
    deriv->Dbc2t = deriv->Dbc2t
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1)
        - 2*(-B1 + T1)*tmp169)*(-(cbe*hb*ht*sbe*((mt*tmp55)/mb - 0.25*s2b/s2t - 0.25*tmp129/(mb*s2t)))
        + (cbe*cbe)*(hb*hb)*(0.125*(1 + c2b)/c2t - 0.125*(mt*s2b)/(mb*s2t) + 0.125*(s2b*Xb)/(c2t*mb))
        + (ht*ht)*(sbe*sbe)*(-(0.125*(1 - c2b)/c2t) - 0.125*(mt*s2b)/(mb*s2t) - 0.125*(s2b*Xt)/(c2t*mb))))
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2)
        - 2*(-B2 + T2)*tmp173)*(-(cbe*hb*ht*sbe*((mt*tmp55)/mb - 0.25*s2b/s2t + 0.25*tmp128/(mb*s2t)))
        + (cbe*cbe)*(hb*hb)*(-(0.125*(1 - c2b)/c2t) - 0.125*(mt*s2b)/(mb*s2t) + 0.125*(s2b*Xb)/(c2t*mb))
        + (ht*ht)*(sbe*sbe)*(0.125*(1 + c2b)/c2t - 0.125*(mt*s2b)/(mb*s2t) - 0.125*(s2b*Xt)/(c2t*mb))))
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2
        + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*(-(cbe*hb*ht*sbe*((mt*tmp54)/mb + 0.25*s2b/s2t + 0.25*tmp129/(mb*s2t)))
        + (cbe*cbe)*(hb*hb)*(-(0.125*(1 + c2b)/c2t) + 0.125*(mt*s2b)/(mb*s2t) - 0.125*(s2b*Xb)/(c2t*mb))
        + (ht*ht)*(sbe*sbe)*(0.125*(1 - c2b)/c2t + 0.125*(mt*s2b)/(mb*s2t) + 0.125*(s2b*Xt)/(c2t*mb))))
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1
        + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*(-(cbe*hb*ht*sbe*((mt*tmp54)/mb + 0.25*s2b/s2t - 0.25*tmp128/(mb*s2t)))
        + (cbe*cbe)*(hb*hb)*(0.125*(1 - c2b)/c2t + 0.125*(mt*s2b)/(mb*s2t) - 0.125*(s2b*Xb)/(c2t*mb))
        + (ht*ht)*(sbe*sbe)*(-(0.125*(1 + c2b)/c2t) + 0.125*(mt*s2b)/(mb*s2t) + 0.125*(s2b*Xt)/(c2t*mb))));
    deriv->Dbc2t = deriv->Dbc2t
        - tmp88*(cbe*hb*ht*sbe*((mt*tmp55)/mb - 0.25*s2b/s2t - 0.25*tmp155/(mb*s2t))
        + (hb*hb)*(sbe*sbe)*(0.125*(1 + c2b)/c2t - 0.125*(mt*s2b)/(mb*s2t) + 0.125*(s2b*Yb)/(c2t*mb))
        + (cbe*cbe)*(ht*ht)*(-(0.125*(1 - c2b)/c2t) - 0.125*(mt*s2b)/(mb*s2t) - 0.125*(s2b*Yt)/(c2t*mb)))
        - tmp109*(cbe*hb*ht*sbe*((mt*tmp55)/mb - 0.25*s2b/s2t + 0.25*tmp154/(mb*s2t))
        + (hb*hb)*(sbe*sbe)*(-(0.125*(1 - c2b)/c2t) - 0.125*(mt*s2b)/(mb*s2t) + 0.125*(s2b*Yb)/(c2t*mb))
        + (cbe*cbe)*(ht*ht)*(0.125*(1 + c2b)/c2t - 0.125*(mt*s2b)/(mb*s2t) - 0.125*(s2b*Yt)/(c2t*mb)))
        - tmp108*(cbe*hb*ht*sbe*((mt*tmp54)/mb + 0.25*s2b/s2t + 0.25*tmp155/(mb*s2t))
        + (hb*hb)*(sbe*sbe)*(-(0.125*(1 + c2b)/c2t) + 0.125*(mt*s2b)/(mb*s2t) - 0.125*(s2b*Yb)/(c2t*mb))
        + (cbe*cbe)*(ht*ht)*(0.125*(1 - c2b)/c2t + 0.125*(mt*s2b)/(mb*s2t) + 0.125*(s2b*Yt)/(c2t*mb)))
        - tmp89*(cbe*hb*ht*sbe*((mt*tmp54)/mb + 0.25*s2b/s2t - 0.25*tmp154/(mb*s2t))
        + (hb*hb)*(sbe*sbe)*(0.125*(1 - c2b)/c2t + 0.125*(mt*s2b)/(mb*s2t) - 0.125*(s2b*Yb)/(c2t*mb))
        + (cbe*cbe)*(ht*ht)*(-(0.125*(1 + c2b)/c2t) + 0.125*(mt*s2b)/(mb*s2t) + 0.125*(s2b*Yt)/(c2t*mb)));
    deriv->DB1c2t = (hb*hb)*(0.125*((1 - c2b)*(-1 + LogT1)*T1)/c2t + 0.125*((1 - c2b)*(-1 + LogB1)*(-1 + LogT1)*T1)/c2t - 0.125*((1 - c2b)*(-1 + LogT2)*T2)/c2t - 0.125*((1 - c2b)*(-1 + LogB1)*(-1 + LogT2)*T2)/c2t)
        + (ht*ht)*(-(0.125*((1 + c2b)*(-1 + LogT1)*T1)/c2t) - 0.125*((1 + c2b)*(-1 + LogB1)*(-1 + LogT1)*T1)/c2t + 0.125*((1 + c2b)*(-1 + LogT2)*T2)/c2t + 0.125*((1 + c2b)*(-1 + LogB1)*(-1 + LogT2)*T2)/c2t)
        - tmp206*(-0.5 + 2*LogB1 - (phiA0B1T2*(-A0 + B1 - T2))/T2 - 0.5*(LogA0*LogB1) + 0.5*(LogA0*LogT2) - 0.5*(LogB1*LogT2) + 0.5*(LogT2*(A0 - B1 - T2))/B1
        +  0.5*(deltA0B1T2*phiA0B1T2)/(B1*T2) + 0.5*(LogA0*(-A0 - B1 + T2))/B1 - 0.5*(deltA0B1T2*(tmp105/deltA0B1T2 + (B1*phiA0B1T2*tmp180)/(deltA0B1T2*T2)))/B1)
        - 0.5*(tmp200*tmp211) - 0.5*(tmp202*tmp215) - tmp204*(-0.5 + 2*LogB1 - (phiA0B1T1*(-A0 + B1 - T1))/T1 - 0.5*(LogA0*LogB1) + 0.5*(LogA0*LogT1) - 0.5*(LogB1*LogT1) + 0.5*(LogT1*(A0 - B1 - T1))/B1
        + 0.5*(deltA0B1T1*phiA0B1T1)/(B1*T1) + 0.5*(LogA0*(-A0 - B1 + T1))/B1 - 0.5*(deltA0B1T1*((B1*phiA0B1T1*tmp176)/(deltA0B1T1*T1) + tmp85/deltA0B1T1))/B1);
    deriv->DB2c2t =  (ht*ht)*(-(0.125* ((1 - c2b)*(-1 + LogT1)*T1)/c2t) - 0.125*((1 - c2b)*(-1 + LogB2)*(-1 + LogT1)*T1)/c2t + 0.125*((1 - c2b)*(-1 + LogT2)*T2)/c2t + 0.125*((1 - c2b)*(-1 + LogB2)*(-1 + LogT2)*T2)/c2t)
        + (hb*hb)*(0.125*((1 + c2b)*(-1 + LogT1)*T1)/c2t + 0.125*((1 + c2b)*(-1 + LogB2)*(-1 + LogT1)*T1)/c2t - 0.125*((1 + c2b)*(-1 + LogT2)*T2)/c2t - 0.125*((1 + c2b)*(-1 + LogB2)*(-1 + LogT2)*T2)/c2t)
        - tmp205*(-0.5 + 2*LogB2 - (phiA0B2T2*(-A0 + B2 - T2))/T2 - 0.5*(LogA0*LogB2) + 0.5*(LogA0*LogT2) - 0.5*(LogB2*LogT2) + 0.5*(LogT2*(A0 - B2 - T2))/B2
        + 0.5*(deltA0B2T2*phiA0B2T2)/(B2*T2) + 0.5*(LogA0*(-A0 - B2 + T2))/B2 - 0.5*(deltA0B2T2*(tmp106/deltA0B2T2 + (B2*phiA0B2T2*tmp181)/(deltA0B2T2*T2)))/B2)
        - 0.5*(tmp199*tmp212) - 0.5*(tmp201*tmp216) - tmp203*(-0.5 + 2*LogB2 - (phiA0B2T1*(-A0 + B2 - T1))/T1 - 0.5*(LogA0*LogB2) + 0.5*(LogA0*LogT1) - 0.5*(LogB2*LogT1) + 0.5*(LogT1*(A0 - B2 - T1))/B2
        + 0.5*(deltA0B2T1*phiA0B2T1)/(B2*T1) + 0.5*(LogA0*(-A0 - B2 + T1))/B2 - 0.5*(deltA0B2T1*((B2*phiA0B2T1*tmp177)/(deltA0B2T1*T1) + tmp86/deltA0B2T1))/B2);
    deriv->DT1c2b =
        (ht*ht)*(0.125*(B1*(1 - c2t)*(-1 + LogB1))/c2b - 0.125*(B2*(1 - c2t)*(-1 + LogB2))/c2b + 0.125*(B1*(1 - c2t)*(-1 + LogB1)*(-1 + LogT1))/c2b - 0.125*(B2*(1 - c2t)*(-1 + LogB2)*(-1 + LogT1))/c2b)
        + (hb*hb)*(-(0.125*(B1*(1 + c2t)*(-1 + LogB1))/c2b) + 0.125*(B2*(1 + c2t)*(-1 + LogB2))/c2b - 0.125*(B1*(1 + c2t)*(-1 + LogB1)*(-1 + LogT1))/c2b + 0.125*(B2*(1 + c2t)*(-1 + LogB2)*(-1 + LogT1))/c2b)
        - 0.5*(tmp214*((cbe*cbe)*(hb*hb)*(-(0.125*(b*(1 + c2t))/c2b) + 0.25*(mb*mt*s2t)/s2b + 0.125*((1 - c2t)*t)/c2b + 0.25*((1 + c2t)*mb*Xb)/s2b + 0.25*(mt*s2t*Xb)/c2b + 0.125*((1 + c2t)*(Xb*Xb))/c2b)
        - cbe*hb*ht*sbe*(mb*s2t*tmp23 + 2*mb*mt*tmp57 + 0.25*(s2t*(b + t))/s2b + 0.5*(mt*tmp130)/s2b + 0.25*(s2t*Xb*Xt)/s2b) + (ht*ht)*(sbe*sbe)*(0.125*(b*(1 - c2t))/c2b + 0.25*(mb*mt*s2t)/s2b
        - 0.125*((1 + c2t)*t)/c2b +0.25*((1 - c2t)*mb*Xt)/s2b - 0.25*(mt*s2t*Xt)/c2b - 0.125*((1 - c2t)*(Xt*Xt))/c2b ))) - 0.5*(tmp213*((cbe*cbe)*(hb*hb)*(0.125*(b*(1 + c2t))/c2b - 0.25*(mb*mt*s2t)/s2b
        - 0.125*((1 - c2t)*t)/c2b - 0.25*((1 + c2t)*mb*Xb)/s2b - 0.25*(mt*s2t*Xb)/c2b - 0.125*((1 + c2t)*(Xb*Xb))/c2b) - cbe*hb*ht*sbe*(mb*s2t*tmp24 + 2*mb*mt*tmp58 - 0.25*(s2t*(b + t))/s2b - 0.5*(mt*tmp130)/s2b - 0.25*(s2t*Xb*Xt)/s2b)
        + (ht*ht)*(sbe*sbe)* (-(0.125*(b*(1 - c2t))/c2b) - 0.25*(mb*mt*s2t)/s2b + 0.125*((1 + c2t)*t)/c2b - 0.25*((1 - c2t)*mb*Xt)/s2b + 0.25*(mt*s2t*Xt)/c2b + 0.125*((1 - c2t)*(Xt*Xt))/c2b )));
    deriv->DT1c2b = deriv->DT1c2b
        - tmp239*((hb*hb)*(sbe*sbe)*(-(0.125*(b*(1 + c2t))/c2b) + 0.25*(mb*mt*s2t)/s2b + 0.125*((1 - c2t)*t)/c2b + 0.25*((1 + c2t)*mb*Yb)/s2b + 0.25*(mt*s2t*Yb)/c2b + 0.125*((1 + c2t)*(Yb*Yb))/c2b)
        + cbe*hb*ht*sbe*(mb*s2t*tmp39 + 2*mb*mt*tmp57 + 0.25*(s2t*(b + t))/s2b + 0.5*(mt*tmp156)/s2b + 0.25*(s2t*Yb*Yt)/s2b)
        + (cbe*cbe)*(ht*ht)*(0.125*(b*(1 - c2t))/c2b + 0.25*(mb*mt*s2t)/s2b - 0.125*((1 + c2t)*t)/c2b + 0.25*((1 - c2t)*mb*Yt)/s2b - 0.25*(mt*s2t*Yt)/c2b - 0.125*((1 - c2t)*(Yt*Yt))/c2b))
        - tmp238*((hb*hb)*(sbe*sbe)*(0.125*(b*(1 + c2t))/c2b - 0.25*(mb*mt*s2t)/s2b - 0.125*((1 - c2t)*t)/c2b - 0.25*((1 + c2t)*mb*Yb)/s2b - 0.25*(mt*s2t*Yb)/c2b - 0.125*((1 + c2t)*(Yb*Yb))/c2b)
        + cbe*hb*ht*sbe*(mb*s2t*tmp40 + 2*mb*mt*tmp58 - 0.25*(s2t*(b + t))/s2b - 0.5*(mt*tmp156)/s2b - 0.25*(s2t*Yb*Yt)/s2b)
        + (cbe*cbe)*(ht*ht)*(-(0.125*(b*(1 - c2t))/c2b) - 0.25*(mb*mt*s2t)/s2b + 0.125*((1 + c2t)*t)/c2b - 0.25*((1 - c2t)*mb*Yt)/s2b + 0.25*(mt*s2t*Yt)/c2b + 0.125*((1 - c2t)*(Yt*Yt))/c2b));
    deriv->DT2c2b =
        (hb*hb)*(-(0.125*(B1*(1 - c2t)*(-1 + LogB1))/c2b) + 0.125*(B2*(1 - c2t)*(-1 + LogB2))/c2b - 0.125*(B1*(1 - c2t)*(-1 + LogB1)*(-1 + LogT2))/c2b + 0.125*(B2*(1 - c2t)*(-1 + LogB2)*(-1 + LogT2))/c2b)
        + (ht*ht)*(0.125*(B1*(1 + c2t)*(-1 + LogB1))/c2b - 0.125*(B2*(1 + c2t)*(-1 + LogB2))/c2b + 0.125*(B1*(1 + c2t)*(-1 + LogB1)*(-1 + LogT2))/c2b - 0.125*(B2*(1 + c2t)*(-1 + LogB2)*(-1 + LogT2))/c2b)
        - 0.5*(tmp218*((cbe*cbe)*(hb*hb)*(-(0.125*(b*(1 - c2t))/c2b) - 0.25*(mb*mt*s2t)/s2b + 0.125*((1 + c2t)*t)/c2b + 0.25*((1 - c2t)*mb*Xb)/s2b - 0.25*(mt*s2t*Xb)/c2b + 0.125*((1 - c2t)*(Xb*Xb))/c2b)
        - cbe*hb*ht*sbe*(-(mb*s2t*tmp23) + 2*mb*mt*tmp58 - 0.25*(s2t*(b + t))/s2b + 0.5*(mt*tmp131)/s2b - 0.25*(s2t*Xb*Xt)/s2b)
        + (ht*ht)*(sbe*sbe)*(0.125*(b*(1 + c2t))/c2b - 0.25*(mb*mt*s2t)/s2b - 0.125*((1 - c2t)*t)/c2b + 0.25*((1 + c2t)*mb*Xt)/s2b + 0.25*(mt*s2t*Xt)/c2b - 0.125*((1 + c2t)*(Xt*Xt))/c2b)))
        - 0.5*(tmp217*((cbe*cbe)*(hb*hb)*(0.125*(b*(1 - c2t))/c2b + 0.25*(mb*mt*s2t)/s2b - 0.125*((1 + c2t)*t)/c2b
        - 0.25*((1 - c2t)*mb*Xb)/s2b + 0.25*(mt*s2t*Xb)/c2b - 0.125*((1 - c2t)*(Xb*Xb))/c2b ) - cbe*hb*ht*sbe*(-(mb*s2t*tmp24) + 2*mb*mt*tmp57 + 0.25*(s2t*(b + t))/s2b - 0.5*(mt*tmp131)/s2b + 0.25*(s2t*Xb*Xt)/s2b)
        + (ht*ht)*(sbe*sbe)*(-(0.125*(b*(1 + c2t))/c2b) + 0.25*(mb*mt*s2t)/s2b + 0.125*((1 - c2t)*t)/c2b - 0.25*((1 + c2t)*mb*Xt)/s2b - 0.25*(mt*s2t*Xt)/c2b + 0.125*((1 + c2t)*(Xt*Xt))/c2b)));
    deriv->DT2c2b = deriv->DT2c2b
        - tmp223*((hb*hb)*(sbe*sbe)*(-(0.125*(b*(1 - c2t))/c2b) - 0.25*(mb*mt*s2t)/s2b + 0.125*((1 + c2t)*t)/c2b + 0.25*((1 - c2t)*mb*Yb)/s2b - 0.25*(mt*s2t*Yb)/c2b + 0.125*((1 - c2t)*(Yb*Yb))/c2b)
        + cbe*hb*ht*sbe*(-(mb*s2t*tmp39) + 2*mb*mt*tmp58 - 0.25*(s2t*(b + t))/s2b + 0.5*(mt*tmp157)/s2b - 0.25*(s2t*Yb*Yt)/s2b)
        + (cbe*cbe)*(ht*ht)*(0.125*(b*(1 + c2t))/c2b - 0.25*(mb*mt*s2t)/s2b - 0.125*((1 - c2t)*t)/c2b + 0.25*((1 + c2t)*mb*Yt)/s2b + 0.25*(mt*s2t*Yt)/c2b - 0.125*((1 + c2t)*(Yt*Yt))/c2b))
        - tmp222*((hb*hb)*(sbe*sbe)*(0.125*(b*(1 - c2t))/c2b + 0.25*(mb*mt*s2t)/s2b - 0.125*((1 + c2t)*t)/c2b - 0.25*((1 - c2t)*mb*Yb)/s2b + 0.25*(mt*s2t*Yb)/c2b - 0.125*((1 - c2t)*(Yb*Yb))/c2b)
        + cbe*hb*ht*sbe*(-(mb*s2t*tmp40) + 2*mb*mt*tmp57 + 0.25*(s2t*(b + t))/s2b - 0.5*(mt*tmp157)/s2b + 0.25*(s2t*Yb*Yt)/s2b)
        + (cbe*cbe)*(ht*ht)*(-(0.125*(b*(1 + c2t))/c2b) + 0.25*(mb*mt*s2t)/s2b + 0.125*((1 - c2t)*t)/c2b - 0.25*((1 + c2t)*mb*Yt)/s2b - 0.25*(mt*s2t*Yt)/c2b + 0.125*((1 + c2t)*(Yt*Yt))/c2b));
    deriv->Dc2tc2b = (hb*hb)*tmp19 + (ht*ht)*tmp19
        - tmp89*((hb*hb)*(sbe*sbe)*tmp38 + (cbe*cbe)*(ht*ht)*tmp49 + cbe*hb*ht*sbe*(-(0.25*(mb*mt)/(c2b*c2t)) - 0.125*(b + t)/(s2b*s2t) - 0.5*(mb*tmp39)/s2t + 0.5*(mt*tmp43)/s2b - 0.125*(Yb*Yt)/(s2b*s2t)))
        - tmp108*((hb*hb)*(sbe*sbe)*tmp38 + (cbe*cbe)*(ht*ht)*tmp49 + cbe*hb*ht*sbe*(-(0.25*(mb*mt)/(c2b*c2t)) - 0.125*(b + t)/(s2b*s2t) + 0.5*(mb*tmp40)/s2t - 0.5*(mt*tmp44)/s2b - 0.125*(Yb*Yt)/(s2b*s2t)))
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*((cbe*cbe)*(hb*hb)*tmp22 + (ht*ht)*(sbe*sbe)*tmp33 - cbe*hb*ht*sbe*(-(0.25*(mb*mt)/(c2b*c2t)) - 0.125*(b + t)/(s2b*s2t) - 0.5*(mb*tmp23)/s2t + 0.5*(mt*tmp27)/s2b - 0.125*(Xb*Xt)/(s2b*s2t))))
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*((cbe*cbe)*(hb*hb)*tmp22 + (ht*ht)*(sbe*sbe)*tmp33 - cbe*hb*ht*sbe*(-(0.25*(mb*mt)/(c2b*c2t)) - 0.125*(b + t)/(s2b*s2t) + 0.5*(mb*tmp24)/s2t - 0.5*(mt*tmp28)/s2b - 0.125*(Xb*Xt)/(s2b*s2t))))
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*((cbe*cbe)*(hb*hb)*tmp21 + (ht*ht)*(sbe*sbe)*tmp32 - cbe*hb*ht*sbe*(0.25*(mb*mt)/(c2b*c2t) + 0.125*(b + t)/(s2b*s2t) - 0.5*(mb*tmp24)/s2t - 0.5*(mt*tmp27)/s2b + 0.125*(Xb*Xt)/(s2b*s2t))))
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*((cbe*cbe)*(hb*hb)*tmp21 + (ht*ht)*(sbe*sbe)*tmp32 - cbe*hb*ht*sbe*(0.25*(mb*mt)/(c2b*c2t) + 0.125*(b + t)/(s2b*s2t) + 0.5*(mb*tmp23)/s2t + 0.5*(mt*tmp28)/s2b + 0.125*(Xb*Xt)/(s2b*s2t))));
    deriv->Dc2tc2b = deriv->Dc2tc2b
        - tmp88*((hb*hb)*(sbe*sbe)*tmp37 + (cbe*cbe)*(ht*ht)*tmp48 + cbe*hb*ht*sbe*(0.25*(mb*mt)/(c2b*c2t) + 0.125*(b + t)/(s2b*s2t) - 0.5*(mb*tmp40)/s2t - 0.5*(mt*tmp43)/s2b + 0.125*(Yb*Yt)/(s2b*s2t)))
        - tmp109*((hb*hb)*(sbe*sbe)*tmp37 + (cbe*cbe)*(ht*ht)*tmp48 + cbe*hb*ht*sbe*(0.25*(mb*mt)/(c2b*c2t) + 0.125*(b + t)/(s2b*s2t) + 0.5*(mb*tmp39)/s2t + 0.5*(mt*tmp44)/s2b + 0.125*(Yb*Yt)/(s2b*s2t)));
    deriv->Dcptpb = -2*cbe*hb*ht*mb*mt*sbe*tmp108*tmp56
        + cbe*hb*ht*mb*mt*sbe*(-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*tmp56
        + cbe*hb*ht*mb*mt*sbe*(-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*tmp56
        - 2*cbe*hb*ht*mb*mt*sbe*tmp109*tmp59
        + cbe*hb*ht*mb*mt*sbe*(-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*tmp59
        + cbe*hb*ht*mb*mt*sbe*(-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*tmp59
        - 2*cbe*hb*ht*mb*mt*sbe*tmp59*tmp88 - 2*cbe*hb*ht*mb*mt*sbe*tmp56*tmp89
        - 4*cbe*hb*ht*mb*mt*sbe*(-2*A0*LogA0 - 2*b*Logb - 2*Logt*t - 0.5*(Logb*Logt*(A0 - b - t)) - 0.5*(LogA0*Logt*(-A0 + b - t)) + 0.5*(deltA0bt*phiA0bt)/t - 0.5*(LogA0*Logb*(-A0 - b + t)) + 2.5*(A0 + b + t) + 0.5*tmp76);
    deriv->Dcpttptb =
        0.25*(cbe*hb*ht*s2b*s2t*sbe*(-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*Xb*Xt)
        - 0.25*(cbe*hb*ht*s2b*s2t*sbe*(-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*Xb*Xt)
        - 0.25*(cbe*hb*ht*s2b*s2t*sbe*(-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*Xb*Xt)
        + 0.25*(cbe*hb*ht*s2b*s2t*sbe*(-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*Xb*Xt)
        + 0.5*(cbe*hb*ht*s2b*s2t*sbe*tmp108*Yb*Yt) - 0.5*(cbe*hb*ht*s2b*s2t*sbe*tmp109*Yb*Yt) - 0.5*(cbe*hb*ht*s2b*s2t*sbe*tmp88*Yb*Yt) + 0.5*(cbe*hb*ht*s2b*s2t*sbe*tmp89*Yb*Yt);
    deriv->Dcpbptt = -2*hb*ht*mb*mu*s2t*tmp113
        - cbe*hb*ht*sbe*tmp89*(mb*s2t*tmp154 - 0.5*(b*s2b*s2t)) - cbe*hb*ht*sbe*tmp108*(-(mb*s2t*tmp155) - 0.5*(b*s2b*s2t))
        - cbe*hb*ht*sbe*tmp109*(-(mb*s2t*tmp154) + 0.5*(b*s2b*s2t)) - cbe*hb*ht*sbe*tmp88*(mb*s2t*tmp155 + 0.5*(b*s2b*s2t))
        + 0.5*(cbe*hb*ht*sbe*(-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*(mb*s2t*tmp128 - 0.5*(b*s2b*s2t)))
        + 0.5*(cbe*hb*ht*sbe*(-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*(-(mb*s2t*tmp129) - 0.5*(b*s2b*s2t)))
        + 0.5*(cbe*hb*ht*sbe*(-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*(-(mb*s2t*tmp128) + 0.5*(b*s2b*s2t)))
        + 0.5*(cbe*hb*ht*sbe*(-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 +  LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*(mb*s2t*tmp129 + 0.5*(b*s2b*s2t)));
    deriv->Dcptptb = -2*hb*ht*mt*mu*s2b*tmp75
        - cbe*hb*ht*sbe*tmp89*(-(mt*s2b*tmp156) - 0.5*(s2b*s2t*t)) - cbe*hb*ht*sbe*tmp108*(mt*s2b*tmp157 - 0.5*(s2b*s2t*t))
        - cbe*hb*ht*sbe*tmp88*(mt*s2b*tmp156 + 0.5*(s2b*s2t*t)) - cbe*hb*ht*sbe*tmp109*(-(mt*s2b*tmp157) + 0.5*(s2b*s2t*t))
        + 0.5*(cbe*hb*ht*sbe*(-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*(-(mt*s2b*tmp130) - 0.5*(s2b*s2t*t)))
        + 0.5*(cbe*hb*ht*sbe*(-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*(mt*s2b*tmp131 - 0.5*(s2b*s2t*t)))
        + 0.5*(cbe*hb*ht*sbe*(-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*(mt*s2b*tmp130 + 0.5*(s2b*s2t*t)))
        + 0.5*(cbe*hb*ht*sbe*(-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*(-(mt*s2b*tmp131) + 0.5*(s2b*s2t*t)));
    deriv->Dcptmptt =
        -(tmp109*(0.5*(cbe*hb*ht*s2b*s2t*sbe*t)
        + (hb*hb)*(sbe*sbe)*(0.5*(mb*mt*s2b*s2t) - 0.5*((1 + c2b)*mt*s2t*Yb))
        + (cbe*cbe)*(ht*ht)*(0.5*(mb*mt*s2b*s2t) - 0.5*((1 - c2b)*mt*s2t*Yt))))
        - tmp89*(-(0.5*(cbe*hb*ht*s2b*s2t*sbe*t)) + (hb*hb)*(sbe*sbe)*(-(0.5*(mb*mt*s2b*s2t)) + 0.5*((1 + c2b)*mt*s2t*Yb)) + (cbe*cbe)*(ht*ht)*(-(0.5*(mb*mt*s2b*s2t)) + 0.5*((1 - c2b)*mt*s2t*Yt)))
        - tmp108*(-(0.5*(cbe*hb*ht*s2b*s2t*sbe*t)) + (hb*hb)*(sbe*sbe)*(-(0.5*(mb*mt*s2b*s2t)) - 0.5*((1 - c2b)*mt*s2t*Yb)) + (cbe*cbe)*(ht*ht)*(-(0.5*(mb*mt*s2b*s2t)) - 0.5*((1 + c2b)*mt*s2t*Yt)))
        - 0.25*((ht*ht)*(-2*mt*s2t*(sbe*sbe)*tmp115*Xt + 2*mt*s2t*(sbe*sbe)*tmp94*Xt - 4*(cbe*cbe)*mt*s2t*tmp114*Yt + 4*(cbe*cbe)*mt*s2t*tmp93*Yt))
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*(-(0.5*(cbe*hb*ht*s2b*s2t*sbe*t))
        + (cbe*cbe)*(hb*hb)*(0.5*(mb*mt*s2b*s2t) - 0.5*((1 + c2b)*mt*s2t*Xb)) + (ht*ht)*(sbe*sbe)*(0.5*(mb*mt*s2b*s2t) - 0.5*((1 - c2b)*mt*s2t*Xt))))
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)*(0.5*(cbe*hb*ht*s2b*s2t*sbe*t)
        + (cbe*cbe)*(hb*hb)*(-(0.5*(mb*mt*s2b*s2t)) + 0.5*((1 + c2b)*mt*s2t*Xb)) + (ht*ht)*(sbe*sbe)*(-(0.5*(mb*mt*s2b*s2t)) + 0.5*((1 - c2b)*mt*s2t*Xt)))) - 0.5*((-5*B1 + 4*B1*LogB1
        + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*(0.5*(cbe*hb*ht*s2b*s2t*sbe*t) + (cbe*cbe)*(hb*hb)*(-(0.5*(mb*mt*s2b*s2t)) - 0.5*((1 - c2b)*mt*s2t*Xb))
        + (ht*ht)*(sbe*sbe)*(-(0.5*(mb*mt*s2b*s2t)) - 0.5*((1 + c2b)*mt*s2t*Xt)))) - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1)
        - 2*(-B1 + T1)*tmp169)*(-(0.5*(cbe*hb*ht*s2b*s2t*sbe*t)) + (cbe*cbe)*(hb*hb)*(0.5*(mb*mt*s2b*s2t) + 0.5*((1 - c2b)*mt*s2t*Xb)) + (ht*ht)*(sbe*sbe)*(0.5*(mb*mt*s2b*s2t) + 0.5*((1 + c2b)*mt*s2t*Xt))));
    deriv->Dcptmptt = deriv->Dcptmptt - tmp88*(0.5*(cbe*hb*ht*s2b*s2t*sbe*t)
        + (hb*hb)*(sbe*sbe)*(0.5*(mb*mt*s2b*s2t) + 0.5*((1 - c2b)*mt*s2t*Yb))
        + (cbe*cbe)*(ht*ht)*(0.5*(mb*mt*s2b*s2t) + 0.5*((1 + c2b)*mt*s2t*Yt)));
    deriv->Dcpbmptb = -(tmp89*(-(0.5*(b*cbe*hb*ht*s2b*s2t*sbe)) + (hb*hb)*(sbe*sbe)*(-(0.5*(mb*mt*s2b*s2t)) - 0.5*((1 + c2t)*mb*s2b*Yb)) + (cbe*cbe)*(ht*ht)*(-(0.5*(mb*mt*s2b*s2t)) - 0.5*((1 - c2t)*mb*s2b*Yt)))) - 0.25*((hb*hb)*(2*(cbe*cbe)*(-10*B1 + 4*B1*LogB1
        + LogB1*(4*B1 - 2*B1*LogB1))*mb*s2b*Xb - 2*(cbe*cbe)*(-10*B2 + 4*B2*LogB2 + LogB2*(4*B2 - 2*B2*LogB2))*mb*s2b*Xb + 4*mb*s2b*(sbe*sbe)*Yb*(2*A0*LogA0 + 4*B1*LogB1 - A0*LogA0*LogB1
        - 2.5*(A0 + 2*B1) + 0.5*((A0 - 2*B1)*(LogB1*LogB1)) - 0.5*(deltA0B1B1*phiA0B1B1)/B1) - 4*mb*s2b*(sbe*sbe)*Yb*(2*A0*LogA0 + 4*B2*LogB2 - A0*LogA0*LogB2 - 2.5*(A0 + 2*B2) + 0.5*((A0 - 2*B2)*(LogB2*LogB2)) - 0.5*(deltA0B2B2*phiA0B2B2)/B2)))
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170)* (0.5*(b*cbe*hb*ht*s2b*s2t*sbe) + (cbe*cbe)*(hb*hb)*(-(0.5*(mb*mt*s2b*s2t)) - 0.5*((1 + c2t)*mb*s2b*Xb)) + (ht*ht)*(sbe*sbe)*(-(0.5*(mb*mt*s2b*s2t)) - 0.5*((1 - c2t)*mb*s2b*Xt))))
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169)*(-(0.5*(b*cbe*hb*ht*s2b*s2t*sbe)) + (cbe*cbe)*(hb*hb)*(0.5*(mb*mt*s2b*s2t) + 0.5*((1 + c2t)*mb*s2b*Xb)) + (ht*ht)*(sbe*sbe)*(0.5*(mb*mt*s2b*s2t) + 0.5*((1 - c2t)*mb*s2b*Xt))))
        - 0.5*((-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173)*(-(0.5*(b*cbe*hb*ht*s2b*s2t*sbe)) + (cbe*cbe)*(hb*hb)*(0.5*(mb*mt*s2b*s2t) - 0.5*((1 - c2t)*mb*s2b*Xb)) + (ht*ht)*(sbe*sbe)*(0.5*(mb*mt*s2b*s2t) - 0.5*((1 + c2t)*mb*s2b*Xt))))
        - 0.5*((-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172)*(0.5*(b*cbe*hb*ht*s2b*s2t*sbe) + (cbe*cbe)*(hb*hb)*(-(0.5*(mb*mt*s2b*s2t)) + 0.5*((1 - c2t)*mb*s2b*Xb)) + (ht*ht)*(sbe*sbe)*(-(0.5*(mb*mt*s2b*s2t)) + 0.5*((1 + c2t)*mb*s2b*Xt))));
    deriv->Dcpbmptb = deriv->Dcpbmptb
        - tmp88*(0.5*(b*cbe*hb*ht*s2b*s2t*sbe) + (hb*hb)*(sbe*sbe)*(0.5*(mb*mt*s2b*s2t) + 0.5*((1 + c2t)*mb*s2b*Yb)) + (cbe*cbe)*(ht*ht)*(0.5*(mb*mt*s2b*s2t) + 0.5*((1 - c2t)*mb*s2b*Yt)))
        - tmp109*(0.5*(b*cbe*hb*ht*s2b*s2t*sbe) + (hb*hb)*(sbe*sbe)*(0.5*(mb*mt*s2b*s2t) - 0.5*((1 - c2t)*mb*s2b*Yb)) + (cbe*cbe)*(ht*ht)*(0.5*(mb*mt*s2b*s2t) - 0.5*((1 + c2t)*mb*s2b*Yt)))
        - tmp108*(-(0.5*(b*cbe*hb*ht*s2b*s2t*sbe)) + (hb*hb)*(sbe*sbe)*(-(0.5*(mb*mt*s2b*s2t)) + 0.5*((1 - c2t)*mb*s2b*Yb)) + (cbe*cbe)*(ht*ht)*(-(0.5*(mb*mt*s2b*s2t)) + 0.5*((1 + c2t)*mb*s2b*Yt)));
    deriv->Dspbmptbspbptt = - (0.5*(b*cbe*hb*ht*s2b*s2t*sbe*tmp108)) + 0.5*(b*cbe*hb*ht*s2b*s2t*sbe*tmp109)
        - 0.25*(b*cbe*hb*ht*s2b*s2t*sbe*(-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169))
        + 0.25*(b*cbe*hb*ht*s2b*s2t*sbe*(-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170))
        + 0.25*(b*cbe*hb*ht*s2b*s2t*sbe*(-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172))
        - 0.25*(b*cbe*hb*ht*s2b*s2t*sbe*(-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173))
        + 0.5*(b*cbe*hb*ht*s2b*s2t*sbe*tmp88) - 0.5*(b*cbe*hb*ht*s2b*s2t*sbe*tmp89);
    deriv->Dsptmpttsptptb = -(0.5*(cbe*hb*ht*s2b*s2t*sbe*t*tmp108)) + 0.5*(cbe*hb*ht*s2b*s2t*sbe*t*tmp109)
        - 0.25*(cbe*hb*ht*s2b*s2t*sbe*t*(-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169))
        + 0.25*(cbe*hb*ht*s2b*s2t*sbe*t*(-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170))
        + 0.25*(cbe*hb*ht*s2b*s2t*sbe*t*(-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172))
        - 0.25*(cbe*hb*ht*s2b*s2t*sbe*t*(-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173))
        + 0.5*(cbe*hb*ht*s2b*s2t*sbe*t*tmp88) - 0.5*(cbe*hb*ht*s2b*s2t*sbe*t*tmp89);
    deriv->Dsptmpttspbmptb = -(tmp108*tmp11) - tmp109*tmp12 - tmp12*tmp88 - tmp11*tmp89
        - 0.5*(tmp14*(-5*B1 + 4*B1*LogB1 + (LogT1*LogT1)*(B1 - T1) - 5*T1 + LogT1*(-2*B1*LogB1 + 4*T1) - 2*(-B1 + T1)*tmp169))
        - 0.5*(tmp13*(-5*B2 + 4*B2*LogB2 + (LogT1*LogT1)*(B2 - T1) - 5*T1 + LogT1*(-2*B2*LogB2 + 4*T1) - 2*(-B2 + T1)*tmp170))
        - 0.5*(tmp13*(-5*B1 + 4*B1*LogB1 + (LogT2*LogT2)*(B1 - T2) - 5*T2 + LogT2*(-2*B1*LogB1 + 4*T2) - 2*(-B1 + T2)*tmp172))
        - 0.5*(tmp14*(-5*B2 + 4*B2*LogB2 + (LogT2*LogT2)*(B2 - T2) - 5*T2 + LogT2*(-2*B2*LogB2 + 4*T2) - 2*(-B2 + T2)*tmp173));
    return;

}

//     SOME AUXILIARY FUNCTIONS CALLED BY THE DSZ, BDSZ & DDS ROUTINES
//
//     Last updates:
//
//                 24/11/2003: 1) phi expansion around lambda=0 removed
//
//                 06/08/2003: 1) phi expansion around x/z=0,y/z=0
//
//                 13/05/2003: 1) new routine for the complex dilogarithm
//                             2) phi expansion around lambda=0
//                             3) more Passarino-Veltman functions
//


double myAA(double m, double q)
{
    double myAA;

    if (m != 0.0)
       myAA = m*(1.0 - log(m/q));
    else
       myAA = 0.0;

    return myAA;
}



double myB0(double q, double m1, double m2, double mu2)
{
    // from Degrassi and Sirlin, Phys. Rev. D46 (1992) 3104.
    double result;

    if (q == 0.0)
    {
        if (m1 == 0.0 && m2 != 0.0)
            result = 1.0 - log(m2/mu2);
        else if (m1 != 0.0 && m2 == 0.0)
            result = 1.0 - log(m1/mu2);
        else if (m1 == m2)
            result = -log(m1/mu2);
        else
            result = 1.0 - log(m2/mu2) + m1/(m1-m2)*log(m2/m1);
    }
    else
    {
        if (m1 == 0.0 && m2 != 0.0)
        {
            if (m2 != q)
                result = -(log(m2/mu2)-2.0-(m2/q-1.0)*log(fabs(1.0-q/m2)));
            else
                result = -(log(m2/mu2) - 2.0);
        }
        else if (m2 == 0.0 && m1 != 0.0)
        {
            if (m1 != q)
                result = -(log(m1/mu2)-2.0-(m1/q-1.0)*log(fabs(1.0-q/m1)));
            else
                result = -(log(m1/mu2) - 2.0);
        }
        else if (m2 == 0.0 && m1 == 0.0)
            result = -(log(q/mu2) - 2.0); // cut the imaginary part (I Pi)
        else
            result = -(log(q/mu2)-2.0 + 1.0/2.0*(1.0 + (m1/q-m2/q))*log(m1/q)
                       + 1.0/2.0*(1.0 - (m1/q-m2/q))*log(m2/q) + 2.0*Omega(m1/q,m2/q));
    }

    return result;
}
      
//     function Omega(a,b) contained in myB0
double Omega(double a, double b)
{
    double Cbig = (a+b)/2.0 - ((a-b)*(a-b))/4.0 - 1.0/4.0;
    double result;

    if (Cbig > 0.0)
        result = sqrt(Cbig)*(atan((1.0 + a - b)/(2.0*sqrt(Cbig)))
                            + atan((1.0 - a + b)/(2.0*sqrt(Cbig))));
    else if (Cbig < 0.0)
    {
        Cbig = -Cbig;
        result = 1.0/2.0*sqrt(Cbig)*log((a/2.0 + b/2.0 - 1.0/2.0 - sqrt(Cbig))
                                        /(a/2.0 + b/2.0 - 1.0/2.0 + sqrt(Cbig)));
    }
    else
        result = 0.0;

    return result;
}

double myB1(double p, double m1, double m2, double q)
{
    double result;

    if (p == 0.0)
        result = (1.0-log(m2/q)+(m1*m1)/((m1-m2)*(m1-m2))*log(m2/m1)
                  +(m1+m2)/(m1-m2)/2.0)/2.0;
    else
        result = (myAA(m2,q)-myAA(m1,q)+(p+m1-m2)*myB0(p,m1,m2,q))/2.0/p;

    return result;
}

double myG(double p, double m1, double m2, double q)
{
    return (p-m1-m2)*myB0(p,m1,m2,q) - myAA(m1,q) - myAA(m2,q);
}
      

double phi(double x, double y, double z)
{
    // from Davydychev and Tausk, Nucl. Phys. B397 (1993) 23
    if (x <= z && y <= z)
        return myphi(x,y,z);
    else if (z <= x && y <= x)
        return z/x*myphi(z,y,x);
    else if (z <= y && x <= y)
        return z/y*myphi(z,x,y);

    return NAN;
}
      

double myphi(double x, double y, double z)
{
    const double Pi = 3.14159265358979;
    double u = x/z;
    double v = y/z;

    if (u <= 1e-8)
    {
        if (v != 1.0)
            return (log(u)*log(v)+2.0*Li2(1.0-v))/(1.0-v);
        else
            return 2.0-log(u);
    }
    else if (v <= 1e-8)
    {
        if (u != 1.0)
            return (log(v)*log(u)+2.0*Li2(1.0-u))/(1.0-u);
        else
            return 2.0-log(v);
    }
    else
    {
        complex<double> clam;
        if (((1.0-u-v)*(1.0-u-v)) >= 4.0*u*v)
            clam = complex<double>(sqrt(((1.0-u-v)*(1.0-u-v)) - 4.0*u*v), 0.0);
        else
            clam = complex<double>(0.0, sqrt(4.0*u*v - ((1.0-u-v)*(1.0-u-v))));

        complex<double> cxp = (1.0+(u-v)-clam)/2.0;
        complex<double> cxm = (1.0-(u-v)-clam)/2.0;

        // phi function from eq. (A4)
        complex<double> ccphi = (2.0*log(cxp)*log(cxm) - log(u)*log(v)
                                - 2.0*(CLI2(cxp) + CLI2(cxm)) + (Pi*Pi)/3.0)/clam;
        return real(ccphi);
    }
}

double delt(double x, double y, double z)
{
    return (x*x) + (y*y) + (z*z) - 2.0*(x*y + x*z + y*z);
}

double Li2(double x)
{
    return real(CLI2(complex<double>(x,0.0)));
}



complex<double> CLI2(complex<double> z)
{
    return CSPEN(z);
}


//CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
//       SPENCE-FUNKTION KOMPLEX, FREI NACH HOLLIK                     C
//---------------------------------------------------------------------C
//       20.07.83    LAST CHANGED 10.05.89        ANSGAR DENNER        C
//CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

//     BEACHTE:                 B(N)=B2N
//     B(1)=1./6.
//     B(2)=-1./30.
//     B(3)=1./42.
//     B(4)=-1./30.
//     B(5)=5./66.
//     B(6)=-691./2730.
//     B(7)=7./6.
//     B(8)=-3617./510.
//     B(9)=43867./798.
//     PI=3.1415926535897932384
//     PI*PI/6.=1.6449..., PI*PI/3=3.28986...

complex<double> CSPEN(complex<double> zz)
{
    const double B[9] = {
        0.1666666666666666666666666667,
        -0.0333333333333333333333333333,
        0.0238095238095238095238095238,
        -0.0333333333333333333333333333,
        0.0757575757575757575757575758,
        -0.2531135531135531135531135531,
        1.1666666666666666666666666667,
        -7.09215686274509804,
        54.97117794486215539
    };

    complex<double> z = zz*complex<double>(1.0,0.0);
    double rz = real(z);
    double az = abs(z);
    complex<double> one(1.0,0.0);
    double a1 = abs(one-z);

    if (az < 1e-20)
        return -log(one-z);
    if (static_cast<float>(rz) == 1.0f && static_cast<float>(imag(z)) == 0.0f)
        return 1.64493406684822643;

    int branch;
    complex<double> w;
    if (rz <= 0.5)
    {
        if (az <= 1.0)
        {
            branch = 0;
            w = -log(one-z);
        }
        else
        {
            branch = 1;
            w = -log(one-one/z);
        }
    }
    else if (a1 <= 1.0)
    {
        branch = 2;
        w = -log(z);
    }
    else
    {
        branch = 3;
        w = log(one-one/z);
    }

    complex<double> sum = w-0.25*w*w;
    complex<double> u = w;
    if (abs(u) >= 1e-10)
    {
        for (int k = 1; k <= 9; ++k)
        {
            u = u*w*w/double(2*k*(2*k+1));
            if (abs(u*B[k-1]/sum) < 1e-20)
                break;
            sum = sum+u*B[k-1];
        }
    }

    if (branch == 0)
        return sum;
    if (branch == 1)
        return -sum-1.64493406684822643-0.5*(log(-z)*log(-z));
    if (branch == 2)
        return -sum+1.64493406684822643-log(z)*log(one-z);
    return sum+3.28986813369645287
           +0.5*(log(z-1.0)*log(z-1.0))-log(z)*log(one-z);
}
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//ccccccccccccccccc  Now add the last programs by Pietro on the tau's
//
//     Two-loop O(a_tau*a_bot) corrections to the Higgs masses 
//     and to the minimization conditions of the effective potential. 
//     Written by P. Slavich (e-mail: slavich@mppmu.mpg.de).
//     Based on unpublished work of P. Slavich.
//
//     Last update:  19/06/2003.
//
//     I/O PARAMETERS:
//     t = m_tau^2, b = m_bot^2, T1 = m_stau1^2, T2 = m_stau2^2,
//     B1 = m_sbot1^2, B2 = m_sbot2^2, st = sin(theta_stau), 
//     ct = cos(theta_stau), sb = sin(theta_sbot), cb = cos(theta_sbot),
//     q = Q^2 (ren. scale), mu = Higgs mixing parameter, tanb = tan(beta), 
//     vv = v^2,
//     Sij = 2-loop corrections to the CP-even Higgs mass matrix elements,
//     Si = 1/vi*dVeff/dvi = 2-loop corrections to the Higgs tadpoles,
//     DMA = 2-loop corrections to the CP-odd Higgs mass.
//
//     Notice: we assume that the 1-loop part is computed in terms of 
//             running (DRbar) parameters, evaluated at the scale Q. The 
//             parameters in the bottom/sbottom (tau/stau) sector should be
//             computed in term of the "resummed" bottom (tau) Yukawa coupling.
//
//


void SU_taubot(double t, double b, double T1, double T2, double B1, double B2, double st, double ct,
              double sb, double cb, double q, double mu, double tanb, double vv,
              double *S11, double *S12, double *S22)
{
    double pi = 3.14159265897;
    double mt = sqrt(t);
    double mb = sqrt(b);
    double s2t = 2.0*ct*st;
    double s2b = 2.0*cb*sb;
    double c2t = (ct*ct) - (st*st);
    double c2b = (cb*cb) - (sb*sb);
    double Xt = (T1-T2)*s2t/2.0/mt;
    double Xb = (B1-B2)*s2b/2.0/mb;
    double At = Xt - mu*tanb; // notice the sign convention for mu
    double Ab = Xb - mu*tanb;
    double cbe = cos(atan(tanb));
    double ht = sqrt(2.0/vv)*mt/cbe;
    double hb = sqrt(2.0/vv)*mb/cbe;
    double k = 3.0/((16.0*(pi*pi))*(16.0*(pi*pi)));
    double F1t, F2t, F3t, F4t, F1b, F2b, F3b, F4b, F5, F6, Ft, Fb, Gt, Gb, FAp;

    makefuncstau(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb,
                &F1t,&F2t,&F3t,&F4t,&F1b,&F2b,&F3b,&F4b,&F5,&F6,&Ft,&Fb,&Gt,&Gb,&FAp);

    *S11 = 2.0*(hb*hb)*(mb*mb)*F1b + 2.0*(hb*hb)*Ab*mb*s2b*F2b
        + 0.5*(hb*hb)*(Ab*Ab)*(s2b*s2b)*F3b
        + 2.0*(ht*ht)*(mt*mt)*F1t + 2.0*(ht*ht)*At*mt*s2t*F2t
        + 0.5*(ht*ht)*(At*At)*(s2t*s2t)*F3t
        + 2.0*hb*ht*mb*At*s2t*F4t + 2.0*ht*hb*mt*Ab*s2b*F4b
        + ht*hb*At*Ab*s2t*s2b*F5 + 4.0*ht*hb*mt*mb*F6;

    *S12 = (ht*ht)*mu*mt*s2t*F2t + 0.5*(ht*ht)*At*mu*(s2t*s2t)*F3t
        + (hb*hb)*mu*mb*s2b*F2b + 0.5*(hb*hb)*Ab*mu*(s2b*s2b)*F3b
        + ht*hb*mb*mu*s2t*F4t + hb*ht*mt*mu*s2b*F4b
        + 0.5*ht*hb*s2t*s2b*mu*(At+Ab)*F5 + 2.0*ht*hb*mt*mb*F6;

    *S22 = 0.5*(hb*hb)*(mu*mu)*(s2b*s2b)*F3b + 0.5*(ht*ht)*(mu*mu)*(s2t*s2t)*F3t
        + hb*ht*(mu*mu)*s2b*s2t*F5;

    *S11 = k*(*S11);
    *S12 = k*(*S12);
    *S22 = k*(*S22);
}

    
void SU_taubotodd(double t, double b, double T1, double T2, double B1, double B2, double st, double ct,
                  double sb, double cb, double q, double mu, double tanb, double vv, double *DMA)
{
    double pi = 3.14159265897;
    double mt = sqrt(t);
    double mb = sqrt(b);
    double s2t = 2.0*ct*st;
    double s2b = 2.0*cb*sb;
    double c2t = (ct*ct) - (st*st);
    double c2b = (cb*cb) - (sb*sb);
    double Xt = (T1-T2)*s2t/2.0/mt;
    double Xb = (B1-B2)*s2b/2.0/mb;
    double At = Xt - mu*tanb;
    double Ab = Xb - mu*tanb;
    double sbe = sin(atan(tanb));
    double cbe = cos(atan(tanb));
    double ht = sqrt(2.0/vv)*mt/cbe;
    double hb = sqrt(2.0/vv)*mb/cbe;
    double k = 3.0/((16.0*(pi*pi))*(16.0*(pi*pi)));
    double F1t, F2t, F3t, F4t, F1b, F2b, F3b, F4b, F5, F6, Ft, Fb, Gt, Gb, FAp;

    makefuncstau(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb,
                 &F1t,&F2t,&F3t,&F4t,&F1b,&F2b,&F3b,&F4b,&F5,&F6,&Ft,&Fb,&Gt,&Gb,&FAp);

    *DMA = -((ht*ht)*mu*At/(T1-T2)*Ft + (hb*hb)*mu*Ab/(B1-B2)*Fb + 2.0*ht*hb*FAp)/sbe/cbe;
    *DMA = k*(*DMA);
}

      
void SU_taubottad(double t, double b, double T1, double T2, double B1, double B2, double st, double ct,
                  double sb, double cb, double q, double mu, double tanb, double vv, double *S1, double *S2)
{
    double pi = 3.14159265897;
    double mt = sqrt(t);
    double mb = sqrt(b);
    double s2t = 2.0*ct*st;
    double s2b = 2.0*cb*sb;
    double c2t = (ct*ct) - (st*st);
    double c2b = (cb*cb) - (sb*sb);
    double Xt = (T1-T2)*s2t/2.0/mt;
    double Xb = (B1-B2)*s2b/2.0/mb;
    double At = Xt - mu*tanb;
    double Ab = Xb - mu*tanb;
    double sbe = sin(atan(tanb));
    double cbe = cos(atan(tanb));
    double k = 3.0/((16.0*(pi*pi))*(16.0*(pi*pi)));
    double F1t, F2t, F3t, F4t, F1b, F2b, F3b, F4b, F5, F6, Ft, Fb, Gt, Gb, FAp;

    makefuncstau(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb,
                 &F1t,&F2t,&F3t,&F4t,&F1b,&F2b,&F3b,&F4b,&F5,&F6,&Ft,&Fb,&Gt,&Gb,&FAp);

    double v1 = sqrt(vv)*cbe;
    double v2 = sqrt(vv)*sbe;
    *S1 = mt*At*s2t*Ft + mb*Ab*s2b*Fb + 2.0*(mt*mt)*Gt + 2.0*(mb*mb)*Gb;
    *S2 = mt*mu*tanb*s2t*Ft + mb*mu*tanb*s2b*Fb;
    *S1 = k*(*S1)/(v1*v1);
    *S2 = k*(*S2)/(v2*v2);
}

      

void makefuncstau(double t, double b, double T1, double T2, double B1, double B2,
                  double s2t, double c2t, double s2b, double c2b, double q, double mu, double vv, double tanb,
                  double *F1t, double *F2t, double *F3t, double *F4t, double *F1b, double *F2b,
                  double *F3b, double *F4b, double *F5, double *F6, double *Ft, double *Fb,
                  double *Gt, double *Gb, double *FAp)
{
    *F1t = tauF1q(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb);
    *F2t = tauF2q(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb);
    *F3t = tauF3q(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb);
    *F4t = tauF4q(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb);

    *F1b = tauF1q(b,t,B1,B2,T1,T2,s2b,c2b,s2t,c2t,q,mu,vv,tanb);
    *F2b = tauF2q(b,t,B1,B2,T1,T2,s2b,c2b,s2t,c2t,q,mu,vv,tanb);
    *F3b = tauF3q(b,t,B1,B2,T1,T2,s2b,c2b,s2t,c2t,q,mu,vv,tanb);
    *F4b = tauF4q(b,t,B1,B2,T1,T2,s2b,c2b,s2t,c2t,q,mu,vv,tanb);

    *F5 = tauF5q(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb);
    *F6 = tauF6q(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb);
    *Ft = tauFq(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb);
    *Gt = tauGq(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb);
    *Fb = tauFq(b,t,B1,B2,T1,T2,s2b,c2b,s2t,c2t,q,mu,vv,tanb);
    *Gb = tauGq(b,t,B1,B2,T1,T2,s2b,c2b,s2t,c2t,q,mu,vv,tanb);
    *FAp = tauFAq(t,b,T1,T2,B1,B2,s2t,c2t,s2b,c2b,q,mu,vv,tanb);
}

      
double tauF1q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb)
{
    double pippob = B1*(log(B1/q)-1.0) - B2*(log(B2/q)-1.0);
    double ht = sqrt(2.0*t/vv)/cos(atan(tanb));
    double hb = sqrt(2.0*b/vv)/cos(atan(tanb));

    return -0.5*ht*hb*s2t*s2b*(T1-T2)/T1/T2*pippob;
}

      
double tauF2q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb)
{
    double pippob = B1*(log(B1/q)-1.0) - B2*(log(B2/q)-1.0);
    double ht = sqrt(2.0*t/vv)/cos(atan(tanb));
    double hb = sqrt(2.0*b/vv)/cos(atan(tanb));

    return 0.5*ht*hb*s2b/s2t/T1/T2/(T1-T2)*pippob
           *((s2t*s2t)*((T1*T1)-(T2*T2)) + 2.0*(c2t*c2t)*T1*T2*log(T1/T2));
}

      
double tauF3q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb)
{
    double pippob = B1*(log(B1/q)-1.0) - B2*(log(B2/q)-1.0);
    double ht = sqrt(2.0*t/vv)/cos(atan(tanb));
    double hb = sqrt(2.0*b/vv)/cos(atan(tanb));

    return -0.5*ht*hb*s2b/s2t/T1/T2/((T1-T2)*(T1-T2))*pippob
           *((T1-T2)*((s2t*s2t)*((T1+T2)*(T1+T2)) - 8.0*(c2t*c2t)*T1*T2)
             -2.0*(3.0*(s2t*s2t) - 2.0)*T1*T2*(T1+T2)*log(T1/T2));
}

      
double tauF4q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb)
{
    double pippot = T1*(log(T1/q)-1.0) - T2*(log(T2/q)-1.0);
    double ht = sqrt(2.0*t/vv)/cos(atan(tanb));
    double hb = sqrt(2.0*b/vv)/cos(atan(tanb));

    return 0.5*ht*hb*s2b/s2t/(T1-T2)*log(B1/B2)
           *(2.0*(c2t*c2t)*pippot + (s2t*s2t)*(T1-T2)*log(T1*T2/(q*q)));
}

      
double tauF5q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb)
{
    double pippob = B1*(log(B1/q)-1.0) - B2*(log(B2/q)-1.0);
    double pippot = T1*(log(T1/q)-1.0) - T2*(log(T2/q)-1.0);
    double ht = sqrt(2.0*t/vv)/cos(atan(tanb));
    double hb = sqrt(2.0*b/vv)/cos(atan(tanb));

    return 0.5*hb*ht/s2b/s2t*
           (-4.0*pippob*pippot/(B1-B2)/(T1-T2)*(1.0-(c2b*c2b)*(c2t*c2t))
            + 2.0*pippot*(s2b*s2b)*(c2t*c2t)/(T1-T2)*log(B1*B2/(q*q))
            + 2.0*pippob*(s2t*s2t)*(c2b*c2b)/(B1-B2)*log(T1*T2/(q*q))
            + (s2t*s2t)*(s2b*s2b)*(log(B1/q)*log(T1/q) + log(B1/q)*log(T2/q)
            + log(B2/q)*log(T1/q) + log(B2/q)*log(T2/q)));
}

      
double tauF6q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb)
{
    double ht = sqrt(2.0*t/vv)/cos(atan(tanb));
    double hb = sqrt(2.0*b/vv)/cos(atan(tanb));

    return 0.5*ht*hb*s2t*s2b*log(B1/B2)*log(T1/T2);
}
    
double tauFq(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
             double s2b, double c2b, double q, double mu, double vv, double tanb)
{
    double pippob = B1*(log(B1/q)-1.0) - B2*(log(B2/q)-1.0);
    double pippot = T1*(log(T1/q)-1.0) - T2*(log(T2/q)-1.0);
    double ht = sqrt(2.0*t/vv)/cos(atan(tanb));
    double hb = sqrt(2.0*b/vv)/cos(atan(tanb));

    return 0.5*ht*hb*s2b/s2t/(T1-T2)*pippob
           *(2.0*(c2t*c2t)*pippot + (s2t*s2t)*(T1-T2)*log(T1*T2/(q*q)));
}

double tauGq(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
             double s2b, double c2b, double q, double mu, double vv, double tanb)
{
    double pippob = B1*(log(B1/q)-1.0) - B2*(log(B2/q)-1.0);
    double ht = sqrt(2.0*t/vv)/cos(atan(tanb));
    double hb = sqrt(2.0*b/vv)/cos(atan(tanb));

    return 0.5*hb*ht*s2b*s2t*pippob*log(T1/T2);
}


      
double tauFAq(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb)
{
    double pippob = B1*(log(B1/q)-1.0) - B2*(log(B2/q)-1.0);
    double pippot = T1*(log(T1/q)-1.0) - T2*(log(T2/q)-1.0);
    double ht = sqrt(2.0*t/vv)/cos(atan(tanb));
    double hb = sqrt(2.0*b/vv)/cos(atan(tanb));
    double Xt = (T1-T2)*s2t/2.0/sqrt(t);
    double Xb = (B1-B2)*s2b/2.0/sqrt(b);
    double At = Xt - mu*tanb;
    double Ab = Xb - mu*tanb;

    return 2.0*ht*hb*sqrt(t)*sqrt(b)*tanb*((Ab-At)*(Ab-At))*(mu*mu)/s2b/s2t
           /((T1-T2)*(T1-T2))/((B1-B2)*(B1-B2))*pippot*pippob;
}
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


void SU_tausqHiggs(double t, double A0, double BL, double T1, double T2, double st, double ct,
                   double q, double mu, double tb, double v2, int OS,
                   double *S11, double *S22, double *S12)
{

//     Two-loop O(a_tau^2) corrections to the CP-even Higgs mass matrix. 
//     Routine written by P. Slavich (e-mail: slavich@mppmu.mpg.de).
//     Based on A. Brignole, G. Degrassi, P. Slavich and F. Zwirner, 
//     hep-ph/0112177 with appropriate substitutions for top -> tau.
//
//     Last update:  19/06/2003.
//
//
//     I/O PARAMETERS:
//     t = m_tau^2, A0 = m_A^2, BL = m_snu^2, T1 = m_stau1^2, T2 = m_stau2^2,
//     st = sin(theta_stau), ct = cos(theta_stau), q = Q^2 (ren. scale),
//     mu = Higgs mixing parameter, tb = tan(beta), v2 = v^2, 
//     OS = renormalization scheme for 1-loop (0 = DRbar, 1 = On-Shell),
//     Sij = 2-loop corrections to the CP-even Higgs mass matrix elements.

    double pi = 3.14159265897;
    double tanb = 1.0/tb; // swap H1 <-> H2 !!!
    double mt = sqrt(t);
    double s2t = 2.0*ct*st;
    double c2t = (ct*ct) - (st*st);
    double X = (T1-T2)*s2t/2.0/mt;
    double A = X - mu/tanb;
    double sb = sin(atan(tanb));
    double cb = cos(atan(tanb));
    double ht = sqrt(2.0/v2)*mt/sb;
    double k = (ht*ht)/((16.0*(pi*pi))*(16.0*(pi*pi))); // remove color factor !!!
    double F1, F2, F3, dmuF2, dmuF3, dAtF2, dAtF3, DM12, DM22;
    double DF1, DF2, DF3, DdmuF2, DdmuF3, DdAtF2, DdAtF3, F2_s;

    taufuncs(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu,&F1,&F2,&F3);
    tausfuncs(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu,A,ht,
              &dmuF2,&dmuF3,&dAtF2,&dAtF3,&DM12,&DM22);
    taudfuncs(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu,A,v2,
              &DF1,&DF2,&DF3,&DdmuF2,&DdmuF3,&DdAtF2,&DdAtF3);

    double osdr = 1.0*OS;
    if (s2t != 0.0 && A != 0.0)
    {
        *S11 = 0.5*(ht*ht)*(mu*mu)*(s2t*s2t)*(F3 + 2.0*dmuF3 + osdr*(DF3 + 2.0*DdmuF3));
        *S12 = 0.5*(ht*ht)*mu*A*(s2t*s2t)*(F3 + dmuF3 + dAtF3 + osdr*(DF3 + DdmuF3 + DdAtF3))
             + (ht*ht)*mt*mu*s2t*(F2 + dmuF2 + osdr*(DF2 + DdmuF2));
        *S22 = 0.5*(ht*ht)*(A*A)*(s2t*s2t)*(F3 + 2.0*dAtF3 + osdr*(DF3 + 2.0*DdAtF3))
             + 2.0*(ht*ht)*mt*A*s2t*(F2 + dAtF2 + osdr*(DF2 + DdAtF2))
             + 2.0*(ht*ht)*(mt*mt)*(F1 + osdr*DF1);
    }
    // Some functions have poles at s2t=0 or A=0; use their residues.
    else if (s2t == 0.0 && A == 0.0)
    {
        *S11 = 0.0;
        *S12 = 0.0;
        *S22 = 2.0*(ht*ht)*(mt*mt)*(F1 + osdr*DF1);
    }
    else if (s2t == 0.0 && A != 0.0)
    {
        tauresfuncs(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu,&F2_s);
        *S11 = 0.0;
        *S12 = (ht*ht)*mt*mu*(F2_s + osdr*DF2);
        *S22 = 2.0*(ht*ht)*(mt*mt)*(F1 + osdr*DF1)
             + 2.0*(ht*ht)*mt*A*(F2_s + osdr*(DF2 + DdAtF2));
    }
    else if (s2t != 0.0 && A == 0.0)
    {
        *S11 = 0.5*(ht*ht)*(mu*mu)*(s2t*s2t)*(F3 + 2.0*dmuF3 + osdr*(DF3 + 2.0*DdmuF3));
        *S12 = 0.5*(ht*ht)*mu*(s2t*s2t)*osdr*DdAtF3
             + (ht*ht)*mt*mu*s2t*(F2 + dmuF2 + osdr*(DF2 + DdmuF2));
        *S22 = 2.0*(ht*ht)*(mt*mt)*(F1 + osdr*DF1) + 2.0*(ht*ht)*mt*s2t*osdr*DdAtF2;
    }

    *S11 = k*(*S11);
    *S12 = k*(*S12 + DM12);
    *S22 = k*(*S22 + DM22);
    double sw = *S11; // swap H1 <-> H2 !!!
    *S11 = *S22;
    *S22 = sw;
}



void taufuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu, double *F1, double *F2, double *F3)
{
    *F1 = tauF1ab(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu) + tauF1c(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu)
        + tauF1c(t,A0,BL,T2,T1,-s2t,-c2t,cb,sb,q,mu);
    *F2 = tauF2ab(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu) + tauF2c(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu)
        - tauF2c(t,A0,BL,T2,T1,-s2t,-c2t,cb,sb,q,mu);
    *F3 = tauF3ab(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu) + tauF3c(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu)
        + tauF3c(t,A0,BL,T2,T1,-s2t,-c2t,cb,sb,q,mu);
}

            
double tauF1ab(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu)
{
    const double Pi = 3.141592654f;
    const double Nc = 1.0; // color factor
    double mu2 = mu*mu;
    if (mu2 == 0.0)
        mu2 = 1e-10;

    return (2.*BL*mu2/t*(mu2-BL+t)/delt(BL,mu2,t) + (BL+mu2-t)/t)*phi(BL,mu2,t)
          +2.*A0*(cb*cb)*(A0-6.*t)/(A0-4.*t)/t*phi(A0,t,t) - 2.*(cb*cb)*Li2(1.-A0/t)
          -2. -(2.+(sb*sb))/3.*(Pi*Pi) + log(t/q)*( (4.*(BL-mu2-10.*t)*t+A0* (mu2-BL+(6.+4.*(sb*sb))*t))/(A0-4.*t)/t
          +1./delt(BL,mu2,t)*(((BL-mu2)*(BL-mu2)*(BL-mu2))/t + (2.*(mu2*mu2)+2.*BL*mu2+5.*BL*t+mu2*t-4.*(BL*BL)-2.*(t*t))))
          +log(A0/q)*(4.*A0*(cb*cb)/(A0-4.*t)) + log(BL/q)*(-BL/t+BL*((-BL+mu2+t)*(-BL+mu2+t))/t/delt(BL,mu2,t))
          +log(mu2/q)*(mu2/t+mu2*((t*t)-((BL-mu2)*(BL-mu2)))/t/delt(BL,mu2,t)) + Nc*((log(t/q)*log(t/q))-(log(T1/q)*log(T1/q))/2.-(log(T2/q)*log(T2/q))/2.)
          +log(BL/q)*log(mu2/q)-log(BL/q)*log(t/q)-log(mu2/q)*log(t/q) - 3.*(log(t/q)*log(t/q))-2.*(log(T1/q)*log(T1/q))-2.*(log(T2/q)*log(T2/q));
}
      

double tauF1c(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu)
{
      const double Pi = 3.141592654f, Nc = 1.0; // color factor !!!
      double mu2 = mu*mu;
      if (mu2 == 0.0) mu2 = 1e-10;

      double Xt = s2t*(T1-T2)/2.0/sqrt(t);
      double Yt = s2t*(T1-T2)/2.0/sqrt(t) - mu/sb/cb;
      double ct2 = (1.0+c2t)/2.0;
      double st2 = (1.0-c2t)/2.0;
 
      return
           2.*(mu2*mu2)*(mu2+t-T1)/T1/delt(T1,mu2,t)*phi(mu2,t,T1) - (A0*A0)*(1+(c2t*c2t))*(cb*cb)*(Yt*Yt)/2./T2/delt(A0,T1,T2)*phi(A0,T1,T2)
           -(cb*cb)*A0/T1*((2.*sqrt(t)+s2t*Yt)/sqrt(t) + ((2.*sqrt(t)+s2t*Yt)*(2.*sqrt(t)+s2t*Yt))/2./(A0-4.*T1))*phi(A0,T1,T1)
           -(cb*cb)/T1*phi(A0,BL,T1)*(2.*A0*BL*(ct2*t+s2t*Yt*sqrt(t)+st2*(Yt*Yt))/delt(A0,T1,BL) + (A0+BL-T1)*((1.+c2t)*sqrt(t)+s2t*Yt)/2./sqrt(t))
           +(sb*sb)*(1+c2t+s2t*Xt/sqrt(t))*Li2(1-BL/T1) + (1-c2t)*Li2(1-mu2/T1) + (s2t*s2t)*((T1-T2)*(T1-T2))/4./T1/T2*Nc
           +(1.0f/3.0f+s2t*((sb*sb)*(Xt-Yt)+Yt)/4./sqrt(t))*(Pi*Pi) - 3.*s2t*((sb*sb)*Xt+(cb*cb)*Yt)*(2.*t-T1)/2./sqrt(t)/T1
           -((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))/4./T1/T2*((1.+(c2t*c2t))*T1+(5.-2.*c2t-(c2t*c2t))*T2) +(3.-c2t)*mu2/T1-(3.-c2t)*(cb*cb)*A0/2./T1
           -(1.+c2t)*t/2./T1-(1.-c2t)*BL/2./T1 -(1.+(c2t*c2t))*((T1*T1)+(T2*T2))/4./T1/T2 +5./2.+c2t/2.-(s2t*s2t)/2.0 +log(t/q)*(1.+mu2/t-t/T1-T1/t
           +(-((mu2-T1)*(mu2-T1)*(mu2-T1))/t + 4.*(mu2*mu2) + 5.*mu2*t + 2.*(t*t) +(mu2*mu2)*t/T1-(t*t*t)/T1-2.*mu2*T1-2.*(T1*T1))/delt(T1,mu2,t))
           +log(mu2/q)*(mu2*((-2.+c2t)*t+T1)/t/T1 -mu2*(((T1-t)*(T1-t)*(T1-t))+2.*mu2*(t-T1)*T1+(mu2*mu2)*(t+T1))/t/T1/delt(mu2,t,T1))
           +log(BL/q)*((1-c2t)/2.*BL/T1 -(cb*cb)*BL*(A0-BL+T1)/T1/delt(A0,T1,BL)*(ct2*t+s2t*Yt*sqrt(t)+st2*(Yt*Yt))
           +(sb*sb)*BL*(ct2*t+s2t*Xt*sqrt(t)+st2*(Xt*Xt))/(BL-T1)/T1) +log(A0/q)*((3.-c2t)*A0*(cb*cb)/2./T1
           +A0*(cb*cb)*((2.*sqrt(t)+s2t*Yt)*(2.*sqrt(t)+s2t*Yt))/2./(A0-4.*T1)/T1 +A0*(1+(c2t*c2t))*(cb*cb)*(A0*(T1+T2)-((T1-T2)*(T1-T2)))*(Yt*Yt)/4./T1/T2/delt(A0,T1,T2)
           +A0*(cb*cb)*(A0-BL-T1)/T1/delt(A0,BL,T1)*(ct2*t+s2t*Yt*sqrt(t)+st2*(Yt*Yt))) + log(T2/q)*((1+(c2t*c2t))*T2/4./T1-Nc*(s2t*s2t)*T2/4./T1
           -(cb*cb)*(1+(c2t*c2t))*(Yt*Yt)/4./T2 +(sb*sb)*(1+(c2t*c2t))*(Xt*Xt)/4./T1 +(cb*cb)*(1+(c2t*c2t))*(Yt*Yt)/4./T1/T2/delt(A0,T1,T2)*((A0*A0)*T1 
           - A0*(2.*(T1*T1)+5*T1*T2+(T2*T2))+((T1-T2)*(T1-T2))*(T1+T2))) +log(T1/q)*((cb*cb)*(ct2*t+s2t*Yt*sqrt(t)+st2*(Yt*Yt))*(1./T1-(A0+BL-T1)/delt(A0,T1,BL))
           +(cb*cb)*(1+(c2t*c2t))*(Yt*Yt)/4./T1/T2/delt(A0,T1,T2)*((A0*A0)*T2-A0*((T1*T1)+5*T1*T2+2.*(T2*T2))+((T1-T2)*(T1-T2))*(T1+T2))
           +1./delt(T1,mu2,t)*(((mu2-T1)*(mu2-T1))*T1/t-((mu2-t)*(mu2-t))*(mu2+t)/T1 +6.*(mu2*mu2)+4.*mu2*t+2.*(t*t)-3.*mu2*T1-2.*(T1*T1))
           +(cb*cb)*(A0-8.*T1)/2./T1/(A0-4.*T1)*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt)) +(sb*sb)*(BL-2.*T1)/T1/(BL-T1)*(ct2*t+s2t*Xt*sqrt(t)+st2*(Xt*Xt))
           -(1-c2t)*(mu2-2.*T1)/2./T1-(s2t*s2t)*Nc*(T1-2.*T2)/4./T2 +(sb*sb)*c2t*(1-c2t)*(Xt*Xt)/2./T1 +(sb*sb)*(1+(c2t*c2t))*(Xt*Xt)/4./T2
           +(sb*sb)*s2t*(t-3.*T1)/sqrt(t)/T1*Xt -3.*(cb*cb)*s2t*(t+T1)/sqrt(t)/T1*Yt -(cb*cb)*(5.-2.*c2t-(c2t*c2t))*(Yt*Yt)/4./T1 -(3.+c2t-8.*(sb*sb))*t/2./T1
           +(3.-c2t)/2./T1*mu2+(1+(c2t*c2t))*T1/4./T2 -T1/t+(-14+c2t-(c2t*c2t))/2.) +(Nc+1.)*(s2t*s2t)/4.* (3.*(log(T1/q)*log(T1/q))-2.*log(T1/q)*log(T2/q)-(log(T2/q)*log(T2/q)))
           +s2t*(6.*(sb*sb)*Xt+5*(cb*cb)*Yt)/2./sqrt(t)*(log(T1/q)*log(T1/q)) +(9.+(sb*sb)-(cb*cb)*c2t)/2.*(log(T1/q)*log(T1/q)) +log(T1/q)*log(T2/q)-2.*log(t/q)*log(T1/q)
           +(cb*cb)*(1.+c2t+s2t*Yt/sqrt(t))/2.*(log(A0/q)*log(T1/q) +log(BL/q)*log(T1/q)-log(A0/q)*log(BL/q));
}

double tauF2ab(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu)
{
    const double Nc = 1.0; // color factor
    return -(3.+Nc)/2.*((log(T1/q)*log(T1/q))-(log(T2/q)*log(T2/q)));
}


double tauF2c(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu)
{
      const double Nc = 1.0; // color factor
      double mu2 = mu*mu;
      if (mu2 == 0.0) mu2 = 1e-10;

      double Xt = s2t*(T1-T2)/2.0/sqrt(t);
      double Yt = Xt - mu/cb/sb;
      double At = (sb*sb)*Xt+(cb*cb)*Yt;

      double ct2 = (1.0+c2t)/2.0;
      double st2 = (1.0-c2t)/2.0;

      return 4*(mu2*mu2)*t/T1/delt(mu2,t,T1)*phi(mu2,t,T1)
      +(A0*(c2t*c2t)*(Yt*Yt)/(T1-T2)/T2 
      +(1+(c2t*c2t))/2.*(T1/T2-1)*(Yt*Yt)*A0/delt(A0,T1,T2))*(cb*cb)*phi(A0,T1,T2)
      -(2*A0*(c2t*c2t)*sqrt(t)*Yt/s2t/T1/(T1-T2)
      +s2t*(A0*Yt/2./sqrt(t)/T1+Yt*A0*(A0-4*T1)/2./sqrt(t)/T1/(T1-T2))
      + A0*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/2./T1/(A0-4*T1)
      + A0/T1+A0*(c2t*c2t)*(Yt*Yt)/T1/(T1-T2))*(cb*cb)*phi(A0,T1,T1)
      -(2*A0*BL/T1*(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt))/delt(A0,BL,T1)
      +(c2t*c2t)*(A0+BL-T1)*Yt*sqrt(t)/s2t/T1/(T1-T2)
      +s2t*((A0+BL-T1)*Yt/4./sqrt(t)/T1
      +delt(A0,BL,T1)*Yt/2./sqrt(t)/T1/(T1-T2))
      +ct2*(A0+BL-T1)/2./T1+c2t*(Yt*Yt)*(A0+BL-T1)/2./T1/(T1-T2)
      +c2t*delt(A0,BL,T1)/2./T1/(T1-T2)
      -c2t*t*(A0+BL-T1)/2./T1/(T1-T2))*(cb*cb)*phi(A0,BL,T1)
      +(s2t*(BL-T1)*Xt/sqrt(t)/(T1-T2)+s2t*Xt/2./sqrt(t)+ct2
      -c2t*(t+T1-BL)/(T1-T2)+c2t*Xt*(2*c2t*sqrt(t)+s2t*Xt)/s2t/(T1-T2))*(sb*sb)*Li2(1-BL/T1)
      +(1-c2t-2*c2t*(mu2-T1)/(T1-T2))*Li2(1-mu2/T1)
      -21*s2t*T1*At/2./(T1-T2)/sqrt(t)+c2t*T1/2./(T1-T2)
      +3*s2t*At/4./sqrt(t)-3*s2t*sqrt(t)*At/T1
      +c2t*(2*BL+2*A0*(cb*cb)-4*mu2-2*t+T1
      +2*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt)))/4./T1
      +(-5+(c2t*c2t))/4./T1*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
      -(2*BL+6*A0*(cb*cb)-12*mu2+2*t+(1+(c2t*c2t)-Nc*(s2t*s2t))*T2)/4./T1
      +((1+(c2t*c2t)-Nc*(s2t*s2t))*T1
      +(1+(c2t*c2t))*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt)))/4./T2
      -t/T1*log(t/q)+(2*mu2*(t-T1)*T1+(mu2*mu2)*(t+T1)-((t-T1)*(t-T1)*(t-T1)))/T1/delt(T1,mu2,t)*log(t*T1/(q*q))
      -log(mu2/q)*(2-c2t)*mu2/T1 +mu2*(((t-T1)*(t-T1))-(mu2*mu2))/T1/delt(T1,mu2,t)*log(mu2*T1/(q*q))
      +log(BL/q)*(st2*BL/T1+(sb*sb)*BL/T1/(BL-T1)*(ct2*t+s2t*sqrt(t)*Xt+st2*(Xt*Xt)))
      -(cb*cb)*BL*(A0-BL+T1)*(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt))/T1/delt(A0,T1,BL)*log(BL*T1/(q*q))
      +log(A0/q)*((3-c2t)*(cb*cb)*A0/2./T1
      +A0*(cb*cb)*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/2./(A0-4*T1)/T1)
      -(cb*cb)*A0*(1+(c2t*c2t))*(A0-T1-T2)*(T1-T2)*(Yt*Yt)/4./T1/T2/delt(A0,T1,T2)*log(A0*T1/(q*q))
      +(cb*cb)*A0*(A0-BL-T1)*(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt))/T1/delt(A0,T1,BL)*log(A0*T1/(q*q))
      +log(T2/q)*((c2t*c2t)*(1+Nc)*(T1+T2)/(T1-T2)
      +(c2t*c2t)*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))/(T1-T2)
      -(1+(c2t*c2t))*(sb*sb)*(T1-T2)*(Xt*Xt)/4./T1/T2
      +(1+(c2t*c2t)-(s2t*s2t)*Nc)*T2/4./T1
      +(1+(c2t*c2t))*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))/4./T2)
      -(1+(c2t*c2t))*(cb*cb)*(Yt*Yt)*((A0*A0)*T1+((T1-T2)*(T1-T2)*(T1-T2))
      -A0*(2*(T1*T1)+3*T1*T2-(T2*T2)))/4./T1/T2/delt(A0,T1,T2)*log(T2*T1/(q*q))
      +log(T1/q)*(4*mu2*(mu2+t-T1)/delt(T1,mu2,t)
      +2*(1+(c2t*c2t))*(cb*cb)*(Yt*Yt)*A0*(A0-T1-3*T2)/4./T2/delt(A0,T1,T2)
      -2*(cb*cb)*(A0+BL-T1)*(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt))/delt(A0,T1,BL)+(cb*cb)*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/2./T1
      -2*(cb*cb)*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/(A0-4*T1)
      +(sb*sb)*(ct2*t+s2t*sqrt(t)*Xt+st2*(Xt*Xt))/T1
      -(sb*sb)*(ct2*t+s2t*sqrt(t)*Xt+st2*(Xt*Xt))/(BL-T1)
      -st2*mu2/T1+1-c2t-6*(c2t*c2t)*sqrt(t)*At/s2t/(T1-T2)
      +9*s2t*T1*At/sqrt(t)/(T1-T2)
      -c2t*(1+c2t)*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))/(T1-T2)
      -(1+(c2t*c2t))*(sb*sb)*(T1-T2)*(Xt*Xt)/4./T1/T2
      -c2t*(BL+A0*(cb*cb)-2*mu2-t+(1+3*c2t*(1+Nc))*T1
      -c2t*(1+Nc)*T2)/(T1-T2)
      -3*s2t*At/2./sqrt(t)+s2t*sqrt(t)*((sb*sb)*Xt-3*(cb*cb)*Yt)/T1
      -(3-2*c2t+(c2t*c2t))/4./T1*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
      +(s2t*s2t)/2./T1*((sb*sb)*(Xt*Xt)-(cb*cb)*(Yt*Yt))
      -6+c2t+(Nc+1)*(s2t*s2t)/2.+((3-c2t)*mu2-(c2t+8*(cb*cb)-5)*t)/2./T1
      -(2*(c2t*c2t)+(1-Nc)*(s2t*s2t))*T1/4./T2)
      +(log(T2/q)*log(T2/q))*(3*(c2t*c2t)*sqrt(t)*At/2./s2t/(T1-T2)
      +c2t*(1-2*c2t)*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))/4./(T1-T2)+3/8.
      +c2t*(2*BL+2*A0*(cb*cb)-4*mu2-2*t+(1-2*c2t*(1+Nc))*T1
      +(1-6*c2t*(1+Nc))*T2)/8./(T1-T2))
      +(log(T1/q)*log(T1/q))*(3*s2t/2./sqrt(t)*At
      +s2t*(cb*cb)*A0*Yt/(T1-T2)/sqrt(t)
      +s2t*(BL-6*T1)*At/2./(T1-T2)/sqrt(t)
      +9*(c2t*c2t)*sqrt(t)/2./s2t*At/(T1-T2)
      +3*c2t*(1+2*c2t)*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))/4./(T1-T2)
      +c2t*(6*BL+6*A0*(cb*cb)-12*mu2-6*t+(7+26*c2t*(1+Nc))*T1
      -(1+2*c2t*(1+Nc))*T2)/8./(T1-T2)+25/8.-c2t/2.+(s2t*s2t)*(1+Nc))
      -(s2t*(2*A0+2*BL-T1-T2)*Yt/4./sqrt(t)/(T1-T2)
      +(1+c2t)/4.+(c2t*c2t)*sqrt(t)*Yt/s2t/(T1-T2)
      +c2t*(A0+BL-t-T1+(Yt*Yt))/2./(T1-T2))*(cb*cb)*log(A0/T1)*log(BL/T1)
      -(cb*cb)*s2t*2*A0*Yt/(T1-T2)/sqrt(t)*log(A0/q)*log(T1/q)
      -s2t*BL*At/(T1-T2)/sqrt(t)*log(BL/q)*log(T1/q)
      -((c2t*c2t)*(1+Nc)*(T1+T2)/(T1-T2)
      +(c2t*c2t)*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))/(T1-T2))*log(T1/q)*log(T2/q);
}

      
double tauF3ab(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu)
{
    const double Nc = 1.0; // color factor
    return (2.+Nc)/2.*(2.-log(T1/q)-log(T2/q))*(2.-(T1+T2)/(T1-T2)*log(T1/T2));
}
      

double tauF3c(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu)
{
      const double Nc = 1.0; // color factor
      double mu2 = mu*mu;
      if (mu2 == 0.0) mu2 = 1e-10;

      double Xt = s2t*(T1-T2)/2.0/sqrt(t);
      double Yt = Xt - mu/cb/sb;
      double At = (sb*sb)*Xt+(cb*cb)*Yt;

      double ct2 = (1.0+c2t)/2.0;
      double st2 = (1.0-c2t)/2.0;

      return
      (2*mu2*t*(mu2+t-T1)/T1/delt(T1,mu2,t) -(4*mu2*t+2*delt(T1,mu2,t))/T1/(T1-T2)
      -(mu2+t-T1)/T1)*phi(mu2,t,T1) +(A0*(1+(c2t*c2t))*(A0-2*(T1+T2))*(Yt*Yt)/2./T2/delt(A0,T1,T2)
      +4*A0*(c2t*c2t)*(A0-2*(T1+T2))*(Yt*Yt)/T2/((T1-T2)*(T1-T2))
      -(1-3*(c2t*c2t))*(Yt*Yt)/2./T2)*(cb*cb)*phi(A0,T1,T2)
      +(-A0*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/2./T1/(A0-4*T1)
      +A0*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/2./T1/(T1-T2)
      -2*A0*(c2t*c2t)*(Yt*Yt)*(2*A0-7*T1-T2)/T1/((T1-T2)*(T1-T2))
      +2*A0*(1-3*(c2t*c2t))*sqrt(t)*(A0-4*T1)*Yt/s2t/T1/((T1-T2)*(T1-T2))
      -4*A0*(c2t*c2t)*sqrt(t)*Yt/s2t/T1/(T1-T2))*(cb*cb)*phi(A0,T1,T1)
      +(-2*A0*BL*(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt))/T1/delt(A0,T1,BL)
      +2*(1-3*(c2t*c2t))*sqrt(t)*Yt*delt(A0,T1,BL)/s2t/T1/((T1-T2)*(T1-T2))
      -2*(c2t*c2t)*sqrt(t)*Yt*(A0+BL-T1)/s2t/T1/(T1-T2)
      +3*c2t*delt(A0,T1,BL)*(t-(Yt*Yt))/T1/((T1-T2)*(T1-T2))
      +(A0+BL-T1)*(c2t*(t-(Yt*Yt))+(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt)))/T1/(T1-T2))*(cb*cb)*phi(A0,BL,T1)
      -(1-3*(c2t*c2t))*(sb*sb)*(Xt*Xt)/(T1-T2)*Li2(1-T2/T1)
      +(1-c2t+2*(1-3*c2t)*(mu2-T1)/(T1-T2)
      -6*c2t*((mu2-T1)*(mu2-T1))/((T1-T2)*(T1-T2)))*Li2(1-mu2/T1)
      +(-4*(1-3*(c2t*c2t))*(sb*sb)*sqrt(t)*(BL-T1)*Xt/s2t/((T1-T2)*(T1-T2))
      +4*(c2t*c2t)*(sb*sb)*sqrt(t)*Xt/s2t/(T1-T2)
      -2*(sb*sb)*(ct2*t+s2t*sqrt(t)*Xt+st2*(Xt*Xt))/(T1-T2)
      -2*(sb*sb)*c2t*(3*BL-2*T1-T2)*(t-(Xt*Xt))/((T1-T2)*(T1-T2)))*Li2(1-BL/T1)
      +2*sqrt(t)*At*(3*(7-18*(c2t*c2t))*T1-9*(c2t*c2t)*T2)/s2t/((T1-T2)*(T1-T2))
      -3*s2t*sqrt(t)*At*(4*T1-T2)/T1/(T1-T2)+2*c2t*(At*At)/(T1-T2)
      -21*c2t*T1*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))/((T1-T2)*(T1-T2))
      +5*c2t/2./(T1-T2)*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
      -(6-2*c2t)/4./T1*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
      +3*mu2/T1+c2t*mu2*(T1+T2)/T1/(T1-T2)+18*c2t*mu2*T1/((T1-T2)*(T1-T2))
      +3*(cb*cb)*A0*c2t/(T1-T2)-(cb*cb)*A0*(3-c2t)/2./T1
      -12*((cb*cb)*A0+BL)*T1*c2t/((T1-T2)*(T1-T2))
      +3*c2t*BL/(T1-T2)-(1-c2t)*BL/2./T1
      +15*c2t*T1*t/((T1-T2)*(T1-T2))-3*c2t*t/2./(T1-T2)-(1+c2t)*t/2./T1
      -(s2t*s2t)/2.*(1+Nc)-(c2t*c2t)*(1+Nc)*((T1-T2)*(T1-T2))/4./T1/T2
      -9*(1+Nc)*T1*(c2t*c2t)/(T1-T2)-3*T1*(2*T1+3*T2)/((T1-T2)*(T1-T2))*c2t
      -(1-Nc)*((T1-T2)*(T1-T2))/4./T1/T2-(28+6*Nc)*T1/2./(T1-T2) +log(t/q)*(-t/T1)
      -log(t*T1/(q*q))*t*(((t-T1)*(t-T1))-(mu2*mu2))/T1/delt(T1,mu2,t)
      +log(mu2/q)*(-6*mu2*(3*mu2-T2)*c2t/((T1-T2)*(T1-T2))-(2-c2t)*mu2/T1)
      -log(mu2*T1/(q*q))*mu2*((T1*T1)+(mu2*mu2)-(t*t)-2*mu2*T1)
      /T1/delt(T1,mu2,t)+log(BL/q)*(12*BL*c2t*T1/((T1-T2)*(T1-T2))
      +(sb*sb)*BL*(ct2*t+s2t*sqrt(t)*Xt+st2*(Xt*Xt))/T1/(BL-T1)
      +(1-c2t)*BL/2./T1-3*c2t*BL/(T1-T2))
      -log(BL*T1/(q*q))*(cb*cb)*BL*(A0-BL+T1)/T1/delt(A0,T1,BL)
      *(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt))
      +log(A0/q)*A0*(cb*cb)*(((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/2./(A0-4*T1)/T1
      +12*c2t*T1/((T1-T2)*(T1-T2))+(3-c2t)/2./T1-3*c2t/(T1-T2))
      -log(A0*T1/(q*q))*A0*(cb*cb)*
      ((Yt*Yt)*(1+(c2t*c2t))/4./T1/T2/delt(A0,T1,T2)
      *(((T1+T2)*(T1+T2))-A0*(T1+T2)+4*T1*T2)-(A0-BL-T1)/T1/delt(A0,T1,BL)
      *(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt)))
      +log(T2/q)*(12*(c2t*c2t)*T2*sqrt(t)*At/s2t/((T1-T2)*(T1-T2))
      -6*s2t*sqrt(t)*T2*At/((T1-T2)*(T1-T2))
      -3*(1-c2t)*(cb*cb)*A0*T2/((T1-T2)*(T1-T2))-(1-3*c2t)*T2*BL/((T1-T2)*(T1-T2))
      +6*(1-c2t)*T2*mu2/((T1-T2)*(T1-T2))-(1+3*c2t)*T2*t/((T1-T2)*(T1-T2))
      +((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))*(-(2-3*c2t+23*(c2t*c2t))*T2/((T1-T2)*(T1-T2))
      -(1+5*(c2t*c2t))/2./(T1-T2)-(1+(c2t*c2t))/4./T2)
      +(1+(c2t*c2t))*(sb*sb)*(Xt*Xt)*((T1*T1)-4*T1*T2-(T2*T2))/4./T1/T2/(T1-T2)
      -(1+Nc)*(c2t*c2t)/4./((T1-T2)*(T1-T2))*(9*(T1*T1)+32*T1*T2+19*(T2*T2))
      -(1+Nc)*(T1-T2)/4./T1*(c2t*c2t)+T2*(2*T1+T2)/((T1-T2)*(T1-T2))*c2t
      -T2*((7+3*Nc)*T1+(1-Nc)*T2)/2./((T1-T2)*(T1-T2))
      -((1-Nc)*T1-(3-Nc)*T2)/2./(T1-T2)+(1-Nc)*T2/4./T1)
      +log(T2*T1/(q*q))*(1+(c2t*c2t))*(cb*cb)*(Yt*Yt)/4./T1/T2/delt(A0,T1,T2)
      *((A0*A0)*T1+((T1-T2)*(T1-T2)*(T1-T2))-2*T2*((T1*T1)-(T2*T2)) -A0*(2*(T1*T1)+T1*T2+(T2*T2)))
      +log(T1/q)*(2*((mu2+t-T1)*(mu2+t-T1))/delt(T1,mu2,t)
      -(cb*cb)*(1+(c2t*c2t))*(Yt*Yt)/2./T2/delt(A0,T1,T2) *((A0*A0)-4*T2*(T1-T2)-A0*(T1+3*T2))
      -2*(cb*cb)*(A0+BL-T1)*(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt))/delt(A0,T1,BL)
      +(cb*cb)*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/2./T1
      -2*(cb*cb)*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/(A0-4*T1)
      +(sb*sb)*(ct2*t+s2t*sqrt(t)*Xt+st2*(Xt*Xt))/T1
      -(sb*sb)*(ct2*t+s2t*sqrt(t)*Xt+st2*(Xt*Xt))/(BL-T1) -(1-c2t)/2.*mu2/T1+1-c2t
      +12*sqrt(t)*At*((-3+7*(c2t*c2t))*T1+(c2t*c2t)*T2)/s2t/((T1-T2)*(T1-T2))
      +6*sqrt(t)*(2*T1-T2)*s2t*At/((T1-T2)*(T1-T2))+(sb*sb)*(s2t*s2t)*(Xt*Xt)/T1
      +s2t*sqrt(t)/T1*((sb*sb)*Xt-3*(cb*cb)*Yt)
      +(1+(c2t*c2t))*(sb*sb)*(Xt*Xt)*((T1*T1)+4*T1*T2-(T2*T2))/4./T1/T2/(T1-T2)
      +((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))*((2+15*c2t+23*(c2t*c2t))*T1/((T1-T2)*(T1-T2))
      +(5-6*c2t-5*(c2t*c2t))/2./(T1-T2)-(5-2*c2t-(c2t*c2t))/4./T1)
      +3*A0*(cb*cb)*(2*(1+c2t)*T1-(1-c2t)*T2)/((T1-T2)*(T1-T2))
      +BL*(2*(1+3*c2t)*T1-(1-3*c2t)*T2)/((T1-T2)*(T1-T2))
      +t*(2*(1-6*c2t)*T1-(1+3*c2t)*T2)/((T1-T2)*(T1-T2))
      +(5-c2t-8*(cb*cb))*t/2./T1+(3-c2t)*mu2/2./T1
      -2*(3+12*c2t)*mu2*T1/((T1-T2)*(T1-T2))-6*(1-c2t)*mu2/(T1-T2)
      -9/2.+(s2t*s2t)/2.*(1+Nc)+3*c2t/2.+c2t*T1*(4*T1+11*T2)/((T1-T2)*(T1-T2))
      +(1+Nc)*(65*(T1*T1)+4*T1*T2-9*(T2*T2))*(c2t*c2t)/4./((T1-T2)*(T1-T2))
      +(1+Nc)*(T1-T2)*(c2t*c2t)/4./T2+(1-Nc)*T1/4./T2
      +T1*((7+3*Nc)*T1+(1-Nc)*T2)/2./((T1-T2)*(T1-T2))
      +(5*(5+Nc)*T1+(1-Nc)*T2)/2./(T1-T2))
      +(2*(log(mu2/q)*log(mu2/q))-(log(mu2/T1)*log(mu2/T1)))*3*c2t*(mu2*mu2)/((T1-T2)*(T1-T2))
      +(2*(log(BL/q)*log(BL/q))-(log(BL/T1)*log(BL/T1)))*
      (2*BL*(1-3*(c2t*c2t))*sqrt(t)*At/s2t/((T1-T2)*(T1-T2))-BL/2./(T1-T2)
      -3*BL*c2t*(T1+T2-2*t+2*(sb*sb)*(Xt*Xt)+2*(cb*cb)*(Yt*Yt))/2./((T1-T2)*(T1-T2)))
      +(2*(log(A0/q)*log(A0/q))-(log(A0/T1)*log(A0/T1)))*(cb*cb)*
      (4*A0*(1-3*(c2t*c2t))*sqrt(t)*Yt/s2t/((T1-T2)*(T1-T2))-3*A0/2./(T1-T2)
      -3*A0*c2t*(T1+T2-2*t+2*(Yt*Yt))/2./((T1-T2)*(T1-T2)))
      +log(t/T1)*log(mu2/T1)*(T1+T2-2*t-2*mu2)/(T1-T2)
      +log(T2/T1)*log(A0/T1)*(Yt*Yt)*(cb*cb)*
      (8*A0*(c2t*c2t)+(1-3*(c2t*c2t))*(T1-T2))/2./((T1-T2)*(T1-T2))
      +log(BL/T1)*log(A0/T1)*(cb*cb)*(2*sqrt(t)*Yt/((T1-T2)*(T1-T2))/s2t
      *((A0+BL)*(1-3*(c2t*c2t))-(1-2*(c2t*c2t))*T1+(c2t*c2t)*T2)
      +s2t*sqrt(t)*Yt/(T1-T2)+(t+(Yt*Yt))/2./(T1-T2)
      +3*c2t*(2*A0+2*BL-T1-T2)*(t-(Yt*Yt))/2./((T1-T2)*(T1-T2)))
      +log(T1/q)*log(T2/q)*(2*(c2t*c2t)*(1+Nc)*((T1+T2)*(T1+T2))/((T1-T2)*(T1-T2))
      +((1+5*(c2t*c2t))*T1
      -(1-11*(c2t*c2t))*T2)/2./((T1-T2)*(T1-T2))*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt)))
      +(log(T1/q)*log(T1/q))*(9*(c2t*c2t)*sqrt(t)*At/s2t/(T1-T2)
      +6*sqrt(t)*T1*(2-5*(c2t*c2t))*At/s2t/((T1-T2)*(T1-T2))
      -3*sqrt(t)*s2t*(2*T1-T2)*At/((T1-T2)*(T1-T2))
      -((5+5*c2t+13*(c2t*c2t))*T1-(3-4*c2t-10*(c2t*c2t))*T2)
      /2./((T1-T2)*(T1-T2))*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
      +mu2*((6+5*c2t)*T1-(3-4*c2t)*T2)/((T1-T2)*(T1-T2))
      +9/4.-c2t+5/4.*(s2t*s2t)*(1+Nc)
      +c2t*(t-BL-A0*(cb*cb))*(5*T1+4*T2)/2./((T1-T2)*(T1-T2))
      -(t+BL+3*A0*(cb*cb))*(2*T1-T2)/2./((T1-T2)*(T1-T2))
      +c2t/4.-9*T1*T2*c2t/2./((T1-T2)*(T1-T2))
      -(c2t*c2t)*(1+Nc)*(8*(T1*T1)+16*T1*T2-(T2*T2))/2./((T1-T2)*(T1-T2))
      -T1*((14+5*Nc)*T1-(10+4*Nc)*T2)/2./((T1-T2)*(T1-T2)))
      +(log(T2/q)*log(T2/q))*(-3*(c2t*c2t)*sqrt(t)*(T1+T2)*At/s2t/((T1-T2)*(T1-T2))
      +3*s2t*sqrt(t)*T2*At/((T1-T2)*(T1-T2))
      +(2*T2-c2t*(T1+2*T2)+(c2t*c2t)*(2*T1+5*T2))
      /2./((T1-T2)*(T1-T2))*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
      +T2*(3*(cb*cb)*A0+BL-6*mu2+t)/2./((T1-T2)*(T1-T2))
      -c2t*((cb*cb)*A0+BL-mu2-t)*(T1+2*T2)/2./((T1-T2)*(T1-T2))
      +c2t*mu2*(T1+2*T2)/2./((T1-T2)*(T1-T2))-3/4.+(s2t*s2t)/4.*(1+Nc)
      +(c2t*c2t)*(((T1+T2)*(T1+T2))+3*(T2*T2))/2./((T1-T2)*(T1-T2))*(1+Nc)
      -c2t*(((T1+T2)*(T1+T2))+2*T1*T2)/4./((T1-T2)*(T1-T2))
      +T2*(2*(1+Nc)*T1+(2-Nc)*T2)/2./((T1-T2)*(T1-T2)));
}


void tauresfuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
                 double cb, double sb, double q, double mu, double *F2_s)
{
      double Xt = s2t*(T1-T2)/2.0/sqrt(t);
      double Yt = Xt - mu/cb/sb;
      double At = (sb*sb)*Xt+(cb*cb)*Yt;
      
      *F2_s =
          2*(c2t*c2t)*(sb*sb)*sqrt(t)*Xt/(T1-T2)*Li2(1-BL/T1)
          -2*(c2t*c2t)*(sb*sb)*sqrt(t)*Xt/(T1-T2)*Li2(1-BL/T2)
          -(c2t*c2t)*(cb*cb)*sqrt(t)*Yt/(T1-T2)*log(A0/T1)*log(BL/T1)
          +(c2t*c2t)*(cb*cb)*sqrt(t)*Yt/(T1-T2)*log(A0/T2)*log(BL/T2)
          -6*At*(c2t*c2t)*sqrt(t)/(T1-T2)*log(T1/T2)
          +3*(c2t*c2t)*At*sqrt(t)/(T1-T2)*(log(T1/q)*log(T1/q))
          -3*(c2t*c2t)*At*sqrt(t)/(T1-T2)*(log(T2/q)*log(T2/q))
          -(c2t*c2t)*(cb*cb)*Yt*sqrt(t)*(A0+BL-T1)/T1/(T1-T2)*phi(A0,BL,T1)
          +(c2t*c2t)*(cb*cb)*Yt*sqrt(t)*(A0+BL-T2)/T2/(T1-T2)*phi(A0,BL,T2)
          -2*A0*(c2t*c2t)*(cb*cb)*Yt*sqrt(t)/T1/(T1-T2)*phi(A0,T1,T1)
          +2*A0*(c2t*c2t)*(cb*cb)*Yt*sqrt(t)/T2/(T1-T2)*phi(A0,T2,T2);
}


void tausfuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu, double At, double ht, double *dmuF2,
               double *dmuF3, double *dAtF2, double *dAtF3, double *DM12, double *DM22)
{
    const double Nc = 1.0; // color factor

    *dmuF2 = -Nc/4.*((log(T1/q)*log(T1/q))-(log(T2/q)*log(T2/q)));
    *dmuF3 = -Nc/4.*(log(T1/q)+log(T2/q)-2.)*(2.-(T1+T2)/(T1-T2)*log(T1/T2));
    *dAtF2 = -(3.+Nc)/2.*((log(T1/q)*log(T1/q))-(log(T2/q)*log(T2/q)));
    *dAtF3 = -(3.+Nc)/2.*(log(T1/q)+log(T2/q)-2.)*(2.-(T1+T2)/(T1-T2)*log(T1/T2));

    *DM12 = (ht*ht)*Nc*s2t*mu*sqrt(t)/4.0*((log(T1/q)*log(T1/q))-(log(T2/q)*log(T2/q)))
          +(ht*ht)*Nc*(s2t*s2t)*mu*At/8.*(log(T1/q)+log(T2/q)-2.)*(2.-(T1+T2)/(T1-T2)*log(T1/T2));
    *DM22 = (ht*ht)*Nc*t*((log(T1/q)*log(T1/q))+(log(T2/q)*log(T2/q))-2.*(log(t/q)*log(t/q)))
          +(ht*ht)*Nc*s2t*At*sqrt(t)*((log(T1/q)*log(T1/q))-(log(T2/q)*log(T2/q)))
          +(ht*ht)*Nc*(s2t*s2t)*(At*At)/4.*(log(T1/q)+log(T2/q)-2.)*(2.-(T1+T2)/(T1-T2)*log(T1/T2));
}


void taudfuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu, double A, double v2, double *DF1,
               double *DF2, double *DF3, double *DdmuF2, double *DdmuF3, double *DdAtF2, double *DdAtF3)
{
      
//     shift of the parameters from DRbar to On-Shell scheme
     

      
      const double Nc = 1.0;
      double mu2 = mu*mu;

      double Xt = A + mu*cb/sb;
      double Yt = A - mu*sb/cb;

      double ct2 = (1.0+c2t)/2.0;
      double st2 = (1.0-c2t)/2.0;

      double v22 = v2*(sb*sb);
      
      double mt = sqrt(t);
      
      double F1o = log(T1/q) + log(T2/q) - 2.0*log(t/q);
      double F2o = log(T1/q) - log(T2/q);
      double F3o = 2.0 - (T1+T2)/(T1-T2)*(log(T1/q) - log(T2/q));

//     counterterms:

      double dv2 = v22 *Nc/2.0* (2.0 *log(t/q) - 1.0 - BL/t +  T1/t * ct2 * (2.0* BL/(BL-T1) * log(BL/T1) - 1.0)+ T2/t * st2 * (2.0* BL/(BL-T2) * log(BL/T2) - 1.0));

      double dcotb = 0.0; // beta DRbar
      double dv22 = v22/v2*dv2;

      double dmt = sqrt(t)/2.0*((1.0-5.0/2.0*(sb*sb))*log(t/q)
          + 3.0*(cb*cb)/2.0*A0/t*(1.0-log(A0/q)) - 3.0/2.0*mu2/t*(1.0-log(mu2/q))
          + 5.0*(sb*sb)-1.0+(cb*cb)/2.0*(1.0-A0/t)*myB0(t,0.0,A0,q) + (cb*cb)*(2.0-A0/t)*myB0(t,t,A0,q)
          + (T1/t*(1.0-log(T1/q))+(t-T1+mu2)/t*myB0(t,mu2,T1,q) + T2/t*(1.0-log(T2/q))+(t-T2+mu2)/t*myB0(t,mu2,T2,q)
          + BL/t*(1.0-log(BL/q))+(t-BL+mu2)/t*myB0(t,mu2,BL,q))/2.0);

      double dmu = 0.0; // mu DRbar
      
      double dm1 = ((T1-t-mu2)*myB0(T1,t,mu2,q) - myAA(t,q)
          + st2*(T1-mu2)*myB0(T1,0.0,mu2,q) - (1.0+st2)*myAA(mu2,q)
          + (cb*cb)*(1.0+st2)* myAA(A0,q) + st2* myAA(BL,q)
          + ((c2t*c2t)-(Nc-1.0)/2.0*(s2t*s2t))*myAA(T2,q)
          + (Nc+1.0)/2.0* (s2t*s2t)* myAA(T1,q) + 1.0/2.0*  
          ((sb*sb)* ((2.0 *sqrt(t)+ s2t* Xt)*(2.0 *sqrt(t)+ s2t* Xt))* myB0(T1,T1,0.0,q)
          + (cb*cb)*((2.0* sqrt(t)+ s2t* Yt)*(2.0* sqrt(t)+ s2t* Yt))* myB0(T1,T1,A0,q)  
          + (sb*sb)*(1.0+(c2t*c2t))*(Xt*Xt)*myB0(T1,T2,0.0,q)  
          + (cb*cb)*(1.0+(c2t*c2t))*(Yt*Yt)*myB0(T1,T2,A0,q)) 
          + (sb*sb)*(ct2*t+s2t*sqrt(t)*Xt+st2*(Xt*Xt))*myB0(T1,BL,0.0,q) 
          + (cb*cb)*(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt))*myB0(T1,BL,A0,q));
      
      double dm2 = ((T2-t-mu2)*myB0(T2,t,mu2,q) - myAA(t,q)
          + ct2*(T2-mu2)*myB0(T2,0.0,mu2,q) - (1.0+ct2)*myAA(mu2,q)
          + (cb*cb)* (1.0+ct2)*myAA(A0,q) + ct2* myAA(BL,q) 
          + ((c2t*c2t) - (Nc-1.0)/2.0* (s2t*s2t))*myAA(T1,q)
          +(Nc+1.0)/2.0* (s2t*s2t)* myAA(T2,q) + 1.0/2.0* ((sb*sb)* ((2.0* sqrt(t)- s2t* Xt)*(2.0* sqrt(t)- s2t* Xt))* myB0(T2,T2,0.0,q) 
          + (cb*cb)*((2.0*sqrt(t)- s2t*Yt)*(2.0*sqrt(t)- s2t*Yt))*myB0(T2,T2,A0,q)
           + (sb*sb)*(1.0+(c2t*c2t))* (Xt*Xt)* myB0(T2,T1,0.0,q)
           + (cb*cb)*(1.0+(c2t*c2t))* (Yt*Yt)* myB0(T2,T1,A0,q))     
           + (sb*sb)*(st2*t-s2t*sqrt(t)*Xt+ct2*(Xt*Xt))*myB0(T2,BL,0.0,q) 
          + (cb*cb)*(st2*t-s2t*sqrt(t)*Yt+ct2*(Yt*Yt))*myB0(T2,BL,A0,q));

      double pi12_1 =1.0/2.0*(s2t*((T1-mu2)*myB0(T1,0.0,mu2,q)-myAA(mu2,q))
          + s2t* (cb*cb)* myAA(A0,q) + s2t* myAA(BL,q) 
          + (Nc+1.0)* c2t* s2t* (myAA(T1,q) - myAA(T2,q)) 
          + (sb*sb)*c2t*Xt*(2.0* sqrt(t) + s2t* Xt)* myB0(T1,T1,0.0,q) 
          + (cb*cb)*c2t*Yt*(2.0* sqrt(t) + s2t* Yt)* myB0(T1,T1,A0,q) 
          + (sb*sb)*c2t*Xt*(2.0* sqrt(t) - s2t* Xt)* myB0(T1,T2,0.0,q) 
          + (cb*cb)*c2t*Yt*(2.0* sqrt(t) - s2t* Yt)* myB0(T1,T2,A0,q) 
          - (sb*sb)*(s2t*t-2.0*c2t*sqrt(t)*Xt-s2t*(Xt*Xt))*myB0(T1,BL,0.0,q) 
          - (cb*cb)*(s2t*t-2.0*c2t*sqrt(t)*Yt-s2t*(Yt*Yt))*myB0(T1,BL,A0,q));

      double pi12_2 =1.0/2.0*(s2t*((T2-mu2)*myB0(T2,0.0,mu2,q)-myAA(mu2,q))
          + s2t* (cb*cb)* myAA(A0,q) + s2t* myAA(BL,q) + (Nc+1.0)* c2t* s2t* (myAA(T1,q) - myAA(T2,q)) 
          + (sb*sb)*c2t*Xt*(2.0* sqrt(t) + s2t* Xt)* myB0(T2,T1,0.0,q) 
          + (cb*cb)*c2t*Yt*(2.0* sqrt(t) + s2t* Yt)* myB0(T2,T1,A0,q) 
          + (sb*sb)*c2t*Xt*(2.0* sqrt(t) - s2t* Xt)* myB0(T2,T2,0.0,q) 
          + (cb*cb)*c2t*Yt*(2.0* sqrt(t) - s2t* Yt)* myB0(T2,T2,A0,q)
          - (sb*sb)*(s2t*t-2.0*c2t*sqrt(t)*Xt-s2t*(Xt*Xt))*myB0(T2,BL,0.0,q)
           - (cb*cb)*(s2t*t-2.0*c2t*sqrt(t)*Yt-s2t*(Yt*Yt))*myB0(T2,BL,A0,q));

      double dth = (pi12_1 + pi12_2)/2.0/(T1-T2);

      double ds2t = 2.0*c2t*dth;

      double dAt = ((dm1-dm2)/(T1-T2) + ds2t/s2t - dmt/mt)*Xt - mu*dcotb - dmu*cb/sb;

      *DF1 = dm1/T1 + dm2/T2 - 4.0*dmt/mt + (4.0*dmt/mt - dv22/v22)*F1o;
      *DF2 = dm1/T1 - dm2/T2 + (3.0*dmt/mt - dv22/v22 + ds2t/s2t)*F2o;
      *DF3 = (2.0*T1*T2/((T1-T2)*(T1-T2))*log(T1/T2) - (T1+T2)/(T1-T2))*(dm1/T1-dm2/T2) + (2.0*dmt/mt-dv22/v22+2.0*ds2t/s2t)*F3o;

      *DdmuF2 = dmu/mu*F2o;
      *DdmuF3 = dmu/mu*F3o;
      *DdAtF2 = dAt/A*F2o;
      *DdAtF3 = dAt/A*F3o;

//     residues of some singular functions for s2t=0 and for A=0

      if(s2t==0.0){
         *DF2 = ds2t*F2o;
         *DdAtF2 = ds2t*Xt/A;
         }

      if(mu==0.0){
         *DdmuF2 = dmu*F2o;
         *DdmuF3 = dmu*F3o;
      }

      if(A==0.0){
         *DdAtF2 = dAt*F2o;
         *DdAtF3 = dAt*F3o;
      }
      
}



void SU_tausqodd(double t, double A0, double BL, double T1, double T2, double st, double ct,
                 double q, double mu, double tb, double v2, double *DMA)
{

//     Two-loop O(a_tau^2) corrections to the CP-odd Higgs mass in the
//     DRbar scheme. Written by P. Slavich (e-mail: slavich@mppmu.mpg.de).
//     Based on A. Brignole, G. Degrassi, P. Slavich and F. Zwirner, 
//     hep-ph/0112177 with appropriate substitutions for top -> tau.
//
//     Last update:  19/06/2003.
//
//
//     I/O PARAMETERS:
//     t = m_tau^2, A0 = m_A^2, BL = m_snu^2, T1 = m_stau1^2, T2 = m_stau2^2,
//     st = sin(theta_stau), ct = cos(theta_stau), q = Q^2 (ren. scale),
//     mu = Higgs mixing parameter, tb = tan(beta), v2 = v^2, 
//     DMA = 2-loop corrections to the CP-odd Higgs mass.

    double pi = 3.14159265897;
    double tanb = 1.0/tb; // swap H1 <-> H2 !!!
    double mt = sqrt(t);
    double s2t = 2.0*ct*st;
    double c2t = (ct*ct) - (st*st);
    double X = (T1-T2)*s2t/2.0/mt;
    double A = X - mu/tanb;
    double sb = sin(atan(tanb));
    double cb = cos(atan(tanb));
    double ht = sqrt(2.0/v2)*mt/sb;
    double k = (ht*ht)/((16.0*(pi*pi))*(16.0*(pi*pi))); // remove color factor !!!
    double FA, FA_A;

    taufuncsodd(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu,&FA,&FA_A);

    if (A != 0.0)
        *DMA = (ht*ht)*mu*A/(T1-T2)/sb/cb*FA;
    else // FA has a pole at A=0; use its residue.
        *DMA = (ht*ht)*mu/(T1-T2)/sb/cb*FA_A;

    *DMA = k*(*DMA);
}
      

void taufuncsodd(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
                 double cb, double sb, double q, double mu, double *FA, double *FA_A)
{
    *FA = tauFAab(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu) + tauFAc(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu)
        - tauFAc(t,A0,BL,T2,T1,-s2t,-c2t,cb,sb,q,mu);
    *FA_A = tauresFAc(t,A0,BL,T1,T2,s2t,c2t,cb,sb,q,mu) - tauresFAc(t,A0,BL,T2,T1,-s2t,-c2t,cb,sb,q,mu);
}

     
double tauFAab(double t,double A0,double BL,double T1,double T2,double s2t,double c2t,double cb,double sb,double q,double mu)
{
      double Nc;  
      double tauFAab;

      Nc = 1.0; // color factor

      tauFAab = (5.+2.*Nc)*(T1*(1.-log(T1/q)+(log(T1/q)*log(T1/q))/2) - T2*(1.-log(T2/q)+(log(T2/q)*log(T2/q))/2));      
      return tauFAab;
}


double tauFAc(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu)
{
      const double Nc = 1.0; // color factor
      double mu2 = mu*mu;
      if (mu2 == 0.0) mu2 = 1e-10;

      double Xt = s2t*(T1-T2)/2.0/sqrt(t);
      double Yt = Xt - mu/cb/sb;
      double At = (sb*sb)*Xt+(cb*cb)*Yt;

      double ct2 = (1.0+c2t)/2.0;
      double st2 = (1.0-c2t)/2.0;

      return - (delt(mu2,t,T1)+2*t*mu2)/T1*phi(mu2,t,T1)
               + (cb*cb)*(Yt*Yt)*(A0*(c2t*c2t)*(A0-2*(T1+T2))/2/(T1-T2)/T2 
               - (s2t*s2t)*(T1-T2)/4/T2)*phi(A0,T1,T2)
               + (cb*cb)*(-A0*sqrt(t)*Yt*(A0-4*T1)*(1./2/At/T1/sqrt(t)-s2t/T1/(T1-T2))
               - A0*(c2t*c2t)*(Yt*Yt)*(A0-4*T1)/2/T1/(T1-T2)
               + A0*((2*sqrt(t)+s2t*Yt)*(2*sqrt(t)+s2t*Yt))/4/T1)*phi(A0,T1,T1)
               + (cb*cb)*(-sqrt(t)*Yt*delt(A0,BL,T1)*(1./2/At/T1/sqrt(t)-s2t/T1/(T1-T2))
               + c2t*delt(A0,BL,T1)*(t-(Yt*Yt))/2/T1/(T1-T2)
               + (A0+BL-T1)*(ct2*t+s2t*sqrt(t)*Yt+st2*(Yt*Yt))/2/T1)*phi(A0,BL,T1)
               - (s2t*s2t)*(sb*sb)*(Xt*Xt)/2*Li2(1-T2/T1)
               + (mu2-T1)*(1-c2t*(1+(mu2-T1)/(T1-T2)))*Li2(1-mu2/T1)
               + (2*(sb*sb)*sqrt(t)*Xt*(BL-T1)
               * (1./2/At/sqrt(t)-s2t/(T1-T2))
               - c2t*(sb*sb)*(t-(Xt*Xt))*(BL-T1)/(T1-T2)
               - (sb*sb)*(ct2*t+s2t*sqrt(t)*Xt+st2*(Xt*Xt)))*Li2(1-BL/T1)
               - 21*sqrt(t)*T1*(1./2/sqrt(t)-s2t*At/(T1-T2))
               - Nc*(c2t*c2t)*T1-9*s2t*sqrt(t)*At/2+c2t/2*BL
               - c2t*T1/(T1-T2)*(A0*(cb*cb)+2*BL-2*t
               - 3*mu2+2*(sb*sb)*(Xt*Xt)+2*(cb*cb)*(Yt*Yt))
               - T1/2-T1*(2*T1+5*T2)/2/(T1-T2)*c2t-T1*(c2t*c2t)-(3+Nc)*(T1-T2)
               + mu2*c2t*T2/(T1-T2)*log(mu2/q)
               + BL*c2t*(3*T1+T2)/2/(T1-T2)*log(BL/q)
               + A0*(cb*cb)*c2t*(3*T1+T2)/2/(T1-T2)*log(A0/q)
               + log(T2/q)*(-3*s2t*sqrt(t)*T2*At/(T1-T2)
               + c2t*T2/2/(T1-T2)*(BL+(cb*cb)*A0-2*mu2-t+T1+
               ( sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
               + (((s2t*s2t)-2)*T1+3*(3*(s2t*s2t)-4)*T2)/4/(T1-T2)
               * ((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
               + Nc*(T1+T2)/4/(T1-T2)*((s2t*s2t)*(T1+2*T2)-4*T2)
               + (s2t*s2t)/4/(T1-T2)*((T1*T1)+3*T1*T2+2*(T2*T2))
               - ((T1*T1)-3*T1*T2+9*(T2*T2))/2/(T1-T2)-(3+Nc)*T2
               - T2*(BL+3*A0*(cb*cb)-6*mu2+t)/2/(T1-T2))
               + log(T1/q)*(18*sqrt(t)*T1*(1./2/sqrt(t)-s2t*At/(T1-T2))
               + 3*s2t*sqrt(t)*(2*T1-T2)/(T1-T2)*At
               + ((9+8*c2t+9*(c2t*c2t))*T1+(-5+2*c2t+(c2t*c2t))*T2)/
               4 /(T1-T2)*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
               + Nc*(4*(3-2*(s2t*s2t))*(T1*T1)
               + (-4+(s2t*s2t))*T1*T2+(s2t*s2t)*(T2*T2))/4/(T1-T2)
               + (c2t*c2t)*(8*(T1*T1)-T1*T2-(T2*T2))/4/(T1-T2)
               + (cb*cb)*A0*(2*(3+c2t)*T1-(3-c2t)*T2)/2/(T1-T2)
               + BL*(2*(1+c2t)*T1-(1-c2t)*T2)/2/(T1-T2)
               - mu2*(3*(2+c2t)*T1-(3-c2t)*T2)/(T1-T2)
               + t*(2*(1-2*c2t)*T1-(1+c2t)*T2)/2/(T1-T2)
               + c2t*T1*(T1+4*T2)/2/(T1-T2)+(3+Nc)*T1
               + (20*(T1*T1)-11*T1*T2-(T2*T2))/4/(T1-T2))
               + T1*log(mu2/q)*log(t/q)+(mu2+t-T1)*log(T1/q)*log(t/q)
               + (mu2+t-T1+c2t*(mu2*mu2)/(T1-T2))*log(T1/q)*log(mu2/q)
               + log(BL/q)*log(T1/q)*((cb*cb)*(A0-BL-T1)*Yt/At/2-BL*(sb*sb)*Xt/At
               + 2*BL*sqrt(t)*s2t*At/(T1-T2)
               - s2t*(cb*cb)*sqrt(t)*Yt*(A0+BL-T1)/(T1-T2)
               - (cb*cb)*sqrt(t)*Yt*s2t/2
               - c2t*(cb*cb)*(A0+BL-T1)*(t-(Yt*Yt))/2/(T1-T2)
               + c2t*BL*(t-T1-(sb*sb)*(Xt*Xt)-(cb*cb)*(Yt*Yt))/(T1-T2)
               - (1-c2t)/2*BL-(cb*cb)*((1+c2t)*t+(1-c2t)*(Yt*Yt))/4)
               + (cb*cb)*log(A0/q)*log(T1/q)*(
               - sqrt(t)*(3*A0-BL+T1)*Yt*(1./2/At/sqrt(t)-s2t/(T1-T2))
               - sqrt(t)*Yt*s2t/2+(c2t*c2t)*(Yt*Yt)*(T1-T2-2*A0)/4/(T1-T2)
               - (6*A0+t+2*(Yt*Yt))/4-c2t*(2*BL-2*A0-T1-T2)*(t-(Yt*Yt))/4/(T1-T2)
               - c2t*A0*(T1+T2)/2/(T1-T2))
               + (cb*cb)*log(A0/q)*log(BL/q)*(sqrt(t)*T1*Yt*(1./2/At/sqrt(t)-s2t/(T1-T2))
            + s2t*sqrt(t)*Yt/2-c2t*(t-(Yt*Yt))*(T1+T2)/2/(T1-T2))
            + (cb*cb)*(A0*(c2t*c2t)*(Yt*Yt)/2/(T1-T2)
            + (s2t*s2t)*(Yt*Yt)/4)*log(A0/q)*log(T2/q)
            + (log(T2/q)*log(T2/q))*(3*s2t*sqrt(t)*T2*At/2/(T1-T2)
            + (2-c2t+(c2t*c2t))*T2/4/(T1-T2)*((sb*sb)*(Xt*Xt)+(cb*cb)*(Yt*Yt))
            + Nc*(1+(c2t*c2t))*(T2*T2)/4/(T1-T2)-(s2t*s2t)*(T2*T2)/4/(T1-T2)
            + BL*T2*(1-c2t)/4/(T1-T2)-(3-c2t)*mu2*T2/2/(T1-T2)
            + (3-c2t)*A0*T2*(cb*cb)/4/(T1-T2)+(1+c2t)*t*T2/4/(T1-T2)
            + T2*(9*T2-(4+c2t)*T1)/4/(T1-T2)+(3+Nc)*T2/2)
            + log(T1/q)*log(T2/q)*(Nc*(4*T1*T2-(s2t*s2t)*((T1+T2)*(T1+T2)))/4/(T1-T2)+(1+(c2t*c2t))/4*(T1-T2)
            + (cb*cb)*(c2t*c2t)*(Yt*Yt)*(T1+T2-A0)/2/(T1-T2)
            + (c2t*c2t)*T2*(T1+(sb*sb)*(Xt*Xt))/(T1-T2))
            + (log(T1/q)*log(T1/q))*((cb*cb)*sqrt(t)*Yt*(A0-BL+T1)*(1./2/At/sqrt(t)-s2t/(T1-T2))
            + sqrt(t)*(BL-6*T1)*(1./2/sqrt(t)-s2t*At/(T1-T2))
            + (cb*cb)*s2t*sqrt(t)*Yt/2-3*At*sqrt(t)*(2*T1-T2)*s2t/2/(T1-T2)
            + Nc*T1*(3*(-2+(s2t*s2t))*T1+2*(s2t*s2t)*T2)/4/(T1-T2)
            - (sb*sb)*(Xt*Xt)/4/(T1-T2)*((5+2*c2t+3*(c2t*c2t))*T1
            + (-3+c2t+2*(c2t*c2t))*T2-2*BL*c2t)
            - (cb*cb)*(Yt*Yt)/4/(T1-T2)*((3+c2t+4*(c2t*c2t))*T1
            - (s2t*s2t)*T2-2*A0*(c2t*c2t))
            - (3+c2t)*(cb*cb)*A0*T1/4/(T1-T2)-T1*BL*(1+c2t)/4/(T1-T2)
            - t*c2t*(sb*sb)*BL/2/(T1-T2)
            + mu2/2/(T1-T2)*(2*(2+c2t)*T1-(1-c2t)*T2)-c2t*(mu2*mu2)/2/(T1-T2)
            + t/4/(T1-T2)*((-5+c2t-(1-c2t)*(sb*sb))*T1+(4+(1+c2t)*(sb*sb))*T2)
            - T1*((4+3*(c2t*c2t))*T1+c2t*(3+2*c2t)*T2)/4/(T1-T2)-(3+Nc)*T1/2);

}


double tauresFAc(double t,double A0,double BL,double T1,double T2,double s2t,double c2t,double cb,double sb,double q,double mu)
{
   double Xt = s2t*(T1-T2)/2.0/sqrt(t);
   double Yt = Xt - mu/cb/sb;
   double tauresFAc;

   tauresFAc = -(cb*cb)*A0*Yt*(A0-4*T1)/2/T1*phi(A0,T1,T1) - (cb*cb)*Yt*delt(A0,BL,T1)/2/T1*phi(A0,BL,T1);
   tauresFAc += +(sb*sb)*Xt*(BL-T1)*Li2(1-BL/T1) + log(BL/q)*log(T1/q)*((cb*cb)*(A0-BL-T1)*Yt/2-BL*(sb*sb)*Xt);
   tauresFAc +=-(cb*cb)*log(A0/q)*log(T1/q)*(3*A0-BL+T1)*Yt/2;
   tauresFAc +=+(cb*cb)*log(A0/q)*log(BL/q)*T1*Yt/2 +(log(T1/q)*log(T1/q))*(cb*cb)*Yt*(A0-BL+T1)/2;
   return tauresFAc;
   }
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



void SU_tausqtad(double t, double A0, double BL, double T1, double T2, double st, double ct,
                 double q, double mu, double tb, double vv, double *S1, double *S2)
{

//     Two-loop O(a_t^2) corrections to the Higgs tadpoles. 
//     Written by P. Slavich (e-mail: slavich@mppmu.mpg.de).
//     Based on A. Dedes and P. Slavich, hep-ph/0212132 
//     with appropriate substitutions for top -> tau.
//
//     Last update:  19/06/2003.
//
//     I/O PARAMETERS:
//     t = m_tau^2, A0 = m_A^2, BL = m_snu^2, T1 = m_stau1^2, T2 = m_stau2^2,
//     st = sin(theta_stau), ct = cos(theta_stau), q = Q^2 (ren. scale),
//     mu = Higgs mixing parameter, tb = tan(beta), vv = v^2,
//     Si = 1/vi*dVeff/dvi = 2-loop corrections to the Higgs tadpoles.
//
//     Notice: we assume that the 1-loop part is computed in terms of 
//             running (DRbar) parameters, evaluated at the scale Q.


    double pi = 3.14159265897;
    double tanb = 1.0/tb; // swap H1 <-> H2 !!!
    double mt = sqrt(t);
    double s2t = 2.0*ct*st;
    double c2t = (ct*ct) - (st*st);
    double X = (T1-T2)*s2t/2.0/mt;
    double A = X - mu/tanb; // notice the sign convention for mu
    double sb = sin(atan(tanb));
    double cb = cos(atan(tanb));
    double v1 = sqrt(vv)*cb;
    double v2 = sqrt(vv)*sb;
    double ht = sqrt(2.0/vv)*mt/sb;
    double k = (ht*ht)/((16.0*(pi*pi))*(16.0*(pi*pi))); // remove color factor !!!
    double F2l, G2l;

    tautadfuncs(t,A0,BL,T1,T2,s2t,c2t,q,mu,sb,cb,&F2l,&G2l);

    *S1 = mt*mu/tanb*s2t*F2l;
    *S1 = *S1/(v1*v1);
    *S2 = mt*A*s2t*F2l + 2.0*(mt*mt)*G2l;
    *S2 = *S2/(v2*v2);
    *S1 = k*(*S1);
    *S2 = k*(*S2);

    double sw = *S1; // swap H1 <-> H2 !!!
    *S1 = *S2;
    *S2 = sw;
}


      
void tautadfuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
                 double q, double mu, double sb, double cb, double *F2l, double *G2l)
{
    const double Pi = 3.14159265897;
    const double Nc = 1.0; // color factor
    double sb2 = sb*sb;
    double cb2 = cb*cb;
    double mu2 = mu*mu;
    if (mu2 == 0.0) mu2 = 1e-10;
    double Xt = s2t*(T1-T2)/2.0/sqrt(t);
    double Yt = Xt - mu/cb/sb;
    double At = sb2*Xt+cb2*Yt;

    *F2l = (delt(mu2,t,T1)+2*mu2*t)/T1*phi(mu2,t,T1)
        -(delt(mu2,t,T2)+2*mu2*t)/T2*phi(mu2,t,T2)
        +A0*cb2*(2*sqrt(t)+s2t*Yt)/4/s2t/T1/(T1-T2)*
        (-2*s2t*sqrt(t)*(T1-T2)+2*(A0-4*T1)*Yt
        +(s2t*s2t)*(7*T1+T2-2*A0)*Yt)*phi(A0,T1,T1)
        -A0*cb2*(2*sqrt(t)-s2t*Yt)/4/s2t/T2/(T1-T2)*
        (-2*s2t*sqrt(t)*(T1-T2)+2*(A0-4*T2)*Yt
        +(s2t*s2t)*(7*T2+T1-2*A0)*Yt)*phi(A0,T2,T2)
        +cb2*(Yt*Yt)/2/(T1-T2)/T2*((s2t*s2t)*((T1-T2)*(T1-T2))-2*(A0*A0)*(c2t*c2t)
        +A0*4*(c2t*c2t)*(T1+T2))*phi(A0,T1,T2)
        +(-cb2*delt(A0,BL,T1)/2/s2t/T1/(T1-T2)
        *(c2t*s2t*(t-(Yt*Yt))-2*(c2t*c2t)*sqrt(t)*Yt)
        -cb2/4/T1*(A0+BL-T1)*((1+c2t)*t+2*s2t*sqrt(t)*Yt
        +(Yt*Yt)*(1-c2t)))*phi(A0,BL,T1)
        -(-cb2*delt(A0,BL,T2)/2/s2t/T2/(T1-T2)
        *(c2t*s2t*(t-(Yt*Yt))-2*(c2t*c2t)*sqrt(t)*Yt)
        -cb2/4/T2*(A0+BL-T2)*((1-c2t)*t-2*s2t*sqrt(t)*Yt
        +(Yt*Yt)*(1+c2t)))*phi(A0,BL,T2)
        +(mu2-T1)*(T2-T1+c2t*(mu2-T2))/(T1-T2)*Li2(1-mu2/T1)
        +(mu2-T2)*(T1-T2-c2t*(mu2-T1))/(T1-T2)*Li2(1-mu2/T2)
        +(-sb2*(BL-T1)*(c2t*s2t*(t-(Xt*Xt))-2*(c2t*c2t)*sqrt(t)*Xt)
        /s2t/(T1-T2)
        -sb2/2*((1+c2t)*t+2*s2t*sqrt(t)*Xt+(1-c2t)*(Xt*Xt)))
        *Li2(1-T1/BL)
        -(-sb2*(BL-T2)*(c2t*s2t*(t-(Xt*Xt))-2*(c2t*c2t)*sqrt(t)*Xt)
        /s2t/(T1-T2)
        -sb2/2*((1-c2t)*t-2*s2t*sqrt(t)*Xt+(1+c2t)*(Xt*Xt)))
        *Li2(1-T2/BL)
        +(s2t*s2t)*sb2*(Xt*Xt)/2*(Li2(1-T2/T1)-Li2(1-T1/T2))
        +(-((-2+(s2t*s2t))*T1+(s2t*s2t)*T2)/2/(T1-T2)
        *(sb2*(Xt*Xt)+cb2*(Yt*Yt)+2*sqrt(t)*At/s2t)
        -(2*A0*(c2t*c2t)+(T1-T2)*(s2t*s2t))/4/(T1-T2)*cb2*(Yt*Yt)
        -A0*cb2*(c2t*c2t)*sqrt(t)*Yt/s2t/(T1-T2)
        -(Nc+1)*T1*((-3+(s2t*s2t))*T1+(1+(s2t*s2t))*T2)/2/(T1-T2)-Nc/2*T1
        +c2t*(mu2-T1)*(mu2-T2)/2/(T1-T2)-mu2/2+t)*(log(T1/q)*log(T1/q))
        -(((-2+(s2t*s2t))*T2+(s2t*s2t)*T1)/2/(T1-T2)
        *(sb2*(Xt*Xt)+cb2*(Yt*Yt)-2*sqrt(t)*At/s2t)
        +(2*A0*(c2t*c2t)-(T1-T2)*(s2t*s2t))/4/(T1-T2)*cb2*(Yt*Yt)
        -A0*cb2*(c2t*c2t)*sqrt(t)*Yt/s2t/(T1-T2)
        +(Nc+1)*T2*((-3+(s2t*s2t))*T2+(1+(s2t*s2t))*T1)/2/(T1-T2)-Nc/2*T2
        +c2t*(mu2-T1)*(mu2-T2)/2/(T1-T2)-mu2/2+t)*(log(T2/q)*log(T2/q))
        +(-(c2t*c2t)*(T1+T2)/(T1-T2)*(sb2*(Xt*Xt)+cb2*(Yt*Yt))
        +(c2t*c2t)*cb2*A0*(Yt*Yt)/(T1-T2)-2*(1+Nc)*(c2t*c2t)*T1*T2/(T1-T2)
        +((1+Nc)*(s2t*s2t)-2)/2*(T1-T2))*log(T1/q)*log(T2/q)
        +(T1-mu2-t)*log(t/q)*log(T1/q)-(T2-mu2-t)*log(t/q)*log(T2/q)
        +((T1-mu2-t)-c2t*(mu2*mu2)/(T1-T2))*log(mu2/q)*log(T1/q)
        -((T2-mu2-t)-c2t*(mu2*mu2)/(T1-T2))*log(mu2/q)*log(T2/q)
        -cb2*sqrt(t)*Yt/s2t*log(A0/q)*log(BL/q)
        -(T1-T2)*log(mu2/q)*log(t/q)-sb2*sqrt(t)*Xt/s2t*(log(BL/q)*log(BL/q))
        +(-cb2*sqrt(t)*Yt/2/s2t/(T1-T2)*
        (2*BL*(c2t*c2t)-6*A0*(c2t*c2t)+(-2+(s2t*s2t))*T1+(s2t*s2t)*T2)
        +c2t*cb2/4/(T1-T2)*((2*BL-T1-T2)*(t-(Yt*Yt))
        +2*A0*(T1+T2+(Yt*Yt)-t))
        +cb2/4*(6*A0+t+(1+2*(s2t*s2t))*(Yt*Yt)))*log(A0/q)*log(T1/q)
        -(-cb2*sqrt(t)*Yt/2/s2t/(T1-T2)*
        (2*BL*(c2t*c2t)-6*A0*(c2t*c2t)+(-2+(s2t*s2t))*T2+(s2t*s2t)*T1)
        +c2t*cb2/4/(T1-T2)*((2*BL-T1-T2)*(t-(Yt*Yt))
        +2*A0*(T1+T2+(Yt*Yt)-t))
        +cb2/4*(6*A0+t+(1+2*(s2t*s2t))*(Yt*Yt)))*log(A0/q)*log(T2/q)
        +(cb2*sqrt(t)*Yt/2/s2t/(T1-T2)*
        (2*BL*(c2t*c2t)-2*A0*(c2t*c2t)+(-2+(s2t*s2t))*T1+(s2t*s2t)*T2)
        -sqrt(t)*At/s2t/(T1-T2)*((-2+(s2t*s2t))*T1+(s2t*s2t)*T2)
        +c2t/4/(T1-T2)*(2*A0*cb2*(t-(Yt*Yt))+(T1+T2)*
        (t*(-2+cb2)+2*sb2*(Xt*Xt)+cb2*(Yt*Yt))
        +2*BL*(T1+T2-cb2*(t-(Yt*Yt))))
        +(2*BL-(-2+cb2)*t+2*sb2*(Xt*Xt)+cb2*(Yt*Yt))/4)
        *log(BL/q)*log(T1/q)
        -(cb2*sqrt(t)*Yt/2/s2t/(T1-T2)*
        (2*BL*(c2t*c2t)-2*A0*(c2t*c2t)+(-2+(s2t*s2t))*T2+(s2t*s2t)*T1)
        -sqrt(t)*At/s2t/(T1-T2)*((-2+(s2t*s2t))*T2+(s2t*s2t)*T1)
        +c2t/4/(T1-T2)*(2*A0*cb2*(t-(Yt*Yt))+(T1+T2)*
        (t*(-2+cb2)+2*sb2*(Xt*Xt)+cb2*(Yt*Yt))
        +2*BL*(T1+T2-cb2*(t-(Yt*Yt))))
        +(2*BL-(-2+cb2)*t+2*sb2*(Xt*Xt)+cb2*(Yt*Yt))/4)
        *log(BL/q)*log(T2/q)
        +(3*sqrt(t)*At/s2t/(T1-T2)*((-4+3*(s2t*s2t))*T1+(s2t*s2t)*T2)
        -(3*(1+c2t)*T1+(-3+c2t)*T2)/2/(T1-T2)*(sb2*(Xt*Xt)+cb2*(Yt*Yt))
        -c2t/2/(T1-T2)*((T1+T2)*(BL+A0*cb2)
        -T1*(4*mu2+3*t-T1)-T2*(2*mu2+t-3*T1))
        -BL/2-3./2.*A0*cb2+3*mu2-t/2
        +Nc/2*((-4+3*(s2t*s2t))*T1+(s2t*s2t)*T2)
        +((-13+3*(s2t*s2t))*T1+(-2+(s2t*s2t))*T2)/2)*log(T1/q)
        -(3*sqrt(t)*At/s2t/(T1-T2)*((-4+3*(s2t*s2t))*T2+(s2t*s2t)*T1)
        +(3*(1-c2t)*T2+(-3-c2t)*T1)/2/(T1-T2)*(sb2*(Xt*Xt)+cb2*(Yt*Yt))
        -c2t/2/(T1-T2)*((T1+T2)*(BL+A0*cb2)
        -T2*(4*mu2+3*t-T2)-T1*(2*mu2+t-3*T2))
        -BL/2-3./2.*A0*cb2+3*mu2-t/2
        +Nc/2*((-4+3*(s2t*s2t))*T2+(s2t*s2t)*T1)
        +((-13+3*(s2t*s2t))*T2+(-2+(s2t*s2t))*T1)/2)*log(T2/q)
        +c2t*(mu2*log(mu2/q)-BL*log(BL/q)-A0*cb2*log(A0/q))
        +3*At*sqrt(t)/s2t*(5-4*(s2t*s2t))
        +2*c2t*(sb2*(Xt*Xt)+cb2*(Yt*Yt))+c2t*(BL+A0*cb2-3*mu2-2*t+T1+T2)
        -(2*Nc*(-1+(s2t*s2t))-11+2*(s2t*s2t))/2*(T1-T2);

    *G2l = -2*A0*cb2*(A0-3*t)/t*phi(A0,t,t)
        +(2*BL+mu2-(BL*BL)/t+BL*mu2/t-t)*phi(BL,mu2,t)
        +mu2/T1*(mu2+t-T1)*phi(mu2,t,T1)
        +mu2/T2*(mu2+t-T2)*phi(mu2,t,T2)
        +A0*cb2*(2*sqrt(t)+s2t*Yt)*(A0-2*t-4*T1-s2t*sqrt(t)*Yt)
        /4/sqrt(t)/T1*phi(A0,T1,T1)
        +A0*cb2*(2*sqrt(t)-s2t*Yt)*(A0-2*t-4*T2+s2t*sqrt(t)*Yt)
        /4/sqrt(t)/T2*phi(A0,T2,T2)
        +A0*cb2*(-2+(s2t*s2t))*(Yt*Yt)/2/T2*phi(A0,T1,T2)
        +((s2t*Yt/sqrt(t)+1+c2t)*delt(A0,BL,T1)
        -(2*s2t*sqrt(t)*Yt+(1-c2t)*(Yt*Yt)+(1+c2t)*t)
        *(A0+BL-T1))*cb2/4/T1*phi(A0,BL,T1)
        +((-s2t*Yt/sqrt(t)+1-c2t)*delt(A0,BL,T2)
        -(-2*s2t*sqrt(t)*Yt+(1+c2t)*(Yt*Yt)+(1-c2t)*t)
        *(A0+BL-T2))*cb2/4/T2*phi(A0,BL,T2)
        +2*cb2*(t-A0)*Li2(1-t/A0)
        +(-1+c2t)*(mu2-T1)*Li2(1-mu2/T1)
        +(-1-c2t)*(mu2-T2)*Li2(1-mu2/T2)
        +(-sb2*s2t*(2*t+T1-BL)*Xt/2/sqrt(t)-sb2/2*(1-c2t)*(Xt*Xt)
        +sb2/2*(1+c2t)*(BL-t-T1))*Li2(1-T1/BL)
        +(sb2*s2t*(2*t+T2-BL)*Xt/2/sqrt(t)-sb2/2*(1+c2t)*(Xt*Xt)
        +sb2/2*(1-c2t)*(BL-t-T2))*Li2(1-T2/BL)
        -sb2*((s2t*s2t)-2)*(Xt*Xt)/2*(Li2(1-T1/T2)+Li2(1-T2/T1))
        +cb2*(t-A0)*(log(A0/q)*log(A0/q))-2*cb2*(t+2*A0)*log(A0/q)*log(t/q)
        +(cb2*(t+2*A0)-3*t)*(log(t/q)*log(t/q))-(BL-t)*log(BL/q)*log(mu2/q)
        +(BL+2*mu2-t)*log(mu2/q)*log(t/q)-(BL+t)*log(BL/q)*log(t/q)
        +(-sb2*s2t*(T1-T2)*Xt/4/sqrt(t)-sb2/2*(Xt*Xt)
        +sb2/4*(2*BL-2*t-(1+c2t)*T1-(1-c2t)*T2))*(log(BL/q)*log(BL/q))
        +(-cb2*s2t*(T1-T2)*Yt/4/sqrt(t)-cb2/2*((Yt*Yt)-A0)
        +cb2/4*(2*BL-2*t-(1+c2t)*T1-(1-c2t)*T2))*log(A0/q)*log(BL/q)
        +(s2t*(2*t+T1)/2/sqrt(t)*At-cb2*s2t*A0*Yt/4/sqrt(t)
        +sb2/2*(Xt*Xt)+cb2*(s2t*s2t)/4*(Yt*Yt)-A0*cb2/2-mu2/2*(1-c2t)
        +t+(3-c2t+(1+Nc)*(s2t*s2t))/2*T1)*(log(T1/q)*log(T1/q))
        +(-s2t*(2*t+T2)/2/sqrt(t)*At+cb2*s2t*A0*Yt/4/sqrt(t)
        +sb2/2*(Xt*Xt)+cb2*(s2t*s2t)/4*(Yt*Yt)-A0*cb2/2-mu2/2*(1+c2t)
        +t+(3+c2t+(1+Nc)*(s2t*s2t))/2*T2)*(log(T2/q)*log(T2/q))
        +(cb2*(2-(s2t*s2t))*(Yt*Yt)/2+(2-(1+Nc)*(s2t*s2t))/2*(T1+T2))
        *log(T1/q)*log(T2/q)
        -(mu2+2*t)*log(t/q)*log(T1/q)-mu2*log(mu2/q)*log(T1/q)
        -(mu2+2*t)*log(t/q)*log(T2/q)-mu2*log(mu2/q)*log(T2/q)
        +(cb2*s2t*(3*A0-BL+2*t+T1)*Yt/4/sqrt(t)+cb2/4*(1-c2t)*(Yt*Yt)
        -cb2/4*((1+c2t)*(BL-t-T1)-(11-c2t)*A0))*log(A0/q)*log(T1/q)
        +(-cb2*s2t*(3*A0-BL+2*t+T2)*Yt/4/sqrt(t)+cb2/4*(1+c2t)*(Yt*Yt)
        -cb2/4*((1-c2t)*(BL-t-T2)-(11+c2t)*A0))*log(A0/q)*log(T2/q)
        +(cb2*s2t*Yt/4/sqrt(t)*(BL-A0+2*t+T1)
        +sb2*s2t*Xt/2/sqrt(t)*(2*t+T1)+sb2/2*(1-c2t)*(Xt*Xt)
        +cb2/4*(1-c2t)*(Yt*Yt)-cb2/4*A0*(1+c2t)
        +BL/4*(2*(1-c2t)+cb2*(1+c2t))
        -(1+c2t)*(-2+cb2)/4*(t+T1))*log(BL/q)*log(T1/q)
        +(-cb2*s2t*Yt/4/sqrt(t)*(BL-A0+2*t+T2)
        -sb2*s2t*Xt/2/sqrt(t)*(2*t+T2)+sb2/2*(1+c2t)*(Xt*Xt)
        +cb2/4*(1+c2t)*(Yt*Yt)-cb2/4*A0*(1-c2t)
        +BL/4*(2*(1+c2t)+cb2*(1-c2t))
        -(1-c2t)*(-2+cb2)/4*(t+T2))*log(BL/q)*log(T2/q)
        +(-3*s2t*(t+T1)/sqrt(t)*At
        -(3-c2t)/2*(sb2*(Xt*Xt)+cb2*(Yt*Yt))-(1-c2t)/2*BL
        -(3-c2t)/2*cb2*A0+(3-c2t)*mu2-(1+c2t)/2*t
        +(c2t-15-(1+Nc)*(s2t*s2t))/2*T1
        +(-2+(1+Nc)*(s2t*s2t))/2*T2)*log(T1/q)
        +(3*s2t*(t+T2)/sqrt(t)*At
        -(3+c2t)/2*(sb2*(Xt*Xt)+cb2*(Yt*Yt))-(1+c2t)/2*BL
        -(3+c2t)/2*cb2*A0+(3+c2t)*mu2-(1-c2t)/2*t
        +(-c2t-15-(1+Nc)*(s2t*s2t))/2*T2
        +(-2+(1+Nc)*(s2t*s2t))/2*T1)*log(T2/q)
        -(Pi*Pi)*sb2*t/3
        +15*s2t*(T1-T2)/4/sqrt(t)*At+3./2.*(sb2*(Xt*Xt)+cb2*(Yt*Yt))
        +18*t*log(t/q)+BL/2+3./2.*A0*cb2-3*mu2
        +35./4.*(T1+T2-2*t)-c2t/4*(T1-T2);
}

//%%%%%%%%%%%%%%%%%%%%%%%  End of routines of Pietro %%%%%%%%%%%%%%%%%%%%%%%%%
//CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
//     THIS PROGRAM COMPUTES THE RENORMALIZATION GROUP IMPROVED
//     VALUES OF HIGGS MASSES AND COUPLINGS IN THE MSSM.
//
//     INPUT: MA,TANB = TAN(BETA),MQ,MUR,MDR,MTOP,AU,AD,MU,MCHI
//
//     ALL MASSES IN GEV UNITS. MA IS THE CP-ODD HIGGS MASS,
//     MTOP IS THE PHYSICAL TOP MASS, MQ AND MUR/MDR ARE THE SOFT
//     SUPERSYMMETRY BREAKING MASS PARAMETERS OF LEFT HANDED
//     AND RIGHT HANDED STOPS RESPECTIVELY, AU AND AD ARE THE
//     STOP AND SBOTTOM TRILINEAR SOFT BREAKING TERMS,
//     RESPECTIVELY,  AND MU IS THE SUPERSYMMETRIC
//     HIGGS MASS PARAMETER. WE USE THE  CONVENTIONS FROM
//     THE PHYSICS REPORT OF HABER AND KANE: LEFT RIGHT
//     STOP MIXING TERM PROPORTIONAL TO (AU - MU/TANB).
//     MCHI IS THE HEAVIEST CHARGINO MASS. 
//     WE USE AS INPUT TANB DEFINED AT THE SCALE MTOP.

//     OUTPUT: MH,HM,MCH, SA = SIN(ALPHA), CA= COS(ALPHA), TANBA
//     WHERE MHP AND HPM ARE THE LIGHTEST AND HEAVIEST CP-EVEN
//     HIGGS MASSES, MHCH IS THE CHARGED HIGGS MASS AND
//     ALPHA IS THE HIGGS MIXING ANGLE.
//     TANBA IS THE ANGLE TANB AT THE CP-ODD HIGGS MASS SCALE.
//cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
//
//       Program based on the work by M. Carena, M. Quiros
//       and C.E.M. Wagner, "Effective potential methods and
//       the Higgs mass spectrum in the MSSM", Nucl. Phys.
//       B461 (1996) 407. 
//
//ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
//
extern "C" {
extern double gf, mz, mw;
extern double la1, la2, la3, la4, la5, la6, la7;
}


void subh_hdec(double ma, double tanb, double mq, double mur, double md, double mtop,
               double au, double ad, double *mu, double mchi0, double *mhp, double *hmp,
               double *mch, double *sa, double *ca, double *tanba, double mglu)
{
    double mchi = mchi0;
    *tanba = tanb;
    double tanbt = tanb;
    double pi = 4*atan(1.0);
    double v = 1/sqrt(2*sqrt(2.0)*gf);
    double cw = (mw*mw)/(mz*mz);
    double sw = 1-cw;
    double alpha2 = (2*mw/v/sqrt(2.0))*(2*mw/v/sqrt(2.0))/4/pi;
    double alpha1 = alpha2*sw/cw;
    falphas(mz, 2);
    double alpha3 = falphas(mtop, 2);
    double mb = runm(mtop, 5);
    double rmtop = runm(mtop, 6);

    double tq = log(((mq*mq)+(mtop*mtop))/(mtop*mtop));
    double tu = log(((mur*mur)+(mtop*mtop))/(mtop*mtop));
    double td = log(((md*md)+(mtop*mtop))/(mtop*mtop));
    double sinb = tanb/sqrt(1.0+(tanb*tanb));
    double cosb = sinb/tanb;
    if (ma > mtop)
        *tanba = tanb*(1.0-3.0/32.0/(pi*pi)*
                 ((rmtop*rmtop)/(v*v)/(sinb*sinb)-(mb*mb)/(v*v)/(cosb*cosb))*
                 log((ma*ma)/(mtop*mtop)));
    if (ma < mtop || ma == mtop) tanbt = *tanba;

    sinb = tanbt/sqrt(1.0+(tanbt*tanbt));
    cosb = 1.0/sqrt(1.0+(tanbt*tanbt));
    double g1 = sqrt(alpha1*4.0*pi);
    double g2 = sqrt(alpha2*4.0*pi);
    double g3 = sqrt(alpha3*4.0*pi);
    double hu = rmtop/v/sinb;
    double hd = mb/v/cosb;
    double tp, tdp, tpd, tdpd, dlambda1, dlambda2;
    if (mq > mur) { tp = tq-tu; tdp = tu; }
    if (mq < mur || mq == mur) { tp = tu-tq; tdp = tq; }
    if (mq > md) { tpd = tq-td; tdpd = td; }
    if (mq < md || mq == md) { tpd = td-tq; tdpd = tq; }

    if (mq > md) dlambda1 = 6.0/96.0/(pi*pi)*(g1*g1)*(hd*hd)*tpd;
    if (mq < md || mq == md)
        dlambda1 = 3.0/32.0/(pi*pi)*(hd*hd)*((g1*g1)/3.0+(g2*g2))*tpd;
    if (mq > mur) dlambda2 = 12.0/96.0/(pi*pi)*(g1*g1)*(hu*hu)*tp;
    if (mq < mur || mq == mur)
        dlambda2 = 3.0/32.0/(pi*pi)*(hu*hu)*(-(g1*g1)/3.0+(g2*g2))*tp;

    // Gluino corrections occur when the stop masses are non-degenerate.
    double dlambdap2 = 0;
    double tglu = log((mglu*mglu)/(mtop*mtop));
    if (mglu < mur || mglu < mq)
    {
        if (mq > mur && mglu > mur)
            dlambdap2 = -4.0/((16.0*(pi*pi))*(16.0*(pi*pi)))*pow(hu, 4)*((tq*tq)-(tglu*tglu));
        if (mq > mur && mglu < mur)
            dlambdap2 = -4.0/((16.0*(pi*pi))*(16.0*(pi*pi)))*pow(hu, 4)*((tq*tq)-(tu*tu));
        if (mq > mur && mglu == mur)
            dlambdap2 = -4.0/((16.0*(pi*pi))*(16.0*(pi*pi)))*pow(hu, 4)*((tq*tq)-(tu*tu));
        if (mur > mq && mglu > mq)
            dlambdap2 = -4.0/((16.0*(pi*pi))*(16.0*(pi*pi)))*pow(hu, 4)*((tu*tu)-(tglu*tglu));
        if (mur > mq && mglu < mq)
            dlambdap2 = -4.0/((16.0*(pi*pi))*(16.0*(pi*pi)))*pow(hu, 4)*((tu*tu)-(tq*tq));
        if (mur > mq && mglu == mq)
            dlambdap2 = -4.0/((16.0*(pi*pi))*(16.0*(pi*pi)))*pow(hu, 4)*((tu*tu)-(tq*tq));
    }

    double dlambda3 = 0, dlambda4 = 0;
    if (mq > md) dlambda3 = -1.0/32.0/(pi*pi)*(g1*g1)*(hd*hd)*tpd;
    if (mq < md || mq == md)
        dlambda3 = 3.0/64.0/(pi*pi)*(hd*hd)*((g2*g2)-(g1*g1)/3.0)*tpd;
    if (mq > mur) dlambda3 = dlambda3-1.0/16.0/(pi*pi)*(g1*g1)*(hu*hu)*tp;
    if (mq < mur || mq == mur)
        dlambda3 = dlambda3+3.0/64.0/(pi*pi)*(hu*hu)*((g2*g2)+(g1*g1)/3.0)*tp;
    if (mq < mur) dlambda4 = -3.0/32.0/(pi*pi)*(g2*g2)*(hu*hu)*tp;
    if (mq < md) dlambda4 = dlambda4-3.0/32.0/(pi*pi)*(g2*g2)*(hd*hd)*tpd;

    la1 = ((g1*g1)+(g2*g2))/4.0*(1.0-3.0*(hd*hd)*(tpd+tdpd)/8.0/(pi*pi))
        +3.0*pow(hd, 4.0)/16.0/(pi*pi)*tpd*(1.0
        +(3.0*(hd*hd)/2.0+(hu*hu)/2.0-8.0*(g3*g3))*(tpd+2.0*tdpd)/16.0/(pi*pi))
        +3.0*pow(hd, 4.0)/8.0/(pi*pi)*tdpd*(1.0
        +(3.0*(hd*hd)/2.0+(hu*hu)/2.0-8.0*(g3*g3))*tdpd/16.0/(pi*pi))+dlambda1;
    la2 = ((g1*g1)+(g2*g2))/4.0*(1.0-3.0*(hu*hu)*(tp+tdp)/8.0/(pi*pi))
        +3.0*pow(hu, 4.0)/16.0/(pi*pi)*tp*(1.0
        +(3.0*(hu*hu)/2.0+(hd*hd)/2.0-8.0*(g3*g3))*(tp+2.0*tdp)/16.0/(pi*pi))
        +3.0*pow(hu, 4.0)/8.0/(pi*pi)*tdp*(1.0
        +(3.0*(hu*hu)/2.0+(hd*hd)/2.0-8.0*(g3*g3))*tdp/16.0/(pi*pi))+dlambda2+dlambdap2;
    la3 = ((g2*g2)-(g1*g1))/4.0*(1.0-3.0*(hu*hu)*(tp+tdp)/16.0/(pi*pi)
        -3.0*(hd*hd)*(tpd+tdpd)/16.0/(pi*pi))+dlambda3;
    la4 = -(g2*g2)/2.0*(1.0-3.0*(hu*hu)*(tp+tdp)/16.0/(pi*pi)
        -3.0*(hd*hd)*(tpd+tdpd)/16.0/(pi*pi))+dlambda4;
    la5 = 0;
    la6 = 0;
    la7 = 0;

    // Contribution from light charginos and neutralinos.
    double mssusy = sqrt(0.5*((mq*mq)+(mur*mur))+(mtop*mtop));
    if (!(mchi > mssusy))
    {
        if (mchi < mtop) mchi = mtop;
        double tchar = log((mssusy*mssusy)/(mchi*mchi));
        double deltal12 = (9.0/64.0/(pi*pi)*pow(g2, 4)
                          +(5.0f/192.0f)/(pi*pi)*pow(g1, 4))*tchar;
        double deltal3p4 = (3.0/64.0/(pi*pi)*pow(g2, 4)
                           +(7.0f/192.0f)/(pi*pi)*pow(g1, 4)
                           +4.0/32.0/(pi*pi)*(g1*g1)*(g2*g2))*tchar;
        double deltam112 = 2.0*deltal12*(v*v)*(cosb*cosb);
        double deltam222 = 2.0*deltal12*(v*v)*(sinb*sinb);
        double deltam122 = 2.0*deltal3p4*(v*v)*sinb*cosb;
        la1 = la1+deltam112/2.0/(v*v)/(cosb*cosb);
        la2 = la2+deltam222/2.0/(v*v)/(sinb*sinb);
        la3 = la3+deltam122/2.0/(v*v)/sinb/cosb*((g1*g1)-(g2*g2))/((g1*g1)+(g2*g2));
        la4 = la4+deltam122/2.0/(v*v)/sinb/cosb*(2*(g2*g2))/((g1*g1)+(g2*g2));
    }

    double dlam1, dlam2, dlam3, dlam4, dlam5, dlam6, dlam7;
    gfun_hdec(ma, *tanba, mq, mur, md, mtop, au, ad, mu, mglu,
              &dlam1, &dlam2, &dlam3, &dlam4, &dlam5, &dlam6, &dlam7);
    la1 = la1+dlam1;
    la2 = la2+dlam2;
    la3 = la3+dlam3;
    la4 = la4+dlam4;
    la5 = la5+dlam5;
    la6 = la6+dlam6;
    la7 = la7+dlam7;

    double m211 = 2.0*(v*v)*(la1*(cosb*cosb)+2.0*la6*cosb*sinb+la5*(sinb*sinb))
                 +(ma*ma)*(sinb*sinb);
    double m222 = 2.0*(v*v)*(la5*(cosb*cosb)+2.0*la7*cosb*sinb+la2*(sinb*sinb))
                 +(ma*ma)*(cosb*cosb);
    double m212 = 2.0*(v*v)*(la6*(cosb*cosb)+(la3+la4)*cosb*sinb+la7*(sinb*sinb))
                 -(ma*ma)*sinb*cosb;
    double trm2p = m211+m222;
    double detm2p = m211*m222-m212*m212;
    double mh2p = (trm2p-sqrt((trm2p*trm2p)-4.0*detm2p))/2.0;
    double hm2p = (trm2p+sqrt((trm2p*trm2p)-4.0*detm2p))/2.0;
    double mch2 = (ma*ma)+(la5-la4)*(v*v);
    *mch = sqrt(mch2);
    *hmp = sqrt(hm2p);
    if (mh2p < 0.0) return;
    *mhp = sqrt(mh2p);
    double sin2alpha = 2.0*m212/sqrt((trm2p*trm2p)-4.0*detm2p);
    double cos2alpha = (m211-m222)/sqrt((trm2p*trm2p)-4.0*detm2p);
    double alpha;
    if (cos2alpha > 0.0) alpha = asin(sin2alpha)/2.0;
    if (cos2alpha < 0.0) alpha = -pi/2.0-asin(sin2alpha)/2.0;
    *sa = sin(alpha);
    *ca = cos(alpha);
}
//
//CCCCCCCCCCCCCCCCCCCCCCC NON DEGENERATE STOP/SBOTTOM EFFECTS CCCCCCCCC
//

void gfun_hdec(double ma, double tanb, double mq, double mur, double md, double mtop,
               double at, double ab, double *mu, double mglu, double *dlam1, double *dlam2,
               double *dlam3, double *dlam4, double *dlam5, double *dlam6, double *dlam7)
{
    if (fabs(*mu) < 0.000001f) *mu = 0.000001f;
    double mq2 = mq*mq, mur2 = mur*mur, md2 = md*md;
    double sinba = tanb/sqrt((tanb*tanb)+1.0);
    double cosba = sinba/tanb;
    double sinb = tanb/sqrt((tanb*tanb)+1.0);
    double cosb = sinb/tanb;
    double mb = runm(mtop, 5);
    double pi = 4*atan(1.0);
    double v = 1/sqrt(2*sqrt(2.0)*gf);
    double cw = (mw*mw)/(mz*mz);
    double sw = 1-cw;
    falphas(mz, 2);
    double alpha3 = falphas(mtop, 2);

    double mst, msb;
    if (mq > mur) mst = mq;
    if (mur > mq || mur == mq) mst = mur;
    if (mq > md) msb = mq;
    if (md > mq || md == mq) msb = md;
    double msusyt = sqrt((mst*mst)+(mtop*mtop));
    double msusyb = sqrt((msb*msb)+(mb*mb));
    double tt = log((msusyt*msusyt)/(mtop*mtop));
    double tb = log((msusyb*msusyb)/(mtop*mtop));
    double rmtop = runm(mtop, 6);
    double ht = rmtop/v/sinb;
    double htst = rmtop/v;
    double hb = mb/v/cosb;
    double g32 = alpha3*4.0*pi;
    double bt2 = -(8.0*g32-9.0*(ht*ht)/2.0-(hb*hb)/2.0)/((4.0*pi)*(4.0*pi));
    double bb2 = -(8.0*g32-9.0*(hb*hb)/2.0-(ht*ht)/2.0)/((4.0*pi)*(4.0*pi));
    double al2 = 3.0/8.0/(pi*pi)*(ht*ht);
    double al1 = 3.0/8.0/(pi*pi)*(hb*hb);

    double vi, h1i, h2i, h1t, h2t, h1b, h2b;
    if (ma > mtop)
    {
        vi = v*(1.0+3.0/32.0/(pi*pi)*(htst*htst)*log((mtop*mtop)/(ma*ma)));
        h1i = vi*cosba;
        h2i = vi*sinba;
        h1t = h1i*pow(1.0+3.0/8.0/(pi*pi)*(hb*hb)*log((ma*ma)/(msusyt*msusyt)), 0.25);
        h2t = h2i*pow(1.0+3.0/8.0/(pi*pi)*(ht*ht)*log((ma*ma)/(msusyt*msusyt)), 0.25);
        h1b = h1i*pow(1.0+3.0/8.0/(pi*pi)*(hb*hb)*log((ma*ma)/(msusyb*msusyb)), 0.25);
        h2b = h2i*pow(1.0+3.0/8.0/(pi*pi)*(ht*ht)*log((ma*ma)/(msusyb*msusyb)), 0.25);
    }
    else
    {
        vi = v;
        h1i = vi*cosb;
        h2i = vi*sinb;
        h1t = h1i*pow(1.0+3.0/8.0/(pi*pi)*(hb*hb)*log((mtop*mtop)/(msusyt*msusyt)), 0.25);
        h2t = h2i*pow(1.0+3.0/8.0/(pi*pi)*(ht*ht)*log((mtop*mtop)/(msusyt*msusyt)), 0.25);
        h1b = h1i*pow(1.0+3.0/8.0/(pi*pi)*(hb*hb)*log((mtop*mtop)/(msusyb*msusyb)), 0.25);
        h2b = h2i*pow(1.0+3.0/8.0/(pi*pi)*(ht*ht)*log((mtop*mtop)/(msusyb*msusyb)), 0.25);
    }
    double tanbst = h2t/h1t;
    double sinbt = tanbst/sqrt(1.0+(tanbst*tanbst));
    double cosbt = sinbt/tanbst;
    double tanbsb = h2b/h1b;
    double sinbb = tanbsb/sqrt(1.0+(tanbsb*tanbsb));
    double cosbb = sinbb/tanbsb;

    double deltamt, deltamb, stop12, stop22, sbot12, sbot22;
    delmb_hdec(ma, tanb, mq, mur, md, at, ab, mu, mglu, mtop,
               &deltamt, &deltamb, &stop12, &stop22, &sbot12, &sbot22);
    if (stop22 < 0.0 || sbot22 < 0.0)
    {
        *dlam1 = -1.0e15;
        *dlam2 = -1.0e15;
        *dlam3 = -1.0e15;
        *dlam4 = -1.0e15;
        *dlam5 = -1.0e15;
        *dlam6 = -1.0e15;
        *dlam7 = -1.0e15;
        return;
    }

    double stop1 = sqrt(stop12), stop2 = sqrt(stop22);
    double sbot1 = sqrt(sbot12), sbot2 = sqrt(sbot22);
    double mtop4 = pow(rmtop, 4.0)*(1.0+2.0*bt2*tt-al2*tt-4.0*deltamt);
    double mbot4 = pow(mb, 4.0)*(1.0+2.0*bb2*tb-al1*tb)/pow(1.0+deltamb, 4.0);
    double mtop2 = sqrt(mtop4);
    double mbot2 = sqrt(mbot4);
    mb = mb/(1+deltamb);

    double gt = 2.0-(stop12+stop22)/(stop12-stop22)*log(stop12/stop22);
    double gb = 2.0-(sbot12+sbot22)/(sbot12-sbot22)*log(sbot12/sbot22);
    double f1t = (mq2-mur2)/(stop12-stop22)*(0.5-(4.0f/3.0f)*sw)*log(stop1/stop2)
        +(0.5-(2.0f/3.0f)*sw)*log(stop1*stop2/(mq2+mtop2))
        +(2.0f/3.0f)*sw*log(stop1*stop2/(mur2+mtop2));
    double f1b = (mq2-md2)/(sbot12-sbot22)*(-0.5+(2.0f/3.0f)*sw)*log(sbot1/sbot2)
        +(-0.5+(1.0f/3.0f)*sw)*log(sbot1*sbot2/(mq2+mbot2))
        -(1.0f/3.0f)*sw*log(sbot1*sbot2/(md2+mbot2));
    double f2t = 1/(stop12-stop22)*(-0.5*log(stop12/stop22)
        +((4.0f/3.0f)*sw-0.5)*(mq2-mur2)/(stop12-stop22)*gt);
    double f2b = 1/(sbot12-sbot22)*(0.5*log(sbot12/sbot22)
        +(-(2.0f/3.0f)*sw+0.5)*(mq2-md2)/(sbot12-sbot22)*gb);

    // Non-degenerate stop and sbottom contributions to the Higgs couplings.
    double st = (stop1*stop1)-(stop2*stop2);
    double sb = (sbot1*sbot1)-(sbot2*sbot2);
    double mu2 = (*mu)*(*mu);
    double dlam1t = mtop4/pow(sinbt, 4)*(mu2/st)*(mu2/st)*gt
        -(mz*mz)*mtop2*mu2/(tanbst*tanbst)*f2t/(cosbt*cosbt);
    double dlam1b = mbot4/pow(cosbb, 4)*(log((sbot1*sbot1)*(sbot2*sbot2)/(mq2+mbot2)/(md2+mbot2))
        +2*(ab*ab)/sb*log((sbot1*sbot1)/(sbot2*sbot2)))
        +mbot4/pow(cosbb, 4)*((ab*ab)/sb)*((ab*ab)/sb)*gb
        +(mz*mz)*(2*mbot2*f1b-mbot2*(ab*ab)*f2b)/(cosbb*cosbb);
    double dlam2t = mtop4/pow(sinbt, 4)*(log((stop1*stop1)*(stop2*stop2)/(mq2+mtop2)/(mur2+mtop2))
        +2*(at*at)/st*log((stop1*stop1)/(stop2*stop2)))
        +mtop4/pow(sinbt, 4)*((at*at)/st)*((at*at)/st)*gt
        +(mz*mz)*(-2*mtop2*f1t+mtop2*(at*at)*f2t)/(sinbt*sinbt);
    double dlam2b = mbot4/pow(cosbb, 4)*pow(*mu, 4)/(sb*sb)*gb
        +(mz*mz)*mbot2*mu2*(tanbsb*tanbsb)*f2b/(sinbb*sinbb);
    double dlam3t = mtop4/pow(sinbt, 4)*mu2/st*(log((stop1*stop1)/(stop2*stop2))/2.0
        +(at*at)/st*gt)
        +(mz*mz)*(mtop2/tanbst*f1t-mtop2*((at*at)-mu2)/tanbst/2.0*f2t)/sinbt/cosbt/2;
    double dlam3b = mbot4/pow(cosbb, 4)*mu2/sb*(log((sbot1*sbot1)/(sbot2*sbot2))/2.0
        +(ab*ab)/sb*gb)
        +(mz*mz)*(-mbot2*tanbsb*f1b+mbot2*((ab*ab)-mu2)*tanbsb/2.0*f2b)/sinbb/cosbb/2;
    double dlam4t = dlam3t;
    double dlam4b = dlam3b;
    double dlam5t = mtop4/pow(sinbt, 4)*(mu2*(at*at))/(st*st)*gt;
    double dlam5b = mbot4/pow(cosbb, 4)*(mu2*(ab*ab))/(sb*sb)*gb;
    double dlam6t = mtop4/pow(sinbt, 4)*(-(*mu)*(*mu)*(*mu)*at)/(st*st)*gt
        +(mz*mz)*mtop2*(*mu)*at/tanbst*f2t/(2*sinbt*cosbt);
    double dlam6b = mbot4/pow(cosbb, 4)*(*mu)*ab*
        (-1.0/sb*log((sbot1*sbot1)/(sbot2*sbot2))-(ab*ab)/(sb*sb)*gb)
        -(mz*mz)*(-mbot2*ab*(*mu)*tanbsb*f2b)/(2*sinbb*cosbb);
    double dlam7t = mtop4/pow(sinbt, 4)*(*mu)*at*
        (-1.0/st*log((stop1*stop1)/(stop2*stop2))-(at*at)/(st*st)*gt)
        -(mz*mz)*mtop2*at*(*mu)/tanbst*f2t/(2*sinbt*cosbt);
    double dlam7b = mbot4/pow(cosbb, 4)*(-(*mu)*(*mu)*(*mu)*ab)/(sb*sb)*gb
        -(mz*mz)*mbot2*(*mu)*ab*tanbsb*f2b/(2*sinbb*cosbb);

    double tq = log((mq2+mtop2)/mtop2);
    double tu = log((mur2+mtop2)/mtop2);
    double tqd = log((mq2+(mb*mb))/(mb*mb));
    double td = log((md2+(mb*mb))/(mb*mb));
    (void)tq; (void)tu; (void)tqd; (void)td;
    double fact = 3.0/(16.0*(pi*pi)*(((h1t*h1t)+(h2t*h2t))*((h1t*h1t)+(h2t*h2t))));
    double facb = 3.0/(16.0*(pi*pi)*(((h1b*h1b)+(h2b*h2b))*((h1b*h1b)+(h2b*h2b))));
    *dlam1 = fact*dlam1t*(1.0-al1*tt)+facb*dlam1b*(1.0-al1*tb);
    *dlam2 = fact*dlam2t*(1.0-al2*tt)+facb*dlam2b*(1.0-al2*tb);
    *dlam3 = fact*dlam3t*(1.0-(al1+al2)/2*tt)+facb*dlam3b*(1.0-(al1+al2)/2*tb);
    *dlam4 = fact*dlam4t*(1.0-(al1+al2)/2*tt)+facb*dlam4b*(1.0-(al1+al2)/2*tb);
    *dlam5 = fact*dlam5t*(1.0-(al1+al2)/2*tt)+facb*dlam5b*(1.0-(al1+al2)/2*tb);
    *dlam6 = fact*dlam6t*(1.0-(3*al1+al2)/4*tt)+facb*dlam6b*(1.0-(3*al1+al2)/4*tb);
    *dlam7 = fact*dlam7t*(1.0-(al1+3*al2)/4*tt)+facb*dlam7b*(1.0-(al1+3*al2)/4*tb);
}

//cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
//       End of program from M. Carena, M. Quiros and C.E.M. Wagner.
//ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

double t_hdec(double *X, double *Y, double *Z)
{
    if (*X == *Y) *X = *X-0.00001f;
    if (*X == *Z) *X = *X-0.00002f;
    if (*Y == *Z) *Y = *Y-0.00003f;

    return (((*X)*(*X))*((*Y)*(*Y))*log(((*X)*(*X))/((*Y)*(*Y)))
           +((*X)*(*X))*((*Z)*(*Z))*log(((*Z)*(*Z))/((*X)*(*X)))
           +((*Y)*(*Y))*((*Z)*(*Z))*log(((*Y)*(*Y))/((*Z)*(*Z))))
           /((((*X)*(*X))-((*Y)*(*Y)))*(((*Y)*(*Y))-((*Z)*(*Z)))
             *(((*X)*(*X))-((*Z)*(*Z))));
}

void delmb_hdec(double ma, double tanb, double mq, double mur, double md, double at,
                double ab, double *mu, double mglu, double mtop, double *deltamt,
                double *deltamb, double *stop12, double *stop22, double *sbot12, double *sbot22)
{
    if (fabs(*mu) < 0.000001f) *mu = 0.000001f;
    double mq2 = mq*mq, mur2 = mur*mur, md2 = md*md;
    double sinba = tanb/sqrt((tanb*tanb)+1.0);
    double cosba = sinba/tanb;
    double sinb = tanb/sqrt((tanb*tanb)+1.0);
    double cosb = sinb/tanb;
    double rmtop = runm(mtop, 6);
    double mb = runm(mtop, 5);
    double pi = 4*atan(1.0);
    double v = 1/sqrt(2*sqrt(2.0)*gf);
    double cw = (mw*mw)/(mz*mz);
    double sw = 1-cw;
    double alpha2 = (2*mw/v/sqrt(2.0))*(2*mw/v/sqrt(2.0))/4/pi;
    double alpha1 = alpha2*sw/cw;
    falphas(mz, 2);
    double alpha3 = falphas(mtop, 2);
    double g1 = sqrt(alpha1*4.0*pi);
    double g2 = sqrt(alpha2*4.0*pi);

    double mst, msb;
    if (mq > mur) mst = mq;
    if (mur > mq || mur == mq) mst = mur;
    if (mq > md) msb = mq;
    if (md > mq || md == mq) msb = md;
    double msusyt = sqrt((mst*mst)+(mtop*mtop));
    double msusyb = sqrt((msb*msb)+(mb*mb));
    double tt = log((msusyt*msusyt)/(mtop*mtop));
    double tb = log((msusyb*msusyb)/(mtop*mtop));
    double ht = rmtop/v/sinb;
    double htst = rmtop/v;
    double hb = mb/v/cosb;
    double g32 = alpha3*4.0*pi;
    double bt2 = -(8.0*g32-9.0*(ht*ht)/2.0-(hb*hb)/2.0)/((4.0*pi)*(4.0*pi));
    double bb2 = -(8.0*g32-9.0*(hb*hb)/2.0-(ht*ht)/2.0)/((4.0*pi)*(4.0*pi));
    double al2 = 3.0/8.0/(pi*pi)*(ht*ht);
    double al1 = 3.0/8.0/(pi*pi)*(hb*hb);

    double vi, h1i, h2i, h1t, h2t, h1b, h2b;
    if (ma > mtop)
    {
        vi = v*(1.0+3.0/32.0/(pi*pi)*(htst*htst)*log((mtop*mtop)/(ma*ma)));
        h1i = vi*cosba;
        h2i = vi*sinba;
        h1t = h1i*pow(1.0+3.0/8.0/(pi*pi)*(hb*hb)*log((ma*ma)/(msusyt*msusyt)), 0.25);
        h2t = h2i*pow(1.0+3.0/8.0/(pi*pi)*(ht*ht)*log((ma*ma)/(msusyt*msusyt)), 0.25);
        h1b = h1i*pow(1.0+3.0/8.0/(pi*pi)*(hb*hb)*log((ma*ma)/(msusyb*msusyb)), 0.25);
        h2b = h2i*pow(1.0+3.0/8.0/(pi*pi)*(ht*ht)*log((ma*ma)/(msusyb*msusyb)), 0.25);
    }
    else
    {
        vi = v;
        h1i = vi*cosb;
        h2i = vi*sinb;
        h1t = h1i*pow(1.0+3.0/8.0/(pi*pi)*(hb*hb)*log((mtop*mtop)/(msusyt*msusyt)), 0.25);
        h2t = h2i*pow(1.0+3.0/8.0/(pi*pi)*(ht*ht)*log((mtop*mtop)/(msusyt*msusyt)), 0.25);
        h1b = h1i*pow(1.0+3.0/8.0/(pi*pi)*(hb*hb)*log((mtop*mtop)/(msusyb*msusyb)), 0.25);
        h2b = h2i*pow(1.0+3.0/8.0/(pi*pi)*(ht*ht)*log((mtop*mtop)/(msusyb*msusyb)), 0.25);
    }
    double tanbst = h2t/h1t;
    double tanbsb = h2b/h1b;
    *deltamt = 0;
    *deltamb = 0;

    double mtop4 = pow(rmtop, 4.0)*(1.0+2.0*bt2*tt-al2*tt-4.0*(*deltamt));
    double mbot4 = pow(mb, 4.0)*(1.0+2.0*bb2*tb-al1*tb)/pow(1.0+(*deltamb), 4.0);
    double mtop2 = sqrt(mtop4);
    double mbot2 = sqrt(mbot4);
    double dt = ((g2*g2)-5.0*(g1*g1)/3.0)/4.0*((h1t*h1t)-(h2t*h2t))+mq2-mur2;
    double db = ((g1*g1)/3.0-(g2*g2))/4.0*((h1b*h1b)-(h2b*h2b))+mq2-md2;
    double topbase = (mq2+mur2)*0.5+mtop2+1.0/8.0*((g2*g2)+(g1*g1))*((h1t*h1t)-(h2t*h2t));
    double topsplit = sqrt((dt*dt)*0.25+mtop2*((at-(*mu)/tanbst)*(at-(*mu)/tanbst)));
    *stop12 = topbase+topsplit;
    *stop22 = topbase-topsplit;
    if (*stop22 < 0.0) return;
    double botbase = (mq2+md2)*0.5-1.0/8.0*((g2*g2)+(g1*g1))*((h1b*h1b)-(h2b*h2b));
    double botsplit = sqrt((db*db)*0.25+mbot2*((ab-(*mu)*tanbsb)*(ab-(*mu)*tanbsb)));
    *sbot12 = botbase+botsplit;
    *sbot22 = botbase-botsplit;
    if (*sbot22 < 0.0) return;

    double stop1 = sqrt(*stop12), stop2 = sqrt(*stop22);
    double sbot1 = sqrt(*sbot12), sbot2 = sqrt(*sbot22);

    double tbot = t_hdec(&sbot1, &sbot2, &mglu);
    double ttopmu = t_hdec(&stop1, &stop2, mu);
    *deltamb = -2*alpha3/3.0/pi*mglu*(ab-(*mu)*tanb)*tbot
        +(ht*ht)/((4.0*pi)*(4.0*pi))*(at-(*mu)/tanb)*(*mu)*tanb*ttopmu;
    double ttopglu = t_hdec(&stop1, &stop2, &mglu);
    *deltamt = -2.0*alpha3/3.0/pi*(at-(*mu)/tanb)*mglu*ttopglu;

    mtop4 = pow(rmtop, 4.0)*(1.0+2.0*bt2*tt-al2*tt-4.0*(*deltamt));
    mbot4 = pow(mb, 4.0)*(1.0+2.0*bb2*tb-al1*tb)/pow(1.0+(*deltamb), 4.0);
    mtop2 = sqrt(mtop4);
    mbot2 = sqrt(mbot4);
    topbase = (mq2+mur2)*0.5+mtop2+1.0/8.0*((g2*g2)+(g1*g1))*((h1t*h1t)-(h2t*h2t));
    topsplit = sqrt((dt*dt)*0.25+mtop2*((at-(*mu)/tanbst)*(at-(*mu)/tanbst)));
    *stop12 = topbase+topsplit;
    *stop22 = topbase-topsplit;
    if (*stop22 < 0.0) return;
    botsplit = sqrt((db*db)*0.25+mbot2*((ab-(*mu)*tanbsb)*(ab-(*mu)*tanbsb)));
    *sbot12 = botbase+botsplit;
    *sbot22 = botbase-botsplit;
}

//---------------------------------------------------------
complex<double> f0_hdec(double m1, double m2, double qsq)
{
    double m1sq = m1*m1;
    double m2sq = m2*m2;
    complex<double> one(1.0, 0.0);
    complex<double> cq2 = qsq*complex<double>(1.0, 1.0e-12);
    complex<double> cd = (m1sq-m2sq)/cq2;
    complex<double> cr = sqrt((one+cd)*(one+cd)-4*m1sq/cq2);
    if (qsq == 0.0) return complex<double>(0.0, 0.0);
    if (m1 == m2)
        return -2.0+cr*log(-(one+cr)/(one-cr));

    complex<double> cbet = sqrt(one-4*m1*m2/(cq2-(m1-m2)*(m1-m2)));
    complex<double> cxx = (cbet-one)/(cbet+one);
    return -1.0+((qsq+m2sq-m1sq)/2/qsq-m2sq/(m2sq-m1sq))*log(m2sq/m1sq)
           -(qsq-(m1-m2)*(m1-m2))/qsq*cbet*log(cxx);
}
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//    End of two loop corrections to the neutral Higgs boson masses 
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
