#include <stdio.h>
#include <math.h>
#include "observables.h"
#include "variables.h"
#include "numericx.h"



//
// Calculates leading (chargino and neutralino loops) susy contributions to g_mu -2
//
// Input: mel,mer, al: relevant soft terms (i.e. 2d generation muon sector)
//  		mu, tb
//  		u,v,z, mn, mc1,mc2: chargino and neutralino masses and mixing matrices
// Ouptut:  gmuon, is a_mu = g_mu -2 in standard units
//-------------------------------------------------------------------------------------------------------------------------------------

static double fgm2a(double x)
{
    // Taylor expansion avoids cancellation and defines the equal-mass limit.
    const double d = x - 1.0;
    if (fabs(d) < 0.01) {
        return -1.0 / 12.0 + d * (1.0 / 30.0
             + d * (-1.0 / 60.0 + d * (1.0 / 105.0
             + d * (-1.0 / 168.0 + d * (1.0 / 252.0
             - d / 360.0)))));
    }

    return -(1.0 - 6 * x + 3 * pow(x, 2) + 2 * pow(x, 3) - 6 * pow(x, 2) * log(x)) / pow(1.0 - x, 4) / 6;
}


static double fgm2b(double x)
{
    // Taylor expansion avoids cancellation and defines the equal-mass limit.
    const double d = x - 1.0;
    if (fabs(d) < 0.01) {
        return 1.0 / 3.0 + d * (-1.0 / 6.0
             + d * (1.0 / 10.0 + d * (-1.0 / 15.0
             + d * (1.0 / 21.0 + d * (-1.0 / 28.0
             + d / 36.0)))));
    }

    return (1.0 - pow(x, 2) + 2 * x * log(x)) / pow(1.0 - x, 3);
}


static double fgm2c(double x)
{
    // Taylor expansion avoids cancellation and defines the equal-mass limit.
    const double d = x - 1.0;
    if (fabs(d) < 0.01) {
        return 1.0 / 12.0 + d * (-1.0 / 20.0
             + d * (1.0 / 30.0 + d * (-1.0 / 42.0
             + d * (1.0 / 56.0 + d * (-1.0 / 72.0
             + d / 90.0)))));
    }

    return (1.0 + 1.5 * x - 3 * pow(x, 2) + 0.50 * pow(x, 3) + 3 * x * log(x)) / pow(1.0 - x, 4) / 3;
}


static double fgm2d(double x)
{
    // Taylor expansion avoids cancellation and defines the equal-mass limit.
    const double d = x - 1.0;
    if (fabs(d) < 0.01) {
        return 2.0 / 3.0 + d * (-1.0 / 2.0
             + d * (2.0 / 5.0 + d * (-1.0 / 3.0
             + d * (2.0 / 7.0 + d * (-1.0 / 4.0
             + d * 2.0 / 9.0)))));
    }

    return -3 * (1.0 - 4.0 / 3 * x + pow(x, 2) / 3 + 2.0 / 3 * log(x)) / pow(1.0 - x, 3);
}


void su_gminus2(double mel, double mer, double amu, double mu, double tb, double mc1, double mc2, double mn[]) //,double u[3][],double v[3][],double z[5][],double gmuon)
{
    double mc[3], msl[3], acl[3];
    const double muon_mass = 0.105658357;
    mc[1] = mc1;
    mc[2] = mc2;
    double b = atan(tb);
    double cw = mw / mz;
    double sw = sqrt(1.0 - pow(cw, 2));
    const double sw2 = pow(sw, 2);

    //  calculation of the slepton masses and mixing
    double dt = cos(2.0 * b) * mz * mz;
    double msel2 = pow(mel, 2) + (-0.50 + sw2) * dt;
    double mser2 = pow(mer, 2) - sw2 * dt;
    double msnl2 = pow(mel, 2) + 0.50 * dt;
    double mlre = amu - mu * tb;
    double msn = sqrt(msnl2);
    double thel = 0.50 * atan(2.0 * muon_mass * mlre / (msel2 - mser2));
    double ccl = cos(thel);
    double ssl = sin(thel);

    // def. of mass eingenvalues in terms of angle:
    msl[1] = sqrt(pow(ccl, 2) * (pow(muon_mass, 2) + msel2) + pow(ssl, 2) * (pow(muon_mass, 2) + mser2) + 2 * ccl * ssl * muon_mass * mlre);
    msl[2] = sqrt(pow(ssl, 2) * (pow(muon_mass, 2) + msel2) + pow(ccl, 2) * (pow(muon_mass, 2) + mser2) - 2 * ccl * ssl * muon_mass * mlre);

    //  calculation of the chargino and neutralino couplings

    double rt2 = sqrt(2.0);
    double yuk = muon_mass / (rt2 * mw * sw * cos(b));
    double xcl[3], xcr[3];
    xcl[1] = yuk * u[1][2];
    xcl[2] = yuk * u[2][2];
    xcr[1] = -v[1][1] / sw;
    xcr[2] = -v[2][1] / sw;

    //
    // i.e. for small mixing angle, slepton_1 should be mostly slepton_l

    double xnr[5][3], xnl[5][3], gau;
    for (int ii = 1; ii <= 4; ii++)
    {
        xnr[ii][1] = yuk * z[ii][3] * ccl + rt2 / cw * z[ii][1] * ssl;
        xnr[ii][2] = -yuk * z[ii][3] * ssl + rt2 / cw * z[ii][1] * ccl;
        gau = (z[ii][1] / cw + z[ii][2] / sw) / rt2;
        xnl[ii][1] = -yuk * z[ii][3] * ssl + gau * ccl;
        xnl[ii][2] = -yuk * z[ii][3] * ccl - gau * ssl;
    }
    double anl[5][3];
    for (int i = 1; i <= 4; i++)
        for (int j = 1; j <= 2; j++)
        {
            anl[i][j] = muon_mass / pow(msl[j], 2) * (xnl[i][j] * xnl[i][j] + xnr[i][j] * xnr[i][j]) * fgm2a(pow(mn[i], 2) / pow(msl[j], 2));
            anl[i][j] += +mn[i] / pow(msl[j], 2) * xnl[i][j] * xnr[i][j] * fgm2b(pow(mn[i], 2) / pow(msl[j], 2));
        }

    double anltot = anl[1][1] + anl[2][1] + anl[3][1] + anl[4][1] + anl[1][2] + anl[2][2] + anl[3][2] + anl[4][2];

    for (int i = 1; i <= 2; i++)
        acl[i] = muon_mass / pow(msn, 2) * (pow(xcl[i], 2) + pow(xcr[i], 2)) * fgm2c(pow(mc[i], 2) / pow(msn, 2)) + mc[i] / pow(msn, 2) * xcl[i] * xcr[i] * fgm2d(pow(mc[i], 2) / pow(msn, 2));

    double acltot = acl[1] + acl[2];
    gmuon = muon_mass / 4.0 / pi / 137.0 * (anltot + acltot);

    // Include leading-log 2-loop qed correction

    double msusy = 0.2 * (msl[1] + msl[2] + msn + mc[1] + mc[2]);
    gmuon = gmuon * (1.0 - 4.0 / (pi * 137.0) * log(msusy / muon_mass));
}


//
// Calculates leading one-loop susy delta_rho contributions of 3rd gen sfermions (plus leading two-loop qcd contributions)
//  input: mt, gmst[2], gmsb[2],gmstau[2],msn: top,stop,sbottom,
//			  stau, stau neutrino masses and stop, sbottom, stau mixing angles
//  output: drho = rho-1
//-------------------------------------------------------------------------------------------------------------------------------------

//
//   PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
//   Equation C4. (https://arxiv.org/abs/hep-ph/9606211)
// -----------------------------------------------------------------------------------------------------

//
// We may also check 
// Leading QCD Corrections to Scalar Quark Contributions to Electroweak Precision Observables
// A. Djouadi, P. Gambino, S. Heinemeyer, W. Hollik, C. Junger, G. Weiglein
// (https://arxiv.org/pdf/hep-ph/9710438) Check Eq. 20
// ------------------------------------------------------------------------------------------------------

double su_fr(double x,double y)
{
	return x+y-2*x*y/(x-y)*log(x/y);
	}


double su_delrho(double gmst[],double gmsb[],double gmstau[],double msn,double thetat,double thetab,double thel) 
{
	//
	//   calculates leading one-loop SUSY delta_rho contributions of 3rd gen
	// sfermions (plus leading two-loop QCD contributions) 
	//  INPUT: MT, gmst(2), gmsb(2),gmstau(2),msn: top,stop,sbottom,
	//  stau, stau neutrino masses and stop, sbottom, stau mixing angles
	//  OUTPUT: drho = rho-1 
	//----------------------------------------------------------------------------
	double ct = cos(thetat);
	double st = sin(thetat);
	double cb = cos(thetab);
	double sb = sin(thetab);
	double ctau = cos(thel);
	double stau = sin(thel);
	double cta2 = pow(ctau,2);
	double sta2 = pow(stau,2);
	double ct2 = pow(ct,2);
	double st2 = pow(st,2);
	double cb2 = pow(cb,2);
	double sb2 = pow(sb,2);
	double mt1 = pow(gmst[1],2);
	double mt2 = pow(gmst[2],2);
	double mb1 = pow(gmsb[1],2);
	double mb2 = pow(gmsb[2],2);
	double mta1 = pow(gmstau[1],2);
	double mta2 = pow(gmstau[2],2);
	
	double drhotb  =   ct2*(cb2*su_fr(mt1,mb1)+sb2*su_fr(mt1,mb2)); 
	drhotb += + st2*(cb2*su_fr(mt2,mb1)+sb2*su_fr(mt2,mb2)); 
	drhotb += - ct2*st2*su_fr(mt1,mt2)-cb2*sb2*su_fr(mb1,mb2);

	double drhotau= -cta2*sta2*su_fr(mta1,mta2)+cta2*su_fr(mta1,msn*msn) + sta2*su_fr(mta2,msn*msn);
	double drho = 3*drhotb*(1.0 +2*0.12/3/pi*(1.0+pow(pi,2)/3))+drhotau;
	drho = gf/(8*pi*pi* sqrt(2.0))*drho;
	return drho;
	}


//
// calculates the degree of fine-tuning in a given model 
//  (at the moment with respect to mz and mtop only).
// input: mu,tbeta, mhd^2, mhu^2 (at the ewsb scale)
// output:   czmu,czbmu,ctmu,ctbmu are (dimensionless) measures of
// the degree of fine-tuning   on mu and b*mu with respect to mz and mtop,
//	respectively. the larger those numbers (>>1), the more it is "fine-tuned"
//--------------------------------------------------------------------------

void su_finetune(double mu,double tb,double mhd2,double mhu2,double *czmu,double *czbmu,double *ctmu,double *ctbmu)
{
   *czmu = 2*pow(mu,2)/pow(mz,2)*(1.0 + (pow(tb,2)+1.0)/pow((pow(tb,2)-1.0),2)*4*pow(tb,2)*(mhd2-mhu2)/((mhd2-mhu2)*(pow(tb,2)+1.0)- pow(mz,2)*(pow(tb,2)-1.0)));  
   *czbmu = 4*pow(tb,2)*(pow(tb,2)+1.0)/pow((pow(tb,2)-1.0),3)*(mhd2-mhu2)/pow(mz,2);   
   *ctmu = *czmu/2 +2*pow(mu,2)/(mhd2+ mhu2+2*pow(mu,2))/(pow(tb,2)-1.0);        
   *ctbmu = *czbmu/2 +1.0/(1.0-pow(tb,2));
   }

   
