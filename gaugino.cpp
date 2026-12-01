#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "gaugino.h"
#include "variables.h"
#include "loop_integrals.h"
#include "numericx.h"


//
// The following routines are for the evaluation of the chargino/neutralino and the squark, slepton masses including the radiative corrections.
// a la pierce, bagger, matchev, zhang, hep-ph/9606211.
//	For these corrections, one needs the one- and two-loop passarino-veltman functions discussed above.
// -----------------------------------------------------------------------------------------------------------------------------------------

//
// Calculates the chargino and neutralino masses and mixing angles (with analytical expressions) including radiative corrections in the higgsino
// and gaugino limits). the input parameters at ewsb scale are:
// 	mu,m1.m2,m3: higgs mass parameter and gaugino mass parameters,
// 	b,a: atan(tan(beta)) and the mixing angle alpha in the higgs sector.
//
//	The output parameters are:
// 	mc: the two chargino masses,
// 	mn: the four neutralino masses (absolute values),
// 	mx: the four neutralino masses (including signs).
// The  mass values are ordered with increasing value. the diagonalizing (ordered) mass matrices u,v for charginos and z for neutralinos are
// given in the common block su_matino/u,v,z
// -----------------------------------------------------------------------------------------------------------------------------------------

void su_gaugino(double mu, double m1, double m2, double m3, double b, double a, double mc[], double mn[], double xmn[])
{

    int iord[5], irem[3];
    double xmc[3];
    double x[3][3];
    double bu[3], bv[3];
    double yz[5][5], zx[5][5];
    double ymn[5];
    double mzsave = mz;
    double mwsave = mw;
    double cw = 1.0 / sqrt(1.0 + pow((g1ewsb / g2ewsb), 2));
    double sw = g1ewsb / g2ewsb * cw;
    const double sw2 = pow(sw, 2);

    double pizz = pizzp;

    if (isnan(pizz) || mz * mz + pizz <= 0.0)
    {
        // protections added non-pert or nan pb, uses tree-level values temporarily:
        pizz = 0.0;
        if (irge == irgmax)
            inonpert = -1;
    }

    double rmz = sqrt(mz * mz + pizz);
    double rmw = rmz * cw;
    mz = rmz;
    mw = rmw;

    double sb = sin(b);
    double cb = cos(b);

    double rcm1, rcm2, rcmu;

    double mq3 = msq;
    double mu3 = mtr;
    double md3 = mbr;

    if (inorc == 1) // only at very end of calculation
    {
        // Adding r.c to m1, m2, mu:
        su_radcino(mel, muq, mq3, mu3, md3, ma, ytewsb, ybewsb, m1, m2, -mu, tan(b), &rcm1, &rcm2, &rcmu);

        m1 = m1 + rcm1;
        m2 = m2 + rcm2; // r.c to m1,m2,mu at very last iter
        mu = mu - rcmu;
    }

    //
    // Neutralino masses and matrix elements
    // Adding protection for the special(unrealistic) problem m1=m2:

    double m1eqm2 = 0.0;
    double m1sav2;

    if (fabs(m1 - m2) < 1.0e-4)
    {
        m1eqm2 = 1.0;
        m1sav2 = m1;
        m1 = m1 + 1.0e-3;
    }

    //
    // Analytic formulas for the neutralino masses and the neutralino mixing matrix
    // Ahmed A Maarouf, Amr Aboshousha
    // Physical Review D - July 1992
    // (Equations for Neutralinos are taken from this. Check Page 3, 4, 5 )
    // -------------------------------------------------------------------------------------------------------------------------------

    //
    // SUPERSYMMETRY,PARTI (THEORY)
    //  Revised October 2007 by Howard E. Haber (UC Santa Cruz)
    // -------------------------------------------------------------------------------------------------------------------------------

    double eps = -1.0e-10;
    double xc2 = (m1 * m2 - pow(mz, 2) - pow(mu, 2)) - 3.0 / 8.0 * pow((m1 + m2), 2);
    double xc3 = -1.0 / 8.0 * pow((m1 + m2), 3) + 1.0 / 2.0 * (m1 + m2) * (m1 * m2 - pow(mz, 2) - pow(mu, 2)) + (m1 + m2) * pow(mu, 2);
    xc3 += +(m1 * pow(cw, 2) + m2 * pow(sw, 2)) * pow(mz, 2) - mu * pow(mz, 2) * sin(2.0 * b);
    double xc4 = +(m1 * pow(cw, 2) + m2 * pow(sw, 2)) * mu * pow(mz, 2) * sin(2.0 * b) - m1 * m2 * pow(mu, 2);
    xc4 += +1.0 / 4.0 * (m1 + m2) * ((m1 + m2) * pow(mu, 2) + (m1 * pow(cw, 2) + m2 * pow(sw, 2)) * pow(mz, 2) - mu * pow(mz, 2) * sin(2.0 * b));
    xc4 += +1.0 / 16.0 * pow((m1 + m2), 2) * (m1 * m2 - pow(mz, 2) - pow(mu, 2)) - 3.0 / 256.0 * pow((m1 + m2), 4);
    double xs = -pow(xc3, 2) - 2.0 / 27.0 * pow(xc2, 3) + 8.0 / 3.0 * xc2 * xc4;
    double xu = -1.0 / 3.0 * pow(xc2, 2) - 4.0 * xc4;

    complex cxd, cxc, cxa, cxb, cx1, cx2, cx3;
    cxd = mult((-4 * pow(xu, 3) - 27 * pow(xs, 2)), initiallize(1.0, eps));
    cxc = mult(1.0 / 2.0, adddouble((cmult(initiallize(0.0, 1.0), csqrt(mult(1.0 / 27.0, cxd)))), -xs));

    cxa = mult(creal(cpow(cxc, (1.0 / 3.0))), initiallize(1.0, -eps));
    cxb = add(mult(8.0, cxa), mult(-8.0 / 3.0 * xc2, initiallize(1.0, -eps)));

    //   Masses and couplings:
    double x0 = (m1 + m2) / 4.0;
    cx1 = add(mult(1.0 / 2.0, cxa), mult(-xc2 / 6.0, initiallize(1.0, -eps)));
    cx2 = add(mult(-1.0 / 2.0, cxa), mult(-xc2 / 3.0, initiallize(1.0, -eps)));
    cx3 = cmult(initiallize(1.0, -eps), cdiv(xc3, csqrt(cxb)));

    xmn[1] = x0 - cabs(csqrt(cx1)) + cabs(csqrt(add(cx2, cx3)));
    xmn[2] = x0 + cabs(csqrt(cx1)) - cabs(csqrt(add(cx2, mult(-1.0, cx3))));
    xmn[3] = x0 - cabs(csqrt(cx1)) - cabs(csqrt(add(cx2, cx3)));
    xmn[4] = x0 + cabs(csqrt(cx1)) + cabs(csqrt(add(cx2, mult(-1.0, cx3))));

    for (int i = 1; i <= 4; i++)
    {
        if (!isfinite(xmn[i]))
        {
            fprintf(stderr, "Cannot calculate neutralino masses: non-finite result.\n");
            exit(EXIT_FAILURE);
        }

        mn[i] = fabs(xmn[i]);
        ymn[i] = xmn[i];
        zx[i][2] = -cw / sw * (m1 - xmn[i]) / (m2 - xmn[i]);
        zx[i][3] = (mu * (m2 - xmn[i]) * (m1 - xmn[i]) - pow(mz, 2) * sb * cb * ((m1 - m2) * pow(cw, 2) + m2 - xmn[i])) / mz / (m2 - xmn[i]) / sw / (mu * cb + xmn[i] * sb);
        zx[i][4] = (-xmn[i] * (m2 - xmn[i]) * (m1 - xmn[i]) - pow(mz, 2) * cb * cb * ((m1 - m2) * pow(cw, 2) + m2 - xmn[i])) / mz / (m2 - xmn[i]) / sw / (mu * cb + xmn[i] * sb);
        zx[i][1] = 1.0 / sqrt(1.0 + pow(zx[i][2], 2) + pow(zx[i][3], 2) + pow(zx[i][4], 2));
        yz[i][1] = zx[i][1];
        yz[i][2] = zx[i][2] * zx[i][1];
        yz[i][3] = zx[i][3] * zx[i][1];
        yz[i][4] = zx[i][4] * zx[i][1];
    }

    //     ============ ordering the disorder

    if (mn[3] == mn[4])
        mn[4] = mn[4] * (1.0 + 1.e-8); // !protection

    // (such a degeneracy (within d.p. accuracy) may happen for very large mu)
    double xx0 = min1(mn[1], mn[2], mn[3], mn[4]);
    double xx1 = max1(mn[1], mn[2], mn[3], mn[4]);
    int idummy = 1;

    for (int i = 1; i <= 4; i++)
    {
        if (mn[i] == xx0)
            iord[1] = i;
        else if (mn[i] == xx1)
            iord[4] = i;
        else
        {
            irem[idummy] = i;
            idummy = idummy + 1;
        }
    }

    if (mn[irem[1]] <= mn[irem[2]])
    {
        iord[2] = irem[1];
        iord[3] = irem[2];
    }
    else
    {
        iord[2] = irem[2];
        iord[3] = irem[1];
    }

    int i;

    for (int j = 1; j <= 4; j++)
    {
        i = iord[j];
        xmn[j] = ymn[i];

        dxmn[j] = xmn[j];
        mn[j] = fabs(ymn[i]);

        for (int i1 = 1; i1 <= 4; i1++)
            z[j][i1] = yz[i][i1];
    }

    //
    // Chargino masses and matrix elements
    // -----------------------------------------------------------------------------------------------------------------------

    //
    // The Search for Supersymmetry: Probing Physics Beyond the Standard Model
    // Howard E. Haber, Gordon L. Kane
    // Page No: 137, Appendix C
    // ------------------------------------------------------------------------------------------------------------------------

    double delta = fabs(b - .25 * pi);
    double ddd = mu * cos(b) + m2 * sin(b);
    double ccc = mu * sin(b) + m2 * cos(b);
    double phim, phip;

    if (delta < 0.01)
    {
        phim = pi / 4.0 - .50 * atan((m2 - mu) / (2.0 * mw));
        phip = phim;
    }
    else if (fabs(ccc) < 1.e-5)
    {
        phim = 0.0;
        phip = atan(sqrt(2.0) * mw * sin(b) / (m2 + 1.e-5));
    }
    else if (fabs(ddd) < 1.e-5)
    {
        phip = 0.0;
        phim = atan(sqrt(2.0) * mw * cos(b) / (m2 + 1.e-5));
    }
    else
    {
        double rad = sqrt(pow((pow(m2, 2) - pow(mu, 2)), 2) + 4.0 * pow(mw, 4) * pow(cos(2.0 * b), 2) + 4.0 * pow(mw, 2) * (pow(m2, 2) + pow(mu, 2) + 2.0 * m2 * mu * sin(2.0 * b)));
        phip = atan((rad - (pow(m2, 2) - pow(mu, 2) + 2.0 * pow(mw, 2) * cos(2.0 * b))) / (2.0 * sqrt(2.0) * mw * (mu * cos(b) + m2 * sin(b))));
        phim = atan((rad - (pow(m2, 2) - pow(mu, 2) - 2.0 * pow(mw, 2) * cos(2.0 * b))) / (2.0 * sqrt(2.0) * mw * (mu * sin(b) + m2 * cos(b))));
    }

    double cp = cos(phip);
    double sp = sin(phip);
    double cm = cos(phim);
    double sm = sin(phim);

    // My convention

    u[2][2] = cm;
    u[2][1] = -sm;
    u[1][2] = sm;
    u[1][1] = cm;
    v[1][1] = cp;
    v[1][2] = sp;
    v[2][1] = -sp;
    v[2][2] = cp;

    x[1][1] = m2;
    x[1][2] = sqrt(2.0) * mw * sin(b);
    x[2][1] = sqrt(2.0) * mw * cos(b);
    x[2][2] = mu;

    while (1)
    {
        xmc[1] = (u[1][1] * x[1][1] + u[1][2] * x[2][1]) * v[1][1] + (u[1][1] * x[1][2] + u[1][2] * x[2][2]) * v[1][2];
        xmc[2] = (u[2][1] * x[1][1] + u[2][2] * x[2][1]) * v[2][1] + (u[2][1] * x[1][2] + u[2][2] * x[2][2]) * v[2][2];

        if (xmc[1] < 0.0)
        {
            // some corrections to deal with case where both m1,m2 <0:
            v[1][1] = -v[1][1];
            v[1][2] = -v[1][2];
            continue;
        }

        if (xmc[2] < 0.0)
        {
            v[2][1] = -v[2][1];
            v[2][2] = -v[2][2];
            continue;
        }
        break;
    }

    double mtemp;
    if (xmc[1] > xmc[2])
    {
        mtemp = xmc[1];
        xmc[1] = xmc[2];
        xmc[2] = mtemp;

        for (int j = 1; j <= 2; j++)
        {
            bu[j] = u[1][j];
            u[1][j] = u[2][j];
            u[2][j] = bu[j];
            bv[j] = v[1][j];
            v[1][j] = v[2][j];
            v[2][j] = bv[j];
        }
    }

    mc[1] = fabs(xmc[1]);
    mc[2] = fabs(xmc[2]);

    // some saving
    if (m1eqm2 == 1.0)
        m1 = m1sav2; // added for m1=m2 pbs (see above)

    mz = mzsave;
    mw = mwsave;
}


//
//  Input (all masses in GeV):
//    TGB       vev's ratio
//    CH_M      lightest chargino mass
//    AMU       MU parameter
//  Internal calculation: AMG (gaugino mass)
//  Output:
//    CHM(2)    chargino masses ( CHM(1) > CHM(2) )
//    U,V (2,2) chargino diagonalization matrices
//    IERR      1 (no solution for MU) 2 (divergent solution for MU)
//========================================================================

int chargino(double tgb, double ch_m, double amu, double chm[], double ubsg[3][3], double vbsg[3][3])
{
    wm = 80.4190;

    double sqrt2 = sqrt(2.0);
    double eps = 1.0e-2;
    //========================================================================
    //       definition of chargino's parameters
    //========================================================================
    double cbe = 1.0 / sqrt(1. + tgb * tgb);
    double sbe = tgb * cbe;
    double s2be = 2.0 * sbe * cbe;
    double c2be = cbe * cbe - sbe * sbe;

    //*********** chargino masses   *******************************************
    double amuq = amu * amu;
    double ch_m2 = pow(ch_m, 2);
    double wm2 = wm * wm;
    double xx = amuq - ch_m2;
    double sqrt_mu = xx * (xx + 2. * wm2) + pow((wm2 * s2be), 2);
    double amg1, amg2;

    if (sqrt_mu < 0.0)
    {
        return 1;
    }
    if (fabs(xx) < pow(eps, 6))
    {
        return 2;
    }
    if (fabs(xx) < eps)
    {
        amg1 = (wm2 * s2be - 2. * amuq / s2be) / (2. * amu);
        amg2 = 2. * amu * wm2 * s2be / xx;
    }
    else
    {
        amg1 = (wm2 * amu * s2be + ch_m * sqrt(sqrt_mu)) / xx;
        amg2 = (wm2 * amu * s2be - ch_m * sqrt(sqrt_mu)) / xx;
    }
    // nb here we can choose either the lighter or the heavier gaugino mass
    // according to whether we prefer a light or heavy heavier chargino
    //       however, choosing the max it is more likely that it will be positive
    // as m2 should be (see notes)

    double amg = max(amg1, amg2);

    if (amg < 0.0)
    {
        return 1;
    }

    double amgq = amg * amg;
    chm[2] = sqrt((amgq + amuq + 2. * wm2 - sqrt(pow((amgq - amuq), 2) + 4. * wm2 * (wm2 * c2be * c2be + amgq + amuq + 2. * amg * amu * s2be))) / 2.);
    double diff_ch = fabs(2.0 * (chm[2] - ch_m) / (chm[2] + ch_m));

    if (diff_ch > pow(eps, 2))
    {
        amg = (amg1 < amg2) ? amg1 : amg2;
        if (amg < 0.0)
        {
            return 1;
        }
        amgq = pow(amg, 2);
        chm[2] = sqrt((amgq + amuq + 2. * wm2 - sqrt(pow((amgq - amuq), 2) + 4. * wm2 * (wm2 * c2be * c2be + amgq + amuq + 2. * amg * amu * s2be))) / 2.);
        diff_ch = fabs(2. * (chm[2] - ch_m) / (chm[2] + ch_m));
        if (diff_ch > eps * eps)
        {
            return 1;
        }
    }

    chm[1] = sqrt((amgq + amuq + 2. * wm2 + sqrt(pow((amgq - amuq), 2) + 4. * wm2 * (wm2 * c2be * c2be + amgq + amuq + 2. * amg * amu * s2be))) / 2.);

    //************* u,v matrices *****************************************
    double hhh = (amg * amu - wm2 * s2be);
    double eep;
    if (hhh > 0.0)
        eep = 1.0;
    else
        eep = -1.0;

    double d_p = pow((amg + amu), 2) + 2. * wm2 * (1. - s2be);
    double d_m = pow((amg - amu), 2) + 2. * wm2 * (1. + s2be);
    double aa_p = (chm[1] + eep * chm[2]) * (amg + amu) / d_p;
    double aa_m = (chm[1] - eep * chm[2]) * (amg - amu) / d_m;
    double bb_p = wm * sqrt2 * (chm[1] + eep * chm[2]) * (sbe - cbe) / d_p;
    double bb_m = wm * sqrt2 * (chm[1] - eep * chm[2]) * (sbe + cbe) / d_m;

    double sqr = sqrt(pow((aa_p + aa_m), 2) + pow((bb_p + bb_m), 2));
    double cteta = sqr / 2.0;
    double steta = cteta * (aa_p - aa_m) / (bb_p + bb_m);
    double cphi = (aa_p + aa_m) / sqr;
    double sphi = (bb_p + bb_m) / sqr;

    vbsg[1][1] = cphi;
    vbsg[1][2] = sphi;
    vbsg[2][1] = -sphi * eep;
    vbsg[2][2] = cphi * eep;
    ubsg[1][1] = cteta;
    ubsg[1][2] = steta;
    ubsg[2][1] = -steta;
    ubsg[2][2] = cteta;
    
    // Check
    // ------------------------------------------------
    double cck1 = ubsg[1][1] * amg + ubsg[1][2] * sqrt2 * wm * cbe;
    double cck2 = ubsg[2][1] * amg + ubsg[2][2] * sqrt2 * wm * cbe;
    double cbk1 = ubsg[1][2] * amu + ubsg[1][1] * sqrt2 * wm * sbe;
    double cbk2 = ubsg[2][2] * amu + ubsg[2][1] * sqrt2 * wm * sbe;
    double c1 = cck1 * vbsg[1][1] + cbk1 * vbsg[1][2] - chm[1];
    double c2 = cck1 * vbsg[2][1] + cbk1 * vbsg[2][2];
    double c3 = cck2 * vbsg[1][1] + cbk2 * vbsg[1][2];
    double c4 = cck2 * vbsg[2][1] + cbk2 * vbsg[2][2] - chm[2];


    if (fabs(c1) > eps)
        printf("\ncheck failed c1= %e", c1);
    if (fabs(c2) > eps)
        printf("\ncheck failed c2= %e", c2);
    if (fabs(c3) > eps)
        printf("\ncheck failed c3= %e", c3);
    if (fabs(c4) > eps)
        printf("\ncheck failed c4= %e", c4);
    return 0;
}



//
//  Gluino : 
//  calculates the radiative correction to the gluino mass, delgino.
//  the input parameters at EWSB scale are:
//  alphas,m3: the strong coupling constant and the su[3] gaugino mass,
//  msu1,msu2,msd1,msd2,msb1,msb2,mst1,mst2: the squark masses.
//-------------------------------------------------------------------------------------------------------------------------------------

void su_ginocr(double alphas, double m3, double mb, double mt, double *delgino)
{
    // EWSB sfermion state; masses and angles use the same convention.
    const double msu1 = msu1bp;
    const double msu2 = msu2bp;
    const double msd1 = msd1bp;
    const double msd2 = msd2bp;
    const double msb1 = msb1bp;
    const double msb2 = msb2bp;
    const double mst1 = mst1bp;
    const double mst2 = mst2bp;



    double mu = 0.005;
    double md = 0.015;
    double ms = 0.190;
    double mc = 1.42;
    double msc1 = msu1;
    double msc2 = msu2;
    double mss1 = msd1;
    double mss2 = msd2;


    if (kpole == 1)
        scale = sqrt(mst1 * mst2);

    double sumb1 = 0.0;

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Implementation of the Eq. D44
    // -------------------------------------------------------------------------

    sumb1 += +creal(su_b1(pow(m3, 2), mu, msu1)) + creal(su_b1(pow(m3, 2), mu, msu2));
    sumb1 += +creal(su_b1(pow(m3, 2), md, msd1)) + creal(su_b1(pow(m3, 2), md, msd2));
    sumb1 += +creal(su_b1(pow(m3, 2), ms, mss1)) + creal(su_b1(pow(m3, 2), ms, mss2));
    sumb1 += +creal(su_b1(pow(m3, 2), mc, msc1)) + creal(su_b1(pow(m3, 2), mc, msc2));
    sumb1 += +creal(su_b1(pow(m3, 2), mb, msb1)) + creal(su_b1(pow(m3, 2), mb, msb2));
    sumb1 += +creal(su_b1(pow(m3, 2), mt, mst1)) + creal(su_b1(pow(m3, 2), mt, mst2));

    double sumb0 = mb * sin(2 * thebbp) * (creal(su_b0(pow(m3, 2), mb, msb1)) - creal(su_b0(pow(m3, 2), mb, msb2)));
    sumb0 += +mt * sin(2 * thetbp) * (creal(su_b0(pow(m3, 2), mt, mst1)) - creal(su_b0(pow(m3, 2), mt, mst2)));

    *delgino = 3 * alphas / pi / 4 * m3 * (5.e0 - 3 * log(pow(m3, 2) / pow(scale, 2))) - alphas / pi / 4 * m3 * sumb1 - alphas / pi / 4 * sumb0;
}


//
// Calculates the radiative corrections to the gaugino and mu mass parameters. input parameters at ewsb scale are:
// 	ml1,mq1,mq3,mu3,md3: sfermion mass parameters of 1st and 3d generations
// 	ma,tb: pseudoscalar higgs boson mass and tan(beta)
// 	yt,yb: top and bottom yukawa couplings,
// 	m1,m2,mu: bare gaugino and higgs mass parameters.
// The outputs are the radiative corrections  rcm1,rcm2,rcmu to m1,m2, mu
// -----------------------------------------------------------------------------------------------------------------------

//
//	Precision corrections in the minimal supersymmetric standard model
//		Damien M. Pierce,
//		Jonathan A. Bagger,
//		Konstantin T. Matchev
//		Ren-Jie Zhang
//	Ref : arXiv:hep-ph/9606211v3
// -----------------------------------------------------------------------------------------------------------------------

void su_radcino(double ml1, double mq1, double mq3, double mu3, double md3, double ma, double yt, double yb, double m1, double m2, double mu, double tb, double *rcm1, double *rcm2, double *rcmu)
{

    if (kpole == 1)
        scale = sqrt(msttr1 * msttr2);

    double cw = g2ewsb / sqrt(pow(g1ewsb, 2) + pow(g2ewsb, 2));
    double sw = sqrt(1.0 - pow(cw, 2));
    double b = atan(tb);
    double ep = 1.0e-5;
    double amu = fabs(mu);
    double alphewsb = pow((g2ewsb * sw), 2) / (4 * pi);

    //
    // The dominant correction to M1 comes from quark/squark, chargino/charged-Higgs and neutralino/neutral-Higgs loops
    // Eq (25)
    // --------------------------------------------------------------------------------------------------------------------

    double rm1 = 0.0;
    rm1 += 11.0 * creal(su_b1(pow(m1, 2), ep, mq1));
    rm1 += +9.0 * creal(su_b1(pow(m1, 2), ep, ml1));
    rm1 += +mu / m1 * sin(2 * b) * (creal(su_b0(pow(m1, 2), amu, ma)) - creal(su_b0(pow(m1, 2), amu, mz)));
    rm1 += +creal(su_b1(pow(m1, 2), amu, ma));
    rm1 += +creal(su_b1(pow(m1, 2), amu, mz));

    *rcm1 = -alphewsb / (4.0 * pi * pow(cw, 2)) * rm1 * m1;

    //
    // The corrections to M2 from quark/squark and Higgs loops and the gauge boson loops
    // 	Eq (27), Eq (29)
    // --------------------------------------------------------------------------------------------------------------------

    double rm2 = 0.0;
    rm2 += 9.0 * creal(su_b1(pow(m2, 2), ep, mq1));
    rm2 += +3.0 * creal(su_b1(pow(m2, 2), ep, ml1));
    rm2 += +mu / m2 * sin(2 * b) * (creal(su_b0(pow(m2, 2), amu, ma)) - creal(su_b0(pow(m2, 2), amu, mz)));
    rm2 += +creal(su_b1(pow(m2, 2), amu, ma));
    rm2 += +creal(su_b1(pow(m2, 2), amu, mz));
    rm2 += -4.0 * (2.0 * creal(su_b0(pow(m2, 2), m2, mw)) - creal(su_b1(pow(m2, 2), m2, mw)));

    *rcm2 = -alphewsb / (4.0 * pi * pow(sw, 2)) * rm2 * m2;

    //
    //	The corrections to  are obtained in a similar manner
    // 	Eq (31)
    // --------------------------------------------------------------------------------------------------------------------

    double rmu1 = 0.0;
    rmu1 += (pow(ybewsb, 2) + pow(ytewsb, 2)) * creal(su_b1(pow(amu, 2), ep, mq3));
    rmu1 += +pow(ytewsb, 2) * creal(su_b1(pow(amu, 2), ep, mu3));
    rmu1 += +pow(ybewsb, 2) * creal(su_b1(pow(amu, 2), ep, md3));

    double rmu2 = 0.0;
    rmu2 += creal(su_b1(pow(amu, 2), m2, ma));
    rmu2 += +creal(su_b1(pow(amu, 2), m2, mz));
    rmu2 += +2.0 * creal(su_b1(pow(amu, 2), amu, mz));
    rmu2 += -4.0 * creal(su_b0(pow(amu, 2), amu, mz));

    *rcmu = (-3.0 / (32 * pow(pi, 2)) * rmu1 - 3 * alphewsb / (16 * pi * pow(sw, 2)) * rmu2) * mu;
}
